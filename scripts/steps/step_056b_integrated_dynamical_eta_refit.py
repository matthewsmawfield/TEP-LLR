#!/usr/bin/env python3
"""
Step 056b: Integrated-template dynamical η extraction on residual archives.

Step 056 extracted η through the linearized template δr ≈ η·A·cos(D) on
published post-fit residuals. This step replaces the circular-limit template
with a numerically integrated response template for the restricted
Sun+Earth+Moon geocentric problem. The extraction remains a correlation of
already-fitted residual archives with a common prescribed template; it is
not a physical INPOP or DE430 production-ephemeris refit.

    ẍ = −(GM_E+GM_M) r/r³ + GM_⊙[(r_s−r)/|r_s−r|³ − r_s/r_s³]
        + η·(U_E/c²)·g_⊙(t)·û_⊙(t),      U_E/c² = GM_E/(c²R_E),

is integrated from de421 initial conditions at η=0 and η=1 with identical
numerics (DOP853, rtol=1e-11); their difference isolates the forced
Nordtvedt response on the real eccentric solar-tide orbit, including the
(a_⊕/r_⊕(t))² solar-distance modulation — a strict superset of step_056's
manually-added cos(D)·heliocentric channel. The geocentric radial
projection is demodulated at the synodic phase D(t) in sliding windows to
separate the bounded D-locked forced response from the orbit phase-slip
beat; the resulting s_η(t) template (metres per unit η) enters a uniform
cross-channel regression against the published post-fit residual archives in
place of A·cos(D). The homogeneous (initial-state) part of the response —
absorbed by the state refit in a production ephemeris — is projected out by
the six-parameter state-transition design before template construction.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from skyfield.api import load

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.llr_constants import ETA_SCALE_FACTOR
from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.provenance import provenance_block, write_json
from scripts.utils.statistical_utils import detect_outliers_sigma, robust_regression

logger = TEPLogger("step_056b")
set_step_logger(logger)

C_LIGHT = 299_792_458.0            # m/s
GM_EARTH = 3.986004418e14          # m^3/s^2
GM_MOON = 4.902800066e12           # m^3/s^2
GM_EM = GM_EARTH + GM_MOON
GM_SUN = 1.32712440018e20          # m^3/s^2
R_EARTH = 6.3781e6                 # m
AU_M = 1.495978707e11              # m
SYNODIC_D = 29.530589              # days
ANOMALISTIC_D = 27.55455           # days
DRACONIC_D = 27.21222              # days
CADENCE_D = 0.25                   # output cadence
SPAN_YEARS = 4.0                   # per-block double-integration span
BLOCK_STEP_YEARS = 3.5             # anchored blocks overlap the baseline
TEMPLATE_KERNEL = PROJECT_ROOT / "data" / "ephemeris" / "de421.bsp"
INPOP_RESIDUALS = PROJECT_ROOT / "data" / "processed" / "INPOP19a_all_stations_residuals.csv"
DE430_RESIDUALS = PROJECT_ROOT / "data" / "processed" / "DE430_all_residuals.csv"

# Earth gravitational self-energy fraction incl. internal density profile;
# the standard LLR convention (Dickey et al. 1994; Williams et al.).
U_E_C2 = 4.45e-10                                # dimensionless
A_NORDTVEDT = U_E_C2 * GM_SUN / AU_M**2         # ~2.64e-12 m/s^2 at 1 AU


def load_ephemeris():
    """Load the declared DE421 template kernel, not the unrelated de440 kernel.

    DE421 is used only as a prescribed geometric solar/lunar template.  It is
    not a refit of either the INPOP or DE430 production ephemerides.
    """
    if not TEMPLATE_KERNEL.is_file():
        raise FileNotFoundError(
            f"Required DE421 template kernel missing: {TEMPLATE_KERNEL}"
        )
    return load(str(TEMPLATE_KERNEL)), load.timescale(), TEMPLATE_KERNEL


def geometric_position(planets, observer_name: str, target_name: str, t):
    """Instantaneous geometric target-minus-observer state (no light-time offset)."""
    return planets[target_name].at(t) - planets[observer_name].at(t)


def clean_residual_frame(df: pd.DataFrame) -> pd.DataFrame:
    required = {"residual_m", "elongation_rad", "date_julian", "date_julian_year"}
    missing = required - set(df.columns)
    if missing:
        raise KeyError(f"Residual frame missing required columns: {sorted(missing)}")
    mask = ~detect_outliers_sigma(df["residual_m"].values, sigma_threshold=6.0)
    return df.loc[mask].copy()


def integrate_eta_pair(jd0: float, planets, ts):
    """Integrate the restricted problem at eta=0 and eta=1 from de421 state, plus
    the 6-parameter homogeneous state transition matrix Phi(t, t0) so that the
    initial-state transient (absorbed by a production ephemeris state fit) is
    projected out to leave the steady-state forced Nordtvedt particular response."""
    day = 86400.0
    jd_grid = np.arange(jd0, jd0 + SPAN_YEARS * 365.25, CADENCE_D)
    t = ts.tt(jd=jd_grid)

    # Geometric states are required for a dynamical template.  Skyfield's
    # astrometric observe() positions contain light-time offsets; those are
    # appropriate for pointing but not for initialising equations of motion.
    sun_pos = geometric_position(planets, "earth", "sun", t).position.km * 1e3
    spl_sun = [CubicSpline(jd_grid, sun_pos[i]) for i in range(3)]

    m0 = geometric_position(planets, "earth", "moon", ts.tt(jd=jd0))
    state0 = np.concatenate([m0.position.km * 1e3, m0.velocity.km_per_s * 1e3])

    def rhs(t_s, y, eta):
        rs = np.array([spl_sun[i](jd0 + t_s / day) for i in range(3)])
        rsm = np.linalg.norm(rs)
        d = rs - y[:3]
        rm = np.linalg.norm(y[:3])
        acc = (
            -GM_EM * y[:3] / rm**3
            + GM_SUN * (d / np.linalg.norm(d)**3 - rs / rsm**3)
            + eta * A_NORDTVEDT * (AU_M / rsm) ** 2 * rs / rsm
        )
        return np.concatenate([y[3:], acc])

    t_span = (0.0, (jd_grid[-1] - jd0) * day)
    kw = dict(method="DOP853", rtol=1e-11, atol=1e-13, dense_output=True, max_step=0.5 * day)
    sol0 = solve_ivp(lambda t_, y: rhs(t_, y, 0.0), t_span, state0, **kw)
    sol1 = solve_ivp(lambda t_, y: rhs(t_, y, 1.0), t_span, state0, **kw)
    if not (sol0.success and sol1.success):
        raise RuntimeError("Integration failed on eta=0/1 pair")

    # 6-parameter homogeneous state transition basis at eta=0
    t_eval = (jd_grid - jd0) * day
    rh = sol0.sol(t_eval)[:3]
    rh = rh / np.linalg.norm(rh, axis=0)
    eps_vec = [10.0, 10.0, 10.0, 1e-5, 1e-5, 1e-5]
    H_cols = []
    for k in range(6):
        st = state0.copy()
        st[k] += eps_vec[k]
        sol_k = solve_ivp(lambda t_, y: rhs(t_, y, 0.0), t_span, st, **kw)
        if not sol_k.success:
            raise RuntimeError(f"Homogeneous state integration failed for k={k}")
        dr_k = (sol_k.sol(t_eval)[:3] - sol0.sol(t_eval)[:3]) / eps_vec[k]
        H_cols.append(np.einsum("ij,ij->j", dr_k, rh))
    H = np.column_stack(H_cols)
    return jd_grid, sol0, sol1, H, jd0


def elongation_on_grid(jd_grid, planets, ts):
    t = ts.tt(jd=jd_grid)
    m = geometric_position(planets, "earth", "moon", t).position.km
    s = geometric_position(planets, "earth", "sun", t).position.km
    m = m / np.linalg.norm(m, axis=0)
    s = s / np.linalg.norm(s, axis=0)
    return np.arccos(np.clip(np.einsum("ij,ij->j", m, s), -1, 1))


def build_template(jd_eval, jd_grid, sol0, sol1, H, jd0, planets, ts):
    """eta-difference -> 6-state homogeneous projection -> D-demodulated template."""
    day = 86400.0
    t_eval = (jd_grid - jd0) * day
    dr = (sol1.sol(t_eval)[:3] - sol0.sol(t_eval)[:3])         # m per unit eta
    rh = sol0.sol(t_eval)[:3]
    rh = rh / np.linalg.norm(rh, axis=0)
    s_raw = np.einsum("ij,ij->j", dr, rh)                     # unadjusted range signature

    # Project out the 6-parameter homogeneous Keplerian initial-state transient
    H_scale = np.linalg.norm(H, axis=0)
    H_n = H / H_scale
    coef_H, *_ = np.linalg.lstsq(H_n, s_raw, rcond=None)
    s_particular = s_raw - np.sum(H_n * coef_H[None, :], axis=1)

    D = elongation_on_grid(jd_grid, planets, ts)
    n_win = int(round(2 * SYNODIC_D / CADENCE_D))
    n = len(jd_grid)
    A = np.full(n, np.nan); phi = np.full(n, np.nan)
    for i in range(n):
        lo, hi = max(0, i - n_win // 2), min(n, i + n_win // 2)
        X = np.column_stack([np.cos(D[lo:hi]), np.sin(D[lo:hi]), np.ones(hi - lo)])
        coef, *_ = np.linalg.lstsq(X, s_particular[lo:hi], rcond=None)
        A[i], phi[i] = np.hypot(coef[0], coef[1]), np.arctan2(coef[1], coef[0])
    # Identity: coef[0]*cos(D) + coef[1]*sin(D) == A * cos(D - phi)
    s_locked = A * np.cos(D - phi)

    return jd_grid, s_locked, {
        "A_mean_m": float(np.nanmean(A)),
        "A_std_m": float(np.nanstd(A)),
        "particular_peak_m": float(np.max(np.abs(s_particular))),
        "raw_unprojected_peak_m": float(np.max(np.abs(s_raw))),
        "corr_particular_cosD": float(np.corrcoef(s_particular, np.cos(D))[0, 1]),
    }


def nuisance_columns(jd, elong):
    return {
        "cos2D": np.cos(2.0 * elong),
        "sin_anom": np.sin(2 * np.pi * jd / ANOMALISTIC_D),
        "cos_anom": np.cos(2 * np.pi * jd / ANOMALISTIC_D),
        "sin_drac": np.sin(2 * np.pi * jd / DRACONIC_D),
        "cos_drac": np.cos(2 * np.pi * jd / DRACONIC_D),
        "sin_y": np.sin(2 * np.pi * jd / 365.25),
        "cos_y": np.cos(2 * np.pi * jd / 365.25),
        "trend": (jd - jd.mean()) / 365.25,
        "const": np.ones(len(jd)),
    }


def refit_channel(df, label, s_eta, sample_label="full_archive"):
    """Fit the linearized and integrated templates on one residual archive.

    Uniform weighting is used deliberately: the DE430 residual product used
    here carries no published per-shot sigma column, so precision weighting
    only the INPOP side would make the two channels non-comparable.  This is
    a residual-template correlation extraction, not a physical ephemeris
    refit.
    """
    if len(df) != len(s_eta):
        raise ValueError(
            f"{label}: template/data length mismatch ({len(s_eta)} vs {len(df)})"
        )
    resid = df["residual_m"].values
    jd = df["date_julian"].values
    elong = df["elongation_rad"].values
    n = len(df)
    if n < 20:
        raise ValueError(f"{label}/{sample_label}: insufficient rows ({n})")

    nuis = nuisance_columns(jd, elong)
    D_nuis = np.column_stack(list(nuis.values()))

    design_lin = np.column_stack([np.cos(elong), D_nuis])
    fl = robust_regression(resid, design_lin, scale_errors_by_birge=False)
    eta_lin = float(fl["coefficients"][0] / ETA_SCALE_FACTOR)
    eta_lin_e = float(fl["errors"][0] / ETA_SCALE_FACTOR)

    design_int = np.column_stack([s_eta, D_nuis])
    fi = robust_regression(resid, design_int, scale_errors_by_birge=False)
    eta_int = float(fi["coefficients"][0])
    eta_int_e = float(fi["errors"][0])

    with np.errstate(all="ignore"):
        rss_lin = float(np.sum((resid - design_lin @ fl["coefficients"]) ** 2))
        rss_int = float(np.sum((resid - design_int @ fi["coefficients"]) ** 2))

    return {
        "ephemeris": label,
        "sample": sample_label,
        "n_obs": int(n),
        "weighting": "uniform (common cross-channel treatment; DE430 product lacks per-shot sigma_m)",
        "eta_linearized": eta_lin,
        "eta_linearized_error": eta_lin_e,
        "snr_linearized": float(abs(eta_lin) / max(eta_lin_e, 1e-20)),
        "eta_integrated": eta_int,
        "eta_integrated_error": eta_int_e,
        "snr_integrated": float(abs(eta_int) / max(eta_int_e, 1e-20)),
        "delta_eta_integrated_minus_linearized": eta_int - eta_lin,
        "rss_linearized_m2": rss_lin,
        "rss_integrated_m2": rss_int,
        "rss_reduction_integrated_m2": rss_lin - rss_int,
        "rss_reduction_integrated_percent": 100.0 * (rss_lin - rss_int) / rss_lin,
        "template_corr_cosD_epochs": float(np.corrcoef(s_eta, np.cos(elong))[0, 1]),
        "condition_number": float(fi["condition_number"]),
    }


def compare_channels(inpop: dict, de430: dict, prefix: str) -> dict:
    """Compute cross-channel differences and quadrature errors once, in one place."""
    out = {}
    for stem, value_key, error_key in (
        ("integrated", "eta_integrated", "eta_integrated_error"),
        ("linearized", "eta_linearized", "eta_linearized_error"),
    ):
        delta = float(inpop[value_key] - de430[value_key])
        delta_error = float(np.sqrt(
            inpop[error_key] ** 2 + de430[error_key] ** 2
        ))
        sigma = float(abs(delta) / max(delta_error, 1e-30))
        out[stem] = {
            "delta_eta_inpop19a_minus_de430": delta,
            "delta_eta_error_nominal_independent": delta_error,
            "delta_sigma_nominal_independent": sigma,
            "same_sign": bool(np.sign(inpop[value_key]) == np.sign(de430[value_key])),
            "both_negative": bool(inpop[value_key] < 0.0 and de430[value_key] < 0.0),
            "consistent_within_2sigma_nominal": bool(sigma < 2.0),
            "consistent_within_3sigma_nominal": bool(sigma < 3.0),
        }
    out["comparison_note"] = (
        "Quadrature propagation is the nominal zero-covariance calculation. "
        "INPOP19a and DE430 are fitted to overlapping LLR normal-point archives, "
        "so their residual channels are not statistically independent and this "
        "sigma is a template-comparison diagnostic, not an independent replication."
    )
    out["window"] = prefix
    return out


def subset_by_window(df, s_eta, jd_lo, jd_hi):
    mask = (df["date_julian"].values >= jd_lo) & (df["date_julian"].values <= jd_hi)
    return df.loc[mask].copy(), s_eta[mask]


def main():
    planets, ts, kernel_path = load_ephemeris()

    input_files = {
        "INPOP19a": INPOP_RESIDUALS,
        "DE430": DE430_RESIDUALS,
    }
    frames = {
        label: clean_residual_frame(pd.read_csv(path))
        for label, path in input_files.items()
    }

    # Anchored blocks tile the full residual baseline.  The 30 d trim is in
    # days (not array indices); overlapping regions are assigned once, to the
    # earliest covering block, so later blocks cannot silently overwrite the
    # template values used in the extraction.
    jd_all = np.concatenate([f["date_julian"].values for f in frames.values()])
    s_eta_all = np.full(len(jd_all), np.nan)
    assigned = np.zeros(len(jd_all), dtype=bool)
    jd_lo = float(jd_all.min()) - 30.0
    jd_hi = float(jd_all.max()) + 30.0
    block_diags = []
    jd0 = jd_lo
    while jd0 < jd_hi:
        jd_grid, sol0, sol1, H, jd0_ = integrate_eta_pair(jd0, planets, ts)
        g, s_locked, d = build_template(jd_all, jd_grid, sol0, sol1, H, jd0_, planets, ts)
        spl = CubicSpline(g, s_locked)
        edge_days = 30.0
        m = (
            (jd_all >= g[0] + edge_days)
            & (jd_all <= g[-1] - edge_days)
            & (~assigned)
        )
        if m.any():
            s_eta_all[m] = spl(jd_all[m])
            assigned[m] = True
        block_diags.append({"jd0": jd0_, **d})
        jd0 += BLOCK_STEP_YEARS * 365.25
    if np.isnan(s_eta_all).any():
        missing = int(np.isnan(s_eta_all).sum())
        raise RuntimeError(
            f"DE421 template blocks leave {missing} residual epochs uncovered; "
            "no interpolation fallback is permitted in the hash-locked extraction"
        )

    A_means = [d["A_mean_m"] for d in block_diags]
    diag = {
        "n_blocks": len(block_diags),
        "A_mean_m": float(np.mean(A_means)),
        "A_std_m": float(np.std(A_means)),
        "A_min_max_m": [float(np.min(A_means)), float(np.max(A_means))],
        "blocks": block_diags,
    }

    slices = {}
    i0 = 0
    for label, df in frames.items():
        slices[label] = slice(i0, i0 + len(df))
        i0 += len(df)

    channels = {}
    channel_templates = {}
    for label, df in frames.items():
        s_eta = s_eta_all[slices[label]]
        channel_templates[label] = s_eta
        channels[label] = refit_channel(df, label, s_eta, sample_label="full_archive")

    cross_full = compare_channels(channels["INPOP19a"], channels["DE430"], "full_archives_nominal")

    # Matched-window control: the DE430 residual product spans only part of
    # the INPOP19a baseline, so the full-archive comparison is supplemented
    # rather than interpreted as a like-for-like replication.
    de_jd = frames["DE430"]["date_julian"].values
    jd_win_lo, jd_win_hi = float(de_jd.min()), float(de_jd.max())
    channels_matched = {}
    for label, df in frames.items():
        dfw, sw = subset_by_window(df, channel_templates[label], jd_win_lo, jd_win_hi)
        channels_matched[label] = refit_channel(
            dfw, label, sw, sample_label="de430_matched_window"
        )
    cross_matched = compare_channels(
        channels_matched["INPOP19a"], channels_matched["DE430"], "de430_matched_window"
    )
    window_meta = {
        "definition": "INPOP19a rows restricted to the exact min/max Julian-date span of the DE430 residual product",
        "jd_min": jd_win_lo,
        "jd_max": jd_win_hi,
    }

    summary = {
        "step": "056b_integrated_dynamical_eta_refit",
        "status": "PASS",
        "forcing_coefficient_m_s2": A_NORDTVEDT,
        "estimand_classification": {
            "what_it_is": (
                "correlation of published post-fit LLR residual archives with a common, "
                "prescribed DE421-geometry Nordtvedt response template"
            ),
            "what_it_is_not": (
                "not a physical refit of the INPOP or DE430 production ephemerides; "
                "solar/planetary states, lunar initial conditions, mass parameters, "
                "station coordinates, and empirical model parameters are not re-estimated"
            ),
            "physical_refit_status": "external source-level INPOP/DE430 integrator refit remains required",
        },
        "provenance": provenance_block(
            root=PROJECT_ROOT,
            script_path=Path(__file__).resolve(),
            inputs=[
                (TEMPLATE_KERNEL, "prescribed DE421 solar/lunar geometry kernel"),
                (INPOP_RESIDUALS, "processed INPOP19a post-fit residual archive"),
                (DE430_RESIDUALS, "processed DE430 post-fit residual archive"),
            ],
            estimand="residual-template correlation coefficient eta_int for a prescribed Nordtvedt response",
            limitations=(
                "common-template correlation only; uniform cross-channel weighting; "
                "zero-covariance cross-ephemeris sigma is nominal because both archives "
                "derive from overlapping LLR normal points"
            ),
        ),
        "integration": {
            "model": "restricted Sun+Earth+Moon geocentric (prescribed DE421 geometric Sun), DOP853 rtol=1e-11",
            "template_kernel": str(kernel_path.relative_to(PROJECT_ROOT)),
            "block_span_years": SPAN_YEARS,
            "block_step_years": BLOCK_STEP_YEARS,
            "edge_trim_days": 30.0,
            "overlap_assignment": "first covering block owns each epoch; no overwrite or interpolation fallback",
            "state_geometry": "instantaneous geometric Earth-Moon/Earth-Sun states, not light-time astrometric positions",
            "homogeneous_state_projection": "6-parameter initial state (r0, v0) projected out per block via state transition matrix Phi(t, t0) to isolate the steady-state forced Nordtvedt particular response",
        },
        "template_diagnostics": diag,
        "channels": channels,
        "cross_ephemeris": cross_full,
        "matched_window": {
            **window_meta,
            "channels": channels_matched,
            "cross_ephemeris": cross_matched,
        },
        "note": (
            "Eta-response template obtained by double integration (eta=0 vs eta=1) "
            "of the restricted problem with the 6-parameter homogeneous initial-state "
            "transient projected out per block, then demodulated as A(t)*cos(D - phi(t)) "
            "at the synodic phase in sliding windows. The coefficient is a template-correlation "
            "amplitude on already-fitted residual archives. The linearized comparison retains "
            f"ETA_SCALE_FACTOR={ETA_SCALE_FACTOR} m."
        ),
    }
    out = PROJECT_ROOT / "results" / "step_056b_integrated_dynamical_eta.json"
    out_canonical = (PROJECT_ROOT / "results" / "outputs"
                     / "step_056b_integrated_dynamical_eta.json")
    write_json(out, summary)
    write_json(out_canonical, summary)
    print_status(f"-> {out_canonical}", "INFO")
    print_status(
        f"template: A={diag['A_mean_m']:.2f}±{diag['A_std_m']:.2f} m per eta "
        f"across {diag['n_blocks']} blocks", "INFO")
    for label, ch in channels.items():
        print_status(
            f"{label}: eta_lin={ch['eta_linearized']:+.4e}±{ch['eta_linearized_error']:.1e}  "
            f"eta_int={ch['eta_integrated']:+.4e}±{ch['eta_integrated_error']:.1e}  "
            f"corr={ch['template_corr_cosD_epochs']:.3f}", "INFO")
    cx = cross_full["integrated"]
    print_status(
        "full-archive cross-ephemeris integrated delta "
        f"{cx['delta_eta_inpop19a_minus_de430']:+.4e}±{cx['delta_eta_error_nominal_independent']:.1e} "
        f"({cx['delta_sigma_nominal_independent']:.2f} sigma nominal)", "INFO")
    cm = cross_matched["integrated"]
    print_status(
        "matched-window cross-ephemeris integrated delta "
        f"{cm['delta_eta_inpop19a_minus_de430']:+.4e}±{cm['delta_eta_error_nominal_independent']:.1e} "
        f"({cm['delta_sigma_nominal_independent']:.2f} sigma nominal)", "INFO")


if __name__ == "__main__":
    main()
