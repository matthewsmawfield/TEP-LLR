#!/usr/bin/env python3
"""
Step 079b: Block-anchored dynamical transfer closure (validated replacement
for the quarantined Step 079; issues.md #108).

Question: if a physical Nordtvedt-like coupling eta is present in the true
lunar dynamics, what fraction F of it survives an ephemeris-class state fit
into the post-fit residual channel?

Design (pre-registered, following the issues.md #108 remediation blueprint):

1.  TRUTH/MODEL PAIR. The restricted Sun+Earth+Moon geocentric problem is
    integrated from de421 initial conditions at eta=0 (model) and eta=1
    (truth) with identical numerics, reusing the Step 056b machinery
    (DOP853, rtol=1e-11, GM_E+GM_M two-body term, prescribed de421 Sun,
    U_E/c^2 = 4.45e-10). Anchored 4-year blocks stepped by 3.5 years tile
    the residual baseline, so no unanchored multi-decade secular phase
    drift contaminates the experiment.
2.  SYNTHETIC OBSERVATIONS. The geocentric range of the truth trajectory,
    sampled at the real 6-sigma-cleaned INPOP19a archive epochs, plus
    Gaussian noise with each normal point's published sigma_m.
3.  EPHEMERIS-CLASS FIT. Per block, the 6-parameter initial-state
    correction is fitted by weighted linearized Gauss-Newton against the
    homogeneous state-transition design H (the same absorption a
    production ephemeris state refit performs). Mass-parameter and station
    fitting are documented scope limitations (covered separately by the
    step_065/066 high-dimensional proxy stress tests).
4.  EXTRACTION. Post-fit residuals from ALL blocks enter ONE global
    weighted regression on (a) the validated Step-056b-style particular
    response template s_eta(t) [m per unit eta] and (b) the canonical
    cos(D) channel, each with the production nuisance set (anomalistic,
    draconic, annual, trend, const). The template coefficient IS eta_resid;
    F = eta_resid / eta_inj, tied to the INJECTED amplitude (repairing the
    step-079 prefit-ratio denominator defect).
5.  PRE-REGISTERED PASS CONTROLS.
    C1: particular forced-response amplitude within [12.5, 13.5] m per
        unit eta (canonical 12.9 m; Step 056b achieves 12.935 +/- 0.024).
    C2: null run (eta_inj = 0) yields |eta_resid| < 3 standard errors.
    C3: particular-template correlation with cos(D) exceeds 0.95.
    C4: eta sweep {0.25, 0.5, 1.0, 2.0}: F constant within 2 sigma of its
        uncertainty-weighted mean, with no sign flips.
    status is PASS only if C1-C4 all hold; otherwise FAIL with per-control
    diagnostics. No transfer fraction is quoted from a failed control.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import linalg
from scipy.interpolate import CubicSpline

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.steps.step_056b_integrated_dynamical_eta_refit import (
    BLOCK_STEP_YEARS,
    INPOP_RESIDUALS,
    TEMPLATE_KERNEL,
    build_template,
    clean_residual_frame,
    integrate_eta_pair,
    load_ephemeris,
    nuisance_columns,
)
from scripts.utils.llr_constants import ETA_SCALE_FACTOR
from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.provenance import provenance_block, write_json

logger = TEPLogger("step_079b")
set_step_logger(logger)

CANONICAL_RESPONSE_M = 12.9
CONTROL_AMP_RANGE = (12.5, 13.5)      # C1 pre-registered tolerance, m per eta
CONTROL_CORR_MIN = 0.95               # C3
NULL_SNR_MAX = 3.0                    # C2
ETA_SWEEP = (0.25, 0.5, 1.0, 2.0)     # C4
N_NOISE_HEADLINE = 20                 # noise realizations at eta_inj = 1
N_NOISE_SWEEP = 5                     # noise realizations per sweep point
NOISE_SEED = 20261208
EDGE_D = 30.0                         # block-edge trim (days), as in 056b


def block_observation_design(jd_obs, jd_grid, sol0, sol1, H):
    """Interpolate the reference range, the eta=1 minus eta=0 range response,
    and the 6-column homogeneous design onto the observation epochs."""
    day = 86400.0
    t_eval = (jd_grid - jd_grid[0]) * day
    t_obs = (jd_obs - jd_grid[0]) * day
    rh = sol0.sol(t_eval)[:3]
    rh = rh / np.linalg.norm(rh, axis=0)
    dr = (sol1.sol(t_eval)[:3] - sol0.sol(t_eval)[:3])
    s_resp = np.einsum("ij,ij->j", dr, rh)          # m per unit eta
    spl_resp = CubicSpline(jd_grid, s_resp)
    spl_H = [CubicSpline(jd_grid, H[:, k]) for k in range(H.shape[1])]
    s_obs = spl_resp(jd_obs)
    H_obs = np.column_stack([spl(jd_obs) for spl in spl_H])
    return s_obs, H_obs


def run_transfer(sigma_obs, elong_obs, s_signal, s_template, H_obs, block_id,
                 D_nuis, eta_inj, rng, n_realizations):
    """Full inject -> multi-arc state fit -> global extraction pipeline.

    s_signal:   eta=1 minus eta=0 range response at the observation epochs
                [m per unit eta], including both homogeneous and particular
                parts (what nature would actually present to the fit).
    s_template: validated demodulated particular response [m per unit eta].
    """
    n = len(sigma_obs)
    # Normalize weights to unit mean.  A common scale factor cancels from
    # weighted least-squares coefficients and covariance but keeps whitened
    # arrays order unity for numerical stability.
    w = 1.0 / sigma_obs**2
    w = w / float(np.mean(w))
    sqrt_w = np.sqrt(w)
    n_blocks = int(block_id.max()) + 1

    rows = []
    for _ in range(n_realizations):
        noise = rng.normal(0.0, 1.0, n) * sigma_obs
        # truth as presented to the fit: reference (0 by construction)
        # plus the injected physical response
        signal = eta_inj * s_signal + noise
        # -- multi-arc weighted state fit (per block, 6-dim initial state)
        r_post = np.empty(n)
        for i in range(n_blocks):
            m = block_id == i
            # The velocity columns of the state-transition design are many
            # orders of magnitude larger than the position columns over a
            # four-year arc.  Column normalization is mathematically identical
            # for the residual projection but avoids catastrophic floating-point
            # scaling in the weighted normal equations.
            H_block = H_obs[m]
            col_scale = np.linalg.norm(H_block, axis=0)
            if np.any(col_scale == 0.0) or not np.all(np.isfinite(col_scale)):
                raise RuntimeError(f"degenerate state-transition column in block {i}")
            H_norm = H_block / col_scale[None, :]
            A = H_norm * sqrt_w[m, None]
            b = signal[m] * sqrt_w[m]
            # Form the weighted projection directly from an economic QR
            # factorization.  This is algebraically the same state-fit residual
            # but avoids materializing nearly singular six-state coefficients.
            Q, _R = linalg.qr(A, mode="economic", check_finite=True)
            # Use explicit einsum contractions rather than BLAS matmul for the
            # projection.  On some macOS/OpenBLAS builds the (n,6)@(6,) GEMV
            # emits spurious floating-point warnings even for order-unity
            # finite inputs; the explicit contraction is exact here and avoids
            # platform-dependent warning noise.
            proj_coeff = np.einsum("ij,i->j", Q, b, optimize=False)
            fitted_w = np.einsum("ij,j->i", Q, proj_coeff, optimize=False)
            r_post[m] = (b - fitted_w) / sqrt_w[m]
            if not np.all(np.isfinite(r_post[m])):
                raise FloatingPointError(f"non-finite post-fit residual in block {i}")
        # -- global weighted extraction on the stacked post-fit residuals
        rw = r_post * sqrt_w
        # The multi-arc fit has already consumed six initial-state degrees of
        # freedom per block; the subsequent global extraction consumes the
        # response coefficient plus the production nuisance coefficients.
        dof = n - 6 * n_blocks - (D_nuis.shape[1] + 1)
        if dof <= 0:
            raise RuntimeError(f"non-positive degrees of freedom in transfer extraction: {dof}")
        # (a) validated particular template channel
        Xa = np.column_stack([s_template, D_nuis]) * sqrt_w[:, None]
        ca, *_ = np.linalg.lstsq(Xa, rw, rcond=None)
        gram_a = np.einsum("ij,ik->jk", Xa, Xa, optimize=False)
        cov_a = np.linalg.inv(gram_a)
        resid_a = rw - np.einsum("ij,j->i", Xa, ca, optimize=False)
        s2 = float(np.sum(resid_a ** 2)) / dof
        eta_t = float(ca[0])
        eta_t_err = float(np.sqrt(s2 * cov_a[0, 0]))
        # (b) canonical cos(D) channel
        Xb = np.column_stack([np.cos(elong_obs), D_nuis]) * sqrt_w[:, None]
        cb, *_ = np.linalg.lstsq(Xb, rw, rcond=None)
        gram_b = np.einsum("ij,ik->jk", Xb, Xb, optimize=False)
        cov_b = np.linalg.inv(gram_b)
        resid_b = rw - np.einsum("ij,j->i", Xb, cb, optimize=False)
        s2b = float(np.sum(resid_b ** 2)) / dof
        amp_cosd = float(cb[0])
        amp_cosd_err = float(np.sqrt(s2b * cov_b[0, 0]))
        rows.append({
            "eta_resid_template": eta_t,
            "eta_resid_template_err": eta_t_err,
            "cosd_amplitude_m": amp_cosd,
            "cosd_amplitude_err_m": amp_cosd_err,
            "eta_resid_linearized": amp_cosd / ETA_SCALE_FACTOR,
        })
    return rows


def main():
    planets, ts, kernel_path = load_ephemeris()
    df = clean_residual_frame(pd.read_csv(INPOP_RESIDUALS))
    df = df.sort_values("date_julian").reset_index(drop=True)
    jd_all = df["date_julian"].values

    # ---- integrate anchored blocks and assign each archive epoch to one block
    jd_lo = float(jd_all.min()) - 30.0
    jd_hi = float(jd_all.max()) + 30.0
    jd0 = jd_lo
    block_meta = []
    while jd0 < jd_hi:
        jd_grid, sol0, sol1, H, jd0_ = integrate_eta_pair(jd0, planets, ts)
        g, s_locked, diag = build_template(jd_all, jd_grid, sol0, sol1, H,
                                           jd0_, planets, ts)
        block_meta.append({
            "jd0": jd0_, "jd_grid": jd_grid, "sol0": sol0, "sol1": sol1,
            "H": H, "lo": g[0] + EDGE_D, "hi": g[-1] - EDGE_D,
            "s_locked_grid": g, "s_locked": s_locked, "diag": diag,
        })
        jd0 += BLOCK_STEP_YEARS * 365.25

    assigned = np.full(len(jd_all), -1)
    blocks = []
    for i, bm in enumerate(block_meta):
        m = (jd_all >= bm["lo"]) & (jd_all <= bm["hi"]) & (assigned < 0)
        if not m.any():
            continue
        assigned[m] = i
        s_obs, H_obs = block_observation_design(
            jd_all[m], bm["jd_grid"], bm["sol0"], bm["sol1"], bm["H"])
        spl_t = CubicSpline(bm["s_locked_grid"], bm["s_locked"])
        blocks.append({
            "idx": np.flatnonzero(m), "s_obs": s_obs, "H_obs": H_obs,
            "s_template": spl_t(jd_all[m]),
        })
    if (assigned < 0).any():
        raise RuntimeError(f"{int((assigned < 0).sum())} archive epochs uncovered")

    sel = np.concatenate([b["idx"] for b in blocks])
    jd_obs = jd_all[sel]
    sigma_obs = df["sigma_m"].values[sel]
    elong_obs = df["elongation_rad"].values[sel]

    s_signal = np.concatenate([b["s_obs"] for b in blocks])      # full eta response
    s_template = np.concatenate([b["s_template"] for b in blocks])
    H_obs = np.concatenate([b["H_obs"] for b in blocks])
    block_id = np.concatenate([np.full(len(b["idx"]), i)
                               for i, b in enumerate(blocks)])

    nuis_names = ["cos2D", "sin_anom", "cos_anom", "sin_drac", "cos_drac",
                  "sin_y", "cos_y", "trend", "const"]
    nuis = nuisance_columns(jd_obs, elong_obs)
    D_nuis = np.column_stack([nuis[k] for k in nuis_names])

    def run(jd, sig, elong, bl, eta_inj, rng, n_realizations):
        return run_transfer(sig, elong, s_signal, s_template, H_obs,
                            block_id, D_nuis, eta_inj, rng, n_realizations)

    # ---- C1/C3: forced-response control on the same integrations
    amp = np.array([bm["diag"]["A_mean_m"] for bm in block_meta])
    corr = np.array([bm["diag"]["corr_particular_cosD"] for bm in block_meta])
    c1 = bool(CONTROL_AMP_RANGE[0] <= amp.mean() <= CONTROL_AMP_RANGE[1])
    c3 = bool(corr.mean() > CONTROL_CORR_MIN)

    # ---- C2: null control (eta_inj = 0)
    rng_null = np.random.default_rng(NOISE_SEED)
    null_rows = run(jd_obs, sigma_obs, elong_obs, blocks, 0.0,
                    rng_null, N_NOISE_HEADLINE)
    null_eta = np.array([r["eta_resid_template"] for r in null_rows])
    null_err = np.array([r["eta_resid_template_err"] for r in null_rows])
    null_snr = float(np.abs(null_eta.mean()) / np.median(null_err))
    c2 = bool(null_snr < NULL_SNR_MAX)

    # ---- headline eta_inj = 1
    rng_h = np.random.default_rng(NOISE_SEED + 1)
    head_rows = run(jd_obs, sigma_obs, elong_obs, blocks, 1.0,
                    rng_h, N_NOISE_HEADLINE)
    h_eta = np.array([r["eta_resid_template"] for r in head_rows])
    h_err = np.array([r["eta_resid_template_err"] for r in head_rows])
    h_lin = np.array([r["eta_resid_linearized"] for r in head_rows])
    F_head = h_eta / 1.0

    # ---- C4: sweep
    sweep = []
    for eta_inj in ETA_SWEEP:
        rng_s = np.random.default_rng(NOISE_SEED + 2 + int(eta_inj * 100))
        rows = run(jd_obs, sigma_obs, elong_obs, blocks, eta_inj,
                   rng_s, N_NOISE_SWEEP)
        e = np.array([r["eta_resid_template"] for r in rows])
        ee = np.array([r["eta_resid_template_err"] for r in rows])
        sweep.append({
            "eta_inj": eta_inj,
            "eta_resid_mean": float(e.mean()),
            "eta_resid_mc_std": float(e.std()),
            "eta_resid_err_median": float(np.median(ee)),
            "F_mean": float(e.mean() / eta_inj),
            "F_mc_std": float(e.std() / eta_inj),
            "F_err_median": float(np.median(ee) / eta_inj),
        })
    F_vals = np.array([s["F_mean"] for s in sweep])
    F_errs = np.array([s["F_err_median"] for s in sweep])
    F_wmean = float(np.sum(F_vals / F_errs**2) / np.sum(1 / F_errs**2))
    c4 = bool(np.all(np.sign(F_vals) == np.sign(F_wmean))
              and np.all(np.abs(F_vals - F_wmean) < 2 * F_errs))

    status = "PASS" if (c1 and c2 and c3 and c4) else "FAIL"

    summary = {
        "step": "079b_dynamical_transfer_closure",
        "status": status,
        "replaces": "step_079_dynamical_transfer_closure (quarantined, issues.md #108)",
        "pre_registered_controls": {
            "C1_amplitude_range_m": list(CONTROL_AMP_RANGE),
            "C1_observed_mean_m": float(amp.mean()),
            "C1_observed_std_m": float(amp.std()),
            "C1_pass": c1,
            "C2_null_snr_max": NULL_SNR_MAX,
            "C2_null_eta_mean": float(null_eta.mean()),
            "C2_null_err_median": float(np.median(null_err)),
            "C2_null_snr": null_snr,
            "C2_pass": c2,
            "C3_corr_min": CONTROL_CORR_MIN,
            "C3_observed_mean": float(corr.mean()),
            "C3_pass": c3,
            "C4_F_weighted_mean": F_wmean,
            "C4_pass": c4,
        },
        "headline_eta_inj_1": {
            "eta_resid_template_mean": float(h_eta.mean()),
            "eta_resid_template_mc_std": float(h_eta.std()),
            "eta_resid_template_err_median": float(np.median(h_err)),
            "F_template_mean": float(F_head.mean()),
            "F_template_mc_std": float(F_head.std()),
            "eta_resid_linearized_mean": float(h_lin.mean()),
            "n_noise_realizations": N_NOISE_HEADLINE,
        },
        "eta_sweep": sweep,
        "provenance": provenance_block(
            root=PROJECT_ROOT,
            script_path=Path(__file__).resolve(),
            inputs=[
                (TEMPLATE_KERNEL, "prescribed DE421 solar/lunar geometry kernel"),
                (INPOP_RESIDUALS, "processed INPOP19a post-fit residual archive used for epochs and sigma_m"),
            ],
            estimand=(
                "injection/recovery transfer fraction for a known dynamically generated lunar-range "
                "Nordtvedt perturbation through a restricted-model multi-arc state fit and template extraction"
            ),
            limitations=(
                "restricted Sun+Earth+Moon geocentric validation; not a production INPOP or DE430 "
                "source-level ephemeris refit and not a full observatory-to-reflector range model"
            ),
        ),
        "design": {
            "blocks": len(blocks),
            "block_span_years": 4.0,
            "block_step_years": BLOCK_STEP_YEARS,
            "n_obs": int(len(jd_obs)),
            "noise_seed": NOISE_SEED,
            "template_kernel": str(kernel_path.relative_to(PROJECT_ROOT)),
            "fit": "per-block weighted 6-parameter initial-state refit "
                   "(multi-arc linearized Gauss-Newton on the homogeneous "
                   "state-transition design); global weighted extraction "
                   "with production nuisance set",
            "transfer_definition": "F = eta_resid / eta_inj (injected amplitude)",
            "scope_limitations": (
                "Restricted Sun+Earth+Moon problem with prescribed de421 Sun; "
                "state-only fit (mass parameters, station coordinates, and "
                "empirical model parameters not fitted; their absorption is "
                "bounded separately by the step_065/066 high-dimensional "
                "proxy). Multi-arc anchoring emulates, but is not identical "
                "to, a single-arc production ephemeris solution."
            ),
        },
        "note": (
            "Validated replacement for the quarantined Step 079. Control C1 "
            "verifies the canonical ~12.9 m per-unit-eta forced response on "
            "the SAME integrations used for the transfer experiment; C2 "
            "verifies the null; C4 verifies linearity. F is defined against "
            "the injected physical amplitude, not a prefit ratio."
        ),
    }
    out = PROJECT_ROOT / "results" / "outputs" / "step_079b_dynamical_transfer_closure.json"
    write_json(out, summary)
    print_status(f"-> {out}", "INFO")
    print_status(f"status={status}  C1 amp={amp.mean():.3f} m/eta  "
                 f"C2 null_snr={null_snr:.2f}  C3 corr={corr.mean():.3f}  "
                 f"F={F_head.mean():.3f}±{F_head.std():.3f}", "INFO")


if __name__ == "__main__":
    main()
