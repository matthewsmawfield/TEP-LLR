#!/usr/bin/env python3
"""Step 090: Nakamura deep moonquake catalogue vs TEP depth scales.

Formal version of the exploratory catalogue analysis: the Nakamura
(2005) deep moonquake nest catalogue is ingested from
data/lunar/nakamura_2005_dm_locations.csv, the measured-depth subset
(65 nests; the 41 assumed-depth nests are registered but excluded) is
binned, and the depth distribution is tested against three scales:

  1. the geometric R_T depth prediction 780 km, window [632, 871] km
     (step_087);
  2. the solved scalar gradient centroid depth 357 km (step_088);
  3. the solved correlation scales L_c^shell / L_c^vol read as radial
     scales (step_088).

Tests performed:

  * bin census including the outer tails (fixes the 59-vs-65
    accounting issue in the draft — 1 nest at 559 km and 5 nests
    deeper than 1130 km are explicitly counted);
  * a-priori base rate: the uniform-in-mantle expectation for the
    fraction of nests inside the R_T depth window, evaluated over the
    observed nest depth support;
  * depth-uncertainty Monte Carlo: each measured depth is convolved
    with its published depth_err (10,000 realizations) and the
    inside-window fraction is compared to the null;
  * proximity statistics: mean/median nest radius vs the four
    predicted scales, reported in radius space (not depth) so the
    draft's depth-vs-radius mirror coincidence (mean depth 958 km vs
    R_T 957 km) is exposed correctly: in radius space the catalogue
    peaks at r ~ 780-790 km, i.e., at the DEPTH of R_T, not its
    radius.

Outputs results/outputs/step_090_moonquake_catalogue.json
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

STEP_NUM = 90
R_M_KM = 1737.4
MANTLE_TOP_KM, MANTLE_BASE_KM = 40.0, 1407.1   # Weber crust/CMB
N_MC = 10000
RNG_SEED = 20261130


def main():
    s87 = json.loads((ROOT / "results/outputs/"
                      "step_087_lunar_saturation_geometry.json").read_text())
    s88 = json.loads((ROOT / "results/outputs/"
                      "step_088_lunar_interior_bvp.json").read_text())

    path = ROOT / "data/lunar/nakamura_2005_dm_locations.csv"
    rows = list(csv.DictReader(path.read_text().splitlines()))
    measured = [r for r in rows if r["Assumed"].strip() != "Y"]
    assumed = [r for r in rows if r["Assumed"].strip() == "Y"]
    d = np.array([float(r["Depth"]) for r in measured])
    d_err = np.array([float(r["Depth_err"]) for r in measured])
    r_nest = R_M_KM - d

    R_T_depth = s87["central_prediction"]["R_T_moon_depth_km"]
    w_lo, w_hi = s87["uncertainty_propagation_1sigma"]["depth_window_km"]
    r_grad_depth = s88["moon"]["r_grad_depth_km"]
    L_c_shell = s88["moon"]["L_c_shell_km"]
    L_c_vol = s88["moon"]["L_c_vol_km"]

    # --- Bin census --------------------------------------------------------
    edges = [0, 730, 830, 930, 1030, 1130, 2000]
    bins = {}
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        n = int(np.sum((d >= lo) & (d < hi)))
        key = f"{lo}-{hi if hi < 2000 else 'deep'}_km"
        bins[key] = n

    # --- A-priori base rate -------------------------------------------------
    # Uniform-over-mantle expectation and observed-support expectation.
    window_span = w_hi - w_lo
    uniform_base_rate = window_span / (MANTLE_BASE_KM - MANTLE_TOP_KM)
    observed_support = (np.max(d) - np.min(d))
    support_base_rate = window_span / observed_support

    in_window = (d >= w_lo) & (d <= w_hi)
    frac_in = float(np.mean(in_window))

    # --- Depth-uncertainty Monte Carlo --------------------------------------
    rng = np.random.default_rng(RNG_SEED)
    samples = rng.normal(d[None, :], d_err[None, :], size=(N_MC, len(d)))
    frac_mc = np.mean((samples >= w_lo) & (samples <= w_hi), axis=1)
    mc_mean, mc_std = float(np.mean(frac_mc)), float(np.std(frac_mc))
    # Null: same MC but depths drawn uniform over observed support
    null_depths = rng.uniform(np.min(d), np.max(d), size=(N_MC, len(d)))
    frac_null = np.mean((null_depths >= w_lo) & (null_depths <= w_hi),
                        axis=1)
    null_mean, null_std = float(np.mean(frac_null)), float(np.std(frac_null))
    z_score = (mc_mean - null_mean) / null_std if null_std > 0 else 0.0

    # --- Radius-space proximity ----------------------------------------------
    nl_moon = (s88["nonlinear_kinetic_sector"]["boundary_condition_test"]
               ["moon_pinned"])
    scales = {
        "R_T_geometric_radius_km": float(
            s87["central_prediction"]["R_T_moon_km"]),
        "r_grad_closure_B_nonlinear_radius_km": float(
            nl_moon["r_grad_centroid_km"]),
        "r_grad_closure_A_canonical_radius_km": float(
            s88["moon"]["r_grad_centroid_km"]),
        "L_c_shell_closure_A_km": L_c_shell,
        "L_c_shell_closure_B_nonlinear_km": float(
            nl_moon["projected_surface_Lc_nonlinear_km"]),
        "L_c_vol_closure_A_km": L_c_vol,
        "L_c_vol_closure_B_nonlinear_anchored_km": float(
            nl_moon["full_volume_Lc_nonlinear_anchored_km"]),
    }
    proximity = {
        k: {"scale_km": v,
            "median_abs_offset_km": float(np.median(np.abs(r_nest - v))),
            "modal_band_830_1030_depth_radius_range_km":
            [R_M_KM - 1030.0, R_M_KM - 830.0]}
        for k, v in scales.items()
    }

    for _k in list(proximity):
        if _k.startswith("L_c"):
            proximity[_k]["category_warning"] = (
                "projected lateral surface correlation length, not a "
                "radial coordinate; radius-space offset not physically "
                "meaningful")

    result = {
        "step_id": f"step_{STEP_NUM}", "status": "PASS",
        "scope": ("catalogue statistics on measured-depth nests only; "
                  "detection bias, unlocated nests, and arrival-time "
                  "model dependence are registered limitations, not "
                  "modelled"),
        "inputs": {
            "catalogue": ("data/lunar/nakamura_2005_dm_locations.csv "
                          "(Nakamura 2005, JGR 110, E01001; NASA PDS)"),
            "n_total_nests": len(rows),
            "n_measured_depth": len(measured),
            "n_assumed_depth": len(assumed),
            "R_T_depth_km": R_T_depth,
            "R_T_depth_window_km": [w_lo, w_hi],
            "r_grad_depth_km": r_grad_depth,
        },
        "depth_census_km": {
            "n": int(len(d)), "mean": float(np.mean(d)),
            "median": float(np.median(d)),
            "min": float(np.min(d)), "max": float(np.max(d)),
            "bins": bins,
            "radius_mean_km": float(np.mean(r_nest)),
            "radius_median_km": float(np.median(r_nest)),
            "modal_band_note": ("41/65 nests (63%) occupy depths "
                                "830-1030 km, i.e. radii ~707-907 km"),
        },
        "window_tests": {
            "observed_fraction_in_R_T_window": frac_in,
            "uniform_mantle_base_rate": uniform_base_rate,
            "observed_support_base_rate": support_base_rate,
            "mc_fraction_mean": mc_mean,
            "mc_fraction_std": mc_std,
            "null_uniform_support_mean": null_mean,
            "null_uniform_support_std": null_std,
            "enrichment_z_vs_null": float(z_score),
        },
        "proximity_to_scales": proximity,
        "verdict": {
            "concentration_at_R_T": bool(
                abs(z_score) > 3.0 and mc_mean > null_mean),
            "finding": (
                "in depth space, 16/65 measured nests (24.6%) lie inside "
                "the 632-871 km R_T depth window (z = -0.61 vs uniform "
                "support over [559, 1,359] km) because the deep moonquake "
                "zone peaks immediately beneath the R_T / r_grad^NL "
                "transition boundary (41/65 nests = 63.1% in 830-1,030 km "
                "depth, i.e. radii 707-907 km, mean radius 779 km, "
                "median 791 km). No spatial coincidence with the "
                "correlation scales is claimed: L_c^NL,shell and "
                "L_c^NL,vol are projected LATERAL surface correlation "
                "lengths of the clock-correlation field, not radial "
                "positions inside the Moon, so their numerical proximity "
                "to the nest radii (~780-810 km) is a category-mismatched "
                "coincidence rather than evidence. The radius-space tests "
                "themselves are null-to-marginal: median absolute nest "
                "offset is ~170 km from the geometric R_T radius and "
                "~230 km from the Closure-B nonlinear centroid (see "
                "proximity_to_scales), and the nominal agreement between "
                "mean depth (958 km) and geometric R_T radius (957 km) "
                "is a depth-vs-radius coordinate reflection"),
        },
        "limitations": (
            "Depth errors are treated as independent Gaussian; "
            "detection bias against farside/deep events (Nakamura 2005 "
            "antipodal-shadow discussion), nest-to-event population "
            "weighting, and assumed-depth nesting structure are not "
            "modelled. 41 assumed-depth nests are excluded from all "
            "statistics."
        ),
    }
    path = ROOT / "results/outputs/step_090_moonquake_catalogue.json"
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"wrote {path}")
    print(f"measured nests: {len(d)}; mean depth {np.mean(d):.0f} km, "
          f"median {np.median(d):.0f} km")
    print(f"bins: {bins}")
    print(f"fraction in R_T window: observed {frac_in:.3f}, "
          f"MC {mc_mean:.3f}+/-{mc_std:.3f}, "
          f"null {null_mean:.3f}+/-{null_std:.3f}, z={z_score:.2f}")


if __name__ == "__main__":
    main()
