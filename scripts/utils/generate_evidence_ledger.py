#!/usr/bin/env python3
"""Generate a compact evidence ledger from canonical pipeline outputs."""

from __future__ import annotations

import json
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUTPUTS_DIR = PROJECT_ROOT / "results" / "outputs"


def load(name: str) -> dict:
    with (OUTPUTS_DIR / name).open(encoding="utf-8") as handle:
        return json.load(handle)


def sci(value: float) -> str:
    return f"{value:.3e}"


def sigma(value: float) -> str:
    return f"{value:.2f}sigma"


def main() -> int:
    step_040 = load("step_040_unified_results_table.json")
    step_050 = load("step_050_corrected_tep_analysis.json")
    step_029 = load("step_029_station_power_analysis.json")
    step_055 = load("step_055_cmb_rigorous_falsification.json")
    step_056 = load("step_056_dynamical_integrator_eta_refit.json")
    step_059 = load("step_059_grasse_systematic_sufficiency.json")
    step_071 = load("step_071_stratified_equal_n.json")
    step_072 = load("step_072_leave_one_station_out_meta.json")
    step_061 = load("step_061_systematic_sensitivity_analysis.json")
    step_064_pi = load("step_064_prediction_coverage.json")
    step_065 = load("step_065_high_dimensional_absorption_test.json")
    step_079 = load("step_079_dynamical_transfer_closure.json")
    step_079b = load("step_079b_dynamical_transfer_closure.json")
    step_056b = load("step_056b_integrated_dynamical_eta.json")
    step_087 = load("step_087_lunar_saturation_geometry.json")
    step_088 = load("step_088_lunar_interior_bvp.json")
    step_089 = load("step_089_lunar_transition_atlas.json")
    step_090 = load("step_090_moonquake_catalogue.json")
    step_091 = load("step_091_external_ep_constraint.json")
    step_092 = load("step_092_lambda_c0_consistency_sweep.json")
    step_093 = load("step_093_blue_ghost_mission1_audit.json")

    headline = step_040["primary_estimands"]["precision_weighted_full_systematic"]
    cooks_excised = step_040["primary_estimands"]["cooks_excised_full_systematic"]
    common_eta = step_050["station_univ"]["common_eta_station_systematics"]
    f_test = step_050["station_univ"]["f_test"]
    systematics = step_061["systematics"]
    min_ratio_name, min_ratio = min(
        (
            (name, entry["ratio_required_to_known"])
            for name, entry in systematics.items()
        ),
        key=lambda item: item[1],
    )
    max_p_exceed = max(
        entry["monte_carlo"]["p_exceed_observed"]
        for entry in systematics.values()
    )
    step056b_cross = step_056b["cross_ephemeris"]["integrated"]
    step056b_delta_sigma = step056b_cross["delta_sigma_nominal_independent"]

    ledger = {
        "summary": "Strong residual-channel evidence for TEP with bounded station and source-level-refit risks.",
        "positive_evidence": [
            {
                "pillar": "Primary synodic estimand (precision-weighted WLS)",
                "source": "step_040_unified_results_table.json / step_050_corrected_tep_analysis.json",
                "result": {
                    "eta": headline["eta"],
                    "eta_error": headline["eta_error"],
                    "snr": headline["snr"],
                    "snr_cluster": headline["snr_cluster"],
                    "n_obs": headline["n_obs"],
                },
                "interpretation": "Headline Nordtvedt estimate from precision-weighted full-systematic WLS on all cleaned shots (no row deletion).",
            },
            {
                "pillar": "Uncertainty calibration (prediction intervals and η brackets)",
                "source": "step_064_prediction_coverage.json",
                "result": {
                    "wls_68pct_observed": step_064_pi["abstract_linkage"]["wls_68pct_observed"],
                    "wls_95pct_observed": step_064_pi["abstract_linkage"]["wls_95pct_observed"],
                    "chi2_reduced_wls": step_064_pi["abstract_linkage"]["chi2_reduced_wls"],
                    "headline_snr_wls": step_064_pi["abstract_linkage"]["headline_snr_wls"],
                    "sigma_calibration_scale": step_064_pi["headline_eta_intervals"][
                        "sigma_calibration_scale_68pct"
                    ],
                    "loso_conformal_95_excludes_zero": step_064_pi["headline_eta_intervals"][
                        "loso_conformal"
                    ]["intervals"]["95pct"]["ci_upper"]
                    < 0.0,
                },
                "interpretation": step_064_pi["interpretation"],
            },
            {
                "pillar": "Leverage diagnostic and cross-station support",
                "source": "step_040_unified_results_table.json / step_050_corrected_tep_analysis.json",
                "result": {
                    "cooks_excised_eta": cooks_excised["eta"],
                    "cooks_excised_snr": cooks_excised["snr"],
                    "cooks_excised_n_obs": cooks_excised["n_obs"],
                    "common_eta": common_eta["eta"],
                    "common_eta_snr": common_eta["snr"],
                    "station_deviation_p": f_test["p"],
                },
                "interpretation": "Cook's-Distance excised OLS and common-eta mixed model remain negative and significant; sign stable under leverage removal.",
            },
            {
                "pillar": "Known-systematic-only simulations",
                "source": "step_061_systematic_sensitivity_analysis.json",
                "result": {
                    "required_amplitude_cm": step_061["required_amplitude_cm"],
                    "minimum_required_to_known_ratio": min_ratio,
                    "minimum_ratio_systematic": min_ratio_name,
                    "max_p_exceed_observed": max_p_exceed,
                    "n_mc_per_systematic": next(iter(systematics.values()))["monte_carlo"]["n_mc"],
                },
                "interpretation": "No modeled known systematic at observed amplitude reproduces the full-systematic eta.",
            },
            {
                "pillar": "Adversarial nuisance + blind hold-out (Step 061)",
                "source": "step_061_systematic_sensitivity_analysis.json",
                "result": {
                    "pca_joint_eta": step_061["adversarial_pca"]["joint_cosd_plus_all_pcs"]["eta"],
                    "pca_joint_snr": step_061["adversarial_pca"]["joint_cosd_plus_all_pcs"]["snr"],
                    "gp_absorption_fraction": step_061["adversarial_gp"]["absorption_fraction_gp_subtract"],
                    "blind_holdout_eta": step_061["blind_year_holdout"]["inverse_variance_combined"]["eta"],
                    "blind_holdout_snr": step_061["blind_year_holdout"]["inverse_variance_combined"]["snr"],
                    "interaction_cells_fitted": step_061["interaction_grid"]["n_cells_fitted"],
                    "interaction_cells_negative_eta": step_061["interaction_grid"]["n_cells_negative_eta"],
                },
                "interpretation": (
                    "Data-driven PCA does not absorb cos(D); blind year hold-out "
                    "recovers significant negative eta with nuisances trained only on "
                    "non-held-out years."
                ),
            },
            {
                "pillar": "Linearized and integrated dynamical post-fit extraction (Steps 056 / 056b)",
                "source": "step_056_dynamical_integrator_eta_refit.json / step_056b_integrated_dynamical_eta.json",
                "result": {
                    "inpop_eta": step_056["inpop19a"]["linearized_integrator_eta"]["eta"],
                    "inpop_snr": step_056["inpop19a"]["linearized_integrator_eta"]["snr"],
                    "de430_eta": step_056["de430"]["linearized_integrator_eta"]["eta"],
                    "de430_snr": step_056["de430"]["linearized_integrator_eta"]["snr"],
                    "inpop_integrated_eta": step_056b["channels"]["INPOP19a"]["eta_integrated"],
                    "inpop_integrated_snr": step_056b["channels"]["INPOP19a"]["snr_integrated"],
                    "de430_integrated_eta": step_056b["channels"]["DE430"]["eta_integrated"],
                    "de430_integrated_snr": step_056b["channels"]["DE430"]["snr_integrated"],
                },
                "interpretation": (
                    "Published residual archives recover consistent negative eta under both the "
                    "linearized static template (Step 056) and the numerically integrated "
                    "Nordtvedt response template with the 6-parameter homogeneous initial-state "
                    "transient projected out per block (Step 056b: A = "
                    f"{step_056b['template_diagnostics']['A_mean_m']:.2f} +/- "
                    f"{step_056b['template_diagnostics']['A_std_m']:.2f} m per unit eta, "
                    f"corr(s_eta, cos D) = {step_056b['channels']['INPOP19a']['template_corr_cosD_epochs']:.3f}; "
                    f"INPOP19a eta_int = {step_056b['channels']['INPOP19a']['eta_integrated']:.2e}, "
                    f"{sigma(step_056b['channels']['INPOP19a']['snr_integrated'])}; "
                    f"DE430 eta_int = {step_056b['channels']['DE430']['eta_integrated']:.2e}, "
                    f"{sigma(step_056b['channels']['DE430']['snr_integrated'])}, "
                    f"nominal cross-ephemeris template difference {step056b_delta_sigma:.2f} sigma "
                    "(zero-covariance diagnostic, not an independent replication)."
                ),
            },
            {
                "pillar": "Directional residual structure",
                "source": "step_055_cmb_rigorous_falsification.json",
                "result": {
                    "diagnostics_passed": step_055["falsification_tests_passed"],
                    "diagnostics_total": step_055["falsification_tests_total"],
                    "sky_scramble_p": step_055["sky_scrambling"]["p_scramble_f"],
                    "correlation_matched_p": step_055["sky_scrambling"]["correlation_matched"]["p_scramble_f_matched"],
                    "phase_null_p_eff": step_055["sky_scrambling"]["refined_directional_nulls"]["phase_null"]["p_f_eff"],
                    "orthogonal_scramble_p_eff": step_055["sky_scrambling"]["refined_directional_nulls"]["orthogonal_scramble_null"]["p_f_eff"],
                    "dual_axis_r_cmb_gal": step_055["dual_axis_identifiability"]["cmb_galactic_cos_correlation"],
                    "dual_eta_cmb_t": step_055["dual_axis_identifiability"]["dual_axis"]["eta_cmb_t"],
                    "dual_eta_gal_t": step_055["dual_axis_identifiability"]["dual_axis"]["eta_gal_t"],
                },
                "interpretation": (
                    "Corroborative fixed-sky directional anatomy on the residual channel, not a replacement eta estimator. "
                    "Synodic phase coupling is decisively rejected; uniform-axis uniqueness remains marginal. "
                    "Dual-axis fit: r(cos theta_CMB, cos theta_gal)=0.984; Planck term absorbed when both axes are included."
                ),
            },
            {
                "pillar": "Leave-one-station-out meta (Step 072)",
                "source": "step_072_leave_one_station_out_meta.json",
                "result": {
                    "descriptive_mean_eta": step_072["meta_analysis"]["descriptive_mean_eta"],
                    "eta_min": step_072["meta_analysis"]["eta_min"],
                    "eta_max": step_072["meta_analysis"]["eta_max"],
                    "eta_spread": step_072["meta_analysis"]["eta_spread"],
                    "combined_error": step_072["meta_analysis"]["combined_error"],
                    "n_powered_loso": step_072["power_accounting"]["n_powered"],
                },
                "interpretation": (
                    "Four of five LOSO exclusions remain powered with the same negative sign; "
                    "excluding Grasse is underpowered. The LOSO fits share up to ~98.6% of "
                    "their observations, so they are reported as a descriptive spread only "
                    "(issues.md #133): no inverse-variance combination, Q, or I2 is computed. "
                    f"Powered-exclusion eta range [{step_072['meta_analysis']['eta_min']:.3e}, "
                    f"{step_072['meta_analysis']['eta_max']:.3e}], all negative."
                ),
            },
        ],
        "bounded_risks": [
            {
                "risk": "Station leverage (LOSO + Grasse-conditioned)",
                "source": (
                    "step_029_station_power_analysis.json / "
                    "step_059_grasse_systematic_sufficiency.json / "
                    "step_072_leave_one_station_out_meta.json / "
                    "step_071_stratified_equal_n.json"
                ),
                "result": {
                    "loso_powered_exclusions": step_072["power_accounting"]["n_powered"],
                    "loso_descriptive_mean_eta": step_072["meta_analysis"]["descriptive_mean_eta"],
                    "exclude_grasse_snr": step_072["grasse_leverage"]["exclude_grasse_snr"],
                    "non_grasse_eta": step_059["grasse_conditioned_estimand"]["non_grasse_direct"]["eta"],
                    "non_grasse_snr": step_059["grasse_conditioned_estimand"]["non_grasse_direct"]["snr_cluster"]
                    or step_059["grasse_conditioned_estimand"]["non_grasse_direct"]["snr"],
                    "equal_n_sign_retained": step_071["stability_report"]["eta_snr_stable_under_balance"][
                        "sign_retained_all_subsamples"
                    ],
                },
                "status": [step_029["status"], step_059["status"], step_072["status"], step_071["status"]],
                "interpretation": (
                    "Grasse leverage is material: excluding Grasse is underpowered, but four other "
                    "LOSO exclusions remain powered with the same negative sign (descriptive "
                    f"mean eta {step_072['meta_analysis']['descriptive_mean_eta']:.3e}; issues.md #133). "
                    "Non-Grasse and Grasse-conditioned "
                    "estimands retain negative eta; equal-N balance reduces SNR without sign reversal."
                ),
            },
            {
                "risk": "Source-level absorption/refit",
                "source": (
                    "step_065_high_dimensional_absorption_test.json / "
                    "step_079b_dynamical_transfer_closure.json (validated replacement) / "
                    "step_079_dynamical_transfer_closure.json (quarantined audit artifact)"
                ),
                "status": [step_065["status"], step_079b["status"], step_079["status"]],
                "interpretation": (
                    "High-dimensional residual-basis stress test supports sideband survival. "
                    "The original auxiliary controlled-integrator closure (step_079) was "
                    "quarantined (issues.md #108, 2026-12-04) after failing its own fidelity "
                    "control by four orders of magnitude; its output is retained as an audit "
                    "artifact only. The validated replacement (step_079b) passes all four "
                    "pre-registered controls (forced response "
                    f"{step_079b['pre_registered_controls']['C1_observed_mean_m']:.3f} m per "
                    "unit eta vs canonical 12.9 m; null "
                    f"{step_079b['pre_registered_controls']['C2_null_snr']:.2f} sigma; "
                    f"template-cosD correlation {step_079b['pre_registered_controls']['C3_observed_mean']:.3f}; "
                    "linear eta sweep) and measures a post-fit transfer fraction "
                    f"F = {step_079b['headline_eta_inj_1']['F_template_mean']:.3f} +/- "
                    f"{step_079b['headline_eta_inj_1']['eta_resid_template_err_median']:.3f} "
                    "under a weighted multi-arc state fit on the real INPOP19a epochs: "
                    "order-unity survival of the physical coupling in the residual channel "
                    "at the state-fit level. Mass/empirical-parameter absorption is bounded "
                    "separately (step_065/066); source-level INPOP/DE430 eta-free refits "
                    "remain the definitive closure."
                ),
            },
            {
                "risk": "Lunar interior saturation geometry, two-closure BVP, and Blue Ghost Mission 1 audit (steps 087-093)",
                "source": (
                    "step_087_lunar_saturation_geometry.json / "
                    "step_088_lunar_interior_bvp.json / "
                    "step_089_lunar_transition_atlas.json / "
                    "step_090_moonquake_catalogue.json / "
                    "step_091_external_ep_constraint.json / "
                    "step_092_lambda_c0_consistency_sweep.json / "
                    "step_093_blue_ghost_mission1_audit.json"
                ),
                "status": [step_087["status"], step_088["status"],
                           step_089["status"], step_090["status"],
                           step_091["status"], step_092["status"],
                           step_093["status"]],
                "interpretation": (
                    "Geometric R_T(M_Moon) = "
                    f"{step_087['central_prediction']['R_T_moon_km']:.1f} km "
                    "(depth "
                    f"{step_087['central_prediction']['R_T_moon_depth_km']:.0f} km, "
                    "1-sigma depth window "
                    f"{step_087['uncertainty_propagation_1sigma']['depth_window_km'][0]:.0f}-"
                    f"{step_087['uncertainty_propagation_1sigma']['depth_window_km'][1]:.0f} km, "
                    f"{100*step_087['a_priori_coverage']['fraction_of_mantle_depths']:.1f}% of "
                    "mantle depth a priori). Under Closure B (Paper-6 Step-14/Step-16 "
                    "core-anchored two-branch nonlinear Picard operator applied verbatim, "
                    "regular in 3D via p=4 > d=3 point capacity; step_092), the lunar "
                    "transition centroid sits at r_grad^NL = 1,017-1,029 km (depth "
                    "709-720 km, r_grad^NL/R_T = 1.063-1.075), inside the 1-sigma R_T "
                    "window; the same operator places the Moon on its own Step-16 "
                    "terrestrial sequence. The Moon and its metallic core are "
                    "sub-Compton by size (R_core/lambda_c = 0.098), so Closure B is an "
                    "operator-consistency choice, not a physically derived lunar "
                    "boundary condition. Closure A (unanchored Neumann BVP) relaxes to "
                    "the mass-moment centroid at "
                    f"{step_088['moon']['r_grad_depth_km']:.0f} km depth with "
                    f"L_c^vol = {step_088['moon']['L_c_vol_km']:.0f}-"
                    f"{step_088['moon']['L_c_vol_anchored_km']:.0f} km inside the R_T "
                    "window. A lambda_c0 sensitivity scan shows the pinned lunar "
                    "centroid leaves the R_T window for lambda_c0 <~ 1.6 x 10^3 km, so "
                    "the Cassini-normalization match is non-trivial. Nakamura (2005) "
                    "measured-depth moonquake nests (n = 65) cluster in radii 707-907 "
                    "km (mean radius 779 km) immediately below the predicted "
                    "transition, but there is no excess inside the window (depth-window "
                    f"enrichment z = {step_090['window_tests']['enrichment_z_vs_null']:.2f}). "
                    "External Ke et al. 2026 EP limits bound direct S-proportional "
                    "solar coupling at alpha_S <~ "
                    f"{step_091['coupling_conversion']['alpha_S_2sigma_bound']:.1e} "
                    f"and are satisfied with a {step_091['two_branch_k_essence_compliance']['compliance_margin_factor']:.1f}x "
                    "margin. Blue Ghost Mission 1 instruments provide engineering and "
                    "prospective context only (LuGRE clock precision ~6 m, LMS horizon "
                    "~600 km, NGLR-1 single-NP timing leverage)."
                ),
            },
        ],
    }

    json_path = OUTPUTS_DIR / "tep_evidence_ledger.json"
    md_path = OUTPUTS_DIR / "tep_evidence_ledger.md"
    json_path.write_text(json.dumps(ledger, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# TEP Evidence Ledger",
        "",
        ledger["summary"],
        "",
        "## Positive Evidence",
        "",
    ]
    for item in ledger["positive_evidence"]:
        lines.extend([
            f"### {item['pillar']}",
            f"- Source: `{item['source']}`",
            f"- Interpretation: {item['interpretation']}",
        ])
        for key, value in item["result"].items():
            if isinstance(value, float):
                value_text = sigma(value) if "snr" in key else sci(value)
            else:
                value_text = str(value)
            lines.append(f"- {key}: {value_text}")
        lines.append("")

    lines.extend(["## Bounded Risks", ""])
    for item in ledger["bounded_risks"]:
        lines.extend([
            f"### {item['risk']}",
            f"- Source: `{item['source']}`",
            f"- Status: {item['status']}",
            f"- Interpretation: {item['interpretation']}",
            "",
        ])

    md_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {json_path.relative_to(PROJECT_ROOT)}")
    print(f"Wrote {md_path.relative_to(PROJECT_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
