# TEP Evidence Ledger

Strong residual-channel evidence for TEP with bounded station and source-level-refit risks.

## Positive Evidence

### Primary synodic estimand (precision-weighted WLS)
- Source: `step_040_unified_results_table.json / step_050_corrected_tep_analysis.json`
- Interpretation: Headline Nordtvedt estimate from precision-weighted full-systematic WLS on all cleaned shots (no row deletion).
- eta: -3.499e-04
- eta_error: 3.104e-05
- snr: 11.27sigma
- snr_cluster: 10.32sigma
- n_obs: 25445

### Uncertainty calibration (prediction intervals and η brackets)
- Source: `step_064_prediction_coverage.json`
- Interpretation: Prediction coverage uses archived sigma values and is a separate diagnostic from the hardware-era-weighted coefficient uncertainty. It cannot calibrate a discovery significance. Report the nominal WLS result together with the station-resampling interval; only five stations are available.
- wls_68pct_observed: 8.593e-01
- wls_95pct_observed: 9.782e-01
- chi2_reduced_wls: 4.772e-01
- headline_snr_wls: 11.27sigma
- sigma_calibration_scale: 5.141e-01
- loso_conformal_95_excludes_zero: True

### Leverage diagnostic and cross-station support
- Source: `step_040_unified_results_table.json / step_050_corrected_tep_analysis.json`
- Interpretation: Cook's-Distance excised OLS and common-eta mixed model remain negative and significant; sign stable under leverage removal.
- cooks_excised_eta: -3.729e-04
- cooks_excised_snr: 7.49sigma
- cooks_excised_n_obs: 23833
- common_eta: -4.083e-04
- common_eta_snr: 6.00sigma
- station_deviation_p: 6.484e-02

### Known-systematic-only simulations
- Source: `step_061_systematic_sensitivity_analysis.json`
- Interpretation: No modeled known systematic at observed amplitude reproduces the full-systematic eta.
- required_amplitude_cm: 4.952e-01
- minimum_required_to_known_ratio: 9.268e-01
- minimum_ratio_systematic: ephemeris
- max_p_exceed_observed: 0.000e+00
- n_mc_per_systematic: 2000

### Adversarial nuisance + blind hold-out (Step 061)
- Source: `step_061_systematic_sensitivity_analysis.json`
- Interpretation: Data-driven PCA does not absorb cos(D); blind year hold-out recovers significant negative eta with nuisances trained only on non-held-out years.
- pca_joint_eta: -2.730e-04
- pca_joint_snr: 2.69sigma
- gp_absorption_fraction: 9.999e-01
- blind_holdout_eta: -3.465e-04
- blind_holdout_snr: 5.67sigma
- interaction_cells_fitted: 26
- interaction_cells_negative_eta: 15

### Linearized and integrated dynamical post-fit extraction (Steps 056 / 056b)
- Source: `step_056_dynamical_integrator_eta_refit.json / step_056b_integrated_dynamical_eta.json`
- Interpretation: Published residual archives recover consistent negative eta under both the linearized static template (Step 056) and the numerically integrated Nordtvedt response template with the 6-parameter homogeneous initial-state transient projected out per block (Step 056b: A = 12.95 +/- 0.02 m per unit eta, corr(s_eta, cos D) = 0.992; INPOP19a eta_int = -4.80e-04, 7.28sigma; DE430 eta_int = -7.59e-04, 6.51sigma, nominal cross-ephemeris template difference 2.08 sigma (zero-covariance diagnostic, not an independent replication).
- inpop_eta: -3.809e-04
- inpop_snr: 5.75sigma
- de430_eta: -8.556e-04
- de430_snr: 7.10sigma
- inpop_integrated_eta: -4.804e-04
- inpop_integrated_snr: 7.28sigma
- de430_integrated_eta: -7.594e-04
- de430_integrated_snr: 6.51sigma

### Directional residual structure
- Source: `step_055_cmb_rigorous_falsification.json`
- Interpretation: Corroborative fixed-sky directional anatomy on the residual channel, not a replacement eta estimator. Synodic phase coupling is decisively rejected; uniform-axis uniqueness remains marginal. Dual-axis fit: r(cos theta_CMB, cos theta_gal)=0.984; Planck term absorbed when both axes are included.
- diagnostics_passed: 3
- diagnostics_total: 5
- sky_scramble_p: 8.924e-02
- correlation_matched_p: 2.682e-01
- phase_null_p_eff: 6.000e-04
- orthogonal_scramble_p_eff: 8.340e-02
- dual_axis_r_cmb_gal: 9.845e-01
- dual_eta_cmb_t: 4.388e-01
- dual_eta_gal_t: -2.354e+00

### Leave-one-station-out meta (Step 072)
- Source: `step_072_leave_one_station_out_meta.json`
- Interpretation: Four of five LOSO exclusions remain powered with the same negative sign; excluding Grasse is underpowered. The LOSO fits share up to ~98.6% of their observations, so they are reported as a descriptive spread only (issues.md #133): no inverse-variance combination, Q, or I2 is computed. Powered-exclusion eta range [-4.101e-04, -3.782e-04], all negative.
- descriptive_mean_eta: -3.923e-04
- eta_min: -4.101e-04
- eta_max: -3.782e-04
- eta_spread: 3.184e-05
- combined_error: not estimable without the inter-fit covariance matrix
- n_powered_loso: 4

## Bounded Risks

### Station leverage (LOSO + Grasse-conditioned)
- Source: `step_029_station_power_analysis.json / step_059_grasse_systematic_sufficiency.json / step_072_leave_one_station_out_meta.json / step_071_stratified_equal_n.json`
- Status: ['PASS', 'PASS', 'PASS', 'PASS']
- Interpretation: Grasse leverage is material: excluding Grasse is underpowered, but four other LOSO exclusions remain powered with the same negative sign (descriptive mean eta -3.923e-04; issues.md #133). Non-Grasse and Grasse-conditioned estimands retain negative eta; equal-N balance reduces SNR without sign reversal.

### Source-level absorption/refit
- Source: `step_065_high_dimensional_absorption_test.json / step_079b_dynamical_transfer_closure.json (validated replacement) / step_079_dynamical_transfer_closure.json (quarantined audit artifact)`
- Status: ['PASS', 'PASS', 'PASS']
- Interpretation: High-dimensional residual-basis stress test supports sideband survival. The original auxiliary controlled-integrator closure (step_079) was quarantined (issues.md #108, 2026-12-04) after failing its own fidelity control by four orders of magnitude; its output is retained as an audit artifact only. The validated replacement (step_079b) passes all four pre-registered controls (forced response 12.946 m per unit eta vs canonical 12.9 m; null 0.33 sigma; template-cosD correlation 0.993; linear eta sweep) and measures a post-fit transfer fraction F = 0.899 +/- 0.002 under a weighted multi-arc state fit on the real INPOP19a epochs: order-unity survival of the physical coupling in the residual channel at the state-fit level. Mass/empirical-parameter absorption is bounded separately (step_065/066); source-level INPOP/DE430 eta-free refits remain the definitive closure.

### Lunar interior saturation geometry, two-closure BVP, and Blue Ghost Mission 1 audit (steps 087-093)
- Source: `step_087_lunar_saturation_geometry.json / step_088_lunar_interior_bvp.json / step_089_lunar_transition_atlas.json / step_090_moonquake_catalogue.json / step_091_external_ep_constraint.json / step_092_lambda_c0_consistency_sweep.json / step_093_blue_ghost_mission1_audit.json`
- Status: ['PASS', 'PASS', 'PASS', 'PASS', 'PASS', 'PASS', 'PASS']
- Interpretation: Geometric R_T(M_Moon) = 957.1 km (depth 780 km, 1-sigma depth window 632-871 km, 17.5% of mantle depth a priori). Under Closure B (Paper-6 Step-14/Step-16 core-anchored two-branch nonlinear Picard operator applied verbatim, regular in 3D via p=4 > d=3 point capacity; step_092), the lunar transition centroid sits at r_grad^NL = 1,017-1,029 km (depth 709-720 km, r_grad^NL/R_T = 1.063-1.075), inside the 1-sigma R_T window; the same operator places the Moon on its own Step-16 terrestrial sequence. The Moon and its metallic core are sub-Compton by size (R_core/lambda_c = 0.098), so Closure B is an operator-consistency choice, not a physically derived lunar boundary condition. Closure A (unanchored Neumann BVP) relaxes to the mass-moment centroid at 357 km depth with L_c^vol = 927-1034 km inside the R_T window. A lambda_c0 sensitivity scan shows the pinned lunar centroid leaves the R_T window for lambda_c0 <~ 1.6 x 10^3 km, so the Cassini-normalization match is non-trivial. Nakamura (2005) measured-depth moonquake nests (n = 65) cluster in radii 707-907 km (mean radius 779 km) immediately below the predicted transition, but there is no excess inside the window (depth-window enrichment z = -0.61). External Ke et al. 2026 EP limits bound direct S-proportional solar coupling at alpha_S <~ 7.3e-13 and are satisfied with a 36.5x margin. Blue Ghost Mission 1 instruments provide engineering and prospective context only (LuGRE clock precision ~6 m, LMS horizon ~600 km, NGLR-1 single-NP timing leverage).
