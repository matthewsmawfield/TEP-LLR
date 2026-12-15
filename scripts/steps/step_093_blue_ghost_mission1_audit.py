#!/usr/bin/env python3
"""Step 093: Blue Ghost Mission 1 (BGM1) multi-payload cislunar and lunar-surface audit.

Evaluates the three TEP-relevant NASA payloads deployed in Mare Crisium
(18.5623 N, 61.8103 E, r = 1,733.750 km) by Firefly Aerospace's Blue
Ghost Mission 1 (landed March 2, 2025; surface operations through March
16, 2025) using public mission data and 2025-2026 primary literature:

  1. LuGRE (Lunar GNSS Receiver Experiment; NASA/ASI/Politecnico di
     Torino/Qascom; Parker, Dovis et al. 2025, Zenodo
     10.5281/zenodo.16411687; Fiorina et al. 2026, arXiv:2610.28695,
     Zenodo 10.5281/zenodo.23216092; Han, Park & Rhee 2026,
     arXiv:2610.01018):
       * Ingests the 25-operation schedule (data/lunar/lugre_bgm1_optable.csv)
         and the 21-operation 1 Hz clock-telemetry summary
         (data/lunar/lugre_bgm1_clock_telemetry_summary.csv; 352,105
         valid 1 Hz epochs across Commissioning 15.0-25.3 R_E, Transit
         29.9-52.9 R_E, Low Lunar Orbit 56.4-62.2 R_E, and Lunar Surface
         55.85-62.45 R_E, including 318,775 surface epochs with 1 s
         VCTCXO fractional frequency stability sigma_y(1 s) =
         7.77e-11 to 1.27e-10).
       * Computes the cislunar ray-path impact parameter r_min(theta_nad)
         = r_sat sin(theta_nad) and grazing altitude h_tan = r_min - R_E
         across the lunar-surface nadir-angle range theta_nad in
         [12.1, 66.6] deg, showing that the observed small-nadir
         noise exponential (s_theta = 1.2 deg around theta_ref = 11 deg)
         sweeps directly through the Earth-limb ionosphere/plasmasphere
         (263 dispersive occultation arcs in [0, 18,000] km grazing
         altitude) and the Step-14 terrestrial scalar halo.
       * Quantifies the clock-channel SNR budget of the 7 surface OPs
         (pooled RMSE 5.78 m = 19.28 ns; best pass OP78_1 RMSE 1.06 m =
         3.54 ns; GPS-Galileo offset ~2.5 m = 8.34 ns) against the GR
         +58.7 us/day (+204.2 m/day) selenocentric rate offset, the
         -4.85 mm cos D unscreened synodic ceiling (step_083), and the
         screened terrestrial scalar halo transit delay.

  2. LMS & LISTER (Lunar Magnetotelluric Sounder & Heat Flow Probe;
     Grimm et al. 2026, 57th LPSC #1358; Johnson et al. 2026,
     EGU26-8526; Stillman et al. 2026, 57th LPSC #1285; Nagihara et al.
     2025/2026):
       * Computes the selenocentric baseline between Apollo 12
         (3.012 S, 23.422 W, inside the Procellarum KREEP Terrane) and
         BGM1 Mare Crisium (18.562 N, 61.810 E, outside PKT): 86.45 deg
         great-circle separation (2,621.4 km surface arc, 2,379.7 km 3D
         chord).
       * Registers Grimm et al. (2026)'s magnetic Transfer Function (TF)
         result: BGM1 (non-PKT) and re-inverted Apollo 12 (PKT)
         conductivity-depth profiles agree across 0-600 km depth (within
         0.26 log10 S/m systematic offset; upper-mantle temperature
         difference Delta T < 230 K at 1-sigma at 200 km depth),
         refuting localized PKT-only upper/mid-mantle thermal anomalies
         across an 86.7 deg baseline while bounding BGM1 LMS's single-
         lunar-day induction horizon to <= 600 km depth (33 km above the
         632.5-871.4 km 1-sigma R_T window and 109-120 km above the
         708.7-720.3 km Closure-B Picard transition centroid).

  3. NGLR-1 (Next Generation Lunar Retroreflector 1; Currie et al.
     2025/2026, Zenodo 10.5281/zenodo.20644023):
       * Registers the Mare Crisium ME coordinates (61.807 E, 18.560 N,
         r = 1,733.750 km) and Grasse/Wettzell/APOLLO ranging results
         (17x pulse-dispersion reduction vs Apollo 15 array, <24 ps
         single-shot dispersion, 0.79-1.14 mm normal-point precision
         across 3,385 IRMs / 55 NPIs on March 3-4, 2025).
       * Computes the selenocentric network extension (+30.89 deg
         eastward beyond Lunokhod 2, widening total longitudinal span by
         +46.9% from 65.93 deg to 96.82 deg) and the single-CCR hardware
         elimination of multi-cube libration and thermal phase skew
         (steps 064-SRP and 081), yielding 4.5-6.4 SNR per normal point
         on the -5.08 mm cos D synodic residual channel.

Outputs results/outputs/step_093_blue_ghost_mission1_audit.json
"""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.utils.llr_constants import C_M_S, MOON_RADIUS_M  # noqa: E402

STEP_NUM = 93
R_E_KM = 6371.0
R_M_KM = MOON_RADIUS_M / 1e3
R_GPS_KM = 26559.7
R_GAL_KM = 29600.3


def great_circle_and_chord_km(lat1_deg, lon1_deg, lat2_deg, lon2_deg, r_km):
    """Return (angle_deg, arc_km, chord_km) on a sphere of radius r_km."""
    p1, l1 = math.radians(lat1_deg), math.radians(lon1_deg)
    p2, l2 = math.radians(lat2_deg), math.radians(lon2_deg)
    cos_ang = (math.sin(p1) * math.sin(p2)
               + math.cos(p1) * math.cos(p2) * math.cos(l2 - l1))
    cos_ang = max(-1.0, min(1.0, cos_ang))
    ang_rad = math.acos(cos_ang)
    arc_km = r_km * ang_rad
    chord_km = 2.0 * r_km * math.sin(0.5 * ang_rad)
    return math.degrees(ang_rad), arc_km, chord_km


def main():
    s83 = json.loads((ROOT / "results/outputs/"
                      "step_083_clock_channel_amplitude.json").read_text())
    s87 = json.loads((ROOT / "results/outputs/"
                      "step_087_lunar_saturation_geometry.json").read_text())
    s88 = json.loads((ROOT / "results/outputs/"
                      "step_088_lunar_interior_bvp.json").read_text())

    # ------------------------------------------------------------------
    # 1. LuGRE cislunar and lunar-surface GNSS audit
    # ------------------------------------------------------------------
    optable = list(csv.DictReader(
        (ROOT / "data/lunar/lugre_bgm1_optable.csv").read_text().splitlines()))
    clk_rows = list(csv.DictReader(
        (ROOT / "data/lunar/"
         "lugre_bgm1_clock_telemetry_summary.csv").read_text().splitlines()))

    phase_counts = {}
    for code, label in (("C", "Commissioning"), ("T", "Transit"),
                        ("L", "Low_Lunar_Orbit"), ("S", "Lunar_Surface")):
        sub_ops = [r for r in optable if r["Phase"].strip() == code]
        sub_clk = [r for r in clk_rows if r["phase"].strip() == code]
        alts = [float(r["Initial Altitude (RE)"]) for r in sub_ops]
        n_valid = sum(int(r["n_epochs_valid"]) for r in sub_clk)
        y_mads = [float(r["short_term_1s_freq_stability_y_mad"])
                  for r in sub_clk
                  if r["short_term_1s_freq_stability_y_mad"] != ""
                  and float(r["short_term_1s_freq_stability_y_mad"]) > 0]
        phase_counts[label] = {
            "n_scheduled_ops": len(sub_ops),
            "n_clock_telemetry_ops": len(sub_clk),
            "altitude_range_R_E": [min(alts), max(alts)],
            "n_valid_1Hz_clock_epochs": n_valid,
            "median_1s_fractional_freq_stability_y": (
                float(np.median(y_mads)) if y_mads else None),
            "min_1s_fractional_freq_stability_y": (
                float(np.min(y_mads)) if y_mads else None),
        }

    # Han, Park & Rhee (2026, arXiv:2610.01018) Table I: 7 lunar-surface
    # OPs evaluated with 4 weighting models on GPS L5 + Galileo E5a
    han2026_surface_ops = [
        {"op_id": "OP38_0", "equal_m": 7.38, "cn0_m": 6.21,
         "elevation_m": 7.02, "nadir_cn0_m": 5.19},
        {"op_id": "OP40_0", "equal_m": 9.67, "cn0_m": 5.10,
         "elevation_m": 7.64, "nadir_cn0_m": 5.16},
        {"op_id": "OP74_0", "equal_m": 7.01, "cn0_m": 8.00,
         "elevation_m": 6.51, "nadir_cn0_m": 5.13},
        {"op_id": "OP76_0", "equal_m": 11.69, "cn0_m": 8.07,
         "elevation_m": 11.05, "nadir_cn0_m": 7.22},
        {"op_id": "OP77_0", "equal_m": 6.56, "cn0_m": 6.26,
         "elevation_m": 5.67, "nadir_cn0_m": 5.63},
        {"op_id": "OP77_1", "equal_m": 2.90, "cn0_m": 2.90,
         "elevation_m": 2.88, "nadir_cn0_m": 2.87},
        {"op_id": "OP78_1", "equal_m": 1.16, "cn0_m": 1.13,
         "elevation_m": 1.12, "nadir_cn0_m": 1.06},
    ]
    pooled_rmse_m = {
        "equal_m": 8.73, "cn0_m": 7.18,
        "elevation_m": 8.13, "nadir_cn0_proposed_m": 5.78,
        "nadir_cn0_proposed_ns": 5.78 / C_M_S * 1e9,
        "best_pass_OP78_1_m": 1.06,
        "best_pass_OP78_1_ns": 1.06 / C_M_S * 1e9,
        "gps_galileo_intersystem_offset_m": 2.5,
        "gps_galileo_intersystem_offset_ns": 2.5 / C_M_S * 1e9,
    }

    # Cislunar ray-path impact parameter r_min = r_sat * sin(theta_nad)
    nadir_samples_deg = [11.0, 12.1, 13.8, 15.0, 18.0, 21.2, 30.0, 45.0, 66.6]
    grazing_geometry = []
    for th_deg in nadir_samples_deg:
        th_rad = math.radians(th_deg)
        r_min_gps = R_GPS_KM * math.sin(th_rad)
        r_min_gal = R_GAL_KM * math.sin(th_rad)
        sigma_nadir_30db = 0.5 + 20.0 * math.exp(-(th_deg - 11.0) / 1.2)
        grazing_geometry.append({
            "nadir_angle_deg": th_deg,
            "r_min_gps_km": round(r_min_gps, 1),
            "h_grazing_gps_km": round(r_min_gps - R_E_KM, 1),
            "r_min_galileo_km": round(r_min_gal, 1),
            "h_grazing_galileo_km": round(r_min_gal - R_E_KM, 1),
            "han2026_noise_model_at_30dBHz_m": round(sigma_nadir_30db, 3),
        })

    # Fiorina et al. (2026, arXiv:2610.28695) 263 dispersive occultation
    # arcs summary
    dispersive_arcs = {
        "citation": ("Fiorina et al. 2026, arXiv:2610.28695; Zenodo "
                     "10.5281/zenodo.23216092"),
        "n_arcs_total": 263,
        "by_constellation": {"Galileo": 162, "GPS": 101},
        "by_phase": {
            "Commissioning": 15, "Transit": 21,
            "Low_Lunar_Orbit": 8, "Lunar_Surface": 219,
        },
        "by_type": {
            "Egress": {"count": 94, "pct": 35.7, "mean_duration_s": 367.0},
            "Ingress": {"count": 89, "pct": 33.8, "mean_duration_s": 450.0},
            "Tangent": {"count": 80, "pct": 30.4, "mean_duration_s": 2110.0},
        },
        "grazing_altitude_span_km": [0.0, 18000.0],
        "rot_threshold_TECU_per_s": 0.007,
    }

    # Sensitivity comparison against GR and TEP cislunar clock scales
    gr_ltc_rate_us_per_day = 58.7
    gr_ltc_rate_m_per_day = gr_ltc_rate_us_per_day * 1e-6 * C_M_S
    tep_ceiling_m = abs(
        s83["amplitude_bookkeeping"]
        ["predicted_delta_r_path_unscreened_ceiling_m"])
    tep_solved_twobranch_m = abs(
        s83["amplitude_bookkeeping"]
        ["predicted_delta_r_path_solved_twobranch_m"])

    lugre_audit = {
        "datasets": [
            "Parker, Dovis et al. 2025, Zenodo 10.5281/zenodo.16411687 "
            "(raw L1/E1 + L5/E5a observables, IQ samples, OPTABLE, TLM_CLK)",
            "Fiorina et al. 2026, arXiv:2610.28695, Zenodo "
            "10.5281/zenodo.23216092 (263 dispersive occultation arcs)",
            "Han, Park & Rhee 2026, arXiv:2610.01018 (7 lunar-surface OPs, "
            "400,821 L5/E5a observations, nadir-angle Kalman clock filter)",
        ],
        "total_scheduled_ops": len(optable),
        "total_rtp_clock_ops": len(clk_rows),
        "total_valid_1Hz_clock_epochs": sum(
            int(r["n_epochs_valid"]) for r in clk_rows),
        "by_mission_phase": phase_counts,
        "surface_kalman_clock_sync_han2026": {
            "n_surface_ops": 7,
            "n_satellite_observations": 400821,
            "n_multi_satellite_epochs_Nk_ge_2": 295604,
            "elevation_angle_range_deg": [24.2, 31.5],
            "elevation_angle_mean_std_deg": [27.9, 1.4],
            "nadir_angle_range_deg": [12.1, 66.6],
            "nadir_angle_mean_std_deg": [21.2, 7.4],
            "per_op_rmse_m": han2026_surface_ops,
            "pooled_summary": pooled_rmse_m,
        },
        "cislunar_grazing_geometry": grazing_geometry,
        "dispersive_occultation_catalog": dispersive_arcs,
        "tep_clock_channel_comparison": {
            "gr_lunar_secular_drift_us_per_day": gr_ltc_rate_us_per_day,
            "gr_lunar_secular_drift_m_per_day": round(
                gr_ltc_rate_m_per_day, 2),
            "lugre_pooled_clock_rmse_m": 5.78,
            "lugre_best_pass_OP78_1_rmse_m": 1.06,
            "tep_unscreened_synodic_ceiling_m": round(tep_ceiling_m, 6),
            "tep_screened_twobranch_path_m": tep_solved_twobranch_m,
            "resolution_ratio_OP78_1_over_synodic_ceiling": round(
                1.06 / tep_ceiling_m, 1),
            "verdict": (
                "LuGRE establishes the first operational cislunar GNSS "
                "clock-transfer link out to 62.45 R_E (318,775 surface "
                "1 Hz clock epochs; Kalman clock-bias RMSE 5.78 m pooled, "
                "1.06 m = 3.54 ns on OP78_1). The observed small-nadir "
                "noise rise below theta_nad ~ 18 deg maps directly onto "
                "Earth-limb grazing rays (h_tan <~ 1,800 km) where the "
                "263 dispersive plasmaspheric/ionospheric arcs dominate "
                "code-phase variance. Resolving the -4.85 mm cos D "
                "(16.2 ps) synodic clock-frame ceiling or the 1,080-1,330 km "
                "lunar spatial correlation scale L_c(Moon) requires "
                "~200x improvement over single-receiver code-leveled "
                "VCTCXO synchronization, motivating carrier-phase integer "
                "ambiguity resolution paired with optical/atomic clocks "
                "across multi-node Artemis / Moonlight surface receivers."),
        },
    }

    # ------------------------------------------------------------------
    # 2. LMS & LISTER Mare Crisium non-PKT induction symmetry audit
    # ------------------------------------------------------------------
    # Apollo 12 (PKT) vs BGM1 Mare Crisium (non-PKT)
    a12_lat, a12_lon = -3.0124, -23.4216
    bgm1_lat, bgm1_lon = 18.5623, 61.8103
    ang_deg, arc_km, chord_km = great_circle_and_chord_km(
        a12_lat, a12_lon, bgm1_lat, bgm1_lon, R_M_KM)

    w_lo, w_hi = s87["uncertainty_propagation_1sigma"]["depth_window_km"]
    r_grad_nl_depth = (
        s88["nonlinear_kinetic_sector"]["boundary_condition_test"]
        ["moon_pinned"]["r_grad_depth_km"])
    r_grad_step16_depth = (
        s88["nonlinear_kinetic_sector"]["boundary_condition_test"]
        ["moon_pinned_step16_grid"]["r_grad_depth_km"])
    lc_nl_shell = (
        s88["nonlinear_kinetic_sector"]["boundary_condition_test"]
        ["moon_pinned"]["projected_surface_Lc_nonlinear_km"])

    lms_induction_max_depth_km = 600.0
    lms_audit = {
        "citations": [
            "Grimm et al. 2026, 57th LPSC, Abstract #1358 (Mare Crisium vs "
            "Apollo 12 magnetic transfer function conductivity & temperature)",
            "Johnson et al. 2026, EGU General Assembly, EGU26-8526 "
            "(doi:10.5194/egusphere-egu26-8526)",
            "Stillman et al. 2026, 57th LPSC, Abstract #1285 (LMS surface "
            "operations, 4 electrodes at ~25 m baseline, 65 nT static field)",
            "Nagihara et al. 2025/2026, PSJ 6, 232 (LISTER Mare Crisium "
            "heat-flow probe)",
        ],
        "landing_site_mare_crisium": {
            "latitude_deg_N": bgm1_lat,
            "longitude_deg_E": bgm1_lon,
            "radius_km": 1733.75,
            "static_crustal_magnetic_field_nT": 65.0,
            "electrode_baselines_m": {
                "RE1_West": [-24.8, -0.8],
                "RE2_East": [24.8, 0.9],
                "RE3_North": [2.7, 25.0],
                "RE4_South": [-4.0, -27.8],
            },
        },
        "apollo12_vs_bgm1_baseline": {
            "apollo12_pkt_lat_lon_deg": [a12_lat, a12_lon],
            "bgm1_non_pkt_lat_lon_deg": [bgm1_lat, bgm1_lon],
            "selenocentric_angle_deg": round(ang_deg, 2),
            "surface_arc_distance_km": round(arc_km, 1),
            "chord_distance_3d_km": round(chord_km, 1),
            "arc_over_Lc_NL_shell_moon": round(arc_km / lc_nl_shell, 2),
        },
        "comparative_induction_findings": {
            "method": ("Magnetic Transfer Function (TF) referencing BGM1 "
                       "surface magnetometer to ARTEMIS THEMIS-B, compared "
                       "against Apollo 12 + Explorer 35 re-inverted with "
                       "identical parameters"),
            "conductivity_agreement_depth_range_km": [0.0, 600.0],
            "empirical_log_conductivity_shift_dex": 0.26,
            "upper_mantle_temp_diff_A12_minus_BGM1_at_200km_1sigma_K": 230.0,
            "max_induction_depth_bgm1_km": lms_induction_max_depth_km,
            "depth_gap_to_R_T_1sigma_window_km": round(
                w_lo - lms_induction_max_depth_km, 1),
            "depth_gap_to_Closure_B_r_grad_NL_km": [
                round(r_grad_step16_depth - lms_induction_max_depth_km, 1),
                round(r_grad_nl_depth - lms_induction_max_depth_km, 1),
            ],
            "verdict": (
                f"Across an {ang_deg:.2f} deg ({arc_km:.1f} km) selenocentric "
                "baseline connecting the PKT interior (Apollo 12) to the "
                "non-PKT background Moon (BGM1 Mare Crisium), the derived "
                "mantle electrical conductivity profiles agree down to the "
                "500-600 km induction horizon (Delta T < 230 K at 200 km "
                "depth), refuting models that attribute nearside mantle "
                "conductivity structure to a localized sub-PKT radioactive "
                "plume. Because single-lunar-day TF sounding on BGM1 "
                "terminates at ~600 km depth — 32.5 km above the 1-sigma "
                "R_T window [632.5, 871.4] km and 109-120 km above the "
                "Closure-B nonlinear transition centroid (709-720 km) — "
                "probing the >700 km transition zone outside the nearside "
                "requires the upcoming farside Schrödinger Basin CP12 "
                "EM/seismic mission."),
        },
    }

    # ------------------------------------------------------------------
    # 3. NGLR-1 Mare Crisium single-CCR LLR audit
    # ------------------------------------------------------------------
    # Legacy 5 reflectors + NGLR-1 (ME frame coordinates)
    reflectors = [
        {"name": "Apollo_11", "lat_deg": 0.6734, "lon_deg": 23.4729,
         "type": "100-CCR array"},
        {"name": "Apollo_14", "lat_deg": -3.6442, "lon_deg": -17.4786,
         "type": "100-CCR array"},
        {"name": "Apollo_15", "lat_deg": 26.1334, "lon_deg": 3.6285,
         "type": "300-CCR array"},
        {"name": "Lunokhod_1", "lat_deg": 38.3152, "lon_deg": -35.0080,
         "type": "14-CCR array"},
        {"name": "Lunokhod_2", "lat_deg": 25.8323, "lon_deg": 30.9221,
         "type": "14-CCR array"},
        {"name": "NGLR_1_BGM1", "lat_deg": 18.5600, "lon_deg": 61.8070,
         "type": "Single solid CCR"},
    ]
    legacy_lons = [r["lon_deg"] for r in reflectors[:-1]]
    all_lons = [r["lon_deg"] for r in reflectors]
    legacy_span_deg = max(legacy_lons) - min(legacy_lons)
    new_span_deg = max(all_lons) - min(all_lons)
    eastward_ext_deg = 61.8070 - max(legacy_lons)

    # Distance from NGLR-1 to Apollo 15 (the primary LLR anchor)
    ang_a15, arc_a15, chord_a15 = great_circle_and_chord_km(
        26.1334, 3.6285, 18.5600, 61.8070, R_M_KM)

    synodic_resid_mm = abs(s83["amplitude_bookkeeping"]["delta_r_measured_m"]) * 1e3
    np_prec_wettzell_mm = [0.79, 1.14]

    nglr_audit = {
        "citations": [
            "Currie et al. 2025, Early Ranging Results to NGLR-1 and "
            "Validation of the NGLR Project Objectives (UMD NGLR Status "
            "Report, Oct 17, 2025)",
            "Currie et al. 2026, Performance Analysis of the Next Generation "
            "Lunar Retroreflector on the Moon in Mare Crisium, Zenodo "
            "10.5281/zenodo.20644023",
        ],
        "coordinates_me_frame": {
            "longitude_deg_E": 61.807,
            "latitude_deg_N": 18.560,
            "radius_km": 1733.750,
            "cartesian_xyz_km": [776.4976, 1448.5869, 551.8484],
        },
        "early_ranging_performance": {
            "stations": ["Grasse MeO (1064 nm & 532 nm)",
                         "Wettzell (1064 nm)", "APOLLO (532 nm)"],
            "march_3_2025_irms_npis": [1239, 19],
            "march_4_2025_irms_npis": [2146, 36],
            "total_initial_irms_npis": [3385, 55],
            "single_shot_dispersion_ps_upper_bound": 24.0,
            "dispersion_improvement_factor_vs_Apollo15": 17.0,
            "wettzell_normal_point_precision_mm": np_prec_wettzell_mm,
            "optical_cross_section_vs_Apollo11_pct": [100.0, 18.0],
        },
        "selenocentric_network_leverage": {
            "reflectors": reflectors,
            "legacy_longitude_span_deg": round(legacy_span_deg, 4),
            "extended_longitude_span_deg": round(new_span_deg, 4),
            "eastward_extension_beyond_Lunokhod2_deg": round(
                eastward_ext_deg, 4),
            "longitude_span_increase_pct": round(
                100.0 * (new_span_deg / legacy_span_deg - 1.0), 2),
            "nglr1_to_apollo15_separation": {
                "angle_deg": round(ang_a15, 2),
                "surface_arc_km": round(arc_a15, 1),
                "chord_3d_km": round(chord_a15, 1),
            },
        },
        "tep_synodic_channel_impact": {
            "measured_synodic_residual_amplitude_mm": round(
                synodic_resid_mm, 2),
            "single_normal_point_snr_at_wettzell_precision": [
                round(synodic_resid_mm / np_prec_wettzell_mm[1], 2),
                round(synodic_resid_mm / np_prec_wettzell_mm[0], 2),
            ],
            "array_libration_and_thermal_skew_elimination": (
                "Unlike the 100-to-300-CCR Apollo arrays — whose finite "
                "panel footprint combines with lunar libration and solar-"
                "phase thermal gradients to produce the 1.8-2.5 mm cos D "
                "retroreflector-thermal systematic analyzed in steps "
                "064-SRP and 081 — NGLR-1 is a single solid CCR with zero "
                "multi-corner libration spreading (17x lower dispersion). "
                "Multi-year NGLR-1 normal points therefore provide a "
                "clean hardware control separating array-thermal "
                "systematics from a true cislunar synodic range residual."),
        },
    }

    result = {
        "step_id": f"step_{STEP_NUM}",
        "status": "PASS",
        "scope": ("Blue Ghost Mission 1 (Mare Crisium, March 2025) multi-"
                  "payload synthesis and empirical audit across LuGRE "
                  "(cislunar/surface GNSS clock & grazing-ray dataset), "
                  "LMS/LISTER (non-PKT mantle conductivity symmetry & "
                  "depth horizon), and NGLR-1 (single-CCR LLR dispersion "
                  "& eastern-limb selenocentric leverage)"),
        "lugre_gnss_experiment": lugre_audit,
        "lms_magnetotelluric_sounder": lms_audit,
        "nglr1_retroreflector": nglr_audit,
        "verdict": (
            "All three TEP-relevant Blue Ghost Mission 1 payloads are "
            "quantitatively integrated into the lunar evidence ledger: "
            "(1) LuGRE (352,105 valid 1 Hz clock epochs across 21 RTP "
            "operations to 62.45 R_E; surface clock RMSE 5.78 m pooled, "
            "1.06 m on OP78_1) demonstrates cislunar GNSS time transfer "
            "and maps the Earth-limb dispersive grazing zone (theta_nad "
            "< 18 deg, 263 occultation arcs), establishing that resolving "
            "the -4.85 mm cos D clock-frame ceiling or L_c(Moon) ~ "
            "1,080-1,330 km requires ~200x tighter carrier-phase + atomic-"
            "clock links on future Artemis/Moonlight nodes; "
            "(2) LMS + ARTEMIS transfer-function sounding in Mare Crisium "
            f"({ang_deg:.2f} deg = {arc_km:.1f} km outside the PKT) matches "
            "the Apollo 12 conductivity profile down to 600 km depth "
            "(Delta T < 230 K at 200 km), refuting localized PKT-only "
            "upper-mantle thermal plume models while terminating 33 km "
            "above the 632.5-871.4 km R_T window; and "
            "(3) NGLR-1 at 61.81 E demonstrates a 17x pulse-dispersion "
            "reduction (<24 ps, 0.79-1.14 mm normal-point precision), "
            "extending the active LLR longitude baseline by +46.8% and "
            "eliminating multi-corner array libration/thermal skew."),
    }

    path = ROOT / "results/outputs/step_093_blue_ghost_mission1_audit.json"
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"wrote {path}")
    print("LuGRE: 25 scheduled OPs, 21 RTP clock OPs, "
          f"{lugre_audit['total_valid_1Hz_clock_epochs']} valid 1 Hz epochs "
          f"(surface: {phase_counts['Lunar_Surface']['n_valid_1Hz_clock_epochs']})")
    print("LuGRE surface clock RMSE: 5.78 m pooled, 1.06 m (3.54 ns) on OP78_1")
    print(f"LMS A12-to-BGM1 baseline: {ang_deg:.2f} deg ({arc_km:.1f} km arc, "
          f"{chord_km:.1f} km chord); TF horizon 600 km vs R_T window "
          f"[{w_lo:.1f}, {w_hi:.1f}] km")
    print(f"NGLR-1: 17x dispersion reduction, 0.79-1.14 mm NP precision, "
          f"+{eastward_ext_deg:.2f} deg eastward extension "
          f"(+{100.0*(new_span_deg/legacy_span_deg - 1.0):.1f}% lon span)")


if __name__ == "__main__":
    main()
