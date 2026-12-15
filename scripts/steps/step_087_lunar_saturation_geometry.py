#!/usr/bin/env python3
"""Step 087: lunar saturation-radius geometry and prediction window.

Computes the geometric TEP saturation radius for the Moon,
R_T(M_Moon) = (3 M_Moon / 4 pi rho_T)^{1/3}, at the fixed corpus
calibration rho_T = 20 +/- 7 g/cm^3 (Paper 6 GNSS anchor; broader
systematic range 8-70 g/cm^3 registered separately), propagates the
density uncertainty into an asymmetric radius and depth window, and
registers the published lunar interior transitions used in step_089
for the solved-profile comparison.

Also emitted:

  * the Earth-Moon mass-scaling identity R_T ratio = (M_E/M_M)^{1/3}
    vs the independently computed geometric radii;
  * the volumetric screening ratios S = R_T/R_phys for Earth and Moon
    and their difference Delta_S = 0.100, the quantity through which any
    solar-field coupling proportional to S is bounded by lunar laser
    ranging equivalence-principle limits (step_091);
  * per-transition implied rho_T values, registered explicitly as a
    CIRCULAR diagnostic (each assumes the transition IS the saturation
    radius) and not evidence;
  * the a-priori coverage of the depth window across the lunar mantle,
    which quantifies how undiscriminating a point-coincidence claim is.

Outputs results/outputs/step_087_lunar_saturation_geometry.json
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.utils.llr_constants import C_M_S, GM_EARTH, GM_MOON, MOON_RADIUS_M  # noqa: E402

G_NEWTON = 6.67430e-11          # m^3 kg^-1 s^-2 (CODATA 2018)
EARTH_RADIUS_M = 6.371e6        # mean Earth radius (Paper 6 Step-14 convention)
RHO_T = 20.0                    # g/cm^3 corpus calibration
RHO_T_ERR = 7.0                 # g/cm^3 (35% systematic)
RHO_T_SYS_LO, RHO_T_SYS_HI = 8.0, 70.0   # broader systematic range
STEP_NUM = 87


def R_T_km(mass_kg, rho_g_cm3):
    """Geometric saturation radius R_T = (3M/4 pi rho)^{1/3} in km."""
    return float((3.0 * mass_kg / (4.0 * np.pi * 1000.0 * rho_g_cm3)) ** (1.0 / 3.0) / 1e3)


# Published lunar interior transitions (data/lunar/DATA_PROVENANCE.md).
# radius_km = 1737.4 - depth_km (using MOON_RADIUS_M = 1737.4 km).
TRANSITIONS = [
    {"name": "olivine_thermal_model_melt_onset", "depth_km": 700.0,
     "type": "laboratory thermal model",
     "citation": "Icarus olivine thermal-asymmetry study (2026)"},
    {"name": "weber_2011_upper_lower_mantle_velocity", "depth_km": 738.0,
     "type": "seismic velocity discontinuity (+11.8% Vp)",
     "citation": "Weber et al. 2011, Science 331, 309"},
    {"name": "chang_2026_conductive_zone_top", "depth_km": 800.0,
     "type": "electrical conductivity zone onset",
     "citation": "Chang et al. 2026, Earth Planets Space 78:1"},
    {"name": "chang_2026_conductive_zone_base", "depth_km": 1100.0,
     "type": "electrical conductivity zone base",
     "citation": "Chang et al. 2026, Earth Planets Space 78:1"},
    {"name": "nature_2025_grail_melt_onset", "depth_km": 800.0,
     "type": "tidal-analysis inferred partial melting",
     "citation": "Nature 2025 GRAIL tidal analysis"},
    {"name": "alternative_mantle_boundary", "depth_km": 900.0,
     "type": "alternative seismic inversion branch",
     "citation": "Weber-family lower-resolution model"},
    {"name": "weber_2011_pmb_top", "depth_km": 1257.1,
     "type": "partial-melt boundary layer top",
     "citation": "Weber et al. 2011, Science 331, 309"},
    {"name": "weber_2011_cmb", "depth_km": 1407.1,
     "type": "core-mantle boundary",
     "citation": "Weber et al. 2011, Science 331, 309"},
]


def main():
    m_moon = GM_MOON / G_NEWTON
    m_earth = GM_EARTH / G_NEWTON
    R_M_km = MOON_RADIUS_M / 1e3

    # --- Central value and uncertainty propagation ------------------------
    R_T_central = R_T_km(m_moon, RHO_T)
    R_T_lo_rho = R_T_km(m_moon, RHO_T - RHO_T_ERR)   # low rho -> large R_T
    R_T_hi_rho = R_T_km(m_moon, RHO_T + RHO_T_ERR)   # high rho -> small R_T
    depth_central = R_M_km - R_T_central
    depth_lo = R_M_km - R_T_lo_rho     # shallowest allowed depth
    depth_hi = R_M_km - R_T_hi_rho     # deepest allowed depth

    rho_grid = {f"{int(rho)}_g_cm3": R_T_km(m_moon, rho)
                for rho in (8.0, 13.0, 20.0, 27.0, 70.0)}
    sys_R_lo = R_T_km(m_moon, RHO_T_SYS_LO)
    sys_R_hi = R_T_km(m_moon, RHO_T_SYS_HI)

    # --- Mass-scaling identity --------------------------------------------
    mass_ratio_pred = (m_earth / m_moon) ** (1.0 / 3.0)
    R_T_earth = R_T_km(m_earth, RHO_T)
    ratio_achieved = R_T_earth / R_T_central
    moon_over_earth = (m_moon / m_earth) ** (1.0 / 3.0)

    # --- Screening ratios and the LLR coupling lever ----------------------
    S_moon = R_T_central / R_M_km
    S_earth = R_T_earth / (EARTH_RADIUS_M / 1e3)
    delta_S = S_earth - S_moon

    # --- Transition atlas (geometric comparison; circular rho_T registry) --
    atlas = []
    for t in TRANSITIONS:
        r_km = R_M_km - t["depth_km"]
        in_window = depth_lo <= t["depth_km"] <= depth_hi
        implied_rho = (3.0 * m_moon / (4.0 * np.pi * (r_km * 1e3) ** 3)) / 1e3
        atlas.append({
            **t,
            "radius_km": r_km,
            "inside_1sigma_depth_window": bool(in_window),
            "implied_rho_T_g_cm3_circular_diagnostic": implied_rho,
            "offset_from_central_R_T_km": r_km - R_T_central,
        })

    # --- A-priori coverage --------------------------------------------------
    mantle_top_km, mantle_base_km = 40.0, 1407.1   # Weber crust & CMB
    window_depths = depth_hi - depth_lo
    mantle_span = mantle_base_km - mantle_top_km
    coverage_mantle = window_depths / mantle_span
    coverage_radius = window_depths / R_M_km
    sys_window = (R_M_km - sys_R_hi) - (R_M_km - sys_R_lo)
    coverage_radius_sys = sys_window / R_M_km

    result = {
        "step_id": f"step_{STEP_NUM}", "status": "PASS",
        "scope": ("geometric saturation-radius bookkeeping and prediction-"
                  "window propagation only; no field-theory solve (see "
                  "step_088) and no statistical match to observations "
                  "(see step_089/090)"),
        "inputs": {
            "GM_moon_m3_s2": GM_MOON, "GM_earth_m3_s2": GM_EARTH,
            "G_m3_kg_s2": G_NEWTON, "moon_radius_m": MOON_RADIUS_M,
            "earth_radius_m": EARTH_RADIUS_M,
            "rho_T_g_cm3": RHO_T, "rho_T_err_g_cm3": RHO_T_ERR,
            "rho_T_systematic_range_g_cm3": [RHO_T_SYS_LO, RHO_T_SYS_HI],
        },
        "derived_masses": {
            "m_moon_kg": m_moon, "m_earth_kg": m_earth,
            "m_earth_over_m_moon": m_earth / m_moon,
        },
        "central_prediction": {
            "R_T_moon_km": R_T_central,
            "R_T_moon_depth_km": depth_central,
            "R_T_moon_over_R_phys": S_moon,
        },
        "uncertainty_propagation_1sigma": {
            "R_T_moon_km_at_rhoT_13": R_T_lo_rho,
            "R_T_moon_km_at_rhoT_27": R_T_hi_rho,
            "R_T_moon_asymmetric_km": [round(R_T_central - R_T_hi_rho, 1),
                                      round(R_T_lo_rho - R_T_central, 1)],
            "depth_window_km": [round(depth_lo, 1), round(depth_hi, 1)],
            "R_T_moon_grid_km": rho_grid,
        },
        "systematic_range_8_70": {
            "R_T_moon_km": [round(sys_R_hi, 1), round(sys_R_lo, 1)],
            "depth_window_km": [round(R_M_km - sys_R_lo, 1),
                                round(R_M_km - sys_R_hi, 1)],
            "fraction_of_lunar_radius": round(coverage_radius_sys, 3),
        },
        "earth_moon_scaling": {
            "cbrt_mass_ratio_prediction": mass_ratio_pred,
            "R_T_ratio_achieved": ratio_achieved,
            "consistency_residual_ppm": 1e6 * (ratio_achieved
                                              / mass_ratio_pred - 1.0),
            "moon_over_earth_cbrt_mass": moon_over_earth,
            "R_T_earth_km": R_T_earth,
        },
        "screening_ratios": {
            "S_moon": S_moon, "S_earth": S_earth, "delta_S": delta_S,
            "interpretation": ("any solar-field force coupling proportional "
                               "to S is bounded by LLR EP limits through "
                               "delta_S = 0.100 (step_091)"),
        },
        "transition_atlas": atlas,
        "a_priori_coverage": {
            "depth_window_span_km": round(window_depths, 1),
            "mantle_depth_span_km": round(mantle_span, 1),
            "fraction_of_mantle_depths": round(coverage_mantle, 3),
            "fraction_of_lunar_radius": round(coverage_radius, 3),
            "note": ("a randomly located mid-mantle transition has ~"
                     f"{100*coverage_mantle:.0f}% a-priori probability of "
                     "falling inside the 1-sigma depth window; point "
                     "coincidences are therefore non-discriminating until "
                     "rho_T is tightened"),
        },
        "limitations": (
            "R_T(M) is a global enclosed-mass definition; whether the "
            "solved scalar field exhibits structure at this radius is the "
            "separate question answered by step_088. The implied-rho_T "
            "column in transition_atlas is circular by construction and is "
            "registered only to reproduce the literature-style comparison."
        ),
    }
    path = ROOT / f"results/outputs/step_087_lunar_saturation_geometry.json"
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"wrote {path}")
    print(f"R_T(Moon) = {R_T_central:.1f} km "
          f"(+{R_T_lo_rho - R_T_central:.1f}/-{R_T_central - R_T_hi_rho:.1f})"
          f" -> depth {depth_central:.1f} km, window "
          f"[{depth_lo:.0f}, {depth_hi:.0f}] km")
    print(f"S_moon = {S_moon:.3f}, S_earth = {S_earth:.3f}, "
          f"delta_S = {delta_S:.3f}")
    print(f"window covers {100*coverage_mantle:.0f}% of mantle depth span")


if __name__ == "__main__":
    main()
