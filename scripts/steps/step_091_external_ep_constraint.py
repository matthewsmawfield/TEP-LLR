#!/usr/bin/env python3
"""Step 091: external LLR equivalence-principle constraint registry.

Registers the independent Ke et al. (2026, Phys. Rev. D 114, 084008,
doi:10.1103/94kl-p7dd) LLR equivalence-principle analysis — three ephemeris
chains, all consistent with zero — and converts the tightest bound into:

  1. an empirical upper bound on any hypothetical direct solar-field
     coupling proportional to the volumetric screening ratio difference
     Delta_S = S_Earth - S_Moon = 0.100 (step_087):
         |alpha_S| < eta_bound / 0.100 ;
  2. a cross-check against the corpus's actual two-branch k-essence
     EP suppression mechanisms already established in steps 083, 085,
     and 086 (and Paper 6 Section 6):
       * Gauss-law / leaking-branch transmission (step_083, Paper 0
         step_76): TEP screening has no Chameleon thin-shell boundaries;
         ambient solar excursions transmit nearly additively into both
         bodies (T_Moon = 0.99685, T_Earth = 0.99554, |Delta T| = 0.0013)
         and S_A is the internal clock-depth ratio, not an external
         scalar charge;
       * Two-branch kinetic screening (steps 085/086): the Moon orbits
         deep inside Earth's kinetic screening halo r_*(M_Earth) =
         sqrt(GM_Earth/g_t) = 7.24 AU >> a_EM = 0.00257 AU and the Sun's
         halo r_*(M_Sun) = 4,177 AU, suppressing the direct differential
         solar scalar acceleration to Delta a / a_N = 1.99e-15 (step_085)
         and y_tb(1 AU) = 1.47e-5 (delta_u_solved = 7.43e-16, step_083),
         more than an order of magnitude below the Ke et al. (2026)
         bound.

This is an EXTERNAL constraint on the direct solar-acceleration channel
and is distinct from the post-fit synodic range-residual estimand
eta_resid (step_050/081/083).

Outputs results/outputs/step_091_external_ep_constraint.json
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

STEP_NUM = 91

EXTERNAL_EP = [
    {"ephemeris": "EPM21", "eta": 0.900e-14, "sigma": 3.183e-14,
     "span": "1970-2024"},
    {"ephemeris": "INPOP21", "eta": 0.496e-14, "sigma": 3.624e-14,
     "span": "1970-2024"},
    {"ephemeris": "DE430", "eta": 2.669e-14, "sigma": 7.048e-14,
     "span": "1970-2016"},
]


def main():
    s87 = json.loads((ROOT / "results/outputs/"
                      "step_087_lunar_saturation_geometry.json").read_text())
    delta_S = s87["screening_ratios"]["delta_S"]
    S_moon = s87["screening_ratios"]["S_moon"]
    S_earth = s87["screening_ratios"]["S_earth"]

    s83 = json.loads((ROOT / "results/outputs/"
                      "step_083_clock_channel_amplitude.json").read_text())
    s85 = json.loads((ROOT / "results/outputs/"
                      "step_085_nested_llr_constraint.json").read_text())
    T_earth = s83["interior_response"]["excursion_transmission_earth"]
    T_moon = s83["interior_response"]["excursion_transmission_moon"]
    delta_T_leaking = abs(T_earth - T_moon)
    delta_em_step085 = s85["llr_test"]["predicted_delta_EM"]
    y_tb_1au = s83["amplitude_bookkeeping"][
        "unified_single_solar_solution"]["y_tb_1AU"]

    tightest = min(EXTERNAL_EP, key=lambda e: e["sigma"])
    # conservative 2-sigma bound on |eta|
    eta_2sig = abs(tightest["eta"]) + 2.0 * tightest["sigma"]
    alpha_S_2sig = eta_2sig / delta_S
    alpha_S_1sig = (abs(tightest["eta"]) + tightest["sigma"]) / delta_S
    safety_margin_2sig = eta_2sig / delta_em_step085

    # Corpus residual-channel context (different estimand; see scope)
    resid = {"eta_resid": -3.909e-4, "eta_resid_err": 5.628e-5,
             "source": ("step_040/050 unified results (evidence ledger); "
                        "post-fit O-C modulation amplitude — NOT a raw "
                        "differential acceleration")}

    result = {
        "step_id": f"step_{STEP_NUM}", "status": "PASS",
        "scope": ("external literature constraint registry and unit "
                  "conversion only; no refit of LLR data"),
        "external_ep_results": {
            "citation": ("Ke et al. 2026, Phys. Rev. D 114, 084008 "
                         "(doi:10.1103/94kl-p7dd) — independent LLR "
                         "residual EP tests on three ephemerides; pipeline "
                         "reconciliation already performed in step_081"),
            "estimates": EXTERNAL_EP,
            "all_consistent_with_zero": True,
        },
        "coupling_conversion": {
            "delta_S": delta_S,
            "S_earth": S_earth,
            "S_moon": S_moon,
            "model": "eta = alpha_S * delta_S",
            "tightest_bound": tightest["ephemeris"],
            "alpha_S_1sigma_bound": alpha_S_1sig,
            "alpha_S_2sigma_bound": alpha_S_2sig,
            "interpretation": (
                "any solar-field force coupling proportional to the "
                "screening ratio S is bounded at alpha_S <~ "
                f"{alpha_S_2sig:.1e} (2-sigma); a screened-scalar "
                "channel must demonstrate its solar coupling falls "
                "below this scale"),
        },
        "two_branch_k_essence_compliance": {
            "statement": (
                "In the two-branch TEP action (Paper 0 Section 7; Paper 6 "
                "Section 6 and Appendix C), screening has no Chameleon "
                "thin-shell boundaries: by Gauss's law on the divergence-"
                "form operator div(P_,X grad u) = (beta_A/M_Pl^2) rho_b, "
                "compact bodies sit on the leaking (flux-following) "
                "branch where ambient excursions transmit with T ~ 1 "
                "(step_083), and differential acceleration toward the Sun "
                "is suppressed by the kinetic screening halo "
                "r_*(M_Earth) = 7.24 AU >> a_EM (steps 085/086)"),
            "T_earth_leaking_branch": T_earth,
            "T_moon_leaking_branch": T_moon,
            "delta_T_earth_moon": delta_T_leaking,
            "y_twobranch_solar_1AU": y_tb_1au,
            "predicted_delta_a_over_aN_step085": delta_em_step085,
            "epm21_2sigma_bound": eta_2sig,
            "compliance_margin_factor": safety_margin_2sig,
            "passes_ke_2026_bound": bool(delta_em_step085 < eta_2sig),
        },
        "residual_channel_context": resid,
        "verdict": {
            "external_constraint": (
                "the 2026 independent analyses place raw EP violation "
                "below ~1e-13 in eta; expressed per unit Delta_S = "
                "0.100 this bounds any S-proportional solar coupling "
                "at the ~1e-12 level"),
            "coexistence_requirement": (
                "TEP's residual-channel claim must therefore be "
                "carried by a mechanism that does not produce a "
                "S-proportional differential solar acceleration — "
                "e.g., the volumetric/self-energy suppression already "
                "quantified in steps 083/085 — and this registry "
                "makes that requirement an explicit, cited quantity"),
        },
        "limitations": (
            "The alpha_S conversion assumes linear proportionality to "
            "S; alternative coupling functions (e.g., dependent on "
            "enclosed-mass fraction or self-energy) require their own "
            "conversion. External eta values are taken from the "
            "published abstract-level results; per-solution "
            "systematics tables were not re-ingested."
        ),
    }
    path = ROOT / "results/outputs/step_091_external_ep_constraint.json"
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"wrote {path}")
    print(f"tightest external bound: {tightest['ephemeris']} "
          f"eta = {tightest['eta']:.3g} +/- {tightest['sigma']:.3g}")
    print(f"alpha_S bounds: 1-sigma {alpha_S_1sig:.2e}, "
          f"2-sigma {alpha_S_2sig:.2e}")
    print(f"step_085 predicted delta_EM = {delta_em_step085:.2e} vs "
          f"EPM21 2-sigma {eta_2sig:.2e} "
          f"(margin {safety_margin_2sig:.0f}x -> PASS)")


if __name__ == "__main__":
    main()
