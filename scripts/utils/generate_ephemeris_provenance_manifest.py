#!/usr/bin/env python3
"""Generate the hash-locked canonical manifest for the LLR ephemeris channel.

The manifest is the single manuscript-facing numerical source for the
Step 056b template comparison and the Step 079b injection/recovery control.
It deliberately separates two different evidentiary objects:

* residual correlation with a prescribed DE421-geometry response template;
* injection/recovery of a known dynamical lunar-range perturbation in a
  restricted validation model.

Neither is represented as a production INPOP/DE430 ephemeris refit.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUTPUTS_DIR = PROJECT_ROOT / "results" / "outputs"
MANIFEST_PATH = OUTPUTS_DIR / "llr_ephemeris_provenance_manifest.json"

sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.provenance import file_record, sha256_file, write_json

STEP056B = OUTPUTS_DIR / "step_056b_integrated_dynamical_eta.json"
STEP079B = OUTPUTS_DIR / "step_079b_dynamical_transfer_closure.json"


def load_json(path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"missing canonical output: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def require_close(actual: float, expected: float, label: str, tol: float = 2e-12) -> None:
    if not math.isclose(actual, expected, rel_tol=tol, abs_tol=tol):
        raise ValueError(f"{label}: output value {actual!r} != recomputed {expected!r}")


def validate_embedded_provenance(payload: dict, output_name: str) -> list[dict]:
    prov = payload.get("provenance")
    if not isinstance(prov, dict):
        raise ValueError(f"{output_name}: missing embedded provenance block")
    script = prov.get("script", {})
    script_path = PROJECT_ROOT / script.get("path", "")
    if not script_path.is_file():
        raise ValueError(f"{output_name}: provenance script missing: {script.get('path')}")
    actual_script_hash = sha256_file(script_path)
    if actual_script_hash != script.get("sha256"):
        raise ValueError(
            f"{output_name}: script hash mismatch; regenerate the output after script edits"
        )

    records = [dict(script, sha256=actual_script_hash)]
    for item in prov.get("inputs", []):
        path = PROJECT_ROOT / item.get("path", "")
        if not path.is_file():
            raise ValueError(f"{output_name}: provenance input missing: {item.get('path')}")
        actual = sha256_file(path)
        if actual != item.get("sha256"):
            raise ValueError(
                f"{output_name}: input hash mismatch for {item.get('path')}; regenerate the output"
            )
        records.append({**item, "sha256": actual})
    return records


def validate_cross_arithmetic(step056b: dict) -> None:
    for scope, channels, cross in (
        (
            "full_archive",
            step056b["channels"],
            step056b["cross_ephemeris"],
        ),
        (
            "matched_window",
            step056b["matched_window"]["channels"],
            step056b["matched_window"]["cross_ephemeris"],
        ),
    ):
        for stem, value_key, error_key in (
            ("integrated", "eta_integrated", "eta_integrated_error"),
            ("linearized", "eta_linearized", "eta_linearized_error"),
        ):
            inp = channels["INPOP19a"]
            de = channels["DE430"]
            delta = inp[value_key] - de[value_key]
            err = math.sqrt(inp[error_key] ** 2 + de[error_key] ** 2)
            sig = abs(delta) / err
            got = cross[stem]
            require_close(got["delta_eta_inpop19a_minus_de430"], delta,
                          f"{scope}/{stem} delta")
            require_close(got["delta_eta_error_nominal_independent"], err,
                          f"{scope}/{stem} delta error")
            require_close(got["delta_sigma_nominal_independent"], sig,
                          f"{scope}/{stem} delta sigma")


def channel_values(channel: dict) -> dict:
    return {
        "n_obs": channel["n_obs"],
        "eta_integrated": channel["eta_integrated"],
        "eta_integrated_error": channel["eta_integrated_error"],
        "snr_integrated": channel["snr_integrated"],
        "eta_linearized": channel["eta_linearized"],
        "eta_linearized_error": channel["eta_linearized_error"],
        "snr_linearized": channel["snr_linearized"],
        "template_corr_cosD_epochs": channel["template_corr_cosD_epochs"],
        "rss_reduction_integrated_percent": channel["rss_reduction_integrated_percent"],
    }


def main() -> int:
    step056b = load_json(STEP056B)
    step079b = load_json(STEP079B)
    validate_cross_arithmetic(step056b)
    inputs_056b = validate_embedded_provenance(step056b, STEP056B.name)
    inputs_079b = validate_embedded_provenance(step079b, STEP079B.name)

    controls = step079b.get("pre_registered_controls", {})
    if step079b.get("status") != "PASS":
        raise ValueError("step_079b injection/recovery output does not report PASS")
    for key in ("C1_pass", "C2_pass", "C3_pass", "C4_pass"):
        if controls.get(key) is not True:
            raise ValueError(f"step_079b control {key} is not true")

    output_records = {
        STEP056B.name: file_record(STEP056B, PROJECT_ROOT, role="canonical Step 056b output"),
        STEP079B.name: file_record(STEP079B, PROJECT_ROOT, role="canonical Step 079b output"),
    }

    manifest = {
        "manifest": "llr_ephemeris_provenance_manifest",
        "version": 1,
        "status": "PASS",
        "purpose": (
            "single hash-locked numerical source for manuscript claims about the "
            "INPOP19a/DE430 template comparison and restricted-model injection recovery"
        ),
        "evidence_classification": {
            "template_channel": step056b["estimand_classification"]["what_it_is"],
            "template_channel_is_not": step056b["estimand_classification"]["what_it_is_not"],
            "injection_channel": step079b["provenance"]["estimand"],
            "production_ephemeris_refit": "not performed locally; remains an external source-level closure test",
        },
        "canonical_outputs": output_records,
        "locked_inputs": {
            "step_056b": inputs_056b,
            "step_079b": inputs_079b,
        },
        "quoted_values": {
            "template": {
                "A_mean_m": step056b["template_diagnostics"]["A_mean_m"],
                "A_std_m": step056b["template_diagnostics"]["A_std_m"],
                "n_blocks": step056b["template_diagnostics"]["n_blocks"],
            },
            "full_archive": {
                "INPOP19a": channel_values(step056b["channels"]["INPOP19a"]),
                "DE430": channel_values(step056b["channels"]["DE430"]),
                "cross_ephemeris": step056b["cross_ephemeris"],
            },
            "matched_window": {
                "jd_min": step056b["matched_window"]["jd_min"],
                "jd_max": step056b["matched_window"]["jd_max"],
                "INPOP19a": channel_values(step056b["matched_window"]["channels"]["INPOP19a"]),
                "DE430": channel_values(step056b["matched_window"]["channels"]["DE430"]),
                "cross_ephemeris": step056b["matched_window"]["cross_ephemeris"],
            },
            "injection_recovery": {
                "F_template_mean": step079b["headline_eta_inj_1"]["F_template_mean"],
                "F_template_mc_std": step079b["headline_eta_inj_1"]["F_template_mc_std"],
                "eta_resid_template_err_median": step079b["headline_eta_inj_1"]["eta_resid_template_err_median"],
                "forced_response_mean_m": controls["C1_observed_mean_m"],
                "forced_response_std_m": controls["C1_observed_std_m"],
                "null_snr": controls["C2_null_snr"],
                "template_cosD_correlation": controls["C3_observed_mean"],
                "eta_sweep_F_weighted_mean": controls["C4_F_weighted_mean"],
                "noise_seed": step079b["design"]["noise_seed"],
            },
        },
        "hash_lock_rule": (
            "verification must recompute the SHA-256 of every canonical output, script, "
            "and declared input and must recompute cross-ephemeris arithmetic from the "
            "locked output values; any mismatch is a provenance failure"
        ),
    }
    write_json(MANIFEST_PATH, manifest)
    print(f"wrote {MANIFEST_PATH.relative_to(PROJECT_ROOT)}")
    print(
        "full-archive integrated delta sigma "
        f"{step056b['cross_ephemeris']['integrated']['delta_sigma_nominal_independent']:.2f}; "
        "matched-window integrated delta sigma "
        f"{step056b['matched_window']['cross_ephemeris']['integrated']['delta_sigma_nominal_independent']:.2f}; "
        f"injection F={step079b['headline_eta_inj_1']['F_template_mean']:.3f}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
