#!/usr/bin/env python3
"""Verify the hash-locked LLR ephemeris provenance chain and manuscript values."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUTPUTS_DIR = PROJECT_ROOT / "results" / "outputs"
MANIFEST_PATH = OUTPUTS_DIR / "llr_ephemeris_provenance_manifest.json"
COMPONENTS_DIR = PROJECT_ROOT / "site" / "components"


def compact(text: str) -> str:
    return " ".join(text.split())


def sci_parts(value: float, decimals: int = 2) -> tuple[str, str, int]:
    if value == 0:
        return "", "0", 0
    sign = "-" if value < 0 else ""
    exponent = int(math.floor(math.log10(abs(value))))
    mantissa = abs(value) / 10**exponent
    mantissa_text = f"{mantissa:.{decimals}f}"
    if float(mantissa_text) >= 10.0:
        exponent += 1
        mantissa /= 10.0
        mantissa_text = f"{mantissa:.{decimals}f}"
    return sign, mantissa_text, exponent


def latex_sci(value: float, decimals: int = 2) -> str:
    sign, mantissa, exponent = sci_parts(value, decimals)
    return f"{sign}{mantissa} \\times 10^{{{exponent}}}"


def latex_pm_same_exponent(central: float, error: float, decimals: int = 2) -> str:
    sign, mantissa, exponent = sci_parts(central, decimals)
    error_mantissa = error / 10**exponent
    return f"{sign}{mantissa} \\pm {error_mantissa:.{decimals}f} \\times 10^{{{exponent}}}"


def sha256_file(path: Path) -> str:
    import hashlib
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def close(a: float, b: float, tol: float = 2e-12) -> bool:
    return math.isclose(float(a), float(b), rel_tol=tol, abs_tol=tol)


def fail(errors: list[str], message: str) -> None:
    errors.append(message)


def require_text(manuscript: str, needle: str, label: str, errors: list[str]) -> None:
    if compact(needle) not in manuscript:
        fail(errors, f"{label}: missing manuscript text/value {needle!r}")


def forbid_text(manuscript: str, needle: str, label: str, errors: list[str]) -> None:
    if compact(needle) in manuscript:
        fail(errors, f"{label}: stale/incorrect manuscript text remains: {needle!r}")


def verify_hashes(manifest: dict, errors: list[str]) -> None:
    for name, record in manifest["canonical_outputs"].items():
        path = PROJECT_ROOT / record["path"]
        if not path.is_file():
            fail(errors, f"canonical output missing: {record['path']}")
            continue
        actual = sha256_file(path)
        if actual != record["sha256"]:
            fail(errors, f"canonical output hash mismatch: {record['path']}")
    for step_name, records in manifest["locked_inputs"].items():
        for record in records:
            path = PROJECT_ROOT / record["path"]
            if not path.is_file():
                fail(errors, f"{step_name}: locked input missing: {record['path']}")
                continue
            actual = sha256_file(path)
            if actual != record["sha256"]:
                fail(errors, f"{step_name}: hash mismatch for {record['path']}")


def verify_arithmetic(manifest: dict, errors: list[str]) -> None:
    for scope in ("full_archive", "matched_window"):
        q = manifest["quoted_values"][scope]
        inp = q["INPOP19a"]
        de = q["DE430"]
        cross = q["cross_ephemeris"]
        for stem, value_key, error_key in (
            ("integrated", "eta_integrated", "eta_integrated_error"),
            ("linearized", "eta_linearized", "eta_linearized_error"),
        ):
            delta = inp[value_key] - de[value_key]
            err = math.sqrt(inp[error_key] ** 2 + de[error_key] ** 2)
            sig = abs(delta) / err
            got = cross[stem]
            if not close(got["delta_eta_inpop19a_minus_de430"], delta):
                fail(errors, f"{scope}/{stem}: manifest delta arithmetic mismatch")
            if not close(got["delta_eta_error_nominal_independent"], err):
                fail(errors, f"{scope}/{stem}: manifest uncertainty arithmetic mismatch")
            if not close(got["delta_sigma_nominal_independent"], sig):
                fail(errors, f"{scope}/{stem}: manifest sigma arithmetic mismatch")


def verify_manuscript(manifest: dict, errors: list[str]) -> None:
    manuscript = compact("\n".join(
        path.read_text(encoding="utf-8") for path in sorted(COMPONENTS_DIR.glob("*.html"))
    ))
    q = manifest["quoted_values"]
    full = q["full_archive"]
    matched = q["matched_window"]

    for channel in ("INPOP19a", "DE430"):
        ch = full[channel]
        require_text(
            manuscript,
            latex_pm_same_exponent(ch["eta_integrated"], ch["eta_integrated_error"]),
            f"full-archive {channel} integrated eta",
            errors,
        )
        require_text(
            manuscript,
            f"{ch['snr_integrated']:.2f}\\sigma",
            f"full-archive {channel} integrated SNR",
            errors,
        )
        require_text(
            manuscript,
            latex_pm_same_exponent(ch["eta_linearized"], ch["eta_linearized_error"]),
            f"full-archive {channel} linearized eta",
            errors,
        )

    delta = full["cross_ephemeris"]["integrated"]["delta_eta_inpop19a_minus_de430"]
    delta_err = full["cross_ephemeris"]["integrated"]["delta_eta_error_nominal_independent"]
    delta_sig = full["cross_ephemeris"]["integrated"]["delta_sigma_nominal_independent"]
    require_text(manuscript, latex_pm_same_exponent(delta, delta_err), "full-archive integrated delta", errors)
    require_text(manuscript, f"{delta_sig:.2f}\\sigma", "full-archive integrated delta sigma", errors)

    m_delta = matched["cross_ephemeris"]["integrated"]["delta_eta_inpop19a_minus_de430"]
    m_delta_err = matched["cross_ephemeris"]["integrated"]["delta_eta_error_nominal_independent"]
    m_delta_sig = matched["cross_ephemeris"]["integrated"]["delta_sigma_nominal_independent"]
    require_text(manuscript, latex_pm_same_exponent(m_delta, m_delta_err), "matched-window integrated delta", errors)
    require_text(manuscript, f"{m_delta_sig:.2f}\\sigma", "matched-window integrated delta sigma", errors)

    inj = q["injection_recovery"]
    require_text(manuscript, f"F = {inj['F_template_mean']:.3f}", "injection recovery transfer fraction", errors)
    require_text(manuscript, f"{inj['forced_response_mean_m']:.3f}", "injection forced-response amplitude", errors)
    require_text(manuscript, f"{inj['null_snr']:.2f}\\sigma", "injection null control", errors)

    require_text(
        manuscript,
        "common prescribed DE421-geometry response template",
        "template-correlation classification",
        errors,
    )
    require_text(
        manuscript,
        "not a physical INPOP or DE430 production-ephemeris refit",
        "physical-refit separation",
        errors,
    )
    require_text(
        manuscript,
        "injection/recovery",
        "injection-recovery validation terminology",
        errors,
    )

    for needle, label in (
        ("cross-ephemeris difference 0.08 sigma", "stale ledger sigma"),
        ("$0.08\\sigma$ agreement", "stale 0.08 sigma agreement"),
        ("0.10 \\pm 1.32 \\times 10^{-4}", "incorrect integrated delta"),
        ("-4.96 \\pm 0.67 \\times 10^{-4}", "stale INPOP linearized value"),
        ("-3.45 \\pm 1.17 \\times 10^{-4}", "stale DE430 linearized value"),
        ("lifts that restriction", "overclaim that 056b is a physical refit"),
    ):
        forbid_text(manuscript, needle, label, errors)


def main() -> int:
    errors: list[str] = []
    if not MANIFEST_PATH.is_file():
        print(f"Ephemeris provenance verification failed: missing {MANIFEST_PATH}")
        print("Run scripts/utils/generate_ephemeris_provenance_manifest.py first.")
        return 1
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    if manifest.get("status") != "PASS":
        errors.append(f"manifest status is {manifest.get('status')!r}, expected PASS")
    verify_hashes(manifest, errors)
    verify_arithmetic(manifest, errors)
    verify_manuscript(manifest, errors)

    if errors:
        print("Ephemeris provenance verification failed:")
        for error in errors:
            print(f"  - {error}")
        return 1

    full = manifest["quoted_values"]["full_archive"]["cross_ephemeris"]["integrated"]
    matched = manifest["quoted_values"]["matched_window"]["cross_ephemeris"]["integrated"]
    inj = manifest["quoted_values"]["injection_recovery"]
    print("Ephemeris provenance verification passed.")
    print(
        "Verified hash lock, arithmetic, manuscript values, template/refit separation, "
        f"and injection recovery: full delta {full['delta_sigma_nominal_independent']:.2f}sigma, "
        f"matched-window delta {matched['delta_sigma_nominal_independent']:.2f}sigma, "
        f"F={inj['F_template_mean']:.3f}."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
