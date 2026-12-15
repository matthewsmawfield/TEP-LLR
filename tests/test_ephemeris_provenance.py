"""Regression tests for the LLR ephemeris-channel provenance repair."""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.steps.step_056b_integrated_dynamical_eta_refit import compare_channels


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def test_compare_channels_arithmetic_is_quadrature():
    a = {
        "eta_integrated": -4.0e-4,
        "eta_integrated_error": 3.0e-5,
        "eta_linearized": -3.0e-4,
        "eta_linearized_error": 4.0e-5,
    }
    b = {
        "eta_integrated": -5.0e-4,
        "eta_integrated_error": 4.0e-5,
        "eta_linearized": -6.0e-4,
        "eta_linearized_error": 3.0e-5,
    }
    out = compare_channels(a, b, "unit_test")
    assert out["integrated"]["delta_eta_inpop19a_minus_de430"] == pytest.approx(1.0e-4)
    assert out["integrated"]["delta_eta_error_nominal_independent"] == pytest.approx(5.0e-5)
    assert out["integrated"]["delta_sigma_nominal_independent"] == pytest.approx(2.0)
    assert out["linearized"]["delta_eta_error_nominal_independent"] == pytest.approx(5.0e-5)
    assert out["integrated"]["both_negative"] is True


def test_step056b_output_contains_embedded_hashes_and_explicit_classification():
    path = ROOT / "results" / "outputs" / "step_056b_integrated_dynamical_eta.json"
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert payload["estimand_classification"]["what_it_is"].startswith(
        "correlation of published post-fit LLR residual archives"
    )
    assert "not a physical refit" in payload["estimand_classification"]["what_it_is_not"]
    prov = payload["provenance"]
    assert prov["script"]["sha256"] == sha256(ROOT / prov["script"]["path"])
    inputs = {item["path"]: item["sha256"] for item in prov["inputs"]}
    assert inputs["data/ephemeris/de421.bsp"] == sha256(ROOT / "data/ephemeris/de421.bsp")
    assert inputs["data/processed/INPOP19a_all_stations_residuals.csv"] == sha256(
        ROOT / "data/processed/INPOP19a_all_stations_residuals.csv"
    )
    assert inputs["data/processed/DE430_all_residuals.csv"] == sha256(
        ROOT / "data/processed/DE430_all_residuals.csv"
    )


def test_step056b_cross_ephemeris_fields_are_recomputable():
    path = ROOT / "results" / "outputs" / "step_056b_integrated_dynamical_eta.json"
    payload = json.loads(path.read_text(encoding="utf-8"))
    for channels, cross in (
        (payload["channels"], payload["cross_ephemeris"]),
        (payload["matched_window"]["channels"], payload["matched_window"]["cross_ephemeris"]),
    ):
        inp = channels["INPOP19a"]
        de = channels["DE430"]
        delta = inp["eta_integrated"] - de["eta_integrated"]
        err = math.sqrt(inp["eta_integrated_error"] ** 2 + de["eta_integrated_error"] ** 2)
        assert cross["integrated"]["delta_eta_inpop19a_minus_de430"] == pytest.approx(delta)
        assert cross["integrated"]["delta_eta_error_nominal_independent"] == pytest.approx(err)
        assert cross["integrated"]["delta_sigma_nominal_independent"] == pytest.approx(abs(delta) / err)


def test_injection_recovery_output_is_passing_and_hash_provenanced():
    path = ROOT / "results" / "outputs" / "step_079b_dynamical_transfer_closure.json"
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert payload["status"] == "PASS"
    controls = payload["pre_registered_controls"]
    assert controls["C1_pass"] is True
    assert controls["C2_pass"] is True
    assert controls["C3_pass"] is True
    assert controls["C4_pass"] is True
    assert 0.0 < payload["headline_eta_inj_1"]["F_template_mean"] <= 1.2
    prov = payload["provenance"]
    assert prov["script"]["sha256"] == sha256(ROOT / prov["script"]["path"])
    inputs = {item["path"]: item["sha256"] for item in prov["inputs"]}
    assert inputs["data/ephemeris/de421.bsp"] == sha256(ROOT / "data/ephemeris/de421.bsp")
    assert inputs["data/processed/INPOP19a_all_stations_residuals.csv"] == sha256(
        ROOT / "data/processed/INPOP19a_all_stations_residuals.csv"
    )
    assert "not a production INPOP or DE430" in prov["limitations"]
