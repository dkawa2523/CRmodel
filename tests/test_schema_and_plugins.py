from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from oescr.api import (
    EEDF_PLUGINS,
    GEOMETRY_PLUGINS,
    EEDFPlugin,
    build_eedf_for_zone,
    tabulated_energy_pdf,
    validate_document,
)
from oescr.forward.model import OESCRModel
from oescr.geometry.plugin import GeometryPlugin
from oescr.inverse.optimize import InverseSolver
from oescr.inverse.priors import prepare_constraints
from oescr.io.validators import ConfigSemanticError
from oescr.io.yaml_loader import load_yaml

ROOT = Path(__file__).resolve().parents[1]


class _SingleChordTestGeometry(GeometryPlugin):
    kind = "test_single_chord"
    description = "Test-only public YAML geometry plugin."
    config_schema = {
        "type": "object",
        "required": ["mode", "n_shells", "weight"],
        "properties": {
            "mode": {"const": "test_single_chord"},
            "n_shells": {"type": "integer", "minimum": 1},
            "weight": {"type": "number", "minimum": 0},
        },
        "additionalProperties": False,
    }

    def build_matrix(self, cfg):
        geom = cfg.get("geometry", cfg)
        return np.full((1, int(geom["n_shells"])), float(geom["weight"]))


def test_registered_geometry_plugin_runs_through_public_yaml_path() -> None:
    if _SingleChordTestGeometry.kind not in GEOMETRY_PLUGINS.list_kinds():
        GEOMETRY_PLUGINS.register(_SingleChordTestGeometry())
    case_cfg = load_yaml(ROOT / "examples" / "case_init_cf4_o2_ar.yaml")
    case_cfg["geometry"] = {
        "mode": _SingleChordTestGeometry.kind,
        "n_shells": 3,
        "weight": 1.0,
    }
    case_cfg["wall"]["characteristic_length_m"] = 0.02

    validate_document(case_cfg, "case")
    result = OESCRModel(case_cfg).predict()

    assert len(result.spectra["uvvis_lowres"]) == 1


def test_user_geometry_requires_valid_path_weights_for_radiance() -> None:
    case_cfg = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "combined_case.yaml")
    case_cfg["geometry"] = {"mode": "user_field", "n_shells": 1, "weights_matrix": [[-1.0]]}
    with pytest.raises(ValueError, match="path weights must be finite and non-negative"):
        OESCRModel(case_cfg)
    case_cfg["geometry"]["weights_matrix"] = [[0.2]]
    with pytest.raises(ValueError, match="dimensionless weights and cannot supply spectral radiance"):
        OESCRModel(case_cfg)
    case_cfg["geometry"]["weights_unit"] = "m"
    assert OESCRModel(case_cfg).predict().provenance["geometry_weight_unit"] == "m"


def test_asymmetry_preserves_each_chords_spectrum_and_applies_its_factor_once() -> None:
    case_cfg = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "case.yaml")
    geometry = case_cfg["geometry"]
    geometry["chord_r_m"] = [0.0, 0.03]
    baseline = OESCRModel(case_cfg).predict_spectra()["analytic_radiance"]
    geometry.update(
        mode="asym_lowrank", chord_angles_rad=[0.0, np.pi], mode1_amplitude=[0.2, 0.3],
    )
    corrected = OESCRModel(case_cfg).predict_spectra()["analytic_radiance"]
    for chord_key, factor in (("chord_0", 1.2), ("chord_1", 0.7)):
        assert corrected[chord_key]["intensity"].shape == corrected[chord_key]["wavelength_nm"].shape
        np.testing.assert_allclose(
            corrected[chord_key]["intensity"], baseline[chord_key]["intensity"] * factor,
            rtol=1.0e-12, atol=1.0e-11,
        )
    geometry.pop("mode1_amplitude")
    uncorrected = OESCRModel(case_cfg).predict_spectra()["analytic_radiance"]
    np.testing.assert_array_equal(uncorrected["chord_0"]["intensity"], baseline["chord_0"]["intensity"])
    geometry["mode1_amplitude"] = [0.2]
    with pytest.raises(ValueError, match="one value per chord"):
        OESCRModel(case_cfg).predict_spectra()


def test_rate_model_envelope_runs_through_public_yaml_path() -> None:
    case_cfg = load_yaml(ROOT / "examples" / "case_init_cf4_o2_ar.yaml")
    case_cfg["reactions"][0].pop("cross_section_file")
    case_cfg["reactions"][0]["rate_model"] = {
        "kind": "constant",
        "coefficient_m3_s": 1.0e-15,
    }

    validate_document(case_cfg, "case")
    result = OESCRModel(case_cfg).predict()

    assert result.zone_populations


class _PublicEnvelopeEEDF(EEDFPlugin):
    kind = "test_public_envelope"
    description = "Test-only EEDF selected through the case envelope."
    config_schema = {
        "type": "object",
        "required": ["kind", "scale_eV"],
        "properties": {
            "kind": {"const": "test_public_envelope"},
            "scale_eV": {"type": "number", "exclusiveMinimum": 0},
        },
        "additionalProperties": False,
    }

    def build_pdf(self, spec, energy_eV):
        pdf = np.sqrt(np.maximum(energy_eV, 0.0)) * np.exp(-energy_eV / float(spec["scale_eV"]))
        return pdf / np.trapezoid(pdf, energy_eV)


def test_registered_eedf_plugin_runs_through_public_yaml_envelope(monkeypatch) -> None:
    if _PublicEnvelopeEEDF.kind not in EEDF_PLUGINS.list_kinds():
        EEDF_PLUGINS.register(_PublicEnvelopeEEDF())
    case_cfg = load_yaml(ROOT / "examples" / "case_init_cf4_o2_ar.yaml")
    case_cfg["eedf"] = {
        "kind": _PublicEnvelopeEEDF.kind,
        "zones": [{"scale_eV": value} for value in (2.1, 2.0, 1.7)],
    }

    validate_document(case_cfg, "case")
    result = OESCRModel(case_cfg).predict()

    assert len(result.zone_diagnostics) == 3
    assert all(zone.eedf.normalization == pytest.approx(1.0) for zone in result.zone_diagnostics)
    assert result.provenance["eedf_kind"] == _PublicEnvelopeEEDF.kind

    plugin = EEDF_PLUGINS.get(_PublicEnvelopeEEDF.kind)
    build_pdf = plugin.build_pdf
    monkeypatch.setattr(plugin, "build_pdf", lambda spec, energy_eV: 2.0 * build_pdf(spec, energy_eV))
    with pytest.raises(ValueError, match="PDF must integrate to one"):
        OESCRModel(case_cfg).predict_spectra()


def test_tabulated_eedf_point_evaluation_and_integration_have_distinct_axes() -> None:
    knots = np.array([5.0, 5.1, 6.0])
    fE = np.ones_like(knots)
    samples = np.array([4.9, 5.0, 5.5, 6.0, 6.1])
    np.testing.assert_array_equal(tabulated_energy_pdf(samples, knots, fE), [0.0, 1.0, 1.0, 1.0, 0.0])

    cfg = {"eedf": {"kind": "eedf_tabulated", "zones": [{"energy_eV": knots.tolist(), "fE": fE.tolist()}]}}
    np.testing.assert_array_equal(build_eedf_for_zone(cfg, 0, knots), fE)
    with pytest.raises(ValueError, match="integration grid must contain all native knots"):
        build_eedf_for_zone(cfg, 0, samples[1:-1])


def test_eedf_requires_one_entry_per_zone_and_one_kind() -> None:
    case_cfg = load_yaml(ROOT / "examples" / "case_init_cf4_o2_ar.yaml")
    case_cfg["eedf"]["zones"] = [{"te_eV": 2.0}]
    with pytest.raises(ConfigSemanticError, match="eedf.zones length 1"):
        OESCRModel(case_cfg)

    case_cfg["eedf"] = {
        "kind": "te_maxwell",
        "zones": [
            {"kind": "eedf_tabulated", "energy_eV": [0.0, 20.0], "fE": [1.0, 0.0]},
            {"te_eV": 2.0}, {"te_eV": 2.0},
        ],
    }
    with pytest.raises(ValueError, match=r"eedf.zones\.0"):
        OESCRModel(case_cfg)


@pytest.mark.parametrize("constraint_kind", ["prior", "regularization"])
def test_inverse_rejects_constraints_on_fixed_values(constraint_kind: str) -> None:
    case_cfg = load_yaml(ROOT / "examples" / "case_init_cf4_o2_ar.yaml")
    inv_cfg = load_yaml(ROOT / "examples" / "inverse_cf4_o2_ar.yaml")
    if constraint_kind == "prior":
        inv_cfg["priors"] = [
            {
                "type": "log_gaussian",
                "path": "plasma_state.metastables.Ar_1s5[0]",
                "mean_log10": 14.7,
                "sigma_log10": 0.5,
            }
        ]
    else:
        inv_cfg["fit"]["regularization"]["smooth_arrays"] = [
            {
                "path": "plasma_state.radicals.O",
                "order": 2,
                "weight": 0.05,
            }
        ]

    with pytest.raises(ConfigSemanticError, match="does not contain a fitted parameter"):
        InverseSolver(case_cfg, inv_cfg)


def test_ordered_scalar_smoothing_matches_array_smoothing() -> None:
    def configuration(values):
        return {"profile": values, "eedf": {"zones": [{"te_eV": value} for value in values]}}

    start = configuration([2.0, 3.0, 4.0])
    trial = configuration([2.0, 3.0, 6.0])
    targets = (
        {"path": "profile"},
        {"paths": [f"eedf.zones[{index}].te_eV" for index in range(3)]},
    )
    for target in targets:
        fit = {"regularization": {"smooth_arrays": [{**target, "order": 2, "weight": 4.0}]}}
        assert prepare_constraints(start, {"fit": fit}).residuals(trial) == [1.0]
