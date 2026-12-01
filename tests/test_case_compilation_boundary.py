from __future__ import annotations

from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
from scipy import constants
from scipy.integrate import quad

from oescr.forward.model import OESCRModel
from oescr.io.yaml_loader import load_yaml, save_yaml

ROOT = Path(__file__).resolve().parents[1]


def test_instrument_reference_owns_its_alias_and_loaded_ids_are_unique(tmp_path: Path) -> None:
    cfg = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "case.yaml")
    instrument_file = tmp_path / "instrument.yaml"
    save_yaml(cfg["instruments"][0], instrument_file)
    cfg["instruments"] = [{"id": "channel_a", "yaml_file": str(instrument_file)}]
    model = OESCRModel(cfg)
    assert list(model.predict_spectra()) == ["channel_a"]
    exported = model.instrument_configs_for()
    original_bin = exported[0]["bin_nm"]
    exported[0]["bin_nm"] *= 2
    assert model.instrument_configs_for()[0]["bin_nm"] == original_bin
    assert model.prediction_keys() == {"channel_a": ("chord_0",)}
    cfg["instruments"] = [{"id": "channel_a", "yaml_file": str(instrument_file)}] * 2
    with pytest.raises(ValueError, match="Duplicate instruments id"):
        OESCRModel(cfg)




def test_pack_provenance_is_preserved_when_numerical_grid_changes() -> None:
    case_cfg = load_yaml(
        ROOT / "examples" / "benchmarks" / "ar_six_kernel_candidate" / "case_truth.yaml"
    )

    model = OESCRModel(case_cfg)

    assert model.compiled.species_pack_provenance
    refined = deepcopy(model.cfg)
    refined["energy_grid"]["n_points"] += 1
    prediction = model.predict_state(refined, audit=True)
    assert prediction.forward_result is not None
    origins = prediction.forward_result.provenance["species_packs"]
    assert [record["source"] for record in origins] == [
        record["source"] for record in model.compiled.species_pack_provenance
    ]
    assert all(not record["verified_source_artifacts"] for record in origins)




def test_reused_case_checks_zone_shape_and_required_band_density() -> None:
    case = load_yaml(ROOT / "examples" / "use_cases" / "two_band" / "case_truth.yaml")
    model = OESCRModel(case)
    override = deepcopy(model.cfg)
    override["plasma_state"]["ne_shells_m3"].append(1.0)
    with pytest.raises(ValueError, match="length 2 does not match geometry.n_shells=1"):
        model.predict_spectra(override)
    override = deepcopy(model.cfg)
    del override["plasma_state"]["radicals"]["Target"]
    with pytest.raises(ValueError, match="source_density_key 'Target' has no externally supplied density"):
        model.predict_state(override, audit=True)


@pytest.mark.parametrize("emission_source", ["reaction", "photon_band"])
def test_electron_driven_sources_require_explicit_ne_at_compile_and_evaluation(emission_source: str) -> None:
    fixture = "combined_case.yaml" if emission_source == "reaction" else "case.yaml"
    case = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / fixture)
    if emission_source == "reaction":
        case["bands"] = []
    model = OESCRModel(case)
    missing = model.cfg
    missing["plasma_state"].pop("ne_shells_m3")
    with pytest.raises(ValueError, match="plasma_state.ne_shells_m3 is required"):
        OESCRModel(missing)
    with pytest.raises(ValueError, match="plasma_state.ne_shells_m3 is required"):
        model.predict_spectra(missing)
    missing["plasma_state"]["ne_shells_m3"] = [0.0]
    assert model.predict_state(missing).zones[0].external_densities_m3["e"] == 0.0




@pytest.mark.parametrize("audit", [False, True])
def test_final_state_and_spectra_use_the_same_zone_inputs(audit: bool) -> None:
    model = OESCRModel.from_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "combined_case.yaml")
    expected = model.predict_spectra()
    prediction = model.predict_state(audit=audit)
    key = next(iter(expected))
    np.testing.assert_array_equal(prediction.spectra[key]["chord_0"]["intensity"], expected[key]["chord_0"]["intensity"])
    zone = prediction.zones[0]
    assert np.trapezoid(zone.electron_pdf_eV_1, zone.electron_energy_eV) == pytest.approx(1.0)
    assert zone.effective_electron_temperature_eV == pytest.approx(2.0 * zone.mean_electron_energy_eV / 3.0)
    assert zone.density_origins["e"] == "plasma_state.ne_shells_m3"
    assert zone.populations_m3["X_excited"] > 0.0
    if audit:
        assert prediction.forward_result is not None
        assert prediction.forward_result.spectra is prediction.spectra
        assert prediction.forward_result.zone_populations == [zone.populations_m3]
    else:
        assert prediction.forward_result is None
    zone.electron_energy_eV[:] = -1.0
    assert model.predict_state().zones[0].electron_energy_eV[0] >= 0.0


def test_tabulated_eedf_preserves_each_native_grid_and_probability() -> None:
    case = load_yaml(ROOT / "examples/benchmarks/ar_six_kernel_candidate/case_truth.yaml")
    case["geometry"]["n_shells"] = 2
    case["plasma_state"]["ne_shells_m3"] *= 2
    case["eedf"] = {"kind": "eedf_tabulated", "zones": [
        {"energy_eV": [4.999, 5.0, 5.001, 15.0, 16.0, 20.0, 21.0],
         "fE": [0.0, 100.0, 0.0, 0.0, 0.002, 0.002, 0.0]},
        {"energy_eV": [21.001, 21.002], "fE": [1.0, 1.0]},
    ]}
    case["energy_grid"] = {"min_eV": 0.0, "max_eV": 50.0, "n_points": 800}
    model = OESCRModel(case)
    result = model.predict_state(audit=True).forward_result
    assert result is not None
    zone_0, zone_1 = (zone.eedf for zone in result.zone_diagnostics)
    assert zone_0.normalization == pytest.approx(1.0)
    assert zone_0.mean_energy_eV == pytest.approx((0.1 * 5.0 + 0.01 * 18.0) / 0.11)
    assert zone_1.energy_range_eV == (21.001, 21.002)
    assert zone_1.normalization == pytest.approx(1.0)
    assert zone_1.mean_energy_eV == pytest.approx(21.0015)

    override = model.compiled.cfg
    override["energy_grid"] = {"min_eV": 0.0, "max_eV": 10.0, "n_points": 801}
    changed_grid = model.predict_state(override, audit=True).forward_result
    assert changed_grid is not None
    expected = result.spectra["vis_650_850"]["chord_0"]["intensity"]
    assert np.max(expected) > 0.0
    np.testing.assert_allclose(
        changed_grid.spectra["vis_650_850"]["chord_0"]["intensity"], expected,
        rtol=1e-12, atol=1e-14 * np.max(expected),
    )

    override = model.compiled.cfg
    override["eedf"]["zones"][1]["energy_eV"] = [22.001, 22.002]
    changed = model.predict_state(override, audit=True)
    assert changed.forward_result is not None
    assert changed.forward_result.zone_diagnostics[1].eedf.mean_energy_eV == pytest.approx(22.0015)

    override = model.compiled.cfg
    override["eedf"]["zones"][1]["fE"] = [0.0, 0.0]
    with pytest.raises(ValueError, match="normalization requires a finite, positive area"):
        OESCRModel(override)
    with pytest.raises(ValueError, match="normalization requires a finite, positive area"):
        model.predict_spectra(override)


def test_threshold_rate_resolves_peak_narrower_than_energy_grid() -> None:
    case = load_yaml(ROOT / "examples/benchmarks/physical_band_analytic/case.yaml")
    case["eedf"] = {"kind": "eedf_tabulated", "zones": [{"energy_eV": [40.0, 100.0], "fE": [1.0, 1.0]}]}
    band = case["bands"][0]
    del band["coefficient_m3_s"]
    threshold, width, sigma = 55.0, 0.001, 1.0e-20
    band["threshold_model"] = {"threshold_eV": threshold, "epeak_eV": threshold + width, "sigma_peak_m2": sigma}
    case["energy_grid"] = {"min_eV": 0.0, "max_eV": 50.0, "n_points": 8}
    spectrum = OESCRModel(case).predict_spectra()["analytic_radiance"]["chord_0"]["intensity"]

    # Independent scaled-coordinate integral for the uniform PDF on [40, 100] eV.
    integral, _ = quad(lambda y: y * np.exp(1.0 - y) * np.sqrt(threshold + width * y), 0.0, 100.0)
    del band["threshold_model"]
    band["coefficient_m3_s"] = sigma * width * np.sqrt(2.0 * constants.e / constants.m_e) * integral / 60.0
    reference = OESCRModel(case).predict_spectra()["analytic_radiance"]["chord_0"]["intensity"]
    assert np.sum(reference) > 0.0
    assert np.sum(spectrum) == pytest.approx(np.sum(reference), rel=1e-9, abs=0.0)


def test_compilation_resolves_cross_section_before_predicting() -> None:
    case = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "combined_case.yaml")
    reaction = case["reactions"][0]
    del reaction["coefficient_m3_s"]
    reaction["cross_section_file"] = "missing_compilation_input.csv"
    with pytest.raises(FileNotFoundError, match="missing_compilation_input.csv"):
        OESCRModel(case)


def test_tabulated_band_preserves_absolute_flux_across_wavelength_grids(tmp_path: Path) -> None:
    case = load_yaml(ROOT / "examples/benchmarks/physical_band_analytic/case.yaml")
    lower, upper = 500.017, 500.217
    profile = tmp_path / "flat_band.csv"
    profile.write_text(f"wavelength_nm,relative_intensity\n{lower},1\n{upper},1\n", encoding="utf-8")
    case["bands"][0].update(profile_kind="tabulated", profile_file=str(profile))
    case["instruments"][0].update(bin_nm=1.0, lsf={"kind": "gaussian", "fwhm_nm": 1.0})
    source_m3 = 1.0 / (constants.k * 300.0)
    photon_rate = 3.0e16 * source_m3 * 2.0e-14 * 0.6 * 0.5
    photon_energy = constants.h * constants.c * 1.0e9 * np.log(upper / lower) / (upper - lower)
    radiance = 0.2 * photon_rate * photon_energy / (4.0 * np.pi)
    for factor in (1.0, 1.1, 2.0):
        case["numerics"] = {"wavelength_refinement_factor": factor}
        observed = OESCRModel(case).predict_spectra()["analytic_radiance"]["chord_0"]["intensity"]
        assert np.sum(observed) == pytest.approx(radiance, rel=1.0e-6)


def test_voigt_source_support_spans_multiple_instruments_without_filling_gaps() -> None:
    case = load_yaml(ROOT / "examples/benchmarks/physical_band_analytic/case.yaml")
    case["bands"][0].update(center_nm=500.0, fwhm_nm=0.1)
    base = case["instruments"][0]
    voigt = {"kind": "voigt", "fwhm_g_nm": 0.2, "fwhm_l_nm": 1.0}
    case["instruments"] = [
        {**base, "id": "near", "wavelength_min_nm": 510.0, "wavelength_max_nm": 512.0, "lsf": voigt},
        {**base, "id": "far_voigt", "wavelength_min_nm": 5000.0, "wavelength_max_nm": 5001.0, "lsf": voigt},
        {**base, "id": "far_gaussian", "wavelength_min_nm": 5000.0, "wavelength_max_nm": 5001.0},
    ]
    model = OESCRModel(case)
    assert model.compiled.fine_wavelength_nm.size < 10_000
    spectra = model.predict_spectra()
    assert np.all(spectra["near"]["chord_0"]["intensity"] > 0.0)
    assert np.all(spectra["far_voigt"]["chord_0"]["intensity"] > 0.0)
    np.testing.assert_array_equal(spectra["far_gaussian"]["chord_0"]["intensity"], 0.0)


def test_prepared_case_isolated_from_model_input_and_result() -> None:
    case = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "combined_case.yaml")
    case["reactions"].append({"id": "other_loss", "kind": "first_order", "source_state": "X_excited",
                              "coefficient_s-1": 1.0e7})
    model = OESCRModel(case)
    original = deepcopy(model.cfg)
    first = model.predict_state(original, audit=True).forward_result
    assert first is not None
    expected = first.zone_atomic_emissivity.copy()
    first.fine_wavelength_nm[:] = -1.0
    first.state_registry.states.clear()
    model.cfg["transitions"][0]["A_s-1"] *= 2.0

    replay = model.predict_state(original, audit=True).forward_result
    assert replay is not None
    np.testing.assert_array_equal(replay.zone_atomic_emissivity, expected)
    assert np.all(replay.fine_wavelength_nm > 0.0)
    assert replay.state_registry.states
    assert replay.atomic_line_details[0][0]["A_s-1"] == replay.atomic_line_details[0][0]["Aeff_s-1"]
    changed = model.predict_state(audit=True).forward_result
    assert changed is not None
    assert not np.array_equal(changed.zone_atomic_emissivity, expected)


@pytest.mark.parametrize(("fault", "message"), [
    ("throughput", "throughput.*finite"),
    ("shift", "wavelength_shift_nm must be finite"),
    ("grid", "positive, strictly increasing centers"),
    ("eedf", "EEDF te_eV must be finite"),
    ("lower", "lower state 'unknown' is unknown"),
    ("transition_id", "Duplicate transitions id: transition_0"),
])
def test_invalid_forward_input_stops_during_compilation(fault: str, message: str) -> None:
    case = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "combined_case.yaml")
    instrument = case["instruments"][0]
    if fault == "throughput":
        instrument["throughput"] = np.nan
    elif fault == "shift":
        instrument["nuisance"] = {"wavelength_shift_nm": np.nan}
    elif fault == "grid":
        instrument["wavelength_grid_nm"] = [-2.0, -1.0]
        for key in ("wavelength_min_nm", "wavelength_max_nm", "bin_nm"):
            instrument.pop(key)
    elif fault == "eedf":
        case["eedf"]["zones"][0]["te_eV"] = np.nan
    elif fault == "lower":
        case["transitions"][0]["lower"] = "unknown"
    else:
        transition = case["transitions"][0]
        transition.pop("id")
        case["transitions"].append({**transition, "id": "transition_0"})
    with pytest.raises(ValueError, match=message):
        OESCRModel(case)
