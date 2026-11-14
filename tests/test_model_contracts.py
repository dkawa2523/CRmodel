from __future__ import annotations

from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as const

import oescr.forward.emissivity as emissivity_module
import oescr.physics.bands as bands_module
from oescr.cli import main
from oescr.data.atomic_db import StateRegistry
from oescr.data.cross_section_db import CrossSectionLibrary
from oescr.forward.model import OESCRModel
from oescr.instrument.calibration import CalibrationTransform
from oescr.instrument.spec import InstrumentSpec
from oescr.inverse.measurements import (
    load_canonical_measurements,
    whiten_feature_residuals,
)
from oescr.inverse.optimize import InverseSolver
from oescr.io.normalize import normalize_case_config, normalize_measurement_bindings
from oescr.io.species_packs import SpeciesPackError
from oescr.io.validators import (
    ConfigSemanticError,
)
from oescr.io.yaml_loader import load_yaml, save_yaml
from oescr.physics.cr_processes import (
    assemble_reaction_process,
    build_state_balances,
    compile_reaction_processes,
    sum_process_contributions,
)
from oescr.physics.rates import RateCalculator, resolve_reaction_rate_spec
from oescr.physics.trapping import escape_factor
from oescr.physics.wall import effective_wall_loss_rate_s, thermal_speed_m_s

ROOT = Path(__file__).resolve().parents[1]


def _example_case():
    return normalize_case_config(load_yaml(ROOT / "examples" / "case_init_cf4_o2_ar.yaml"))


def test_solved_state_cannot_also_be_an_external_density() -> None:
    cfg = _example_case()
    model = OESCRModel(cfg)
    cfg["plasma_state"]["radicals"]["Ar_2p6"] = [1.0e17] * cfg["geometry"]["n_shells"]
    with pytest.raises(ConfigSemanticError, match=r"Ar_2p6.*solved state.*plasma_state.radicals"):
        OESCRModel(cfg)
    with pytest.raises(ValueError, match=r"Ar_2p6.*solved state.*plasma_state.radicals"):
        model.runtime_spectrum_model().predict_spectra(cfg)


@pytest.mark.parametrize("profile_kind", ["gaussian", "tabulated"])
def test_band_power_does_not_depend_on_another_instruments_coverage(
    tmp_path: Path, profile_kind: str,
) -> None:
    cfg = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "case.yaml")
    cfg["bands"][0]["fwhm_nm"] = 40.0
    if profile_kind == "tabulated":
        path = tmp_path / "contour.csv"
        path.write_text(
            "wavelength_nm,relative_intensity\n460,0\n480,1\n500,2\n520,1\n540,0\n",
            encoding="utf-8",
        )
        cfg["bands"][0]["profile_kind"] = "tabulated"
        cfg["bands"][0]["profile_file"] = str(path)
    original = OESCRModel(cfg).predict_spectra()["analytic_radiance"]["chord_0"]["intensity"]
    wide = deepcopy(cfg["instruments"][0])
    wide.update(id="wide", wavelength_min_nm=400.0, wavelength_max_nm=600.0)
    cfg["instruments"].append(wide)
    extended = OESCRModel(cfg).predict_spectra()["analytic_radiance"]["chord_0"]["intensity"]
    np.testing.assert_allclose(extended, original, rtol=1.0e-8, atol=1.0e-9)


def test_nested_band_rate_file_uses_the_same_case_relative_path(tmp_path: Path) -> None:
    cfg = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "case.yaml")
    curve = tmp_path / "curve.csv"
    curve.write_text("energy_eV,sigma_m2\n0,0\n1,1e-20\n20,1e-20\n", encoding="utf-8")
    cfg["__base_dir__"] = str(tmp_path)
    band = cfg["bands"][0]
    band.pop("coefficient_m3_s")
    band["cross_section_file"] = "curve.csv"
    expected = OESCRModel(cfg).predict().spectra["analytic_radiance"]["chord_0"]["intensity"]
    band["rate_model"] = {"kind": "cross_section_file", "cross_section_file": band.pop("cross_section_file")}
    actual = OESCRModel(cfg).predict().spectra["analytic_radiance"]["chord_0"]["intensity"]
    np.testing.assert_array_equal(actual, expected)


def test_atomic_line_profiles_are_compiled_once(monkeypatch: pytest.MonkeyPatch) -> None:
    model = OESCRModel(_example_case())

    def unexpected_profile_rebuild(*_args, **_kwargs):
        raise AssertionError("runtime prediction must reuse compiled atomic line bases")

    monkeypatch.setattr(emissivity_module, "gaussian_line_profile", unexpected_profile_rebuild)

    spectra = model.predict_spectra()

    assert spectra


def test_molecular_band_profiles_are_compiled_once(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    case_path = ROOT / "examples" / "use_cases" / "two_band" / "case_absolute_init.yaml"
    case_cfg = load_yaml(case_path)
    profile_path = tmp_path / "profile.csv"
    profile_path.write_text(
        "wavelength_nm,relative_intensity\n499.99,0.0\n500.0,1.0\n500.01,0.0\n",
        encoding="utf-8",
    )
    case_cfg["bands"][0]["profile_kind"] = "tabulated"
    case_cfg["bands"][0]["profile_file"] = str(profile_path)
    profile_loads = 0
    original_loader = bands_module.load_profile_csv

    def counting_profile_loader(path):
        nonlocal profile_loads
        profile_loads += 1
        return original_loader(path)

    monkeypatch.setattr(bands_module, "load_profile_csv", counting_profile_loader)
    model = OESCRModel(case_cfg)
    assert profile_loads == 1
    assert np.max(np.diff(model.compiled.fine_wavelength_nm)) <= (0.01 / 6.0) * 1.000001

    def unexpected_profile_rebuild(*_args, **_kwargs):
        raise AssertionError("runtime prediction must reuse compiled molecular-band profiles")

    monkeypatch.setattr(bands_module, "band_profile", unexpected_profile_rebuild)

    spectra = model.predict_spectra()
    model.predict_spectra()

    assert spectra
    assert profile_loads == 1
    assert set(model.compiled.band_profiles) == {"target_band", "actinometer_band"}


def test_cross_section_load_records_provenance(tmp_path: Path) -> None:
    path = tmp_path / "valid.csv"
    path.write_text(
        "# source: unit-test\nenergy_eV,sigma_m2\n0.0,0.0\n1.0,1.0e-20\n",
        encoding="utf-8",
    )

    cross_section = CrossSectionLibrary().load(path)

    assert cross_section.metadata["source"] == "unit-test"
    assert len(cross_section.sha256) == 64
    assert cross_section.energy_range_eV == (0.0, 1.0)


@pytest.mark.parametrize(
    "rows, message",
    [
        ("0.0,0.0\n0.0,1.0e-20\n", "strictly increasing"),
        ("0.0,0.0\n1.0,-1.0e-20\n", "negative sigma"),
        ("0.0,0.0\n", "at least two"),
    ],
)
def test_cross_section_load_rejects_invalid_tables(tmp_path: Path, rows: str, message: str) -> None:
    path = tmp_path / "invalid.csv"
    path.write_text(f"energy_eV,sigma_m2\n{rows}", encoding="utf-8")

    with pytest.raises(ValueError, match=message):
        CrossSectionLibrary().load(path)


def test_reaction_requires_exactly_one_rate_source() -> None:
    reaction = {
        "id": "bad",
        "cross_section_file": "one.csv",
        "coefficient_m3_s": 1.0e-15,
    }

    with pytest.raises(ValueError, match="exactly one rate source"):
        resolve_reaction_rate_spec(reaction)


@pytest.mark.parametrize(
    "reaction, external, expected_frequency, expected_unit",
    [
        (
            {
                "id": "electron",
                "kind": "electron_excitation",
                "source_state": "X",
                "target_state": "U",
                "coefficient_m3_s": 2.0,
            },
            {"X": 5.0, "e": 3.0},
            6.0,
            "m^3 s^-1",
        ),
        (
            {
                "id": "first",
                "kind": "first_order",
                "source_state": "X",
                "target_state": "U",
                "coefficient_s-1": 2.0,
            },
            {"X": 5.0},
            2.0,
            "s^-1",
        ),
        (
            {
                "id": "second",
                "kind": "two_body",
                "source_state": "X",
                "target_state": "U",
                "colliders": ["M"],
                "coefficient_m3_s": 2.0,
            },
            {"X": 5.0, "M": 3.0},
            6.0,
            "m^3 s^-1",
        ),
        (
            {
                "id": "third",
                "kind": "three_body",
                "source_state": "X",
                "target_state": "U",
                "colliders": ["M", "M"],
                "coefficient_m6_s": 2.0,
            },
            {"X": 5.0, "M": 3.0},
            18.0,
            "m^6 s^-1",
        ),
    ],
)
def test_compiled_reaction_families_have_explicit_units_and_analytic_rhs(
    reaction: dict,
    external: dict,
    expected_frequency: float,
    expected_unit: str,
) -> None:
    registry = StateRegistry({"states": [{"id": "U", "energy_eV": 1.0, "solve": True}]})
    rate_calculator = RateCalculator(np.asarray([0.0, 1.0]), CrossSectionLibrary())
    process = compile_reaction_processes({"reactions": [reaction]})[0]
    contribution = assemble_reaction_process(
        process,
        registry,
        rate_calculator,
        external,
        np.asarray([1.0, 1.0]),
    )

    assert contribution.coefficient_unit == expected_unit
    assert contribution.effective_frequency_s_1 == expected_frequency
    assert np.allclose(contribution.matrix, 0.0)
    assert np.allclose(contribution.rhs, [expected_frequency * external["X"]])


def test_reaction_contributions_reproduce_matrix_rhs_and_state_budgets() -> None:
    registry = StateRegistry(
        {
            "states": [
                {"id": "A", "energy_eV": 1.0, "solve": True},
                {"id": "B", "energy_eV": 2.0, "solve": True},
            ]
        }
    )
    reaction = {
        "id": "transfer",
        "kind": "two_body",
        "source_state": "A",
        "target_state": "B",
        "colliders": ["M"],
        "coefficient_m3_s": 2.0,
    }
    process = compile_reaction_processes({"reactions": [reaction]})[0]
    contribution = assemble_reaction_process(
        process,
        registry,
        RateCalculator(np.asarray([0.0, 1.0]), CrossSectionLibrary()),
        {"M": 3.0},
        np.asarray([1.0, 1.0]),
    )

    matrix, rhs = sum_process_contributions([contribution], 2)
    balances = build_state_balances([contribution], np.asarray([4.0, 1.0]), registry)

    assert np.allclose(matrix, [[6.0, 0.0], [-6.0, 0.0]])
    assert np.allclose(rhs, [0.0, 0.0])
    assert balances["A"].total_loss_m3_s == 24.0
    assert balances["B"].total_source_m3_s == 24.0


def test_reaction_family_rejects_wrong_coefficient_dimension() -> None:
    reaction = {
        "id": "bad_second_order",
        "kind": "two_body",
        "source_state": "A",
        "colliders": ["M"],
        "coefficient_m6_s": 1.0,
    }

    with pytest.raises(ValueError, match="requires only 'coefficient_m3_s'"):
        compile_reaction_processes({"reactions": [reaction]})


def test_case_rejects_duplicate_state_ids() -> None:
    cfg = _example_case()
    cfg["states"].append(deepcopy(cfg["states"][0]))

    with pytest.raises(ValueError, match="Duplicate state id"):
        OESCRModel(cfg)


def test_case_rejects_gas_fractions_that_do_not_sum_to_one() -> None:
    cfg = _example_case()
    cfg["gas_mixture"]["fractions"]["Ar"] = 0.2

    with pytest.raises(ConfigSemanticError, match="must sum to 1.0"):
        OESCRModel(cfg)


def test_case_rejects_duplicate_external_density_origins_with_both_names() -> None:
    cfg = _example_case()
    cfg["plasma_state"]["radicals"]["Ar"] = [1.0e15] * int(cfg["geometry"]["n_shells"])

    with pytest.raises(
        ConfigSemanticError,
        match=r"Ar.*gas_mixture\.fractions.*plasma_state\.radicals",
    ):
        OESCRModel(cfg)


def test_case_rejects_residual_density_when_mode_is_off() -> None:
    cfg = _example_case()
    cfg["residuals"] = {"mode": "off", "species_density_m3": {"N2": 1.0e12}}

    with pytest.raises(ConfigSemanticError, match="must be empty when residuals.mode='off'"):
        OESCRModel(cfg)


def test_case_rejects_nonlinear_solved_state_collider() -> None:
    cfg = _example_case()
    cfg["reactions"].append(
        {
            "id": "nonlinear_quenching",
            "kind": "two_body",
            "source_state": "Ar_2p6",
            "colliders": ["Ar_2p1"],
            "coefficient_m3_s": 1.0e-16,
        }
    )

    with pytest.raises(ConfigSemanticError, match="would make the current CR system nonlinear"):
        OESCRModel(cfg)


def test_effective_bands_require_explicit_empirical_mode() -> None:
    cfg = _example_case()
    cfg["emission_mode"] = "physical"

    with pytest.raises(ConfigSemanticError, match="emission_mode='empirical'"):
        OESCRModel(cfg)

    cfg["emission_mode"] = "empirical"
    relative = OESCRModel(cfg).predict_spectra()
    assert relative["uvvis_lowres"]["chord_0"]["output_basis"] == "relative_instrument_signal"
    assert relative["uvvis_lowres"]["chord_0"]["output_unit"] == "arb"

    physical_case = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "case.yaml")
    cfg["instruments"] = physical_case["instruments"]
    with pytest.raises(ValueError, match="calibration.input_basis='spectral_radiance'.*incompatible"):
        OESCRModel(cfg)
    cfg["instruments"][0]["calibration"]["absolute"] = False
    with pytest.raises(ValueError, match="calibration.input_basis='spectral_radiance'.*incompatible"):
        OESCRModel(cfg)


def test_relative_shape_reports_electron_density_gain_confounding() -> None:
    example = ROOT / "examples" / "use_cases" / "two_band"
    case = load_yaml(example / "case_absolute_init.yaml")
    inverse = load_yaml(example / "inverse_absolute.yaml")
    inverse["inference_mode"] = "relative_shape"
    solver = InverseSolver(case, inverse)

    assert any("can confound electron-density scale" in warning for warning in solver.assessment.warnings)


@pytest.mark.parametrize(
    "enabled_flag",
    ["auto_gain_fit", "auto_offset_fit"],
)
def test_calibrated_absolute_rejects_explicitly_enabled_inverse_correction(
    enabled_flag: str,
) -> None:
    example = ROOT / "examples" / "use_cases" / "two_band"
    case_cfg = normalize_case_config(load_yaml(example / "case_absolute_init.yaml"))
    inverse_cfg = load_yaml(example / "inverse_absolute.yaml")
    inverse_cfg["fit"].setdefault("objective", {})[enabled_flag] = True

    with pytest.raises(ValueError, match="cannot fit automatic gain or offset"):
        InverseSolver(case_cfg, inverse_cfg)


def test_absolute_inverse_semantics_reject_explicit_gain_parameter() -> None:
    example = ROOT / "examples" / "use_cases" / "two_band"
    case_cfg = normalize_case_config(load_yaml(example / "case_absolute_init.yaml"))
    inverse_cfg = load_yaml(example / "inverse_absolute.yaml")
    inverse_cfg["parameters"].append(
        {
            "name": "instrument_gain",
            "path": "instruments[0].nuisance.gain",
            "bounds": [0.5, 2.0],
        }
    )
    with pytest.raises(ConfigSemanticError, match="cannot fit an instrument scale"):
        InverseSolver(case_cfg, inverse_cfg)


def test_feature_covariance_whitens_named_ratio_residuals(tmp_path: Path) -> None:
    measurement_path = tmp_path / "measurement.csv"
    measurement_path.write_text(
        "wavelength_nm,intensity\n500.0,2.0\n501.0,3.0\n",
        encoding="utf-8",
    )
    covariance = np.asarray([[0.04, 0.01], [0.01, 0.09]])
    inverse = {
        "__base_dir__": str(tmp_path),
        "measurements": [
            {
                "instrument_id": "uvvis",
                "file": "measurement.csv",
                "feature_covariance": {
                    "names": ["ratio:X_to_Y", "ratio:Z_to_Y"],
                    "matrix": covariance.tolist(),
                },
            }
        ],
    }

    inverse["measurements"] = normalize_measurement_bindings(inverse)
    measurement = load_canonical_measurements(inverse, {})["uvvis"][0]
    residual = whiten_feature_residuals(
        measurement,
        {"ratio:X_to_Y": 0.2, "ratio:Z_to_Y": -0.3},
    )
    expected = np.linalg.solve(np.linalg.cholesky(covariance), [0.2, -0.3])

    assert np.allclose(residual, expected)


def test_measurement_noise_requirements_for_fit_and_uncertainty(tmp_path: Path) -> None:
    root = ROOT / "examples" / "use_cases" / "two_band"
    case = load_yaml(root / "case_absolute_init.yaml")
    inverse = load_yaml(root / "inverse_absolute.yaml")
    measurement = tmp_path / "measurement.csv"
    rows = (root / "measurement.csv").read_text(encoding="utf-8").splitlines()
    measurement.write_text(
        "\n".join(row if row.startswith("#") else ",".join(row.split(",")[:2]) for row in rows) + "\n",
        encoding="utf-8",
    )
    inverse["measurements"][0]["file"] = str(measurement)

    with pytest.raises(ValueError, match="calibration uncertainty but no pointwise sigma"):
        InverseSolver(case, inverse)

    case["instruments"][0]["calibration"]["relative_standard_uncertainty"] = 0.0
    absolute = InverseSolver(case, inverse).fit(audit=True)
    assert absolute.success
    assert absolute.parameters["electron_density_m3"] == pytest.approx(3.0e16)
    assert absolute.uncertainty is not None
    assert absolute.uncertainty["status"] == "not_evaluated"
    assert "std_opt_space" not in absolute.uncertainty

    case["instruments"][0]["calibration"]["relative_standard_uncertainty"] = 0.01

    ratio = load_yaml(root / "inverse_ratio.yaml")
    ratio["measurements"][0]["file"] = str(measurement)
    fit = InverseSolver(case, ratio).fit()
    assert fit.success
    assert fit.calibration_uncertainty is None


def test_absolute_measurement_metadata_must_match_instrument(tmp_path: Path) -> None:
    measurement_path = tmp_path / "measurement.csv"
    measurement_path.write_text(
        "# output_basis: spectral_power_W_nm-1\n"
        "# output_unit: W_nm-1\n"
        "# calibration_reference: wrong calibration\n"
        "wavelength_nm,intensity\n500.0,2.0\n501.0,3.0\n",
        encoding="utf-8",
    )
    instrument = {
        "id": "uvvis",
        "calibration": {
            "kind": "spectral_radiance",
            "absolute": True,
            "input_basis": "spectral_radiance",
            "output_unit": "W_m-2_sr-1_nm-1",
            "reference": "expected calibration",
        },
    }
    inverse = {
        "__base_dir__": str(tmp_path),
        "inference_mode": "calibrated_absolute",
        "measurements": [{"instrument_id": "uvvis", "file": "measurement.csv"}],
    }

    inverse["measurements"] = normalize_measurement_bindings(inverse)
    calibrations = {"uvvis": CalibrationTransform.from_instrument_config(instrument)}
    with pytest.raises(ValueError, match="metadata does not match"):
        load_canonical_measurements(inverse, calibrations)


@pytest.mark.parametrize("field", ["collection_area_m2", "integration_time_s", "relative_standard_uncertainty"])
@pytest.mark.parametrize("value", [np.nan, np.inf])
def test_nonfinite_supplied_calibration_is_rejected_during_model_preparation(field: str, value: float) -> None:
    cfg = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "case.yaml")
    calibration = cfg["instruments"][0]["calibration"]
    calibration.update(
        kind="photoelectron_spectrum",
        output_unit="photoelectron_nm-1",
        collection_area_m2=2.0e-6,
        collection_solid_angle_sr=3.0e-4,
        integration_time_s=0.02,
        quantum_efficiency=0.25,
    )
    calibration[field] = value

    with pytest.raises(ValueError, match=field):
        OESCRModel(cfg)


def test_instrument_calibration_applies_etendue_and_photon_conversion() -> None:
    common = {
        "id": "calibrated",
        "wavelength_grid_nm": [500.0, 501.0],
        "throughput": 1.0,
        "lsf": {"kind": "gaussian", "fwhm_nm": 0.001},
        "baseline": {"kind": "constant", "offset": 0.0},
        "calibration": {
            "kind": "photoelectron_spectrum",
            "absolute": True,
            "input_basis": "spectral_radiance",
            "output_unit": "photoelectron_nm-1",
            "reference": "unit-test calibration",
            "collection_area_m2": 2.0e-6,
            "collection_solid_angle_sr": 3.0e-4,
            "viewing_factor": 0.5,
            "integration_time_s": 0.02,
            "quantum_efficiency": 0.25,
        },
    }
    instrument = InstrumentSpec(common)
    fine_wavelength = np.linspace(499.0, 502.0, 3001)
    observed = instrument.observe(fine_wavelength, np.ones_like(fine_wavelength))

    photon_energy = const.h * const.c / (500.5e-9)
    expected = 2.0e-6 * 3.0e-4 * 0.5 * 0.02 * 0.25 / photon_energy
    assert np.allclose(observed["intensity"], expected, rtol=2.0e-3)
    assert observed["output_unit"] == "photoelectron_nm-1"

    # Readout wavelength error and LSF broadening must preserve photon count;
    # photon energy is set by the incident line at 500 nm, not its shifted peak.
    common["wavelength_grid_nm"] = np.arange(480.0, 520.25, 0.25).tolist()
    common["nuisance"] = {"wavelength_shift_nm": 7.0}
    common["lsf"] = {"kind": "gaussian", "fwhm_nm": 3.0}
    shifted_instrument = InstrumentSpec(common)
    incident_wavelength = np.linspace(470.0, 530.0, 12001)
    unit_power_line = emissivity_module.gaussian_line_profile(incident_wavelength, 500.0, 0.05)
    shifted = shifted_instrument.observe(incident_wavelength, unit_power_line)
    expected_photons = 2.0e-6 * 3.0e-4 * 0.5 * 0.02 * 0.25 / (const.h * const.c / 500.0e-9)
    assert np.sum(shifted["intensity"]) * 0.25 == pytest.approx(expected_photons, rel=2.0e-6)


def test_physical_band_analytic_benchmark() -> None:
    benchmark_dir = ROOT / "examples" / "benchmarks" / "physical_band_analytic"
    benchmark = load_yaml(benchmark_dir / "benchmark.yaml")
    result = OESCRModel.from_yaml(benchmark_dir / benchmark["case"]).predict()
    expected = benchmark["expected"]
    tolerance = float(expected["relative_tolerance"])

    integrated_emissivity = np.trapezoid(result.zone_band_emissivity[0], result.fine_wavelength_nm)
    observed = result.spectra["analytic_radiance"]["chord_0"]
    integrated_radiance = np.trapezoid(observed["intensity"], observed["wavelength_nm"])

    assert result.emission_basis == "spectral_radiant_power_W_m-3_sr-1_nm-1"
    band, = result.zone_diagnostics[0].bands
    assert band["output_basis"] == result.emission_basis
    assert observed["output_unit"] == "W_m-2_sr-1_nm-1"
    assert np.isclose(
        integrated_emissivity,
        float(expected["integrated_emissivity_W_m3_sr"]),
        rtol=tolerance,
    )
    assert np.isclose(
        integrated_radiance,
        float(expected["central_chord_integrated_radiance_W_m2_sr"]),
        rtol=tolerance,
    )


def test_atomic_line_and_physical_band_conserve_combined_radiant_power() -> None:
    benchmark_dir = ROOT / "examples" / "benchmarks" / "physical_band_analytic"
    benchmark = load_yaml(benchmark_dir / "combined_benchmark.yaml")
    result = OESCRModel.from_yaml(benchmark_dir / benchmark["case"]).predict()
    expected = benchmark["expected"]
    tolerance = float(expected["relative_tolerance"])

    atomic = np.trapezoid(result.zone_atomic_emissivity[0], result.fine_wavelength_nm)
    band = np.trapezoid(result.zone_band_emissivity[0], result.fine_wavelength_nm)
    total = np.trapezoid(result.zone_emissivity[0], result.fine_wavelength_nm)
    observed = result.spectra["combined_radiance"]["chord_0"]
    radiance = np.trapezoid(observed["intensity"], observed["wavelength_nm"])

    assert np.isclose(atomic, float(expected["atomic_line_emissivity_W_m3_sr"]), rtol=tolerance)
    assert np.isclose(band, float(expected["band_emissivity_W_m3_sr"]), rtol=tolerance)
    assert np.isclose(total, atomic + band, rtol=1.0e-12)
    assert np.isclose(total, float(expected["combined_emissivity_W_m3_sr"]), rtol=tolerance)
    assert np.isclose(
        radiance,
        float(expected["central_chord_combined_radiance_W_m2_sr"]),
        rtol=tolerance,
    )
    state_balance = result.zone_diagnostics[0].state_balances["X_excited"]
    assert any(key.startswith("reaction:") for key in state_balance.sources_m3_s)
    assert any(key.startswith("radiative:") for key in state_balance.losses_m3_s)
    assert np.isclose(state_balance.net_m3_s, 0.0, atol=1.0e-6 * state_balance.total_source_m3_s)


@pytest.mark.parametrize("audit", [False, True])
def test_singular_cr_system_fails_in_both_prediction_paths(audit: bool) -> None:
    benchmark_dir = ROOT / "examples" / "benchmarks" / "physical_band_analytic"
    cfg = load_yaml(benchmark_dir / "case.yaml")
    cfg["states"] = [{"id": "unbalanced", "energy_eV": 1.0, "solve": True}]
    cfg["reactions"] = [{
        "id": "unbalanced_pump", "kind": "electron_excitation",
        "source_state": "X", "target_state": "unbalanced", "coefficient_m3_s": 1.0e-15,
    }]
    model = OESCRModel(cfg)
    with pytest.raises(ValueError, match="no unique steady-state solution"):
        model.predict() if audit else model.predict_spectra()


def test_forward_audit_preserves_spectrum_and_traces_emission(tmp_path: Path) -> None:
    benchmark_dir = ROOT / "examples" / "benchmarks" / "physical_band_analytic"
    cfg = load_yaml(benchmark_dir / "combined_case.yaml")
    cfg["energy_grid"]["max_eV"] = 2.0
    cfg["energy_grid"]["n_points"] = 8
    case_path = tmp_path / "case.yaml"
    save_yaml(cfg, case_path)
    ordinary, audited = tmp_path / "ordinary", tmp_path / "audited"

    assert main(["forward", str(case_path), "--out", str(ordinary)]) == 0
    assert main(["forward", str(case_path), "--out", str(audited), "--audit"]) == 0

    plain = load_yaml(ordinary / "forward_result.yaml")
    manifest = load_yaml(audited / "forward_result.yaml")
    assert "diagnostics" not in plain
    ordinary_spectrum = ordinary / plain["spectra"][0]["file"]
    audited_spectrum = audited / manifest["spectra"][0]["file"]
    assert ordinary_spectrum.read_bytes() == audited_spectrum.read_bytes()

    diagnostics = load_yaml(audited / manifest["diagnostics"])
    assert diagnostics["chord_zone_weights"]["chord_0"] == pytest.approx([0.2])
    zone, = diagnostics["zones"]
    assert zone["eedf"]["energy_range_eV"] == [0.0, 2.0]
    assert 0.0 < zone["eedf"]["upper_decile_probability"] < 1.0
    assert zone["cr"]["matrix_rank"] == 1

    line, = zone["atomic_lines"]
    assert line["wavelength_nm"] == 600.0
    assert line["upper_population_m3"] == zone["solved_populations_m3"][line["upper_state"]]
    assert line["integrated_emissivity_W_m3_sr"] > 0.0
    processes = {process["balance_key"]: process for process in zone["processes"]}
    balance = zone["state_balances"][line["upper_state"]]
    source, = balance["sources_m3_s"]
    loss, = balance["losses_m3_s"]
    assert processes[source]["source_state"] == "X"
    assert processes[loss]["id"] == line["transition_id"]

    band, = zone["bands"]
    assert band["output_basis"] == diagnostics["emission_component_bases"][band["id"]]
    assert zone["external_densities_m3"][band["source_density_key"]] > 0.0


def test_cr_condition_estimate_failure_preserves_spectrum(monkeypatch: pytest.MonkeyPatch) -> None:
    benchmark_dir = ROOT / "examples" / "benchmarks" / "physical_band_analytic"
    model = OESCRModel.from_yaml(benchmark_dir / "combined_case.yaml")

    def fail_svd(*args, **kwargs):
        raise np.linalg.LinAlgError("SVD did not converge")

    monkeypatch.setattr(np.linalg, "svd", fail_svd)
    ordinary, audited = model.predict_spectra(), model.predict()

    cr = audited.zone_diagnostics[0].cr
    assert cr.condition_number is None
    assert cr.matrix_rank is None
    np.testing.assert_array_equal(
        audited.spectra["combined_radiance"]["chord_0"]["intensity"],
        ordinary["combined_radiance"]["chord_0"]["intensity"],
    )


def test_slab_escape_factor_resolves_thin_and_thick_limits() -> None:
    assert escape_factor(0.0) == 1.0
    assert escape_factor(1.0e-9) == pytest.approx(1.0 - 0.5e-9, rel=1.0e-13)
    assert escape_factor(1.0e8) == pytest.approx(1.0e-8, rel=1.0e-13)


def test_unimplemented_trapping_geometry_is_rejected() -> None:
    case = ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "combined_case.yaml"
    cfg = load_yaml(case)
    cfg["transitions"][0]["trapping"] = {"kind": "escape_factor", "shape": "cylinder", "tau0": 1.0}

    with pytest.raises(ValueError, match="not one of"):
        OESCRModel(cfg)


def test_species_pack_adds_namespaced_state_and_provenance(tmp_path: Path) -> None:
    pack_path = tmp_path / "test_species.yaml"
    pack_path.write_text(
        "\n".join(
            [
                "kind: oescr_species_pack",
                "namespace: ignored_by_entry_override",
                "metadata:",
                "  source: unit-test",
                "states:",
                "  - id: X_excited",
                "    species: X",
                "    energy_eV: 1.0",
                "    solve: false",
            ]
        ),
        encoding="utf-8",
    )
    cfg = load_yaml(ROOT / "examples" / "case_init_cf4_o2_ar.yaml")
    cfg.setdefault("species_packs", []).append(
        {"yaml_file": str(pack_path), "namespace": "test"}
    )

    result = OESCRModel(cfg).predict()

    assert "test:X_excited" in result.state_registry.states
    added_pack = next(
        pack for pack in result.provenance["species_packs"] if pack["namespace"] == "test"
    )
    assert added_pack["metadata"]["source"] == "unit-test"


def test_multigas_example_composes_namespaced_packs_and_rebases_data_paths() -> None:
    model = OESCRModel.from_yaml(ROOT / "examples" / "case_truth_cf4_o2_ar.yaml")

    result = model.predict()
    oxygen_pack = next(
        pack for pack in result.provenance["species_packs"] if pack["namespace"] == "oxygen"
    )
    excitation = next(
        reaction
        for reaction in model.cfg["reactions"]
        if reaction["id"] == "oxygen:exc_O_to_3p5P"
    )

    assert "oxygen:O_3p5P" in result.state_registry.states
    assert "O_3p5P" not in result.state_registry.states
    assert excitation["source_state"] == "O"
    assert excitation["target_state"] == "oxygen:O_3p5P"
    assert Path(excitation["cross_section_file"]).is_file()
    assert oxygen_pack["metadata"]["evidence"].startswith("Illustrative")
    assert len(result.provenance["species_packs"]) == 2


def test_species_pack_rejects_duplicate_ids() -> None:
    cfg = load_yaml(ROOT / "examples" / "case_init_cf4_o2_ar.yaml")
    cfg.setdefault("species_packs", []).append(
        {
            "kind": "oescr_species_pack",
            "states": [{"id": "Ar_2p1", "species": "Ar", "energy_eV": 13.48, "solve": True}],
        }
    )

    with pytest.raises(SpeciesPackError, match="Duplicate states id"):
        OESCRModel(cfg)


def test_wall_loss_requires_mass_and_applies_explicit_flux_factor() -> None:
    with pytest.raises(ValueError, match="requires state mass_amu"):
        thermal_speed_m_s(None, 300.0)

    common = {
        "geometry_cfg": {"chamber_radius_m": 0.1, "chamber_height_m": 0.1},
        "gas_temperature_K": 300.0,
        "state_id": "Ar_meta",
        "species": "Ar",
        "mass_amu": 39.948,
    }
    full = effective_wall_loss_rate_s(
        wall_cfg={"model": "gamma_thermal", "gamma_default": 0.1, "thermal_flux_factor": 1.0},
        **common,
    )
    quarter = effective_wall_loss_rate_s(
        wall_cfg={"model": "gamma_thermal", "gamma_default": 0.1, "thermal_flux_factor": 0.25},
        **common,
    )

    assert np.isclose(quarter, 0.25 * full)


def test_wall_loss_requires_dimensions_only_when_active() -> None:
    wall_cfg = {"model": "gamma_thermal", "gamma_default": 0.1}
    args = (300.0, "Ar_meta", "Ar", 39.948)
    with pytest.raises(ValueError, match="characteristic_length_m.*chamber_radius_m.*chamber_height_m"):
        effective_wall_loss_rate_s(wall_cfg, {"chamber_radius_m": 0.1}, *args)
    expected = effective_wall_loss_rate_s(wall_cfg, {"chamber_radius_m": 0.1, "chamber_height_m": 0.1}, *args)
    assert effective_wall_loss_rate_s({**wall_cfg, "characteristic_length_m": 0.025}, {}, *args) == pytest.approx(expected)
    assert effective_wall_loss_rate_s({**wall_cfg, "gamma_default": 0.0}, {}, *args) == 0.0


def test_namespaced_species_retains_implicit_physical_species_and_wall_rate() -> None:
    case = load_yaml(ROOT / "examples" / "benchmarks" / "physical_band_analytic" / "combined_case.yaml")
    case["states"][0].pop("species")
    case["states"][0]["mass_amu"] = 39.948
    case["wall"] = {"model": "gamma_thermal", "characteristic_length_m": 0.025, "gamma": {"X": 0.1}}
    reference = OESCRModel(case).predict()
    case["species_packs"] = [{
        "namespace": "pack",
        **{key: case.pop(key) for key in ("states", "reactions", "transitions")},
    }]
    namespaced = OESCRModel(case).predict()
    assert namespaced.state_registry.state("pack:X_excited").species == "X"
    np.testing.assert_array_equal(namespaced.zone_atomic_emissivity, reference.zone_atomic_emissivity)
