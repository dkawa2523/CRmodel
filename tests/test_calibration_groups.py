from __future__ import annotations

import numpy as np
import pytest
from scipy.optimize import least_squares

from oescr.instrument.calibration import CalibrationTransform
from oescr.instrument.spec import InstrumentSpec
from oescr.inverse.measurements import Measurement, load_canonical_measurements, spectrum_residual_blocks
from oescr.inverse.objectives import _compile_objective_plan, residual_vector
from oescr.io.normalize import normalize_measurement_bindings


def _absolute_instrument() -> dict:
    return {
        "id": "uvvis",
        "wavelength_grid_nm": [500.0, 501.0],
        "throughput": 1.0,
        "lsf": {"kind": "gaussian", "fwhm_nm": 0.1},
        "baseline": {"kind": "constant", "offset": 0.0},
        "nuisance": {"gain": 1.0},
        "calibration": {
            "kind": "spectral_radiance",
            "absolute": True,
            "input_basis": "spectral_radiance",
            "output_unit": "W_m-2_sr-1_nm-1",
            "reference": "expected calibration",
            "relative_standard_uncertainty": 0.1,
        },
    }


def _write_absolute_measurement(path, first: float, second: float) -> None:
    path.write_text(
        "# output_basis: spectral_radiance_W_m-2_sr-1_nm-1\n"
        "# output_unit: W_m-2_sr-1_nm-1\n"
        "# calibration_reference: expected calibration\n"
        "wavelength_nm,intensity,sigma\n"
        f"500.0,{first},0.1\n"
        f"501.0,{second},0.1\n",
        encoding="utf-8",
    )


def test_group_whitening_matches_explicit_dense_covariance() -> None:
    first_covariance = np.asarray([[4.0, 1.0], [1.0, 3.0]])
    first = Measurement(
        wavelength_nm=np.asarray([500.0, 501.0]),
        intensity=np.asarray([10.0, 20.0]),
        covariance=first_covariance,
        calibration_relative_standard_uncertainty=0.1,
        calibration_group_id="shared",
        id="first",
    )
    second_sigma = np.asarray([0.5, 0.8, 0.6])
    second = Measurement(
        wavelength_nm=np.asarray([500.0, 501.0, 502.0]),
        intensity=np.asarray([5.0, 12.0, 8.0]),
        sigma=second_sigma,
        calibration_relative_standard_uncertainty=0.1,
        calibration_group_id="shared",
        id="second",
    )
    first_prediction = np.asarray([12.0, 19.0])
    second_prediction = np.asarray([4.0, 14.0, 8.5])

    blocks = spectrum_residual_blocks([(first, first_prediction), (second, second_prediction)])
    actual_quadratic = float(np.dot(np.concatenate(blocks), np.concatenate(blocks)))

    second_covariance = np.diag(second_sigma**2)
    base_covariance = np.block(
        [
            [first_covariance, np.zeros((2, 3))],
            [np.zeros((3, 2)), second_covariance],
        ]
    )
    delta = np.concatenate([first_prediction - first.intensity, second_prediction - second.intensity])
    calibration_direction = 0.1 * np.concatenate([first_prediction, second_prediction])
    full_covariance = base_covariance + np.outer(calibration_direction, calibration_direction)
    expected_quadratic = float(delta @ np.linalg.solve(full_covariance, delta))

    assert actual_quadratic == pytest.approx(expected_quadratic)


def test_shared_calibration_group_does_not_shrink_like_independent_repeats() -> None:
    def measurement(measurement_id: str, group_id: str) -> Measurement:
        return Measurement(
            wavelength_nm=np.asarray([500.0]),
            intensity=np.asarray([10.0]),
            sigma=np.asarray([0.01]),
            calibration_relative_standard_uncertainty=0.1,
            calibration_group_id=group_id,
            id=measurement_id,
        )

    prediction = np.asarray([11.0])
    first = measurement("first", "shared")
    repeated = measurement("repeat", "shared")
    independent = measurement("independent", "separate")

    single = np.concatenate(spectrum_residual_blocks([(first, prediction)]))
    shared = np.concatenate(spectrum_residual_blocks([(first, prediction), (repeated, prediction)]))
    separate = np.concatenate(spectrum_residual_blocks([(first, prediction), (independent, prediction)]))

    assert np.dot(single, single) == pytest.approx(10_000.0 / 12_101.0)
    assert np.dot(shared, shared) == pytest.approx(20_000.0 / 24_201.0)
    assert np.dot(separate, separate) == pytest.approx(2.0 * 10_000.0 / 12_101.0)


def test_common_calibration_scale_does_not_weight_noisy_repeats_by_their_measured_amplitude() -> None:
    measurements = [
        Measurement(
            wavelength_nm=np.asarray([500.0]),
            intensity=np.asarray([value]),
            sigma=np.asarray([20.0]),
            calibration_relative_standard_uncertainty=0.2,
            calibration_group_id="shared",
        )
        for value in (80.0, 120.0)
    ]

    def residual(prediction: np.ndarray) -> np.ndarray:
        return np.concatenate(spectrum_residual_blocks([(measurement, prediction) for measurement in measurements]))

    assert least_squares(residual, [90.0], gtol=1.0e-13).x[0] == pytest.approx(100.0)


def test_explicit_group_is_shared_across_instruments_in_objective() -> None:
    class MultiInstrumentModel:
        def __init__(self) -> None:
            self.instruments = []
            self.spectra = {}
            for instrument_id in ("left", "right"):
                instrument = _absolute_instrument()
                instrument["id"] = instrument_id
                instrument["baseline"] = {"kind": "constant", "offset": 100.0}
                self.instruments.append(instrument)
                fine_wavelength = np.linspace(498.0, 503.0, 501)
                self.spectra[instrument_id] = {"chord_0": InstrumentSpec(instrument).observe(
                    fine_wavelength, np.full_like(fine_wavelength, 11.0)
                )}

    def measurement(measurement_id: str) -> Measurement:
        return Measurement(
            wavelength_nm=np.asarray([500.0]),
            intensity=np.asarray([110.0]),
            sigma=np.asarray([0.01]),
            calibration_relative_standard_uncertainty=0.1,
            calibration_group_id="common-standard",
            id=measurement_id,
            prediction_key="chord_0",
        )

    inverse = {
        "fit": {
            "objective": {
                "auto_gain_fit": False,
                "auto_offset_fit": False,
            }
        }
    }
    model = MultiInstrumentModel()
    observations = {"left": [measurement("left")], "right": [measurement("right")]}
    plan = _compile_objective_plan(model.instruments, observations, [], inverse)
    residual, _ = residual_vector(model.spectra, plan, include_gain_prior=True, collect_spectral_fits=False)

    assert np.dot(residual, residual) == pytest.approx(20_000.0 / 24_201.0)


def test_absolute_loader_uses_default_or_explicit_calibration_group(tmp_path) -> None:
    _write_absolute_measurement(tmp_path / "first.csv", 10.0, 20.0)
    _write_absolute_measurement(tmp_path / "second.csv", 11.0, 21.0)
    base_inverse = {
        "__base_dir__": str(tmp_path),
        "inference_mode": "calibrated_absolute",
        "measurements": [
            {
                "instrument_id": "uvvis",
                "file": "first.csv", "id": "first", "prediction_key": "chord_0",
            },
            {"instrument_id": "uvvis", "file": "second.csv", "id": "second", "prediction_key": "chord_0"},
        ],
    }

    calibrations = {"uvvis": CalibrationTransform.from_instrument_config(_absolute_instrument())}
    default_loaded = load_canonical_measurements(
        {**base_inverse, "measurements": normalize_measurement_bindings(base_inverse)}, calibrations,
    )["uvvis"]
    assert {measurement.calibration_group_id for measurement in default_loaded} == {"uvvis:expected calibration"}

    explicit_inverse = {
        **base_inverse,
        "measurements": [{**item, "calibration_group_id": "session-a"} for item in base_inverse["measurements"]],
    }
    explicit_loaded = load_canonical_measurements(
        {**explicit_inverse, "measurements": normalize_measurement_bindings(explicit_inverse)}, calibrations,
    )["uvvis"]
    assert {measurement.calibration_group_id for measurement in explicit_loaded} == {"session-a"}
