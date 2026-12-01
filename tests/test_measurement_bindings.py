from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from oescr.analysis.benchmark_results import _score_spectra
from oescr.inverse.measurements import Measurement, load_canonical_measurements, load_measurement_csv
from oescr.inverse.objectives import _compile_objective_plan, residual_vector
from oescr.io.normalize import normalize_measurement_bindings


class _BoundPredictionModel:
    def __init__(self, spectra):
        self._spectra = spectra
        self._instrument = {
            "id": "uvvis",
            "wavelength_grid_nm": [500.0, 501.0, 502.0],
            "throughput": 1.0,
            "lsf": {"kind": "gaussian", "fwhm_nm": 0.1},
            "baseline": {"kind": "constant", "offset": 0.0},
            "nuisance": {"gain": 1.0},
        }

    def evaluate(
        self,
        inverse: dict[str, Any],
        measurements: list[Measurement],
        windows: list[dict[str, Any]] | None = None,
    ) -> tuple[np.ndarray, dict[str, Any]]:
        plan = _compile_objective_plan([self._instrument], {"uvvis": measurements}, windows or [], inverse)
        return residual_vector(
            {"uvvis": self._spectra}, plan, include_gain_prior=True, collect_spectral_fits=True,
        )


def _measurement(measurement_id: str, prediction_key: str, intensity) -> Measurement:
    wavelength = np.asarray([500.0, 501.0, 502.0])
    return Measurement(
        wavelength_nm=wavelength,
        intensity=np.asarray(intensity, dtype=float),
        sigma=np.ones(3),
        id=measurement_id,
        prediction_key=prediction_key,
    )


def test_explicit_bindings_keep_identity_and_resolve_paths_once(tmp_path) -> None:
    inverse = {
        "__base_dir__": str(tmp_path),
        "measurements": [
            {
                "instrument_id": "uvvis", "id": "repeat-a", "prediction_key": "chord_0",
                "file": "repeat_a.csv", "covariance_file": "repeat_a_cov.csv",
            },
            {
                "instrument_id": "uvvis", "id": "repeat-b", "prediction_key": "chord_0",
                "file": "repeat_b.csv",
            },
        ],
    }
    normalized = normalize_measurement_bindings(inverse)
    assert [(item["id"], item["prediction_key"]) for item in normalized] == [
        ("repeat-a", "chord_0"), ("repeat-b", "chord_0"),
    ]
    assert normalized[0]["file"] == str((tmp_path / "repeat_a.csv").resolve())
    assert normalized[0]["covariance_file"] == str((tmp_path / "repeat_a_cov.csv").resolve())
    assert normalize_measurement_bindings({**inverse, "measurements": normalized}) == normalized


@pytest.mark.parametrize("field", ["id", "prediction_key", "file"])
def test_binding_requires_explicit_identity_and_source(tmp_path, field: str) -> None:
    item = {"instrument_id": "uvvis", "id": "observation", "prediction_key": "chord_0", "file": "a.csv"}
    item.pop(field)
    with pytest.raises(ValueError, match=f"requires a non-empty '{field}'"):
        normalize_measurement_bindings({"__base_dir__": str(tmp_path), "measurements": [item]})


def test_explicit_bindings_allow_repeated_observations_of_one_prediction(tmp_path) -> None:
    items = []
    for name, scale in (("repeat-a", 1.0), ("repeat-b", 1.1)):
        path = tmp_path / f"{name}.csv"
        path.write_text(
            f"wavelength_nm,intensity,sigma\n500.0,{scale},0.1\n501.0,{2 * scale},0.1\n502.0,{3 * scale},0.1\n",
            encoding="utf-8",
        )
        items.append({"instrument_id": "uvvis", "id": name, "prediction_key": "chord_0", "file": str(path)})
    loaded = load_canonical_measurements({"measurements": items}, {})["uvvis"]
    assert [measurement.id for measurement in loaded] == ["repeat-a", "repeat-b"]
    assert [measurement.prediction_key for measurement in loaded] == ["chord_0", "chord_0"]


def test_objective_is_invariant_to_measurement_order() -> None:
    wavelength = np.asarray([500.0, 501.0, 502.0])
    spectra = {
        "view_left": {"wavelength_nm": wavelength, "intensity": np.asarray([1.0, 2.0, 4.0])},
        "view_right": {"wavelength_nm": wavelength, "intensity": np.asarray([4.0, 2.0, 1.0])},
    }
    model = _BoundPredictionModel(spectra)
    left = _measurement("measurement-b", "view_left", [1.1, 1.9, 4.2])
    right = _measurement("measurement-a", "view_right", [3.8, 2.2, 0.9])
    inverse = {
        "fit": {
            "objective": {
                "auto_gain_fit": False,
                "auto_offset_fit": False,
            }
        }
    }

    residual_a, aux_a = model.evaluate(inverse, [left, right])
    residual_b, aux_b = model.evaluate(inverse, [right, left])

    assert np.array_equal(residual_a, residual_b)
    assert aux_a["gain_offset"] == aux_b["gain_offset"]
    assert set(aux_a["gain_offset"]) == {("uvvis", "measurement-a"), ("uvvis", "measurement-b")}


def test_objective_accepts_multiple_observations_bound_to_same_prediction() -> None:
    wavelength = np.asarray([500.0, 501.0, 502.0])
    model = _BoundPredictionModel({"chord_0": {"wavelength_nm": wavelength, "intensity": np.asarray([1.0, 2.0, 3.0])}})
    first = _measurement("repeat-a", "chord_0", [1.0, 2.0, 3.0])
    second = _measurement("repeat-b", "chord_0", [1.1, 1.9, 3.2])
    inverse = {
        "fit": {
            "objective": {
                "auto_gain_fit": False,
                "auto_offset_fit": False,
            }
        }
    }

    residual, _ = model.evaluate(inverse, [first, second])

    assert residual.shape == (6,)


def test_benchmark_analysis_uses_measurement_binding_not_list_position() -> None:
    wavelength = np.asarray([500.0, 501.0, 502.0])
    spectra = {
        "view_left": {"wavelength_nm": wavelength, "intensity": np.asarray([1.0, 2.0, 4.0])},
        "view_right": {"wavelength_nm": wavelength, "intensity": np.asarray([4.0, 2.0, 1.0])},
    }
    model = _BoundPredictionModel(spectra)
    left = _measurement("measurement-z", "view_left", [1.0, 2.0, 4.0])
    right = _measurement("measurement-a", "view_right", [4.0, 2.0, 1.0])
    inverse = {
        "fit": {
            "objective": {
                "auto_gain_fit": False,
                "auto_offset_fit": False,
                "window_baseline_mode": "none",
            }
        }
    }
    windows = [{"name": "whole", "kind": "atomic_line", "center_nm": 501.0, "half_width_nm": 1.1}]
    residual, details = model.evaluate(inverse, [left, right], windows)
    analysis = _score_spectra(
        "test", details["spectral_fits"], windows,
        cost=0.5 * float(np.dot(residual, residual)), corrections={}, origin="saved",
    )

    rows = {row["observation_id"]: row for row in analysis["chord_metrics"]}
    assert rows["measurement-z"]["prediction_key"] == "view_left"
    assert rows["measurement-a"]["prediction_key"] == "view_right"
    spectra_by_id = {fit.observation_id: fit for fit in analysis["spectral_fits"]}
    assert np.allclose(spectra_by_id["measurement-z"].predicted, [1.0, 2.0, 4.0])
    assert np.allclose(spectra_by_id["measurement-a"].predicted, [4.0, 2.0, 1.0])
    window_areas = {row["observation_id"]: row["measurement_area"] for row in analysis["window_metrics"]}
    assert window_areas == pytest.approx({"measurement-z": 7.0, "measurement-a": 7.0})


@pytest.mark.parametrize(
    ("contents", "message"),
    [
        ("", "empty or has no CSV header"),
        ("wavelength_nm,intensity\n", "contains no data rows"),
        ("wavelength_nm,intensity\n500.0,1.0\n500.0,2.0\n", "duplicate wavelength"),
        ("wavelength_nm,intensity\n501.0,1.0\n500.0,2.0\n", "strictly increasing"),
        ("wavelength_nm,intensity\n500.0,nan\n", "must be finite"),
        ("wavelength_nm,intensity\ninf,1.0\n", "must be finite"),
    ],
)
def test_measurement_csv_rejects_invalid_sample_grids(tmp_path, contents: str, message: str) -> None:
    path = tmp_path / "invalid.csv"
    path.write_text(contents, encoding="utf-8")

    with pytest.raises(ValueError, match=message):
        load_measurement_csv(path)
