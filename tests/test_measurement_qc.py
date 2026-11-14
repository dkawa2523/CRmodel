from __future__ import annotations

import numpy as np
import pytest

from oescr.inverse.measurements import (
    load_canonical_measurements,
    load_measurement_csv,
    spectrum_residual_blocks,
)
from oescr.io.normalize import normalize_measurement_bindings


def _write_csv(path, contents: str) -> None:
    path.write_text(contents, encoding="utf-8")


def test_two_column_csv_is_explicitly_all_valid(tmp_path) -> None:
    path = tmp_path / "spectrum.csv"
    _write_csv(path, "wavelength_nm,intensity\n500,1\n501,2\n")

    measurement = load_measurement_csv(path, measurement_id="observation", prediction_key="chord_0")

    assert measurement.output_basis == "unspecified"
    assert measurement.output_unit == "arb"
    assert measurement.pixel_status is not None
    assert measurement.pixel_status.tolist() == ["valid", "valid"]
    residual = spectrum_residual_blocks([(measurement, np.array([2.0, 4.0]))])[0]
    assert np.array_equal(residual, [2.0, 4.0])


def test_observation_binding_preserves_replicate_and_units(tmp_path) -> None:
    path = tmp_path / "observation.csv"
    _write_csv(path, "wavelength_nm,intensity,sigma\n500,1,0.1\n501,2,0.1\n")
    item = {
        "instrument_id": "uvvis",
        "id": "c001-v0-r0",
        "prediction_key": "chord_0",
        "replicate_id": "rep-0",
        "file": path.name,
        "output_basis": "relative_instrument_signal",
        "output_unit": "arb",
    }
    inverse = {"__base_dir__": str(tmp_path), "measurements": [item]}

    loaded = load_canonical_measurements(inverse, {})["uvvis"][0]

    assert loaded.replicate_id == "rep-0"
    assert loaded.output_basis == "relative_instrument_signal"
    assert loaded.output_unit == "arb"


def test_measurement_entry_rejects_multiple_source_forms(tmp_path) -> None:
    measurement = {
        "instrument_id": "uvvis",
        "file": "observation.csv",
        "files": ["observation.csv"],
    }
    inverse = {"measurements": [measurement], "parameters": []}

    with pytest.raises(ValueError, match="exactly one of file, files, or files_glob"):
        normalize_measurement_bindings({"__base_dir__": str(tmp_path), **inverse})


@pytest.mark.parametrize("field", ["condition_id", "state_group_id"])
def test_one_inverse_rejects_multiple_conditions_or_state_groups(tmp_path, field: str) -> None:
    common = {
        "instrument_id": "uvvis",
        "condition_id": "condition-a",
        "state_group_id": "state-a",
        "view_id": "view-a",
        "replicate_id": "rep-a",
        "stage": "model_ready",
        "output_basis": "relative_instrument_signal",
        "output_unit": "arb",
        "calibration_artifact": {"id": "response-v1", "sha256": "12" * 32},
    }
    first = {**common, "id": "a", "prediction_key": "chord_0", "file": "a.csv"}
    second = {
        **common,
        "id": "b",
        "prediction_key": "chord_1",
        "file": "b.csv",
        "view_id": "view-b",
        "replicate_id": "rep-b",
        field: f"{field}-b",
    }

    with pytest.raises(ValueError, match=f"only one {field}"):
        normalize_measurement_bindings(
            {"__base_dir__": str(tmp_path), "measurements": [first, second]}
        )


def test_plural_metadata_requires_singular_view_and_replicate_records(tmp_path) -> None:
    with pytest.raises(ValueError, match="scalar view_id or replicate_id"):
        normalize_measurement_bindings(
            {
                "__base_dir__": str(tmp_path),
                "measurements": [
                    {
                        "instrument_id": "uvvis",
                        "files": ["a.csv", "b.csv"],
                        "condition_id": "condition-a",
                        "view_id": "view-a",
                    }
                ],
            }
        )


def test_plural_measurements_may_share_condition_and_calibration_metadata(tmp_path) -> None:
    normalized = normalize_measurement_bindings(
        {
            "__base_dir__": str(tmp_path),
            "measurements": [
                {
                    "instrument_id": "uvvis",
                    "files": ["a.csv", "b.csv"],
                    "prediction_key": "chord_0",
                    "condition_id": "condition-a",
                    "state_group_id": "state-a",
                    "output_basis": "relative_instrument_signal",
                    "output_unit": "arb",
                }
            ],
        }
    )

    assert len(normalized) == 2
    assert {item["condition_id"] for item in normalized} == {"condition-a"}
    assert {item["state_group_id"] for item in normalized} == {"state-a"}
    assert [item["prediction_key"] for item in normalized] == ["chord_0", "chord_0"]


def test_missing_provenance_does_not_create_a_false_second_state(tmp_path) -> None:
    normalized = normalize_measurement_bindings(
        {
            "__base_dir__": str(tmp_path),
            "measurements": [
                {
                    "instrument_id": "uvvis",
                    "file": "a.csv",
                    "condition_id": "condition-a",
                },
                {"instrument_id": "uvvis", "file": "b.csv"},
            ],
        }
    )

    assert normalized[0]["condition_id"] == "condition-a"
    assert normalized[1]["condition_id"] == "condition-a"


def test_qc_status_excludes_nonvalid_pixels_from_residual(tmp_path) -> None:
    path = tmp_path / "qc.csv"
    _write_csv(
        path,
        "wavelength_nm,intensity,sigma,pixel_status\n"
        "500,1,1,valid\n"
        "501,999,,saturated\n"
        "502,,,missing\n"
        "503,999,,spike\n"
        "504,5,1,valid\n",
    )
    measurement = load_measurement_csv(path, measurement_id="qc", prediction_key="chord_0")
    predicted = np.array([2.0, -10.0, -20.0, -30.0, 7.0])

    residual = spectrum_residual_blocks([(measurement, predicted)])[0]
    assert np.array_equal(residual, [1.0, 2.0])


@pytest.mark.parametrize(
    "metadata", [
        "spectral_axis_unit: angstrom", "wavelength_medium: vacuum", "spectral_sampling: point",
        "wavelength_medium: vacuum\n# wavelength_medium: air",
    ],
)
def test_incompatible_detector_axis_metadata_is_rejected(tmp_path, metadata: str) -> None:
    path = tmp_path / "metadata.csv"
    _write_csv(path, f"# {metadata}\nwavelength_nm,intensity\n500,1\n501,2\n")
    with pytest.raises(ValueError, match=metadata.partition(":")[0]):
        load_measurement_csv(path)


def test_covariance_is_refactored_on_final_valid_subset(tmp_path) -> None:
    path = tmp_path / "covariance.csv"
    covariance_path = tmp_path / "covariance_matrix.csv"
    _write_csv(
        path,
        "wavelength_nm,intensity,pixel_status\n"
        "500,1,valid\n"
        "501,99,saturated\n"
        "502,3,valid\n",
    )
    covariance = np.array([[4.0, 0.2, 1.0], [0.2, 16.0, 0.3], [1.0, 0.3, 9.0]])
    np.savetxt(covariance_path, covariance, delimiter=",")
    measurement = load_measurement_csv(path, covariance_path)
    predicted = np.array([3.0, -100.0, 6.0])

    residual = spectrum_residual_blocks([(measurement, predicted)])[0]
    expected = np.linalg.solve(
        np.linalg.cholesky(covariance[np.ix_([True, False, True], [True, False, True])]),
        np.array([2.0, 3.0]),
    )

    assert measurement.covariance is not None
    assert measurement.covariance.shape == (3, 3)
    assert np.allclose(residual, expected)

    fit_window_mask = np.array([True, False, False])
    first = spectrum_residual_blocks([(measurement, predicted)], analysis_masks=[fit_window_mask])[0]
    measurement.covariance *= 4.0
    second = spectrum_residual_blocks([(measurement, predicted)], analysis_masks=[fit_window_mask])[0]
    np.testing.assert_allclose(second, first / 2.0)
    np.savetxt(covariance_path, np.array([[1.0, 0.9, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]) * 1.0e-18, delimiter=",")
    with pytest.raises(ValueError, match="must be symmetric"):
        load_measurement_csv(path, covariance_path)


def test_analysis_mask_is_intersected_with_qc(tmp_path) -> None:
    path = tmp_path / "mask.csv"
    _write_csv(path, "wavelength_nm,intensity,sigma,pixel_status\n500,1,1,valid\n501,2,1,user_excluded\n502,3,1,valid\n")
    measurement = load_measurement_csv(path, measurement_id="m", prediction_key="chord_0")

    residual = spectrum_residual_blocks(
        [(measurement, np.array([2.0, 4.0, 8.0]))],
        analysis_masks=[np.array([True, True, False])],
    )[0]
    assert np.array_equal(residual, [1.0])
