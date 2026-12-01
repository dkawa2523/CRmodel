from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest

from oescr.data.cross_section_db import CrossSectionLibrary
from oescr.data.emission_kernels import compile_emission_kernel_inventory
from oescr.inverse.measurements import Measurement
from oescr.inverse.objectives import (
    _compile_objective_plan,
    _read_windows,
    _window_kernel_bindings,
    residual_vector,
    select_windows_for_instrument,
)
from oescr.inverse.optimize import InverseSolver
from oescr.inverse.window_policy import (
    fit_pixel_mask,
    fit_windows,
    resolve_window_policy,
    windows_for_analysis_role,
)
from oescr.io.schema import validate_document
from oescr.io.yaml_loader import load_yaml, save_yaml


def test_case_comparison_rejects_a_changed_linked_transition(tmp_path: Path) -> None:
    root = Path(__file__).resolve().parents[1]
    case = load_yaml(root / "examples/benchmarks/ar_six_kernel_candidate/case_truth.yaml")
    wavelengths = np.arange(666.0, 670.0, 0.2)
    measurement = tmp_path / "measurement.csv"
    values = np.linspace(1.0, 2.0, len(wavelengths))
    np.savetxt(
        measurement, np.column_stack((wavelengths, values)),
        delimiter=",", header="wavelength_nm,intensity", comments="",
    )
    inverse = {
        "measurements": [{
            "instrument_id": "vis_650_850", "id": "observed", "prediction_key": "chord_0",
            "file": str(measurement),
        }],
        "parameters": [{"name": "Te", "path": "eedf.zones[0].te_eV", "bounds": [2.0, 6.0]}],
        "window_selection": {
            "mode": "window_union",
            "registry": str(root / "examples/benchmarks/ar_six_kernel_candidate/windows.yaml"),
            "names": ["Ar_2p1_667"],
        },
    }
    solver = InverseSolver(case, inverse)
    candidate = solver.case_cfg
    transition = next(line for line in candidate["transitions"] if line["id"] == "Ar_2p1_667")
    transition["A_s-1"] *= 0.9
    solver.evaluate_case(candidate)
    transition["wavelength_nm"] += 0.1
    solver.evaluate_case(candidate)
    transition["lower"] = "another_terminal"
    with pytest.raises(ValueError, match="changes the prepared emission binding.*Ar_2p1_667"):
        solver.evaluate_case(candidate)
    index = candidate["transitions"].index(transition)
    inverse["parameters"] = [
        {"name": "line_wavelength", "path": f"transitions[{index}].wavelength_nm", "bounds": [665.0, 668.0]},
    ]
    with pytest.raises(ValueError, match="bounds for transition 'Ar_2p1_667' must stay within window"):
        InverseSolver(case, inverse)


class _PolicyModel:
    def __init__(self) -> None:
        wavelength = np.asarray([499.5, 500.0, 500.5, 501.0, 501.5])
        self.spectra = {
            "uvvis": {
                "chord_0": {
                    "wavelength_nm": wavelength,
                    "intensity": np.ones_like(wavelength),
                }
            }
        }
        self.instrument = {
            "id": "uvvis",
            "wavelength_grid_nm": wavelength.tolist(),
            "throughput": 1.0,
            "lsf": {"kind": "gaussian", "fwhm_nm": 0.1},
            "baseline": {"kind": "constant", "offset": 0.0},
            "nuisance": {"gain": 1.0},
        }

def _measurement_with_score_value(score_value: float) -> Measurement:
    return Measurement(
        wavelength_nm=np.asarray([499.5, 500.0, 500.5, 501.0, 501.5]),
        intensity=np.asarray([9.0, 2.0, 9.0, score_value, 9.0]),
        sigma=np.ones(5),
        id="measurement",
        prediction_key="chord_0",
    )


def _spectrum_only_inverse(*, auto_gain: bool, window_union: bool = False) -> dict[str, Any]:
    return {
        "window_selection": {"mode": "window_union" if window_union else "full_spectrum"},
        "fit": {
            "objective": {
                "auto_gain_fit": auto_gain,
                "auto_offset_fit": False,
            }
        }
    }


def _evaluate(
    model: _PolicyModel,
    inverse: dict[str, Any],
    measurements: dict[str, list[Measurement]],
    windows: list[dict[str, Any]],
    *,
    collect_spectral_fits: bool = True,
) -> tuple[np.ndarray, dict[str, Any]]:
    plan = _compile_objective_plan([model.instrument], measurements, windows, inverse)
    return residual_vector(
        model.spectra, plan, include_gain_prior=True, collect_spectral_fits=collect_spectral_fits,
    )


def _window(name: str, center_nm: float, **policy: str) -> dict[str, object]:
    return {
        "name": name,
        "center_nm": center_nm,
        "half_width_nm": 0.2,
        **policy,
    }


def test_window_bin_limit_uses_the_actual_detector_grid() -> None:
    instrument = {
        "id": "uvvis",
        "wavelength_grid_nm": (500.0 + np.arange(-4, 5) * 0.05).tolist(),
        "lsf": {"kind": "gaussian", "fwhm_nm": 0.1},
    }
    window = {
        "name": "line",
        "center_nm": 500.0,
        "half_width_nm": 0.1,
        "max_bin_nm": 0.05,
    }
    assert select_windows_for_instrument(instrument, [window]) == [window]
    assert select_windows_for_instrument(instrument, [{**window, "max_bin_nm": 0.04}]) == []


def test_windows_at_detector_edges_are_covered_and_select_by_center() -> None:
    model = _PolicyModel()
    fit = {**_window("first_bin", 499.5, analysis_role="fit"), "half_width_nm": 0.25}
    score = {**_window("last_bin", 501.5, analysis_role="score"), "half_width_nm": 0.25}
    clipped = {**fit, "half_width_nm": 0.3}
    assert select_windows_for_instrument(model.instrument, [clipped]) == []

    _, aux = _evaluate(
        model,
        _spectrum_only_inverse(auto_gain=False, window_union=True),
        {"uvvis": [_measurement_with_score_value(20.0)]},
        [fit, score],
    )
    record = aux["spectral_fits"][0]
    assert record.used_for_fit.tolist() == [True, False, False, False, False]
    assert record.used_for_score.tolist() == [False, False, False, False, True]


def _case_with_kernel_window(tmp_path: Path, window: dict) -> tuple[dict, dict]:
    registry = tmp_path / "windows.yaml"
    save_yaml({"windows": [window]}, registry)
    case = {
        "states": [{"id": "upper", "energy_eV": 1.0}],
        "reactions": [{"id": "process", "target_state": "upper"}],
        "transitions": [
            {
                "id": "line",
                "upper": "upper",
                "lower": "ground",
                "wavelength_nm": 500.0,
            },
            {
                "id": "other_line",
                "upper": "upper",
                "lower": "ground",
                "wavelength_nm": 501.0,
            },
        ],
        "emission_kernels": [
            {
                "id": "kernel",
                "upper_state": "upper",
                "process_ids": ["process"],
                "transition_ids": ["line"],
                "pathway": "direct_ground",
                "evidence": {
                    "status": "illustrative",
                    "reference": "Unit-test declaration",
                    "limitations": [],
                },
            }
        ],
    }
    return case, _inverse_with_registry(registry)


def _inverse_with_registry(registry: Path) -> dict:
    return {
        "__base_dir__": str(registry.parent),
        "window_selection": {"mode": "window_union", "registry": registry.name},
    }


def _load_windows(case: dict, inverse: dict) -> list[dict]:
    windows = _read_windows(inverse)
    _window_kernel_bindings(case, windows, compile_emission_kernel_inventory(case, CrossSectionLibrary()))
    return windows


def test_window_policy_defaults_to_physical_fit_with_illustrative_evidence() -> None:
    windows = [_window("Ar_750", 750.4)]

    policy = resolve_window_policy(windows[0])

    assert policy.analysis_role == "fit"
    assert policy.model_coverage == "physical"
    assert policy.evidence_status == "illustrative"


def test_explicit_policy_masks_to_physical_fit_window_union() -> None:
    windows = [
        _window(
            "Ar_fit",
            750.4,
            analysis_role="fit",
            model_coverage="physical",
            evidence_status="literature_anchored",
        ),
        _window(
            "O_score",
            777.4,
            analysis_role="score",
            model_coverage="physical",
            evidence_status="validation_candidate",
        ),
    ]
    wavelength = np.asarray([750.1, 750.4, 750.7, 777.4, 800.0])

    mask = fit_pixel_mask(wavelength, windows)
    assert mask.tolist() == [False, True, False, False, False]
    assert [window["name"] for window in fit_windows(windows)] == ["Ar_fit"]
    assert [window["name"] for window in windows_for_analysis_role(windows, "score")] == ["O_score"]


def test_explicit_registry_with_no_instrument_windows_selects_no_pixels() -> None:
    assert not np.any(fit_pixel_mask(np.asarray([500.0, 501.0]), []))


def test_full_spectrum_default_ignores_window_role_for_fit_mask() -> None:
    windows = [_window("fit", 500.0, analysis_role="fit", model_coverage="physical")]
    inverse = _spectrum_only_inverse(auto_gain=False)
    inverse.pop("window_selection")

    residual, aux = _evaluate(
        _PolicyModel(),
        inverse,
        {"uvvis": [_measurement_with_score_value(20.0)]},
        windows,
    )

    assert residual.shape == (5,)
    assert aux["spectral_fits"][0].used_for_fit.tolist() == [True] * 5
    windows.append(_window("holdout", 501.0, analysis_role="score"))
    with pytest.raises(ValueError, match="Score windows require"):
        _evaluate(_PolicyModel(), inverse, {"uvvis": [_measurement_with_score_value(20.0)]}, windows)


def test_window_areas_use_native_pixel_widths_across_missing_bins() -> None:
    model = _PolicyModel()
    detector = np.asarray([499.5, 500.0, 500.5, 501.5, 503.0])
    model.instrument["wavelength_grid_nm"] = detector.tolist()
    model.spectra["uvvis"]["chord_0"]["wavelength_nm"] = detector
    measurement = Measurement(
        wavelength_nm=np.asarray([500.0 - 4.0e-9, 501.5]),
        intensity=np.asarray([2.0, 4.0]),
        sigma=np.ones(2),
        id="sparse",
        prediction_key="chord_0",
    )
    inverse = _spectrum_only_inverse(auto_gain=False)
    window = _window("line", 500.75, analysis_role="fit")
    window.update(half_width_nm=0.75, baseline_mode="none")
    residual, aux = _evaluate(model, inverse, {"uvvis": [measurement]}, [window], collect_spectral_fits=True)

    record = aux["spectral_fits"][0]
    assert record.used_for_fit.tolist() == [True, True]
    assert record.pixel_width_nm.tolist() == pytest.approx([0.5, 1.25])
    assert record.windows[0]["measured_area"] == pytest.approx(6.0)
    assert record.windows[0]["predicted_area"] == pytest.approx(1.75)
    assert residual.tolist() == pytest.approx([-1.0, -3.0])

    window["baseline_mode"] = "local_linear"
    with_baseline, aux = _evaluate(model, inverse, {"uvvis": [measurement]}, [window])
    assert with_baseline.tolist() == pytest.approx(residual)
    window_comparison = aux["spectral_fits"][0].windows[0]
    assert window_comparison["observed_pixel_count"] == 2
    assert "measured_peak" not in window_comparison
    assert "measured_area" not in window_comparison

    measurement.wavelength_nm = np.asarray([500.0 - 4.0e-9, 500.0 + 4.0e-9])
    with pytest.raises(ValueError, match="duplicate detector pixel"):
        _evaluate(model, inverse, {"uvvis": [measurement]}, [window])


def test_window_union_requires_a_registry() -> None:
    inverse = {
        "window_selection": {"mode": "window_union"},
        "measurements": [{"instrument_id": "uvvis"}],
        "parameters": [],
    }

    with pytest.raises(ValueError, match="'registry' is a required property"):
        validate_document(inverse, "inverse")


def test_score_pixels_do_not_affect_spectrum_residual_or_fitted_gain() -> None:
    windows = [
        _window("fit", 500.0, analysis_role="fit", model_coverage="physical"),
        _window("score", 501.0, analysis_role="score", model_coverage="physical"),
    ]
    inverse = _spectrum_only_inverse(auto_gain=True, window_union=True)

    first_residual, first_aux = _evaluate(
        _PolicyModel(),
        inverse,
        {"uvvis": [_measurement_with_score_value(20.0)]},
        windows,
    )
    second_residual, second_aux = _evaluate(
        _PolicyModel(),
        inverse,
        {"uvvis": [_measurement_with_score_value(2000.0)]},
        windows,
    )

    aux_key = ("uvvis", "measurement")
    assert first_residual.shape == (1,)
    assert np.array_equal(first_residual, second_residual)
    assert first_aux["gain_offset"][aux_key]["gain"] == pytest.approx(2.0)
    assert second_aux["gain_offset"][aux_key]["gain"] == pytest.approx(2.0)
    record = first_aux["spectral_fits"][0]
    assert record.used_for_fit.tolist() == [False, True, False, False, False]
    assert record.used_for_score.tolist() == [False, False, False, True, False]
    assert [window["fit_selection_pixel_count"] for window in record.windows] == [1, 0]


def test_optimizer_path_can_skip_explanatory_details_without_changing_residual() -> None:
    windows = [
        _window("fit", 500.0, analysis_role="fit", model_coverage="physical"),
        _window("score", 501.0, analysis_role="score", model_coverage="physical"),
    ]
    arguments = (
        _PolicyModel(),
        _spectrum_only_inverse(auto_gain=True, window_union=True),
        {"uvvis": [_measurement_with_score_value(20.0)]},
        windows,
    )

    detailed_residual, detailed = _evaluate(*arguments)
    compact_residual, compact = _evaluate(*arguments, collect_spectral_fits=False)

    assert np.array_equal(compact_residual, detailed_residual)
    assert detailed["spectral_fits"]
    assert compact == {}


def test_final_objective_can_return_aligned_spectral_fit_record() -> None:
    measurement = _measurement_with_score_value(20.0)
    _residual, aux = _evaluate(
        _PolicyModel(),
        _spectrum_only_inverse(auto_gain=True, window_union=True),
        {"uvvis": [measurement]},
        [
            _window("fit", 500.0, analysis_role="fit", model_coverage="physical"),
            _window("score", 501.0, analysis_role="score", model_coverage="physical"),
        ],
        collect_spectral_fits=True,
    )

    records = aux["spectral_fits"]
    assert len(records) == 1
    record = records[0]
    assert record.observation_id == "measurement"
    assert np.array_equal(record.wavelength_nm, measurement.wavelength_nm)
    assert record.used_for_fit.tolist() == [False, True, False, False, False]
    assert record.predicted[1] == pytest.approx(measurement.intensity[1])


def test_measurement_pixels_bind_to_the_detector_grid_without_resampling() -> None:
    measurement = Measurement(
        np.asarray([499.500000003, 500.25, 501.5]),
        np.asarray([2.0, 999.0, 3.0]),
        sigma=np.ones(3),
        id="cropped",
        prediction_key="chord_0",
        pixel_status=np.asarray(["valid", "user_excluded", "valid"]),
    )
    inverse = _spectrum_only_inverse(auto_gain=False)
    residual, auxiliary = _evaluate(
        _PolicyModel(),
        inverse,
        {"uvvis": [measurement]},
        [],
        collect_spectral_fits=True,
    )

    assert residual == pytest.approx([-1.0, -2.0])
    predicted = auxiliary["spectral_fits"][0].predicted
    assert predicted[[0, 2]] == pytest.approx([1.0, 1.0])
    assert np.isnan(predicted[1])

    measurement.pixel_status = np.asarray(["valid", "valid", "valid"])
    with pytest.raises(ValueError, match="Instrument 'uvvis', measurement 'cropped'.*wavelength_grid_nm"):
        _evaluate(_PolicyModel(), inverse, {"uvvis": [measurement]}, [])


def test_explicit_policy_rejects_globally_empty_fit_selection() -> None:
    score_only = [_window("score", 501.0, analysis_role="score", model_coverage="physical")]

    with pytest.raises(ValueError, match="selected no valid physical-fit pixels"):
        _evaluate(
            _PolicyModel(),
            _spectrum_only_inverse(auto_gain=False, window_union=True),
            {"uvvis": [_measurement_with_score_value(20.0)]},
            score_only,
        )

    measurement = _measurement_with_score_value(20.0)
    measurement.pixel_status = np.asarray(["invalid", "valid", "invalid", "invalid", "invalid"])
    inverse = _spectrum_only_inverse(auto_gain=False, window_union=True)
    window = _window("unmeasured", 501.0, analysis_role="fit", model_coverage="physical")
    with pytest.raises(ValueError, match="selected no valid physical-fit pixels"):
        _evaluate(_PolicyModel(), inverse, {"uvvis": [measurement]}, [window])


def test_nuisance_gain_minimizes_the_whitened_spectrum_objective() -> None:
    measurement = _measurement_with_score_value(100.0)
    measurement.intensity = np.asarray([1.0, 100.0, 1.0e9, 100.0, 1.0])
    measurement.sigma = np.asarray([1.0, 100.0, 1.0, 100.0, 1.0])
    measurement.pixel_status = np.asarray(["valid", "valid", "spike", "valid", "valid"])
    inverse = _spectrum_only_inverse(auto_gain=True)

    residual, auxiliary = _evaluate(_PolicyModel(), inverse, {"uvvis": [measurement]}, [])

    valid = measurement.pixel_status == "valid"
    weights = 1.0 / measurement.sigma[valid] ** 2
    expected_gain = float(np.sum(weights * measurement.intensity[valid]) / np.sum(weights))
    assert auxiliary["gain_offset"][("uvvis", "measurement")]["gain"] == pytest.approx(expected_gain)
    assert residual == pytest.approx((expected_gain - measurement.intensity[valid]) / measurement.sigma[valid])


def test_positive_gain_constraint_reoptimizes_the_offset() -> None:
    model = _PolicyModel()
    model.spectra["uvvis"]["chord_0"]["intensity"] = np.arange(1.0, 6.0)
    measurement = _measurement_with_score_value(2.0)
    measurement.intensity = np.arange(5.0, 0.0, -1.0)
    inverse = _spectrum_only_inverse(auto_gain=True)
    inverse["fit"]["objective"]["auto_offset_fit"] = True

    residual, auxiliary = _evaluate(model, inverse, {"uvvis": [measurement]}, [])

    correction = auxiliary["gain_offset"][("uvvis", "measurement")]
    assert correction["gain"] < 1.0e-6
    assert correction["offset"] == pytest.approx(3.0, abs=1.0e-6)
    assert np.dot(residual, residual) == pytest.approx(10.0, abs=1.0e-6)


def test_disabled_inverse_correction_preserves_the_instrument_prediction() -> None:
    model = _PolicyModel()
    model.instrument["nuisance"]["gain"] = 2.5
    model.instrument["baseline"]["offset"] = 0.4
    model.spectra["uvvis"]["chord_0"]["intensity"] = np.arange(5.0) + 2.5
    measurement = _measurement_with_score_value(2.0)
    measurement.intensity = model.spectra["uvvis"]["chord_0"]["intensity"].copy()

    inverse = _spectrum_only_inverse(auto_gain=False)
    inverse["fit"]["objective"].pop("auto_offset_fit")
    residual, auxiliary = _evaluate(model, inverse, {"uvvis": [measurement]}, [])

    assert residual == pytest.approx(np.zeros(5))
    assert auxiliary["gain_offset"][("uvvis", "measurement")] == {"gain": 1.0, "offset": 0.0}
    inverse["fit"]["objective"]["auto_offset_fit"] = True
    with pytest.raises(ValueError, match="requires auto_gain_fit=true: auto_offset_fit"):
        _evaluate(model, inverse, {"uvvis": [measurement]}, [])


def test_gain_prior_participates_in_nuisance_minimization() -> None:
    from scipy.optimize import minimize_scalar

    measurement = _measurement_with_score_value(2.0)
    measurement.intensity = np.full(5, 2.0)
    inverse = _spectrum_only_inverse(auto_gain=True)
    inverse["fit"]["objective"].update(gain_prior_weight=100.0, gain_prior_target=1.0, gain_prior_sigma_log10=0.1)

    residual, auxiliary = _evaluate(_PolicyModel(), inverse, {"uvvis": [measurement]}, [])
    expected = minimize_scalar(
        lambda gain: 5 * (gain - 2.0) ** 2 + 100 * (np.log10(gain) / 0.1) ** 2, bounds=(0.1, 3.0), method="bounded"
    )

    assert auxiliary["gain_offset"][("uvvis", "measurement")]["gain"] == pytest.approx(expected.x, rel=1.0e-5)
    assert np.dot(residual, residual) == pytest.approx(expected.fun)


def test_policy_rejects_unmodeled_fit_window() -> None:
    with pytest.raises(ValueError, match="unmodeled windows"):
        resolve_window_policy(_window("unsupported-fit", 500.0, model_coverage="unmodeled"))


def test_window_policy_fields_are_schema_checked() -> None:
    validate_document(
        {
            "windows": [
                _window(
                    "Ar_750",
                    750.4,
                    analysis_role="score",
                    model_coverage="physical",
                    evidence_status="validation_candidate",
                )
            ]
        },
        "windows",
    )

    with pytest.raises(ValueError):
        validate_document(
            {"windows": [_window("bad", 500.0, model_coverage="unknown")]},
            "windows",
        )


def test_window_kernel_binding_appears_in_observation_output(tmp_path: Path) -> None:
    case_cfg, inverse_cfg = _case_with_kernel_window(
        tmp_path,
        _window("line_window", 500.0, kernel_id="kernel", transition_id="line"),
    )
    windows = _load_windows(case_cfg, inverse_cfg)
    _, aux = _evaluate(
        _PolicyModel(),
        inverse_cfg,
        {"uvvis": [_measurement_with_score_value(20.0)]},
        windows,
    )

    report = aux["spectral_fits"][0].windows[0]
    assert report["kernel_id"] == "kernel"
    assert report["transition_id"] == "line"
    assert report["evidence_status"] == "illustrative"


@pytest.mark.parametrize("field", ["kernel_id", "transition_id"])
def test_window_kernel_binding_requires_both_ids(tmp_path: Path, field: str) -> None:
    case_cfg, inverse_cfg = _case_with_kernel_window(
        tmp_path,
        _window("line_window", 500.0, **{field: "kernel"}),
    )

    with pytest.raises(ValueError, match="dependency"):
        _load_windows(case_cfg, inverse_cfg)


def test_window_kernel_binding_rejects_unknown_kernel_in_selected_window(tmp_path: Path) -> None:
    case_cfg, inverse_cfg = _case_with_kernel_window(
        tmp_path,
        _window(
            "line_window",
            500.0,
            kernel_id="missing",
            transition_id="line",
        ),
    )
    with pytest.raises(ValueError, match="unknown emission kernel 'missing'"):
        _load_windows(case_cfg, inverse_cfg)


def test_window_selection_checks_names_and_only_links_selected_windows(tmp_path: Path) -> None:
    selected = _window("line_window", 500.0, kernel_id="kernel", transition_id="line")
    case_cfg, inverse_cfg = _case_with_kernel_window(tmp_path, selected)
    unrelated = _window("other_species", 501.0, kernel_id="missing", transition_id="other_line")
    save_yaml({"windows": [selected, unrelated]}, tmp_path / "windows.yaml")
    selection = inverse_cfg["window_selection"]
    selection["names"] = ["line_window"]

    assert _load_windows(case_cfg, inverse_cfg) == [selected]

    selection["names"].append("misspelled_window")
    with pytest.raises(ValueError, match="unknown windows: misspelled_window"):
        _load_windows(case_cfg, inverse_cfg)


def test_window_kernel_binding_rejects_transition_from_another_kernel(tmp_path: Path) -> None:
    case_cfg, inverse_cfg = _case_with_kernel_window(
        tmp_path,
        _window(
            "line_window",
            501.0,
            kernel_id="kernel",
            transition_id="other_line",
        ),
    )

    with pytest.raises(ValueError, match="does not belong to emission kernel 'kernel'"):
        _load_windows(case_cfg, inverse_cfg)


def test_window_kernel_binding_requires_transition_wavelength_inside_window(tmp_path: Path) -> None:
    case_cfg, inverse_cfg = _case_with_kernel_window(
        tmp_path,
        _window(
            "line_window",
            501.0,
            kernel_id="kernel",
            transition_id="line",
        ),
    )

    with pytest.raises(ValueError, match="does not contain transition 'line' wavelength"):
        _load_windows(case_cfg, inverse_cfg)


def test_explicit_fit_and_score_windows_must_not_overlap() -> None:
    windows = [
        _window("fit_window", 500.0, analysis_role="fit"),
        _window("score_window", 500.3, analysis_role="score"),
    ]
    with pytest.raises(ValueError, match="held-out leakage"):
        _evaluate(
            _PolicyModel(),
            _spectrum_only_inverse(auto_gain=False, window_union=True),
            {"uvvis": [_measurement_with_score_value(20.0)]},
            windows,
        )


def test_window_registry_requires_unique_names_before_filtering(tmp_path: Path) -> None:
    registry = tmp_path / "windows.yaml"
    save_yaml({"windows": [_window("first", 500.0), _window("first", 500.3)]}, registry)
    inverse_cfg = _inverse_with_registry(registry)
    inverse_cfg["window_selection"]["names"] = ["not_selected"]
    with pytest.raises(ValueError, match="duplicate name 'first'"):
        _load_windows({}, inverse_cfg)


def test_included_inverse_rebases_window_selection_registry(tmp_path: Path) -> None:
    fragment_dir = tmp_path / "fragment"
    project_dir = tmp_path / "project"
    fragment_dir.mkdir()
    project_dir.mkdir()
    save_yaml(
        {"windows": [_window("inverse_fit", 501.0)]},
        fragment_dir / "windows.yaml",
    )
    save_yaml(
        {
            "window_selection": {
                "mode": "window_union",
                "registry": "windows.yaml",
            }
        },
        fragment_dir / "selection.yaml",
    )
    save_yaml({"include": "../fragment/selection.yaml"}, project_dir / "inverse.yaml")

    inverse_cfg = load_yaml(project_dir / "inverse.yaml")

    resolved_registry = (Path(inverse_cfg["__base_dir__"]) / inverse_cfg["window_selection"]["registry"]).resolve()
    assert resolved_registry == (fragment_dir / "windows.yaml").resolve()
