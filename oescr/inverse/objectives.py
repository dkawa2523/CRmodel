from __future__ import annotations

from collections.abc import Callable, Iterator
from copy import deepcopy
from dataclasses import dataclass, replace
from typing import Any, Dict, List, Tuple

import numpy as np

from ..instrument.spec import detector_bin_edges_nm, instrument_wavelength_grid_nm
from ..io.normalize import RATIO_INFERENCE_MODES, resolve_inverse_nuisance_flags
from ..io.pathmap import path_tokens
from ..io.schema import validate_document
from ..io.yaml_loader import load_yaml, resolve_path
from .gain_model import GainTangent, fit_nuisance_corrections
from .measurements import (
    Measurement,
    combined_residual_mask,
    covariance_cholesky_for_mask,
    spectrum_residual_blocks,
    whiten_feature_residuals,
    whiten_spectrum_values,
)
from .spectral_fit import SpectralFit
from .window_metrics import (
    compare_detector_windows,
    emission_ratio_residual,
    supported_ratio_pair_indices,
    window_feature_map,
    window_mask,
    window_metric_value,
)
from .window_policy import fit_pixel_mask, fit_windows, windows_for_analysis_role


def _window_kernel_bindings(
    case_cfg: Dict[str, Any],
    windows: List[Dict[str, Any]],
    emission_kernel_inventory: Dict[str, Any],
    parameters: List[Dict[str, Any]] | None = None,
) -> dict[str, tuple[Any, ...]]:
    """Validate and identify the physical source of each linked window."""
    linked_windows = [window for window in windows if "kernel_id" in window or "transition_id" in window]
    if not linked_windows:
        return {}

    kernels = {str(record["id"]): record for record in emission_kernel_inventory["records"]}
    transitions = {
        str(transition["id"]): (index, transition)
        for index, transition in enumerate(case_cfg.get("transitions", [])) if "id" in transition
    }
    wavelength_bounds = {}
    for parameter in parameters or []:
        tokens = path_tokens(parameter["path"])
        if len(tokens) == 3 and tokens[0] == "transitions" and tokens[2] == "wavelength_nm":
            wavelength_bounds[tokens[1]] = parameter["bounds"]
    reactions = {str(reaction["id"]): reaction for reaction in case_cfg.get("reactions", [])}
    bindings = {}
    for window in linked_windows:
        name = str(window.get("name", "<unnamed>"))
        kernel_id = str(window.get("kernel_id", "")).strip()
        transition_id = str(window.get("transition_id", "")).strip()
        kernel = kernels.get(kernel_id)
        if kernel is None:
            raise ValueError(f"Window '{name}' references unknown emission kernel '{kernel_id}'.")
        if transition_id not in kernel["transition_ids"]:
            raise ValueError(
                f"Window '{name}' transition '{transition_id}' does not belong to emission kernel '{kernel_id}'."
            )
        if transition_id not in transitions:
            raise ValueError(f"Window '{name}' references unknown transition '{transition_id}'.")
        index, transition = transitions[transition_id]
        wavelength_nm = float(transition["wavelength_nm"])
        center_nm = float(window["center_nm"])
        half_width_nm = float(window["half_width_nm"])
        if not center_nm - half_width_nm <= wavelength_nm <= center_nm + half_width_nm:
            raise ValueError(
                f"Window '{name}' does not contain transition '{transition_id}' wavelength "
                f"{wavelength_nm:g} nm within center_nm +/- half_width_nm "
                f"[{center_nm - half_width_nm:g}, {center_nm + half_width_nm:g}] nm."
            )
        if bounds := wavelength_bounds.get(index):
            if not center_nm - half_width_nm <= bounds[0] <= bounds[1] <= center_nm + half_width_nm:
                raise ValueError(
                    f"Fitted wavelength bounds for transition '{transition_id}' must stay within window '{name}'."
                )
        process_links = []
        for process_id in sorted(kernel["process_ids"]):
            process = reactions[process_id]
            process_links.append((
                process_id, process.get("kind"), process.get("source_state"), process.get("target_state"),
                tuple(sorted(process.get("colliders", []))),
            ))
        bindings[name] = (
            kernel_id, kernel["upper_state"], kernel["pathway"], tuple(process_links),
            transition_id, transition["upper"], transition["lower"],
            bool(transition.get("lower_is_terminal", False)),
        )
    return bindings


def _validate_held_out_window_separation(windows: List[Dict[str, Any]]) -> None:
    fit_declared = fit_windows(windows)
    score_declared = windows_for_analysis_role(windows, "score")
    for fit_window in fit_declared:
        fit_center = float(fit_window["center_nm"])
        fit_half_width = float(fit_window["half_width_nm"])
        fit_interval = (fit_center - fit_half_width, fit_center + fit_half_width)
        for score_window in score_declared:
            score_center = float(score_window["center_nm"])
            score_half_width = float(score_window["half_width_nm"])
            score_interval = (
                score_center - score_half_width,
                score_center + score_half_width,
            )
            if max(fit_interval[0], score_interval[0]) <= min(fit_interval[1], score_interval[1]):
                raise ValueError(
                    "Explicit window policy has held-out leakage: fit window "
                    f"'{fit_window.get('name', '')}' overlaps score window "
                    f"'{score_window.get('name', '')}'."
                )


def _read_windows(inverse_cfg: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Read and select unique records from the requested registry."""
    selection = inverse_cfg.get("window_selection", {})
    registry = selection.get("registry")
    include_names = set(selection.get("names", []))
    if registry is None:
        if include_names:
            raise ValueError("window_selection.names requires a window registry.")
        return []
    cfg = load_yaml(resolve_path(inverse_cfg, registry))
    validate_document(cfg, "windows")
    windows = list(cfg.get("windows", []))
    names: set[str] = set()
    for window in windows:
        name = str(window["name"])
        if name in names:
            raise ValueError(
                f"Window registry contains duplicate name '{name}'; window references must be unambiguous."
            )
        names.add(name)
    missing_names = include_names - names
    if missing_names:
        raise ValueError(f"window_selection.names references unknown windows: {', '.join(sorted(missing_names))}.")
    if include_names:
        windows = [window for window in windows if window["name"] in include_names]
    return windows


def load_windows(
    case_cfg: Dict[str, Any],
    inverse_cfg: Dict[str, Any],
    *,
    emission_kernel_inventory: Dict[str, Any],
) -> List[Dict[str, Any]]:
    """Read the registry and check the selected windows against the compiled case."""
    windows = _read_windows(inverse_cfg)
    _window_kernel_bindings(case_cfg, windows, emission_kernel_inventory)
    return windows


def select_windows_for_instrument(
    inst_cfg: Dict[str, Any],
    windows: List[Dict[str, Any]],
) -> List[Dict[str, Any]]:
    if not windows:
        return []
    grid = instrument_wavelength_grid_nm(inst_cfg)
    edges = detector_bin_edges_nm(grid)
    widths = np.diff(edges)
    selected = []
    for w in windows:
        center = float(w["center_nm"])
        half = float(w.get("half_width_nm", 1.0))
        if center - half < edges[0] or center + half > edges[-1]:
            continue
        max_bin = w.get("max_bin_nm")
        if max_bin is not None:
            selected_widths = widths[window_mask(grid, center, half)]
            if selected_widths.size == 0 or np.max(selected_widths) > float(max_bin) + 1.0e-9:
                continue
        selected.append(w)
    return selected


@dataclass(frozen=True)
class ObjectiveOptions:
    absolute: bool
    uses_spectrum: bool
    auto_gain: bool
    auto_offset: bool
    gain_scope: str
    baseline_mode: str
    ratio_pairs: List[Dict[str, Any]]
    gain_prior_weight: float
    gain_prior_target: Any
    gain_prior_sigma: float

    @classmethod
    def from_config(cls, cfg: Dict[str, Any], mode: str = "relative_shape") -> "ObjectiveOptions":
        nuisance = resolve_inverse_nuisance_flags(mode, cfg)
        gain, offset = nuisance["auto_gain_fit"], nuisance["auto_offset_fit"]
        gain_prior_weight = float(cfg.get("gain_prior_weight", 0.0))
        if mode != "relative_shape" and (gain or offset):
            raise ValueError(f"{mode} inference cannot fit automatic gain or offset.")
        if offset and not gain:
            raise ValueError("Automatic correction requires auto_gain_fit=true: auto_offset_fit.")
        if gain_prior_weight > 0.0 and not gain:
            raise ValueError("gain_prior_weight requires auto_gain_fit=true.")
        options = cls(
            absolute=mode == "calibrated_absolute",
            uses_spectrum=mode not in RATIO_INFERENCE_MODES,
            auto_gain=gain,
            auto_offset=offset,
            gain_scope=str(cfg.get("auto_gain_scope", "chord")),
            baseline_mode=str(cfg.get("window_baseline_mode", "local_linear")),
            ratio_pairs=list(cfg.get("ratio_pairs", [])),
            gain_prior_weight=gain_prior_weight,
            gain_prior_target=cfg.get("gain_prior_target"),
            gain_prior_sigma=float(cfg.get("gain_prior_sigma_log10", 1.0)),
        )
        for name, value in vars(options).items():
            if isinstance(value, float) and not np.isfinite(value):
                raise ValueError(f"Objective option '{name}' must be finite.")
        return options


@dataclass(frozen=True)
class _RatioTerm:
    name: str
    numerator: str
    denominator: str
    metric: str
    weight: float
    covariance_feature: str | None = None


@dataclass(frozen=True)
class _ObservationBinding:
    measurement: Measurement
    valid_pixels: np.ndarray
    fit_pixels: np.ndarray
    score_pixels: np.ndarray
    detector_indices: np.ndarray
    wavelength_nm: np.ndarray
    pixel_width_nm: np.ndarray
    covariance_factor: np.ndarray | None
    measured_features: Dict[str, Dict[str, float]]
    ratio_terms: tuple[_RatioTerm, ...]


@dataclass(frozen=True)
class _ObjectiveInstrumentPlan:
    """Invariant measurement/window binding for one instrument."""

    instrument_id: str
    config: Dict[str, Any]
    detector_grid_nm: np.ndarray
    fit_windows: List[Dict[str, Any]]
    observations: tuple[_ObservationBinding, ...]
    windows: List[Dict[str, Any]]


@dataclass(frozen=True)
class _ObjectivePlan:
    """Static objective preparation reused across optimizer evaluations."""

    options: ObjectiveOptions
    instruments: tuple[_ObjectiveInstrumentPlan, ...]

    def pixel_instruments(self) -> tuple[str, ...]:
        if not self.options.uses_spectrum:
            return ()
        return tuple(
            instrument.instrument_id for instrument in self.instruments
            if any(np.any(observation.fit_pixels) for observation in instrument.observations)
        )

    def has_measurement_error_model(self) -> bool:
        """Return whether every active measurement term has a supplied error scale."""
        observations = (observation for instrument in self.instruments for observation in instrument.observations)
        if self.options.uses_spectrum:
            return all(
                observation.covariance_factor is not None or observation.measurement.sigma is not None
                for observation in observations if np.any(observation.fit_pixels)
            )
        return all(term.covariance_feature is not None for observation in observations for term in observation.ratio_terms)


@dataclass(frozen=True)
class _PreparedMeasurement:
    binding: _ObservationBinding
    prediction: np.ndarray
    gain_offset: Dict[str, float]
    aux_key: tuple[str, str]
    calibrated_signal: np.ndarray | None


@dataclass(frozen=True)
class _PreparedInstrument:
    config: Dict[str, Any]
    windows: List[Dict[str, Any]]
    measurements: List[_PreparedMeasurement]
    declared_windows: List[Dict[str, Any]]


def _validate_score_selection(selection_mode: str, windows: List[Dict[str, Any]]) -> None:
    if selection_mode == "full_spectrum" and windows_for_analysis_role(windows, "score"):
        raise ValueError("Score windows require window_selection.mode='window_union' to exclude them from the fit.")


def _ordered_measurements(
    instrument_id: str,
    measurements: List[Measurement],
) -> tuple[Measurement, ...]:
    measurement_ids = [measurement.id for measurement in measurements]
    if any(not measurement_id for measurement_id in measurement_ids):
        raise ValueError("Every measurement must have a stable non-empty id before objective evaluation.")
    if len(set(measurement_ids)) != len(measurement_ids):
        raise ValueError(f"Measurement ids must be unique within instrument '{instrument_id}'.")

    ordered = tuple(sorted(measurements, key=lambda measurement: measurement.id))
    missing_bindings = [measurement.id for measurement in ordered if not measurement.prediction_key]
    if missing_bindings:
        raise ValueError(
            "Measurements must be normalized with explicit prediction_key bindings before "
            f"objective evaluation: {', '.join(missing_bindings)}."
        )
    return ordered


def _compile_instrument_objective_plan(
    instrument_id: str,
    instrument_config: Dict[str, Any],
    measurements: List[Measurement],
    windows: List[Dict[str, Any]],
    selection_mode: str,
    options: ObjectiveOptions,
) -> _ObjectiveInstrumentPlan:
    instrument_windows = select_windows_for_instrument(instrument_config, windows)
    fitted_windows = fit_windows(instrument_windows)
    if not options.uses_spectrum:
        pair_windows = {str(pair[key]) for pair in options.ratio_pairs for key in ("numerator", "denominator")}
        fitted_windows = [window for window in fitted_windows if window["name"] in pair_windows]
    ordered = _ordered_measurements(instrument_id, measurements)
    detector_grid = instrument_wavelength_grid_nm(instrument_config)
    detector_widths = np.diff(detector_bin_edges_nm(detector_grid))
    score_windows = windows_for_analysis_role(instrument_windows, "score")
    observations = []
    for measurement in ordered:
        # Measurement inputs stay editable for callers; this plan owns the data it factors.
        measurement = deepcopy(measurement)
        indices = _measurement_pixel_indices(instrument_id, detector_grid, measurement)
        wavelength = np.where(indices >= 0, detector_grid[indices], measurement.wavelength_nm)
        widths = np.where(indices >= 0, detector_widths[indices], np.nan)
        valid = combined_residual_mask(measurement)
        fitted = valid.copy()
        scored = np.zeros_like(valid)
        for window in score_windows:
            scored |= window_mask(wavelength, float(window["center_nm"]), float(window.get("half_width_nm", 1.0)))
        covariance_names = set(measurement.feature_covariance.names) if measurement.feature_covariance else set()
        measured_features = {}
        ratio_terms = ()
        if not options.uses_spectrum:
            measured_features = window_feature_map(
                wavelength[valid], measurement.intensity[valid], fitted_windows,
                options.baseline_mode, pixel_width_nm=widths[valid],
            )
            ratio_terms = _compile_ratio_terms(measured_features, options, covariance_names)
            ratio_windows = {name for term in ratio_terms for name in (term.numerator, term.denominator)}
            fitted = np.zeros_like(valid)
            for window in fitted_windows:
                if window["name"] in ratio_windows:
                    fitted |= window_mask(wavelength, float(window["center_nm"]), float(window["half_width_nm"]))
            fitted &= valid
        elif selection_mode == "window_union":
            fitted &= fit_pixel_mask(wavelength, fitted_windows)
        if np.any(scored & fitted):
            raise ValueError(f"Fit and score select overlapping detector pixels for observation '{measurement.id}'.")
        feature_names = {term.covariance_feature for term in ratio_terms if term.covariance_feature is not None}
        if missing := sorted(covariance_names - feature_names):
            raise ValueError(
                f"Feature covariance for observation '{measurement.id}' references unavailable residuals: "
                f"{', '.join(missing)}. Use ratio:<explicit_pair_name> for ratios supported by this observation."
            )
        pixel_active = options.uses_spectrum and np.any(fitted)
        covariance_factor = covariance_cholesky_for_mask(measurement, fitted) if pixel_active else None
        if (pixel_active and measurement.calibration_relative_standard_uncertainty > 0.0
                and measurement.sigma is None and covariance_factor is None):
            raise ValueError(
                f"Absolute measurement {instrument_id}/{measurement.id} has calibration uncertainty but no "
                "pointwise sigma or measurement covariance."
            )
        observations.append(
            _ObservationBinding(
                measurement=measurement,
                valid_pixels=valid,
                fit_pixels=fitted,
                score_pixels=scored & valid,
                detector_indices=indices,
                wavelength_nm=wavelength,
                pixel_width_nm=widths,
                covariance_factor=covariance_factor,
                measured_features=measured_features,
                ratio_terms=ratio_terms,
            )
        )
    return _ObjectiveInstrumentPlan(
        instrument_id=instrument_id,
        config=instrument_config,
        detector_grid_nm=detector_grid,
        fit_windows=fitted_windows,
        observations=tuple(observations),
        windows=instrument_windows,
    )


def _measurement_pixel_indices(
    instrument_id: str,
    detector_grid: np.ndarray,
    measurement: Measurement,
) -> np.ndarray:
    """Bind bin-average samples to detector pixels, allowing CSV rounding."""

    wavelength = measurement.wavelength_nm
    insertion = np.searchsorted(detector_grid, wavelength)
    left = np.maximum(insertion - 1, 0)
    right = np.minimum(insertion, len(detector_grid) - 1)
    indices = np.where(
        np.abs(wavelength - detector_grid[left]) <= np.abs(wavelength - detector_grid[right]),
        left,
        right,
    )
    matched = np.isclose(wavelength, detector_grid[indices], rtol=0.0, atol=1.0e-8)
    valid = combined_residual_mask(measurement)
    invalid = valid & ~matched
    if np.any(invalid):
        value = float(wavelength[np.flatnonzero(invalid)[0]])
        raise ValueError(
            f"Instrument '{instrument_id}', measurement '{measurement.id}': valid pixel at {value:.12g} nm "
            "does not match the detector grid. Set wavelength_grid_nm or wavelength_grid_file to the actual detector "
            "pixel centers; retain the measured bin averages without resampling."
        )
    if np.unique(indices[valid]).size != np.count_nonzero(valid):
        raise ValueError(f"Instrument '{instrument_id}', measurement '{measurement.id}': duplicate detector pixel.")
    indices[~matched] = -1
    return indices


def _compile_objective_plan(
    instrument_configs: List[Dict[str, Any]],
    measurements: Dict[str, List[Measurement]],
    windows: List[Dict[str, Any]],
    inv_cfg: Dict[str, Any],
) -> _ObjectivePlan:
    """Compile only data that cannot change during one inverse problem."""

    selection_mode = str(inv_cfg.get("window_selection", {}).get("mode", "full_spectrum"))
    _validate_score_selection(selection_mode, windows)
    _validate_held_out_window_separation(windows)
    mode = str(inv_cfg.get("inference_mode", "relative_shape"))
    options = ObjectiveOptions.from_config(inv_cfg.get("fit", {}).get("objective", {}), mode)
    _validate_objective_window_references(windows, options)
    instrument_config_by_id = {str(config["id"]): config for config in instrument_configs}
    instrument_plans: List[_ObjectiveInstrumentPlan] = []
    for instrument_id in sorted(measurements):
        if instrument_id not in instrument_config_by_id:
            raise ValueError(f"Measurements reference unknown instrument '{instrument_id}'.")
        instrument_plan = _compile_instrument_objective_plan(
            instrument_id,
            instrument_config_by_id[instrument_id],
            measurements[instrument_id],
            windows,
            selection_mode,
            options,
        )
        instrument_plans.append(instrument_plan)
    observations = [observation for instrument in instrument_plans for observation in instrument.observations]
    if options.uses_spectrum and selection_mode == "window_union" and not any(
        np.any(observation.fit_pixels) for observation in observations
    ):
        raise ValueError(
            "Explicit window policy selected no valid physical-fit pixels across the inverse "
            "problem. Declare at least one analysis_role='fit', model_coverage='physical' "
            "window that overlaps a valid measured wavelength."
        )
    if not options.uses_spectrum and not any(observation.ratio_terms for observation in observations):
        raise ValueError(
            f"{mode} inference has no contributing measured ratio after detector coverage, QC, and signal selection."
        )
    plan = _ObjectivePlan(
        options=options,
        instruments=tuple(instrument_plans),
    )
    if options.uses_spectrum and not plan.pixel_instruments():
        raise ValueError(
            "The inverse problem has no effective measurement objective after window coverage, QC, and signal selection."
        )
    return plan


def _validate_objective_window_references(
    windows: List[Dict[str, Any]],
    options: ObjectiveOptions,
) -> None:
    names = {str(window.get("name", "")) for window in fit_windows(windows)}
    pair_names = set()
    for index, pair in enumerate(options.ratio_pairs):
        name = str(pair.get("name", f"pair_{index}"))
        if not name.strip() or name in pair_names:
            raise ValueError(f"Ratio pair names must be non-empty and unique; got '{name}'.")
        pair_names.add(name)
        for key in ("numerator", "denominator"):
            if str(pair[key]) not in names:
                raise ValueError(f"Ratio {key} references unknown or non-fit window '{pair[key]}'.")
        if pair["numerator"] == pair["denominator"]:
            raise ValueError("A ratio must reference two different fit windows.")


def _gain_prior_residual(
    gain_offset: Dict[str, float],
    inst_cfg: Dict[str, Any],
    options: ObjectiveOptions,
) -> float:
    gain = max(float(gain_offset["gain"]), 1.0e-12)
    target = options.gain_prior_target
    if target is None:
        target = inst_cfg.get("nuisance", {}).get("gain", 1.0)
    difference = np.log10(gain) - np.log10(max(float(target), 1.0e-12))
    return float(np.sqrt(options.gain_prior_weight) * difference / max(options.gain_prior_sigma, 1.0e-12))


def _compile_ratio_terms(
    measured_features: Dict[str, Dict[str, float]],
    options: ObjectiveOptions,
    covariance_names: set[str],
) -> tuple[_RatioTerm, ...]:
    if not measured_features:
        return ()
    terms = []
    for index in supported_ratio_pair_indices(measured_features, options.ratio_pairs):
        pair = options.ratio_pairs[index]
        weight = float(pair.get("weight", 1.0))
        name = str(pair.get("name", f"pair_{index}"))
        feature_key = f"ratio:{name}"
        covariance_feature = feature_key if "name" in pair and feature_key in covariance_names else None
        if weight > 0.0 or covariance_feature is not None:
            terms.append(_RatioTerm(
                name, str(pair["numerator"]), str(pair["denominator"]),
                str(pair.get("metric", "peak")), weight, covariance_feature,
            ))
    return tuple(terms)


def _prepare_instrument_measurements(
    plan: _ObjectiveInstrumentPlan,
    predictions: Dict[str, Dict[str, Any]],
    options: ObjectiveOptions,
) -> _PreparedInstrument:
    unknown_bindings = {
        binding.measurement.prediction_key for binding in plan.observations
        if binding.measurement.prediction_key not in predictions
    }
    if unknown_bindings:
        raise ValueError(
            f"Instrument '{plan.instrument_id}' has no forward predictions for keys: "
            f"{', '.join(sorted(unknown_bindings))}."
        )

    prepared_measurements: List[_PreparedMeasurement] = []
    for binding in plan.observations:
        measurement = binding.measurement
        prediction = predictions[measurement.prediction_key]
        if not np.array_equal(prediction["wavelength_nm"], plan.detector_grid_nm):
            raise ValueError(f"Prediction for '{plan.instrument_id}/{measurement.id}' changed the prepared detector grid.")
        if options.absolute and (
            prediction["output_basis"] != measurement.output_basis
            or prediction["output_unit"] != measurement.output_unit
            or prediction["calibration_reference"] != (measurement.metadata or {}).get("calibration_reference")
        ):
            raise ValueError(
                f"Prediction for '{plan.instrument_id}/{measurement.id}' changed the prepared absolute signal declaration."
            )
        indices = binding.detector_indices
        matched = indices >= 0
        sampled = np.full(measurement.wavelength_nm.shape, np.nan, dtype=float)
        sampled[matched] = prediction["intensity"][indices[matched]]
        calibrated_signal = None
        if measurement.calibration_relative_standard_uncertainty > 0.0 and "calibrated_signal" in prediction:
            calibrated_signal = np.full_like(sampled, np.nan)
            calibrated_signal[matched] = prediction["calibrated_signal"][indices[matched]]
        gain_offset = {"gain": 1.0, "offset": 0.0}
        aux_key = (plan.instrument_id, measurement.id)
        prepared_measurements.append(
            _PreparedMeasurement(
                binding=binding,
                prediction=sampled,
                gain_offset=gain_offset,
                aux_key=aux_key,
                calibrated_signal=calibrated_signal,
            )
        )

    return _PreparedInstrument(
        config=plan.config,
        windows=plan.fit_windows,
        measurements=prepared_measurements,
        declared_windows=plan.windows,
    )


def _append_ratio_objective(
    residuals: List[float],
    details: Dict[str, Any] | None,
    prepared: _PreparedMeasurement,
    windows: List[Dict[str, Any]],
    options: ObjectiveOptions,
) -> None:
    binding = prepared.binding
    measurement = binding.measurement
    if not binding.ratio_terms:
        return

    valid = binding.valid_pixels
    predicted_features = window_feature_map(
        binding.wavelength_nm[valid],
        prepared.prediction[valid],
        windows,
        options.baseline_mode,
        pixel_width_nm=binding.pixel_width_nm[valid],
    )
    feature_residuals: Dict[str, float] = {}
    for term in binding.ratio_terms:
        residual, predicted_ratio_defined = emission_ratio_residual(
            window_metric_value(predicted_features[term.numerator], term.metric),
            window_metric_value(predicted_features[term.denominator], term.metric),
            window_metric_value(binding.measured_features[term.numerator], term.metric),
            window_metric_value(binding.measured_features[term.denominator], term.metric),
        )
        if details is not None and not predicted_ratio_defined:
            invalid = details.setdefault("invalid_predicted_ratios", {})
            invalid.setdefault(prepared.aux_key, []).append(term.name)
        if term.covariance_feature is None:
            residuals.append(np.sqrt(term.weight) * residual)
        else:
            feature_residuals[term.covariance_feature] = residual
    residuals.extend(whiten_feature_residuals(measurement, feature_residuals).tolist())


def _prepare_objective_instruments(
    plan: _ObjectivePlan,
    forward_spectra: Dict[str, Dict[str, Dict[str, np.ndarray]]],
) -> List[_PreparedInstrument]:
    """Resolve window policy and bind all observations before whitening."""

    prepared_instruments: List[_PreparedInstrument] = []
    for instrument_plan in plan.instruments:
        instrument_id = instrument_plan.instrument_id
        if instrument_id not in forward_spectra:
            raise ValueError(f"Forward prediction did not produce instrument '{instrument_id}'.")
        prepared_instruments.append(
            _prepare_instrument_measurements(
                instrument_plan,
                forward_spectra[instrument_id],
                plan.options,
            )
        )
    return prepared_instruments


def _spectrum_blocks_for_objective(
    prepared_instruments: List[_PreparedInstrument],
) -> List[np.ndarray]:
    prepared_measurements = [prepared for instrument in prepared_instruments for prepared in instrument.measurements]
    return spectrum_residual_blocks(
        [(prepared.binding.measurement, prepared.prediction) for prepared in prepared_measurements],
        analysis_masks=[prepared.binding.fit_pixels for prepared in prepared_measurements],
        calibrated_signals=[prepared.calibrated_signal for prepared in prepared_measurements],
        covariance_factors=[prepared.binding.covariance_factor for prepared in prepared_measurements],
    )


def _data_residual_vector(
    instruments: List[_PreparedInstrument],
    options: ObjectiveOptions,
    include_constraints: bool,
    details: Dict[str, Any] | None = None,
) -> np.ndarray:
    terms: List[float] = []
    if not options.uses_spectrum:
        for instrument in instruments:
            for prepared in instrument.measurements:
                _append_ratio_objective(terms, details, prepared, instrument.windows, options)
        return np.asarray(terms, dtype=float)

    for block in _spectrum_blocks_for_objective(instruments):
        terms.extend(block.tolist())
    if not include_constraints or options.gain_prior_weight <= 0.0:
        return np.asarray(terms, dtype=float)

    for instrument_index, members in _active_gain_groups(instruments, options.gain_scope):
        instrument = instruments[instrument_index]
        terms.append(_gain_prior_residual(instrument.measurements[members[0]].gain_offset, instrument.config, options))
    return np.asarray(terms, dtype=float)


def _active_gain_groups(
    instruments: List[_PreparedInstrument], scope: str,
) -> Iterator[tuple[int, list[int]]]:
    for instrument_index, instrument in enumerate(instruments):
        members = list(range(len(instrument.measurements)))
        member_groups = [members] if scope == "instrument" else [[index] for index in members]
        for group in member_groups:
            if any(np.any(instrument.measurements[index].binding.fit_pixels) for index in group):
                yield instrument_index, group


def _profile_nuisance(
    instruments: List[_PreparedInstrument],
    options: ObjectiveOptions,
    include_constraints: bool,
) -> List[_PreparedInstrument]:
    """Use the final objective for nuisance fitting, including its whitening.

    With fixed weights the spectrum is affine in gain and offset. Gain priors
    or prediction-dependent calibration weights make the problem nonlinear.
    """

    if not options.auto_gain:
        return instruments
    groups: List[tuple[int, List[int], float, float]] = []
    for instrument_index, members in _active_gain_groups(instruments, options.gain_scope):
        instrument = instruments[instrument_index]
        observations = [instrument.measurements[index] for index in members]
        measured = np.concatenate(
            [item.binding.measurement.intensity[item.binding.fit_pixels] for item in observations]
        )
        predicted = np.concatenate([item.prediction[item.binding.fit_pixels] for item in observations])
        signal_scale = max(float(np.max(np.abs(measured), initial=0.0)), 1.0e-30)
        prediction_scale = float(np.max(np.abs(predicted), initial=0.0))
        gain_scale = signal_scale / prediction_scale if prediction_scale > 0.0 else 1.0
        if include_constraints and options.gain_prior_weight > 0.0:
            gain_scale = float(options.gain_prior_target or instrument.config.get("nuisance", {}).get("gain", 1.0))
        groups.append((instrument_index, members, gain_scale, signal_scale))
    if not groups:
        return instruments
    width = 1 + int(options.auto_offset)
    gain_indices = list(range(0, len(groups) * width, width))
    lower = np.full(len(groups) * width, -np.inf)
    lower[gain_indices] = [1.0e-12 / group[2] for group in groups]

    def corrected(x: np.ndarray) -> List[_PreparedInstrument]:
        updated = [replace(instrument, measurements=list(instrument.measurements)) for instrument in instruments]
        for group_index, (instrument_index, members, gain_scale, offset_scale) in enumerate(groups):
            coordinates = x[group_index * width : (group_index + 1) * width]
            gain = float(coordinates[0]) * gain_scale
            offset = float(coordinates[-1]) * offset_scale if options.auto_offset else 0.0
            instrument = updated[instrument_index]
            for index in members:
                original = instruments[instrument_index].measurements[index]
                instrument.measurements[index] = replace(
                    original,
                    prediction=original.prediction * gain + offset,
                    calibrated_signal=None if original.calibrated_signal is None else original.calibrated_signal * gain,
                    gain_offset={"gain": gain, "offset": offset},
                )
        return updated

    def objective(x: np.ndarray) -> np.ndarray:
        return _data_residual_vector(corrected(x), options, include_constraints)

    x0 = np.zeros(len(groups) * width, dtype=float)
    x0[gain_indices] = 1.0
    x0 = np.maximum(x0, lower)
    has_calibration = any(
        prepared.binding.measurement.calibration_relative_standard_uncertainty > 0.0
        for instrument in instruments
        for prepared in instrument.measurements
    )
    nonlinear = has_calibration or (include_constraints and options.gain_prior_weight > 0.0)
    x_opt = fit_nuisance_corrections(objective, x0, lower, linear=not nonlinear)
    return corrected(x_opt)


def _whiten_sensitivity_values(binding: _ObservationBinding, values: np.ndarray) -> np.ndarray:
    return whiten_spectrum_values(binding.measurement, values, binding.fit_pixels, binding.covariance_factor)


def linearize_profiled_spectrum(
    plan: _ObjectivePlan,
    reference_spectra: Dict[str, Dict[str, Dict[str, Any]]],
    *,
    include_gain_prior: bool,
) -> Callable[[Dict[str, Dict[str, Dict[str, Any]]]], np.ndarray]:
    """Linearize relative spectra at fitted gains and remove their nuisance tangent."""
    options = plan.options
    reference = _prepare_objective_instruments(plan, reference_spectra)
    fitted = _profile_nuisance(reference, options, include_gain_prior)
    gains: dict[tuple[int, int], float] = {}
    gain_columns: dict[tuple[int, int], np.ndarray] = {}
    row_slices: dict[tuple[int, int], slice] = {}
    n_rows = 0
    for instrument_index, instrument in enumerate(reference):
        for index, item in enumerate(instrument.measurements):
            key = instrument_index, index
            gain = fitted[instrument_index].measurements[index].gain_offset["gain"]
            gains[key] = gain
            column = gain * _whiten_sensitivity_values(item.binding, item.prediction)
            gain_columns[key] = column
            row_slices[key] = slice(n_rows, n_rows + column.size)
            n_rows += column.size

    use_gain_prior = include_gain_prior and options.gain_prior_weight > 0.0
    gain_prior = 0.0
    if use_gain_prior:
        # The gain column differentiates with respect to log(gain).
        gain_prior = float(np.sqrt(options.gain_prior_weight) / (np.log(10.0) * max(options.gain_prior_sigma, 1.0e-12)))
    projections = []
    row_indices = np.arange(n_rows)
    for instrument_index, members in _active_gain_groups(reference, options.gain_scope):
        keys = [(instrument_index, index) for index in members]
        rows = np.concatenate([row_indices[row_slices[key]] for key in keys])
        group_reference = np.concatenate([gain_columns[key] for key in keys])
        offset = None
        if options.auto_offset:
            observations = [reference[instrument_index].measurements[index] for index in members]
            offset = np.concatenate([
                _whiten_sensitivity_values(item.binding, np.ones_like(item.prediction)) for item in observations
            ])
        projections.append((rows, GainTangent.prepare(group_reference, offset, gain_prior)))

    def prediction(spectra: Dict[str, Dict[str, Dict[str, Any]]]) -> np.ndarray:
        instruments = _prepare_objective_instruments(plan, spectra)
        blocks = [
            gains[instrument_index, index] * _whiten_sensitivity_values(item.binding, item.prediction)
            for instrument_index, instrument in enumerate(instruments)
            for index, item in enumerate(instrument.measurements)
        ]
        projected = np.concatenate(blocks)
        priors = []
        for rows, tangent in projections:
            projected[rows], prior = tangent.project_change(projected[rows])
            priors.append(prior)
        if use_gain_prior:
            return np.concatenate((projected, priors))
        return projected

    return prediction


def _spectral_fit_records(
    prepared_instruments: List[_PreparedInstrument],
    options: ObjectiveOptions,
) -> List[SpectralFit]:
    records: List[SpectralFit] = []
    for instrument in prepared_instruments:
        instrument_id = str(instrument.config["id"])
        for prepared in instrument.measurements:
            binding = prepared.binding
            measurement = binding.measurement
            valid = binding.valid_pixels
            used_for_fit = binding.fit_pixels
            records.append(
                SpectralFit(
                    instrument_id=instrument_id,
                    observation_id=measurement.id,
                    prediction_key=measurement.prediction_key,
                    output_basis=measurement.output_basis,
                    output_unit=measurement.output_unit,
                    wavelength_nm=binding.wavelength_nm.copy(),
                    measured=np.asarray(measurement.intensity, dtype=float).copy(),
                    predicted=np.asarray(prepared.prediction, dtype=float).copy(),
                    sigma=(None if measurement.sigma is None else np.asarray(measurement.sigma, dtype=float).copy()),
                    used_for_fit=used_for_fit.copy(),
                    pixel_status=None if measurement.pixel_status is None else measurement.pixel_status.copy(),
                    pixel_width_nm=binding.pixel_width_nm.copy(),
                    detector_indices=binding.detector_indices.copy(),
                    valid_pixels=valid.copy(),
                    used_for_score=binding.score_pixels.copy(),
                    ratio_pairs_used=[term.name for term in binding.ratio_terms] if not options.uses_spectrum else None,
                    windows=compare_detector_windows(
                        instrument.declared_windows,
                        binding.wavelength_nm[valid],
                        measurement.intensity[valid],
                        prepared.prediction[valid],
                        binding.pixel_width_nm[valid],
                        used_for_fit[valid],
                        options.baseline_mode,
                    ),
                )
            )
    return records


def residual_vector(
    predicted_spectra: Dict[str, Dict[str, Dict[str, Any]]],
    plan: _ObjectivePlan,
    *,
    include_gain_prior: bool,
    collect_spectral_fits: bool,
) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Compare one forward prediction with the prepared observations."""

    aux: Dict[str, Any] = {}
    # Prepare every fitted spectrum before whitening.  Calibration group ids
    # are global, so repeated observations can share one scale systematic even
    # when they were collected through different instrument definitions.
    instruments = _prepare_objective_instruments(plan, predicted_spectra)
    instruments = _profile_nuisance(instruments, plan.options, include_gain_prior)
    residuals = _data_residual_vector(
        instruments, plan.options, include_gain_prior, aux,
    )
    if collect_spectral_fits:
        aux["gain_offset"] = {
            prepared.aux_key: dict(prepared.gain_offset)
            for instrument in instruments for prepared in instrument.measurements
        }
        aux["spectral_fits"] = _spectral_fit_records(instruments, plan.options)
    return residuals, aux
