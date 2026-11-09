from __future__ import annotations

from typing import Any, Dict, List, Tuple

import numpy as np

from .window_policy import resolve_window_policy


def window_mask(wavelength_nm: np.ndarray, center_nm: float, half_width_nm: float) -> np.ndarray:
    return (wavelength_nm >= center_nm - half_width_nm) & (wavelength_nm <= center_nm + half_width_nm)


def _corrected_window(
    wavelength_nm: np.ndarray,
    intensity: np.ndarray,
    baseline_mode: str,
) -> np.ndarray:
    if baseline_mode == "none":
        return np.asarray(intensity, dtype=float)
    if baseline_mode not in {"constant", "local_linear"}:
        raise ValueError(f"Unknown window baseline mode: {baseline_mode}.")
    sample_count = len(wavelength_nm)
    if sample_count < 3:
        return np.zeros(0, dtype=float)

    n_edge = min((sample_count - 1) // 2, max(2, int(np.ceil(sample_count * 0.2))))
    left = np.arange(0, n_edge)
    right = np.arange(sample_count - n_edge, sample_count)
    edges = np.concatenate([left, right])
    if baseline_mode == "constant":
        return intensity - float(np.mean(intensity[edges]))

    relative_wavelength = wavelength_nm - wavelength_nm[0]
    if not np.isfinite(relative_wavelength[-1]) or relative_wavelength[-1] <= 0.0:
        raise ValueError("A local linear baseline requires increasing, finite wavelengths.")
    coordinates = relative_wavelength / relative_wavelength[-1]
    coef = np.polyfit(coordinates[edges], intensity[edges], deg=1)
    return intensity - np.polyval(coef, coordinates)


def window_features(
    wavelength_nm: np.ndarray,
    intensity: np.ndarray,
    center_nm: float,
    half_width_nm: float,
    baseline_mode: str = "local_linear",
    *,
    pixel_width_nm: np.ndarray | None = None,
) -> Dict[str, float]:
    """Measure supported features, leaving unavailable quantities absent."""

    mask = window_mask(wavelength_nm, center_nm, half_width_nm)
    widths = None if pixel_width_nm is None else pixel_width_nm[mask]
    return _measure_window(wavelength_nm[mask], intensity[mask], baseline_mode, widths)


def _measure_window(
    wavelength_nm: np.ndarray,
    intensity: np.ndarray,
    baseline_mode: str,
    widths_nm: np.ndarray | None,
) -> Dict[str, float]:
    corrected = _corrected_window(wavelength_nm, intensity, baseline_mode)
    if len(corrected) == 0:
        return {}
    peak_idx = int(np.argmax(corrected))
    features = {
        "peak": float(corrected[peak_idx]),
        "peak_wavelength_nm": float(wavelength_nm[peak_idx]),
    }
    if widths_nm is not None or len(wavelength_nm) >= 2:
        features["area"] = _integrated_signal(corrected, wavelength_nm, widths_nm)
    return features


def _integrated_signal(y: np.ndarray, wl: np.ndarray, widths: np.ndarray | None) -> float:
    return float(np.trapezoid(y, wl) if widths is None else np.dot(y, widths))


def _measure_window_pair(
    wavelength_nm: np.ndarray,
    y_pred: np.ndarray,
    y_meas: np.ndarray,
    mask: np.ndarray,
    baseline_mode: str,
    widths_nm: np.ndarray | None,
) -> Tuple[Dict[str, float], Dict[str, float]]:
    wavelength = wavelength_nm[mask]
    return (
        _measure_window(wavelength, y_pred[mask], baseline_mode, widths_nm),
        _measure_window(wavelength, y_meas[mask], baseline_mode, widths_nm),
    )


def window_feature_map(
    wavelength_nm: np.ndarray,
    intensity: np.ndarray,
    windows: List[Dict[str, Any]],
    default_baseline_mode: str = "local_linear",
    *,
    pixel_width_nm: np.ndarray | None = None,
) -> Dict[str, Dict[str, float]]:
    return {
        str(window["name"]): window_features(
            wavelength_nm,
            intensity,
            float(window["center_nm"]),
            float(window.get("half_width_nm", 1.0)),
            str(window.get("baseline_mode", default_baseline_mode)),
            pixel_width_nm=pixel_width_nm,
        )
        for window in windows
    }


def compare_detector_windows(
    windows: list[dict[str, Any]],
    wavelength_nm: np.ndarray,
    measured: np.ndarray,
    predicted: np.ndarray,
    pixel_width_nm: np.ndarray,
    selected_for_fit: np.ndarray,
    default_baseline_mode: str,
) -> list[dict[str, Any]]:
    """Summarize declared windows on the QC-valid detector bins supplied by the caller."""

    records = []
    for window in windows:
        policy = resolve_window_policy(window)
        center = float(window["center_nm"])
        half_width = float(window.get("half_width_nm", 1.0))
        baseline = str(window.get("baseline_mode", default_baseline_mode))
        selected = window_mask(wavelength_nm, center, half_width)
        widths = pixel_width_nm[selected]
        record = {
            "name": str(window["name"]),
            "analysis_role": policy.analysis_role,
            "model_coverage": policy.model_coverage,
            "evidence_status": policy.evidence_status,
            "center_nm": center,
            "half_width_nm": half_width,
            "baseline_mode": baseline,
            "observed_pixel_count": len(widths),
            "fit_selection_pixel_count": int(np.count_nonzero(selected & selected_for_fit)),
            "observed_width_nm": float(np.sum(widths)),
        }
        record.update({key: window[key] for key in ("kernel_id", "transition_id") if key in window})
        predicted_features, measured_features = _measure_window_pair(
            wavelength_nm, predicted, measured, selected, baseline, widths
        )
        record.update({f"measured_{metric}": value for metric, value in measured_features.items()})
        record.update({f"predicted_{metric}": value for metric, value in predicted_features.items()})
        records.append(record)
    return records


def window_metric_value(features: Dict[str, float], metric: str) -> float:
    if metric not in {"area", "peak"}:
        raise ValueError(f"Unsupported window ratio metric: {metric}")
    return float(features.get(metric, 0.0))


def window_ratio_log_error(num_pred: float, den_pred: float, num_meas: float, den_meas: float) -> float | None:
    """Compute an emission-ratio discrepancy only for positive, finite features."""
    if not np.all(np.isfinite([num_pred, den_pred, num_meas, den_meas])):
        return None
    if min(num_pred, den_pred, num_meas, den_meas) <= 0.0:
        return None
    return float(np.log(num_pred) - np.log(den_pred) - np.log(num_meas) + np.log(den_meas))


def emission_ratio_residual(
    num_pred: float, den_pred: float, num_meas: float, den_meas: float,
) -> tuple[float, bool]:
    """Return the fixed-row residual and whether the predicted ratio is defined."""
    error = window_ratio_log_error(num_pred, den_pred, num_meas, den_meas)
    if error is not None:
        return error, True
    # Keep the observation in the objective when its predicted line is absent.
    penalty = float(-np.log(1.0e-300))
    return (-penalty if num_pred <= 0.0 < den_pred else penalty), False


def supported_ratio_pair_indices(
    meas_features: Dict[str, Dict[str, float]],
    ratio_pairs: List[Dict[str, Any]],
) -> list[int]:
    if not ratio_pairs:
        return []

    max_signal_by_metric: Dict[str, float] = {}
    for metric in {"area", "peak"}:
        signal = [window_metric_value(features, metric) for features in meas_features.values()]
        max_signal_by_metric[metric] = max((value for value in signal if np.isfinite(value)), default=0.0)

    out: list[int] = []
    for pair_idx, pair in enumerate(ratio_pairs):
        numerator = str(pair["numerator"])
        denominator = str(pair["denominator"])
        metric = str(pair.get("metric", "peak"))
        min_relative_signal = float(pair.get("min_relative_signal", 0.02))
        if numerator not in meas_features or denominator not in meas_features:
            continue

        num_meas = window_metric_value(meas_features[numerator], metric)
        den_meas = window_metric_value(meas_features[denominator], metric)
        signal_cutoff = max_signal_by_metric.get(metric, 0.0) * max(min_relative_signal, 0.0)

        if not (np.isfinite(num_meas) and np.isfinite(den_meas)):
            continue
        if min(num_meas, den_meas) <= max(signal_cutoff, 0.0):
            continue
        out.append(pair_idx)
    return out
