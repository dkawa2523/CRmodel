"""Pure benchmark metrics with no report-rendering dependencies."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np


def spectral_correlation(first: np.ndarray, second: np.ndarray) -> float | None:
    """Return Pearson correlation when both spectra have variation."""
    if len(first) < 2 or len(second) < 2 or np.ptp(first) == 0.0 or np.ptp(second) == 0.0:
        return None
    return float(np.corrcoef(first, second)[0, 1])


def _spectral_squares(
    prediction: Mapping[str, np.ndarray],
    reference: Mapping[str, np.ndarray],
) -> tuple[float, float]:
    centers = np.asarray(reference["wavelength_nm"], dtype=float)
    predicted_centers = np.asarray(prediction["wavelength_nm"], dtype=float)
    if centers.shape != predicted_centers.shape or not np.allclose(centers, predicted_centers, rtol=0, atol=1e-8):
        raise ValueError("Benchmark detector-bin centers must match. Compare on the same detector grid.")
    observed = np.asarray(reference["intensity"], dtype=float)
    predicted = np.asarray(prediction["intensity"], dtype=float)
    if observed.shape != centers.shape or predicted.shape != centers.shape:
        raise ValueError("Benchmark signal arrays must contain one value per detector bin.")
    return float(np.sum((predicted - observed) ** 2)), float(np.sum(observed**2))


def spectral_relative_l2(
    prediction: Mapping[str, np.ndarray],
    reference: Mapping[str, np.ndarray],
) -> float:
    """Return relative L2 error on matching detector bins."""

    squared_error, squared_reference = _spectral_squares(prediction, reference)
    return float(np.sqrt(squared_error / max(squared_reference, 1.0e-300)))


def aggregate_spectral_relative_l2(
    predictions: Mapping[str, Mapping[str, np.ndarray]],
    references: Mapping[str, Mapping[str, np.ndarray]],
    spectrum_ids: Sequence[str],
) -> float:
    """Return a sample-weighted relative L2 error over declared spectra."""

    if not spectrum_ids:
        raise ValueError("At least one spectrum is required for spectral evaluation.")
    squared_error = 0.0
    squared_reference = 0.0
    for spectrum_id in spectrum_ids:
        error, scale = _spectral_squares(predictions[spectrum_id], references[spectrum_id])
        squared_error += error
        squared_reference += scale
    return float(np.sqrt(squared_error / max(squared_reference, 1.0e-300)))
