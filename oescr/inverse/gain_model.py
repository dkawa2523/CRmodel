from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares, lsq_linear

_PREDICTION_ROUNDOFF = 8.0 * np.finfo(float).eps


@dataclass(frozen=True)
class GainTangent:
    """Remove a group's free gain and offset directions from weighted signal changes."""

    reference: np.ndarray
    offset_direction: np.ndarray | None
    gain_direction: np.ndarray
    gain_fraction: float
    prior_fraction: float

    @classmethod
    def prepare(cls, reference: np.ndarray, offset: np.ndarray | None, gain_prior: float) -> GainTangent:
        offset_direction = None
        gain = reference.copy()
        if offset is not None:
            offset_direction = offset / np.linalg.norm(offset)
            gain -= offset_direction * (offset_direction @ gain)
        gain_norm = float(np.linalg.norm(gain))
        if gain_norm <= _PREDICTION_ROUNDOFF * np.linalg.norm(reference):
            return cls(reference, offset_direction, np.zeros_like(reference), 0.0, 0.0)
        joint_norm = np.hypot(gain_norm, gain_prior)
        return cls(reference, offset_direction, gain / gain_norm, gain_norm / joint_norm, gain_prior / joint_norm)

    def project_change(self, prediction: np.ndarray) -> tuple[np.ndarray, float]:
        change = prediction - self.reference
        if self.offset_direction is not None:
            change -= self.offset_direction * (self.offset_direction @ change)
        along_gain = float(self.gain_direction @ change)
        shape = change - self.gain_direction * along_gain
        # A finite difference can magnify representational error in otherwise
        # identical spectra. Compare the shape change to signal precision first.
        scale = np.linalg.norm(prediction) + np.linalg.norm(self.reference)
        if np.linalg.norm(shape) <= _PREDICTION_ROUNDOFF * scale:
            shape.fill(0.0)
        # In the gain/prior plane the orthogonal direction is (prior, -gain).
        # Calculate its contribution directly to avoid subtracting large gains.
        prior_component = self.prior_fraction * along_gain
        shape += self.gain_direction * (self.prior_fraction * prior_component)
        return shape, -self.gain_fraction * prior_component


def fit_nuisance_corrections(
    residual: Callable[[np.ndarray], np.ndarray],
    initial: np.ndarray,
    lower_bounds: np.ndarray,
    *,
    linear: bool,
) -> np.ndarray:
    """Fit corrections against the caller's complete, already-whitened residual."""

    if linear:
        baseline = residual(np.zeros_like(initial))
        matrix = np.column_stack([residual(direction) - baseline for direction in np.eye(len(initial))])
        coefficients, *_ = np.linalg.lstsq(matrix, -baseline, rcond=None)
        if np.all(coefficients >= lower_bounds):
            return coefficients
        result = lsq_linear(matrix, -baseline, bounds=(lower_bounds, np.inf), tol=1.0e-12)
    else:
        result = least_squares(residual, initial, bounds=(lower_bounds, np.inf), x_scale="jac", max_nfev=100)
    if not result.success:
        raise ValueError(f"Nuisance optimization failed: {result.message}")
    return result.x
