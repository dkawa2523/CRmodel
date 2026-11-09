from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any, Dict, Sequence

import numpy as np

_DIFFERENCE_STEP = np.cbrt(np.finfo(float).eps)
_RANK_RTOL = 1.0e-8
_RANK_FLOOR = 1.0e-8


class DerivativeUnavailable(RuntimeError):
    """The fitted residual is valid, but no nearby perturbation is evaluable."""


def _bounded_derivative(
    evaluate: Callable[[int, float], np.ndarray],
    column: int,
    value: float,
    lower: float,
    upper: float,
    base: np.ndarray,
) -> np.ndarray:
    span = upper - lower
    local_scale = max(abs(value), min(1.0, span))
    step = min(_DIFFERENCE_STEP * local_scale, 0.25 * span)
    room_left = value - lower
    room_right = upper - value
    if min(room_left, room_right) >= step:
        first, second = value - step, value + step
    else:
        bound = upper if room_right >= room_left else lower
        reach = np.clip(bound - value, -2.0 * step, 2.0 * step)
        second = np.clip(value + reach, lower, upper)
        first = value + (second - value) / 2.0

    samples: list[tuple[float, np.ndarray]] = []
    attempted: set[float] = {value}
    failure: ValueError | None = None

    def probe(point: float) -> None:
        nonlocal failure
        if point in attempted:
            return
        attempted.add(point)
        try:
            shifted = evaluate(column, point)
        except ValueError as exc:
            failure = exc
            return
        if shifted.shape != base.shape:
            raise ValueError("The residual shape must remain fixed during differentiation.")
        if not np.all(np.isfinite(shifted)):
            failure = ValueError("The perturbed residual contains non-finite values.")
            return
        samples.append((point, (shifted - base) / (point - value)))

    probe(first)
    probe(second)
    if not samples:
        # Coupled physical constraints can be tighter than the scalar bounds.
        probe(max(value - step / 2.0, lower))
        probe(min(value + step / 2.0, upper))
    if not samples:
        raise DerivativeUnavailable(
            f"No valid perturbation for optimizer coordinate {column} at {value:.12g}."
        ) from failure
    if len(samples) == 1:
        probe(value + (samples[0][0] - value) / 2.0)
    if len(samples) == 1:
        return samples[0][1]

    (first, first_secant), (second, secant) = samples
    # This form also accounts for rounding of the perturbations themselves.
    return first_secant + (value - first) / (second - first) * (secant - first_secant)


def residual_jacobian(
    residual: Callable[[np.ndarray], np.ndarray],
    x: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
) -> np.ndarray:
    """Differentiate in optimizer coordinates using valid bounded perturbations."""

    base = residual(x)
    if not np.all(np.isfinite(base)):
        raise ValueError("The base residual contains non-finite values.")
    jacobian = np.zeros((base.size, x.size))

    def evaluate(column: int, value: float) -> np.ndarray:
        point = x.copy()
        point[column] = value
        return residual(point)

    for column, value in enumerate(x):
        jacobian[:, column] = _bounded_derivative(evaluate, column, value, lower[column], upper[column], base)
    return jacobian


@dataclass(frozen=True)
class JacobianModes:
    singular_values: np.ndarray
    right_vectors: np.ndarray
    threshold: float
    rank: int

    def unresolved(self) -> np.ndarray:
        """Find coordinates with more than roundoff-sized overlap with the null space."""
        return np.linalg.norm(self.right_vectors[self.rank:], axis=0) > np.sqrt(np.finfo(float).eps)

    def unresolved_names(self, names: Sequence[str]) -> list[str]:
        return [name for name, unresolved in zip(names, self.unresolved(), strict=True) if unresolved]


def jacobian_modes(matrix: np.ndarray, *, rank_atol: float = 0.0) -> JacobianModes:
    """Decompose without forming normal equations or a square basis in pixel space."""
    n_parameters = matrix.shape[1]
    _, compact, right_vectors = np.linalg.svd(matrix, full_matrices=matrix.shape[0] < n_parameters)
    singular_values = np.zeros(n_parameters, dtype=float)
    singular_values[: len(compact)] = compact
    largest = float(singular_values[0]) if n_parameters else 0.0
    threshold = max(largest * _RANK_RTOL, rank_atol, _RANK_FLOOR)
    rank = int(np.count_nonzero(singular_values > threshold))
    return JacobianModes(singular_values, right_vectors, threshold, rank)


def _project_target_jacobian(target: np.ndarray, nuisance: np.ndarray) -> np.ndarray:
    """Remove measurement-space directions explained by explicit nuisance parameters."""
    # Projection depends on directions, irrespective of their units or amplitudes.
    norms = np.linalg.norm(nuisance, axis=0)
    active = norms > _RANK_FLOOR
    left_vectors, values, _ = np.linalg.svd(nuisance[:, active] / norms[active], full_matrices=False)
    largest = float(values[0]) if values.size else 0.0
    basis = left_vectors[:, values > max(largest * _RANK_RTOL, _RANK_FLOOR)]
    return target - basis @ (basis.T @ target)


def _describe_modes(matrix: np.ndarray, modes: JacobianModes, names: Sequence[str]) -> Dict[str, Any]:
    values = modes.singular_values
    count = matrix.shape[1]
    condition = float(values[0] / values[-1]) if count and modes.rank == count else float("inf")
    return {
        "singular_values": values.tolist(),
        "singular_directions": [
            {
                names[column]: float(vector[column])
                for column in np.argsort(np.abs(vector))[::-1][:5]
                if abs(float(vector[column])) > 1.0e-12
            }
            for vector in modes.right_vectors
        ],
        "parameter_column_norms": dict(zip(names, np.linalg.norm(matrix, axis=0).tolist(), strict=True)),
        "unresolved_parameters": modes.unresolved_names(names),
        "condition_number": condition,
        "rank_estimate": modes.rank,
        "rank_threshold": modes.threshold,
        "n_observations": matrix.shape[0],
        "n_parameters": count,
    }


def analyze_measurement_jacobian(
    matrix: np.ndarray,
    *,
    parameter_names: Sequence[str],
    parameter_roles: Sequence[str],
    parameter_scales: np.ndarray,
    detailed: bool,
) -> tuple[JacobianModes | None, set[str], Dict[str, Any] | None]:
    """Determine target support and describe the scaled modes when auditing."""
    scaled = matrix * parameter_scales
    nuisance = np.asarray(parameter_roles) == "nuisance"
    has_nuisance = bool(np.any(nuisance))
    full = jacobian_modes(scaled) if detailed or not has_nuisance else None
    report = None
    if detailed:
        assert full is not None
        report = _describe_modes(scaled, full, parameter_names)
        report["basis"] = "measurement_data_only"
        report["parameter_scales_opt_space"] = dict(zip(parameter_names, parameter_scales.tolist(), strict=True))
    if has_nuisance:
        target_names = [name for name, is_nuisance in zip(parameter_names, nuisance, strict=True) if not is_nuisance]
        target_jacobian = scaled[:, ~nuisance]
        projected = _project_target_jacobian(target_jacobian, scaled[:, nuisance])
        # A tolerance based on the remainder alone can turn cancellation into signal.
        target_scale = float(np.max(np.linalg.norm(target_jacobian, axis=0), initial=0.0))
        target = jacobian_modes(projected, rank_atol=_RANK_RTOL * target_scale)
        if report is not None:
            report["projected_target"] = _describe_modes(projected, target, target_names)
        unresolved = target.unresolved_names(target_names)
    else:
        assert full is not None
        unresolved = full.unresolved_names(parameter_names)
    return full, set(unresolved), report
