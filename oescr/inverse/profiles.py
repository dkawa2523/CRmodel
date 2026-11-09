"""Bounded conditional profiles of the measurement-only objective."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from typing import Any

import numpy as np
from scipy.optimize import least_squares

from .params import ParameterSet

ResidualFunction = Callable[[np.ndarray], np.ndarray]


def _minimize(
    residual: ResidualFunction,
    start: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    max_nfev: int,
) -> tuple[np.ndarray, dict[str, Any]]:
    def checked(values: np.ndarray) -> np.ndarray:
        vector = np.asarray(residual(values), dtype=float)
        if vector.ndim != 1 or not np.all(np.isfinite(vector)):
            raise ValueError("A profile residual must be a finite one-dimensional vector.")
        return vector

    if not len(start):
        vector = checked(start)
        return start, {
            "success": True,
            "measurement_sum_squares": float(vector @ vector),
        }
    result = least_squares(
        checked, np.clip(start, lower, upper), bounds=(lower, upper),
        x_scale="jac", max_nfev=max_nfev,
    )
    vector = result.fun
    return result.x, {
        "success": bool(result.success),
        "message": str(result.message),
        "nfev": int(result.nfev),
        "measurement_sum_squares": float(vector @ vector),
    }


def _fit_with_fixed_parameter(
    residual: ResidualFunction,
    start: np.ndarray,
    index: int,
    value: float,
    lower: np.ndarray,
    upper: np.ndarray,
    max_nfev: int,
) -> tuple[np.ndarray, dict[str, Any]]:
    free = np.arange(start.size) != index
    template = start.copy()
    template[index] = value

    def unpack(values: np.ndarray) -> np.ndarray:
        point = template.copy()
        point[free] = values
        return point

    solution, fit = _minimize(
        lambda values: residual(unpack(values)), start[free], lower[free], upper[free], max_nfev,
    )
    return unpack(solution), fit


def _active_bounds(params: ParameterSet, x: np.ndarray) -> dict[str, str]:
    return {
        parameter.name: side
        for parameter, value in zip(params.params, x, strict=True)
        if (side := parameter.active_bound(float(value))) is not None
    }


def evaluate_parameter_profiles(
    residual: ResidualFunction,
    params: ParameterSet,
    x_start: np.ndarray,
    config: Mapping[str, Any],
) -> dict[str, Any]:
    """Reoptimize all other parameters at each requested physical coordinate.

    Use one all-free local measurement fit as the reference. A negative delta
    shows a conditional point reached a lower loss than that reference.
    """
    lower, upper = params.bounds()
    max_nfev = int(config.get("max_nfev", 100))
    reference_x, reference_fit = _minimize(residual, x_start, lower, upper, max_nfev)
    reference = {
        **reference_fit,
        "parameters": params.physical_values(reference_x),
        "active_bounds": _active_bounds(params, reference_x),
    }
    reference_cost = float(reference_fit["measurement_sum_squares"])
    indices = {parameter.name: index for index, parameter in enumerate(params.params)}
    profiles = {}
    for axis in config["parameters"]:
        name = str(axis["name"])
        index = indices[name]
        parameter = params.params[index]
        low, high = map(float, axis["range"])
        points = int(axis.get("points", 9))
        physical_grid = (
            np.geomspace(low, high, points) if parameter.scale == "log" else np.linspace(low, high, points)
        )
        reference_value = float(reference_x[index])
        grid = {reference_value, *(parameter.to_opt(value) for value in physical_grid)}

        rows = []
        for value in sorted(grid):
            is_reference = value == reference_value
            if is_reference:
                point, fit = reference_x, reference_fit
            else:
                point, fit = _fit_with_fixed_parameter(
                    residual, reference_x, index, value, lower, upper, max_nfev,
                )
            rows.append({
                "value": parameter.from_opt(value),
                "is_reference": is_reference,
                **fit,
                "delta_measurement_sum_squares": float(fit["measurement_sum_squares"]) - reference_cost,
                "conditional_parameters": params.physical_values(point),
                "active_bounds": _active_bounds(params, point),
            })
        profiles[name] = {"configured_range": [low, high], "points": rows}
    return {"basis": "measurement_data_only", "reference": reference, "profiles": profiles}
