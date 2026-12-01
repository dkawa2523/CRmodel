"""Bounded residual fitting in dimensionless coordinates."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
from scipy.optimize import OptimizeResult, least_squares


def fit_bounded_residual(
    residual: Callable[[np.ndarray], np.ndarray],
    start: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    *,
    max_nfev: int,
) -> tuple[np.ndarray, OptimizeResult]:
    """Return caller coordinates and the normalized fit's termination information.

    SciPy's initial bound adjustment and step termination use absolute scales
    even with ``x_scale='jac'``. A unit interval per parameter keeps both local
    fits and conditional profiles independent of the physical units.
    """
    span = upper - lower

    def coordinates(unit: np.ndarray) -> np.ndarray:
        return lower + span * unit

    result = least_squares(
        lambda unit: residual(coordinates(unit)),
        (start - lower) / span,
        bounds=(np.zeros_like(lower), np.ones_like(upper)),
        x_scale="jac",
        max_nfev=max_nfev,
    )
    return coordinates(result.x), result
