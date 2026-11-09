from __future__ import annotations

from typing import Any, Dict

import numpy as np

from .identifiability import JacobianModes


def summarize_laplace(
    modes: JacobianModes,
    param_names: list[str],
    parameter_scales: np.ndarray,
) -> Dict[str, Any]:
    """Report conditional curvature, leaving unresolved coordinates unquantified."""

    rank = modes.rank
    unresolved = modes.unresolved()

    # Projecting onto the resolved modes alone would give a fictitious zero
    # variance along the null space. Use that factor only for resolved coordinates.
    factor = parameter_scales[:, None] * (modes.right_vectors[:rank].T / modes.singular_values[:rank])
    std = np.linalg.norm(factor, axis=1)
    normalized = np.divide(factor, std[:, None], out=np.zeros_like(factor), where=std[:, None] > 0.0)
    correlation = normalized @ normalized.T

    return {
        "rank_estimate": rank,
        "rank_threshold": modes.threshold,
        "std_opt_space": {
            name: None if missing else float(value)
            for name, value, missing in zip(param_names, std, unresolved, strict=True)
        },
        "correlation_matrix": [
            [
                None if missing_row or missing_col else float(value)
                for value, missing_col in zip(row, unresolved, strict=True)
            ]
            for row, missing_row in zip(correlation, unresolved, strict=True)
        ],
        "interpretation": (
            "Local conditional curvature of the full objective, including configured priors and "
            "regularization, with the configured measurement errors and calibration model. Null-space overlap "
            "leaves uncertainty undefined. Model discrepancy, cross-section uncertainty and covariance "
            "hyperparameter uncertainty are outside this calculation."
        ),
    }
