"""User-facing records for measured and fitted spectra."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np


@dataclass(frozen=True)
class SpectralFit:
    """One observation aligned with its final model prediction."""

    instrument_id: str
    observation_id: str
    prediction_key: str
    output_basis: str
    output_unit: str
    wavelength_nm: np.ndarray
    measured: np.ndarray
    predicted: np.ndarray
    sigma: np.ndarray | None
    used_for_fit: np.ndarray
    pixel_status: np.ndarray | None = None
    pixel_width_nm: np.ndarray | None = None
    windows: list[dict[str, Any]] = field(default_factory=list)
    detector_indices: np.ndarray | None = None
    valid_pixels: np.ndarray | None = None
    used_for_score: np.ndarray | None = None
    ratio_pairs_used: list[str] | None = None

    @property
    def residual(self) -> np.ndarray:
        """Return the unweighted model-minus-measurement residual."""

        return self.predicted - self.measured

    def selected_pixel_comparison(self) -> dict[str, float | int | None]:
        """Describe the selected pixels in physical signal units, outside the fit objective."""

        measured = self.measured[self.used_for_fit]
        residual = self.residual[self.used_for_fit]
        scale = float(np.linalg.norm(measured))
        return {
            "selected_count": int(measured.size),
            "total_count": int(self.measured.size),
            "rmse": float(np.sqrt(np.mean(residual**2))) if measured.size else None,
            "relative_l2": float(np.linalg.norm(residual) / scale) if scale > 0.0 else None,
        }
