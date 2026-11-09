"""Window-level model coverage and analysis-role policy.

The three declarations in this module answer independent questions:

``analysis_role``
    How the observation is used by an analysis.
``model_coverage``
    Whether the forward model represents the emitting physics.
``evidence_status``
    How strongly the window has been supported by external evidence.

Only a physically covered fit window is allowed into a plasma-state inverse
objective.  Evidence maturity is reported, but deliberately does not change
the numerical objective.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Mapping

import numpy as np


@dataclass(frozen=True)
class WindowPolicy:
    """Resolved policy for one diagnostic window."""

    analysis_role: str
    model_coverage: str
    evidence_status: str

def resolve_window_policy(window: Mapping[str, Any]) -> WindowPolicy:
    """Resolve one window without mutating its user-facing declaration.

    By default a window is eligible for a physical fit and carries illustrative
    evidence. The inverse's selection mode determines which wavelengths are fit.
    """

    analysis_role = str(window.get("analysis_role", "fit"))
    model_coverage = str(window.get("model_coverage", "physical"))
    if analysis_role == "fit" and model_coverage != "physical":
        name = str(window.get("name", "<unnamed>"))
        raise ValueError(
            f"Window '{name}' declares analysis_role='fit' but model_coverage="
            f"'{model_coverage}'; use analysis_role='score' for empirical or unmodeled windows."
        )
    return WindowPolicy(
        analysis_role=analysis_role,
        model_coverage=model_coverage,
        evidence_status=str(window.get("evidence_status", "illustrative")),
    )


def windows_for_analysis_role(
    windows: List[Dict[str, Any]],
    role: str,
) -> List[Dict[str, Any]]:
    """Select windows by their declared analysis role."""

    return [window for window in windows if resolve_window_policy(window).analysis_role == role]


def fit_windows(windows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Return only windows eligible for Te/ne/EEDF objective residuals."""

    return windows_for_analysis_role(windows, "fit")


def fit_pixel_mask(
    wavelength_nm: np.ndarray,
    windows: List[Dict[str, Any]],
) -> np.ndarray:
    """Build the union of physical-fit windows on the supplied detector centers."""

    wavelength = np.asarray(wavelength_nm, dtype=float)
    mask = np.zeros(wavelength.shape, dtype=bool)
    for window in fit_windows(windows):
        center = float(window["center_nm"])
        half_width = float(window.get("half_width_nm", 1.0))
        mask |= (wavelength >= center - half_width) & (wavelength <= center + half_width)
    return mask
