
from __future__ import annotations

from typing import Any, Dict, List, Mapping, TypedDict

import numpy as np
from scipy import constants as const

from ..physics.cr_processes import require_external_density

AtomicLineDetails = TypedDict(
    "AtomicLineDetails",
    {
        "transition_id": str,
        "upper_state": str,
        "lower_state": str,
        "wavelength_nm": float,
        "upper_population_m3": float,
        "A_s-1": float,
        "Aeff_s-1": float,
        "integrated_emissivity_W_m3_sr": float,
    },
)


def gaussian_line_profile(wavelength_nm: np.ndarray, center_nm: float, fwhm_nm: float) -> np.ndarray:
    sigma = max(float(fwhm_nm) / 2.35482004503, 1.0e-6)
    y = np.exp(-0.5 * ((wavelength_nm - center_nm) / sigma) ** 2)
    # The emitter's integrated power belongs to the full line, even when the
    # observing instrument covers only part of its contour.
    return y / (sigma * np.sqrt(2.0 * np.pi))


def _photon_energy_j(wavelength_nm: float) -> float:
    if not np.isfinite(wavelength_nm) or wavelength_nm <= 0.0:
        raise ValueError("An atomic transition wavelength_nm must be finite and positive.")
    return const.h * const.c * 1.0e9 / wavelength_nm


def compile_atomic_line_bases(
    cfg: Mapping[str, Any],
    wavelength_nm: np.ndarray,
) -> Dict[str, np.ndarray]:
    """Compile static line-shape and photon-energy factors by transition id."""

    bases: Dict[str, np.ndarray] = {}
    for transition in cfg.get("transitions", []):
        wavelength = float(transition["wavelength_nm"])
        profile = transition.get("profile", {})
        shape = gaussian_line_profile(
            wavelength_nm,
            wavelength,
            float(profile.get("fwhm_nm", 0.02)),
        )
        photon_energy = _photon_energy_j(wavelength)
        scale = photon_energy / (4.0 * np.pi)
        bases[str(transition["id"])] = scale * shape
    return bases


def atomic_line_spectrum_zone(
    cfg: Dict[str, Any],
    populations_m3: Dict[str, float],
    wavelength_nm: np.ndarray,
    *,
    zone_context: Mapping[str, float],
    line_bases: Mapping[str, np.ndarray],
    radiative_rates_s_1: Mapping[str, float],
    collect_details: bool,
) -> Dict[str, Any]:
    """Assemble emission using the prepared line bases and CR radiative rates."""
    spec = np.zeros_like(wavelength_nm, dtype=float)
    line_info: List[AtomicLineDetails] = []
    zone_densities = {**zone_context, **populations_m3}
    for tr in cfg.get("transitions", []):
        transition_id = str(tr["id"])
        upper = tr["upper"]
        if upper not in zone_densities:
            raise ValueError(
                f"Transition '{transition_id}' requires a solved or externally supplied density for '{upper}'."
            )
        n_upper = require_external_density(zone_densities, upper, transition_id)
        Aeff = radiative_rates_s_1[transition_id]
        photon_rate = n_upper * Aeff
        spec += photon_rate * line_bases[transition_id]
        if collect_details:
            lam_nm = float(tr["wavelength_nm"])
            static_scale = _photon_energy_j(lam_nm) / (4.0 * np.pi)
            line_info.append(
                {
                    "transition_id": transition_id,
                    "upper_state": str(upper),
                    "lower_state": str(tr["lower"]),
                    "wavelength_nm": lam_nm,
                    "upper_population_m3": n_upper,
                    "A_s-1": float(tr["A_s-1"]),
                    "Aeff_s-1": Aeff,
                    "integrated_emissivity_W_m3_sr": float(photon_rate * static_scale),
                }
            )
    return {"spectrum": spec, "lines": line_info}
