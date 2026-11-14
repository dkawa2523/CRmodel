
from __future__ import annotations

from math import isfinite
from typing import Any, Mapping

import numpy as np
from scipy import constants as const


def neutral_density_from_pressure(pressure_Pa: float, gas_temperature_K: float) -> float:
    if not isfinite(pressure_Pa) or pressure_Pa < 0.0:
        raise ValueError("gas_mixture.total_pressure_Pa must be finite and non-negative.")
    if not isfinite(gas_temperature_K) or gas_temperature_K <= 0.0:
        raise ValueError("gas_mixture.gas_temperature_K must be finite and positive.")
    thermal_energy = const.k * gas_temperature_K
    if thermal_energy <= 0.0:
        raise ValueError("Gas temperature is below the numerical range for neutral density.")
    density = float(pressure_Pa / thermal_energy)
    if not isfinite(density):
        raise ValueError("Neutral density implied by gas pressure and temperature must be finite.")
    return density


def resolve_external_densities(
    cfg: Mapping[str, Any], zone_count: int, *, requires_electron_density: bool,
) -> tuple[list[dict[str, float]], dict[str, str]]:
    """Resolve one owner and one density per species and zone."""

    origins = {str(state["id"]): "solved state" for state in cfg.get("states", []) if state.get("solve", True)}
    zones: list[dict[str, float]] = [{} for _ in range(zone_count)]
    electron_path = "plasma_state.ne_shells_m3"

    def add(species: str, values: Any, origin: str, *, per_zone: bool = False) -> None:
        previous = origins.get(species)
        if previous is not None:
            raise ValueError(
                f"Density species '{species}' is defined by both "
                f"'{previous}' and '{origin}'; each species must have exactly one density origin."
            )
        origins[species] = origin
        label = origin if species == "e" else f"{origin}.{species}"
        density = np.asarray(values, dtype=float)
        if density.ndim != 1 and (per_zone or density.ndim != 0):
            raise ValueError(f"{label} must be an array with one entry per zone.")
        if density.ndim == 1 and len(density) != zone_count:
            raise ValueError(f"{label} length {len(density)} does not match geometry.n_shells={zone_count}.")
        if not np.all(np.isfinite(density) & (density >= 0.0)):
            raise ValueError(f"{label} must contain finite, non-negative densities.")
        for zone, value in zip(zones, np.broadcast_to(density, (zone_count,)), strict=True):
            zone[species] = float(value)

    plasma = cfg.get("plasma_state", {})
    if "ne_shells_m3" in plasma:
        add("e", plasma["ne_shells_m3"], electron_path, per_zone=True)
    elif requires_electron_density:
        raise ValueError(f"{electron_path} is required by the selected reactions or emission bands.")
    elif "e" in origins:
        raise ValueError(f"Density species 'e' cannot be a solved state; use '{electron_path}'.")
    else:
        # Reserve the electron density key even when the case does not supply it.
        origins["e"] = electron_path

    gas = cfg.get("gas_mixture", {})
    total_neutral = neutral_density_from_pressure(
        float(gas.get("total_pressure_Pa", 1.0)), float(gas.get("gas_temperature_K", 300.0))
    )
    for species, fraction in gas.get("fractions", {}).items():
        add(str(species), float(fraction) * total_neutral, "gas_mixture.fractions")

    for section in ("radicals", "metastables"):
        for species, values in plasma.get(section, {}).items():
            add(str(species), values, f"plasma_state.{section}", per_zone=True)

    residuals = cfg.get("residuals", {})
    mode = str(residuals.get("mode", "off"))
    if mode not in {"off", "custom"}:
        raise ValueError(
            f"Unsupported residuals.mode '{mode}'; use 'off' or provide explicit densities with 'custom'."
        )
    residual_species = residuals.get("species_density_m3", {})
    if mode == "off" and residual_species:
        raise ValueError(
            "residuals.species_density_m3 must be empty when residuals.mode='off'; "
            "use mode='custom' for explicit residual densities."
        )
    for species, values in residual_species.items():
        add(str(species), values, "residuals.species_density_m3")
    return zones, {name: origins[name] for name in zones[0]}
