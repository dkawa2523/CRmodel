from __future__ import annotations

from abc import abstractmethod
from typing import Any, Dict, Mapping

import numpy as np
from scipy import constants as const

from ..plugins import PluginBase, PluginRegistry

WALL_LOSS_PLUGINS: PluginRegistry["WallLossPlugin"] = PluginRegistry("wall_loss")


class WallLossPlugin(PluginBase):
    @abstractmethod
    def loss_rate(
        self,
        wall_cfg: Mapping[str, Any],
        geometry_cfg: Mapping[str, Any],
        gas_temperature_K: float,
        state_id: str,
        species: str,
        mass_amu: float | None,
    ) -> float:
        raise NotImplementedError


def cylinder_characteristic_length(radius_m: float, height_m: float) -> float:
    if not (0.0 < radius_m < np.inf and 0.0 < height_m < np.inf):
        raise ValueError("Wall-loss chamber_radius_m and chamber_height_m must be finite and positive.")
    short, long = sorted((radius_m, height_m))
    # V/A = (Rh)/(2(R+h)), evaluated without large products or sums.
    length_m = (0.5 * short) / (1.0 + short / long)
    if length_m == 0.0:
        raise ValueError("Wall-loss cylinder characteristic length is below the numerical range.")
    return length_m


def thermal_speed_m_s(mass_amu: float | None, gas_temperature_K: float) -> float:
    if mass_amu is None:
        raise ValueError("Wall-loss thermal speed requires state mass_amu; no fallback speed is assumed.")
    if not (0.0 < mass_amu < np.inf and 0.0 < gas_temperature_K < np.inf):
        raise ValueError("Wall-loss mass_amu and gas_temperature_K must be finite and positive.")
    speed_m_s = np.sqrt(8.0 * const.k / (np.pi * const.atomic_mass)) * (
        np.sqrt(gas_temperature_K) / np.sqrt(mass_amu)
    )
    if not 0.0 < speed_m_s < np.inf:
        raise ValueError("Wall-loss thermal speed is outside the numerical range.")
    return float(speed_m_s)


def resolve_gamma(wall_cfg: Mapping[str, Any], state_id: str, species: str) -> float:
    gamma_map = wall_cfg.get("gamma", {})
    if state_id in gamma_map:
        return float(gamma_map[state_id])
    if species in gamma_map:
        return float(gamma_map[species])
    return float(wall_cfg.get("gamma_default", 0.0))


class _NoWallLossPlugin(WallLossPlugin):
    kind = "none"
    description = "Disable wall-loss contribution."
    config_schema = {
        "type": "object",
        "properties": {"model": {"enum": ["none"]}},
        "additionalProperties": False,
    }

    def loss_rate(
        self,
        wall_cfg: Mapping[str, Any],
        geometry_cfg: Mapping[str, Any],
        gas_temperature_K: float,
        state_id: str,
        species: str,
        mass_amu: float | None,
    ) -> float:
        return 0.0


class _GammaThermalWallLossPlugin(WallLossPlugin):
    kind = "gamma_thermal"
    description = "Gamma-based thermal flux to walls using an effective characteristic length."
    config_schema = {
        "type": "object",
        "properties": {
            "model": {"enum": ["gamma_thermal"]},
            "characteristic_length_m": {"type": "number", "exclusiveMinimum": 0},
            "gamma_default": {"type": "number", "minimum": 0, "maximum": 1},
            "gamma": {"type": "object"},
            "thermal_flux_factor": {"type": "number", "exclusiveMinimum": 0, "maximum": 1},
        },
        "additionalProperties": False,
    }

    def loss_rate(
        self,
        wall_cfg: Mapping[str, Any],
        geometry_cfg: Mapping[str, Any],
        gas_temperature_K: float,
        state_id: str,
        species: str,
        mass_amu: float | None,
    ) -> float:
        gamma = resolve_gamma(wall_cfg, state_id, species)
        if not 0.0 <= gamma <= 1.0:
            raise ValueError(f"Wall-loss gamma for '{state_id}' must be finite and between zero and one.")
        if gamma == 0.0:
            return 0.0
        if "characteristic_length_m" in wall_cfg:
            length_m = float(wall_cfg["characteristic_length_m"])
            if not 0.0 < length_m < np.inf:
                raise ValueError("Wall-loss characteristic_length_m must be finite and positive.")
        else:
            radius_m = geometry_cfg.get("chamber_radius_m")
            height_m = geometry_cfg.get("chamber_height_m")
            if radius_m is None or height_m is None:
                raise ValueError(
                    "Active gamma_thermal wall loss requires wall.characteristic_length_m "
                    "or both geometry.chamber_radius_m and geometry.chamber_height_m."
                )
            length_m = cylinder_characteristic_length(float(radius_m), float(height_m))
        if mass_amu is None:
            raise ValueError(f"Wall loss for '{state_id}' requires state mass_amu.")
        vth = thermal_speed_m_s(mass_amu, gas_temperature_K)
        flux_factor = float(wall_cfg.get("thermal_flux_factor", 1.0))
        rate_s_1 = gamma * flux_factor * vth / length_m
        if not 0.0 < rate_s_1 < np.inf:
            raise ValueError(f"Wall loss for '{state_id}' is outside the numerical range.")
        return rate_s_1


WALL_LOSS_PLUGINS.register(_NoWallLossPlugin())
WALL_LOSS_PLUGINS.register(_GammaThermalWallLossPlugin())


def resolve_wall_model_kind(wall_cfg: Mapping[str, Any]) -> str:
    return str(wall_cfg.get("model", "none"))


def effective_wall_loss_rate_s(
    wall_cfg: Dict[str, Any],
    geometry_cfg: Dict[str, Any],
    gas_temperature_K: float,
    state_id: str,
    species: str,
    mass_amu: float | None,
    *,
    validate: bool = True,
) -> float:
    kind = resolve_wall_model_kind(wall_cfg)
    plugin = WALL_LOSS_PLUGINS.get(kind)
    if validate:
        plugin.validate_config(wall_cfg)
    return plugin.loss_rate(wall_cfg, geometry_cfg, gas_temperature_K, state_id, species, mass_amu)
