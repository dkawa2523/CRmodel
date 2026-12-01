from __future__ import annotations

from abc import abstractmethod
from typing import Any, Dict, Mapping

import numpy as np

from ..plugins import PluginBase, PluginRegistry

THROUGHPUT_PLUGINS: PluginRegistry["ThroughputPlugin"] = PluginRegistry("throughput")


class ThroughputPlugin(PluginBase):
    def max_step_nm(self, cfg: Mapping[str, Any]) -> float | None:
        """Return the wavelength step needed to resolve this transmission curve."""
        return None

    @abstractmethod
    def evaluate(self, cfg: Mapping[str, Any], wavelength_nm: np.ndarray) -> np.ndarray:
        raise NotImplementedError


class _ConstantThroughput(ThroughputPlugin):
    kind = "constant"
    description = "Scalar throughput applied across the full wavelength range."
    config_schema = {
        "type": "object",
        "required": ["kind", "value"],
        "properties": {
            "kind": {"const": "constant"},
            "value": {"type": "number", "minimum": 0},
        },
        "additionalProperties": False,
    }

    def _validate_semantics(self, cfg: Mapping[str, Any]) -> None:
        if not np.isfinite(float(cfg["value"])):
            raise ValueError("Instrument throughput must be finite.")

    def evaluate(self, cfg: Mapping[str, Any], wavelength_nm: np.ndarray) -> np.ndarray:
        return np.full_like(wavelength_nm, float(cfg["value"]), dtype=float)


class _TabulatedThroughput(ThroughputPlugin):
    kind = "tabulated"
    description = "Interpolated wavelength-dependent throughput curve."
    config_schema = {
        "type": "object",
        "required": ["kind", "wavelength_nm", "values"],
        "properties": {
            "kind": {"const": "tabulated"},
            "wavelength_nm": {"type": "array", "items": {"type": "number"}, "minItems": 2},
            "values": {"type": "array", "items": {"type": "number", "minimum": 0}, "minItems": 2},
        },
        "additionalProperties": False,
    }

    def _validate_semantics(self, cfg: Mapping[str, Any]) -> None:
        wl = np.asarray(cfg["wavelength_nm"], dtype=float)
        val = np.asarray(cfg["values"], dtype=float)
        if len(wl) != len(val):
            raise ValueError("Tabulated throughput requires wavelength_nm and values arrays of equal length.")
        if not np.all(np.isfinite(wl) & (wl > 0.0)) or np.any(np.diff(wl) <= 0.0):
            raise ValueError("Tabulated throughput wavelength_nm must be finite, positive and strictly increasing.")
        if not np.all(np.isfinite(val)):
            raise ValueError("Tabulated throughput values must be finite.")

    def evaluate(self, cfg: Mapping[str, Any], wavelength_nm: np.ndarray) -> np.ndarray:
        wl = np.asarray(cfg["wavelength_nm"], dtype=float)
        val = np.asarray(cfg["values"], dtype=float)
        return np.interp(wavelength_nm, wl, val, left=val[0], right=val[-1])

    def max_step_nm(self, cfg: Mapping[str, Any]) -> float:
        return float(np.min(np.diff(cfg["wavelength_nm"]))) / 8.0


THROUGHPUT_PLUGINS.register(_ConstantThroughput())
THROUGHPUT_PLUGINS.register(_TabulatedThroughput())


def normalize_throughput_config(inst_cfg: Mapping[str, Any]) -> Dict[str, Any]:
    thr = inst_cfg.get("throughput", 1.0)
    if isinstance(thr, (int, float)):
        return {"kind": "constant", "value": float(thr)}
    if isinstance(thr, dict) and "kind" in thr:
        return dict(thr)
    raise ValueError("Throughput requires a scalar or a mapping with kind.")
