from __future__ import annotations

from abc import abstractmethod
from dataclasses import dataclass
from typing import Any, Dict, Mapping

from ..plugins import PluginBase, PluginRegistry

TRAPPING_PLUGINS: PluginRegistry["TrappingPlugin"] = PluginRegistry("trapping")


class TrappingPlugin(PluginBase):
    @abstractmethod
    def effective_A(self, A_s1: float, trapping_cfg: Mapping[str, Any], zone_context: Mapping[str, Any] | None) -> float:
        raise NotImplementedError


def escape_factor(tau0: float, model: str = "slab") -> float:
    if model != "slab":
        raise ValueError(
            f"Escape-factor geometry '{model}' is not implemented; use 'slab' or provide a dedicated plugin."
        )
    tau = max(float(tau0), 0.0)
    if tau <= 1.0e-12:
        return 1.0
    beta = (1.0 - pow(2.718281828459045, -tau)) / tau
    return float(max(min(beta, 1.0), 1.0e-6))


class _NoTrappingPlugin(TrappingPlugin):
    kind = "none"
    description = "No trapping; A_eff = A."
    config_schema = {
        "type": "object",
        "properties": {"kind": {"const": "none"}},
        "additionalProperties": False,
    }

    def effective_A(self, A_s1: float, trapping_cfg: Mapping[str, Any], zone_context: Mapping[str, Any] | None) -> float:
        return float(A_s1)


class _BetaOverridePlugin(TrappingPlugin):
    kind = "beta_override"
    description = "User-provided escape factor beta_override."
    config_schema = {
        "type": "object",
        "required": ["kind", "beta_override"],
        "properties": {
            "kind": {"const": "beta_override"},
            "beta_override": {"type": "number", "minimum": 0, "maximum": 1},
        },
        "additionalProperties": False,
    }

    def effective_A(self, A_s1: float, trapping_cfg: Mapping[str, Any], zone_context: Mapping[str, Any] | None) -> float:
        return float(A_s1) * float(trapping_cfg["beta_override"])


class _EscapeFactorPlugin(TrappingPlugin):
    kind = "escape_factor"
    description = "Slab escape-factor trapping model."
    config_schema = {
        "type": "object",
        "properties": {
            "kind": {"const": "escape_factor"},
            "tau0": {"type": "number", "minimum": 0},
            "shape": {"type": "string", "enum": ["slab"]},
        },
        "additionalProperties": False,
    }

    def effective_A(self, A_s1: float, trapping_cfg: Mapping[str, Any], zone_context: Mapping[str, Any] | None) -> float:
        tau0 = float(trapping_cfg.get("tau0", 0.0))
        shape = str(trapping_cfg.get("shape", "slab"))
        return float(A_s1) * escape_factor(tau0, model=shape)


TRAPPING_PLUGINS.register(_NoTrappingPlugin())
TRAPPING_PLUGINS.register(_BetaOverridePlugin())
TRAPPING_PLUGINS.register(_EscapeFactorPlugin())


def resolve_trapping_spec(transition: Mapping[str, Any]) -> Dict[str, Any]:
    trap = dict(transition.get("trapping", {}) or {})
    if not trap:
        return {"kind": "none"}
    if "kind" not in trap:
        raise ValueError("transition.trapping requires an explicit plugin kind.")
    return trap


@dataclass(frozen=True)
class RadiativeRate:
    transition_id: str
    coefficient_s_1: float
    trapping_spec: Mapping[str, Any]
    trapping_plugin: TrappingPlugin

    def evaluate(self, zone_context: Mapping[str, Any] | None) -> float:
        rate = float(self.trapping_plugin.effective_A(self.coefficient_s_1, self.trapping_spec, zone_context))
        if not 0.0 <= rate <= self.coefficient_s_1 < float("inf"):
            raise ValueError(
                f"Transition '{self.transition_id}' requires finite radiative rates with 0 <= Aeff <= A."
            )
        return rate


def prepare_radiative_rate(transition: Mapping[str, Any], *, validate: bool) -> RadiativeRate:
    A = float(transition["A_s-1"])
    transition_id = str(transition.get("id", "<unknown>"))
    if not 0.0 <= A < float("inf"):
        raise ValueError(f"Transition '{transition_id}' radiative rate A must be finite and non-negative.")
    spec = resolve_trapping_spec(transition)
    plugin = TRAPPING_PLUGINS.get(str(spec["kind"]))
    if validate:
        plugin.validate_config(spec)
    return RadiativeRate(transition_id, A, spec, plugin)
