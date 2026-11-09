from __future__ import annotations

from abc import abstractmethod
from dataclasses import dataclass
from typing import Any, Dict, Mapping

import numpy as np

from ..plugins import PluginBase, PluginRegistry

EEDF_PLUGINS: PluginRegistry["EEDFPlugin"] = PluginRegistry("eedf")


@dataclass(frozen=True)
class EEDFDiagnostics:
    energy_range_eV: tuple[float, float]
    normalization: float
    mean_energy_eV: float
    upper_decile_probability: float


def summarize_eedf(energy_eV: np.ndarray, pdf: np.ndarray) -> EEDFDiagnostics:
    """Return grid-dependent EEDF checks without claiming an unobserved tail."""

    normalization = float(np.trapezoid(pdf, energy_eV))
    left, right = energy_eV[:-1], energy_eV[1:]
    # Exact first moment of the piecewise-linear density on each interval.
    mean_energy = float(np.sum((right - left) * (
        pdf[:-1] * ((2.0 / 3.0) * left + right / 3.0)
        + pdf[1:] * (left / 3.0 + (2.0 / 3.0) * right)
    ) / 2.0))
    lower, upper = float(energy_eV[0]), float(energy_eV[-1])
    cutoff = lower + 0.9 * (upper - lower)
    mask = energy_eV > cutoff
    tail_energy = np.concatenate(([cutoff], energy_eV[mask]))
    tail_pdf = np.concatenate(([np.interp(cutoff, energy_eV, pdf)], pdf[mask]))
    return EEDFDiagnostics(
        energy_range_eV=(lower, upper),
        normalization=normalization,
        mean_energy_eV=mean_energy,
        upper_decile_probability=float(np.trapezoid(tail_pdf, tail_energy)),
    )


class EEDFPlugin(PluginBase):
    @abstractmethod
    def build_pdf(self, spec: Mapping[str, Any], energy_eV: np.ndarray) -> np.ndarray:
        """Return a nonnegative energy-space PDF with unit area on the supplied grid."""
        raise NotImplementedError


def _normalize_pdf(energy_eV: np.ndarray, pdf: np.ndarray) -> np.ndarray:
    pdf = np.maximum(pdf, 0.0)
    area = np.trapezoid(pdf, energy_eV)
    if not 0.0 < area < np.inf:
        raise ValueError("EEDF normalization requires a finite, positive area.")
    return pdf / area


def maxwell_energy_pdf(energy_eV: np.ndarray, te_eV: float) -> np.ndarray:
    te = max(te_eV, 1.0e-6)
    pdf = (2.0 / np.sqrt(np.pi)) * np.sqrt(np.maximum(energy_eV, 0.0)) / (te ** 1.5)
    pdf *= np.exp(-energy_eV / te)
    return _normalize_pdf(energy_eV, pdf)


def druyvesteyn_energy_pdf(energy_eV: np.ndarray, te_eV: float) -> np.ndarray:
    te = max(te_eV, 1.0e-6)
    pdf = np.sqrt(np.maximum(energy_eV, 0.0)) * np.exp(-((energy_eV / te) ** 2))
    return _normalize_pdf(energy_eV, pdf)


def bi_maxwell_energy_pdf(
    energy_eV: np.ndarray,
    tc_eV: float,
    th_eV: float,
    hot_fraction: float,
) -> np.ndarray:
    alpha = float(np.clip(hot_fraction, 0.0, 1.0))
    pdf = (1.0 - alpha) * maxwell_energy_pdf(energy_eV, tc_eV) + alpha * maxwell_energy_pdf(
        energy_eV, th_eV
    )
    return _normalize_pdf(energy_eV, pdf)


def tabulated_energy_pdf(energy_eV: np.ndarray, input_energy_eV: np.ndarray, fE: np.ndarray) -> np.ndarray:
    """Evaluate the native normalized density, with zero outside its support.

    The evaluation points do not set the normalization or a quadrature grid.
    For integration, retain every native knot and both support endpoints.
    """

    return np.interp(energy_eV, input_energy_eV, _normalize_pdf(input_energy_eV, fE), left=0.0, right=0.0)


class _TeMaxwellPlugin(EEDFPlugin):
    kind = "te_maxwell"
    description = "Thermal Maxwellian derived from the supplied electron temperature."
    config_schema = {
        "type": "object",
        "required": ["kind", "te_eV"],
        "properties": {
            "kind": {"const": "te_maxwell"},
            "te_eV": {"type": "number", "exclusiveMinimum": 0},
        },
        "additionalProperties": False,
    }

    def _validate_semantics(self, cfg: Mapping[str, Any]) -> None:
        if not np.isfinite(float(cfg["te_eV"])):
            raise ValueError("EEDF te_eV must be finite.")

    def build_pdf(self, spec: Mapping[str, Any], energy_eV: np.ndarray) -> np.ndarray:
        return maxwell_energy_pdf(energy_eV, float(spec["te_eV"]))


class _TeDruyvesteynPlugin(_TeMaxwellPlugin):
    kind = "te_druyvesteyn"
    description = "Druyvesteyn-like thermal EEDF derived from the supplied electron temperature."
    config_schema = {
        "type": "object",
        "required": ["kind", "te_eV"],
        "properties": {
            "kind": {"const": "te_druyvesteyn"},
            "te_eV": {"type": "number", "exclusiveMinimum": 0},
        },
        "additionalProperties": False,
    }

    def build_pdf(self, spec: Mapping[str, Any], energy_eV: np.ndarray) -> np.ndarray:
        return druyvesteyn_energy_pdf(energy_eV, float(spec["te_eV"]))


class _BiMaxwellPlugin(EEDFPlugin):
    kind = "te_bimaxwell"
    description = "Two-temperature Maxwellian mixture."
    config_schema = {
        "type": "object",
        "required": ["kind", "Tc_eV", "Th_eV", "hot_fraction"],
        "properties": {
            "kind": {"type": "string"},
            "Tc_eV": {"type": "number", "exclusiveMinimum": 0},
            "Th_eV": {"type": "number", "exclusiveMinimum": 0},
            "hot_fraction": {"type": "number", "minimum": 0, "maximum": 1},
        },
        "additionalProperties": False,
    }

    def _validate_semantics(self, cfg: Mapping[str, Any]) -> None:
        if not np.isfinite([float(cfg[key]) for key in ("Tc_eV", "Th_eV", "hot_fraction")]).all():
            raise ValueError(f"Bi-Maxwell plugin '{self.kind}' requires finite parameters.")
        self._validate_temperature_order(float(cfg["Tc_eV"]), float(cfg["Th_eV"]))

    def _validate_temperature_order(self, cold: float, hot: float) -> None:
        if hot < cold:
            raise ValueError(f"Bi-Maxwell plugin '{self.kind}' requires Th_eV >= Tc_eV.")

    def validate_parameter_box(self, lower: Mapping[str, Any], upper: Mapping[str, Any]) -> None:
        super().validate_parameter_box(lower, upper)
        self._validate_temperature_order(float(upper["Tc_eV"]), float(lower["Th_eV"]))

    def build_pdf(self, spec: Mapping[str, Any], energy_eV: np.ndarray) -> np.ndarray:
        return bi_maxwell_energy_pdf(
            energy_eV,
            float(spec["Tc_eV"]),
            float(spec["Th_eV"]),
            float(spec["hot_fraction"]),
        )


class _TabulatedPlugin(EEDFPlugin):
    kind = "eedf_tabulated"
    description = "Piecewise-linear EEDF on its native energy support."
    config_schema = {
        "type": "object",
        "required": ["kind", "energy_eV", "fE"],
        "properties": {
            "kind": {"const": "eedf_tabulated"},
            "energy_eV": {"type": "array", "items": {"type": "number", "minimum": 0}, "minItems": 2},
            "fE": {"type": "array", "items": {"type": "number", "minimum": 0}, "minItems": 2},
        },
        "additionalProperties": False,
    }

    def _validate_semantics(self, cfg: Mapping[str, Any]) -> None:
        energy = np.asarray(cfg["energy_eV"], dtype=float)
        fE = np.asarray(cfg["fE"], dtype=float)
        if len(energy) != len(fE):
            raise ValueError("Tabulated EEDF requires energy_eV and fE arrays of identical length.")
        if not np.isfinite(energy).all() or not np.isfinite(fE).all() or np.any(np.diff(energy) <= 0.0):
            raise ValueError("Tabulated EEDF requires finite values and strictly increasing energy_eV.")
        if not np.any(fE > 0.0):
            raise ValueError("EEDF normalization requires a finite, positive area.")

    def build_pdf(self, spec: Mapping[str, Any], energy_eV: np.ndarray) -> np.ndarray:
        native = np.asarray(spec["energy_eV"], dtype=float)
        if (
            energy_eV.ndim != 1
            or energy_eV.size < 2
            or energy_eV[0] != native[0]
            or energy_eV[-1] != native[-1]
            or np.any(np.diff(energy_eV) <= 0.0)
            or not np.isin(native, energy_eV).all()
        ):
            raise ValueError("Tabulated EEDF integration grid must contain all native knots and match their support.")
        return tabulated_energy_pdf(energy_eV, native, np.asarray(spec["fE"], dtype=float))


EEDF_PLUGINS.register(_TeMaxwellPlugin())
EEDF_PLUGINS.register(_TeDruyvesteynPlugin())
EEDF_PLUGINS.register(_BiMaxwellPlugin())
EEDF_PLUGINS.register(_TabulatedPlugin())


def validate_energy_grid_limits(grid: Mapping[str, Any]) -> tuple[float, float]:
    """Resolve and validate energy endpoints without allocating a grid."""
    emin = float(grid.get("min_eV", 0.0))
    emax = float(grid.get("max_eV", 50.0))
    if not 0.0 <= emin < emax < np.inf:
        raise ValueError("EEDF energy grid requires finite, increasing bounds in non-negative eV.")
    return emin, emax


def build_energy_grid(cfg: Dict[str, Any]) -> np.ndarray:
    eg = cfg.get("energy_grid", {})
    emin, emax = validate_energy_grid_limits(eg)
    npts = int(eg.get("n_points", 800))
    return np.linspace(emin, emax, npts)


def tabulated_eedf_grids(cfg: Mapping[str, Any]) -> tuple[tuple[float, ...], ...] | None:
    """Return the native tabulated axes that form part of the compiled rate plan."""

    envelope = cfg["eedf"]
    if envelope["kind"] != "eedf_tabulated":
        return None
    try:
        return tuple(tuple(float(energy) for energy in zone["energy_eV"]) for zone in envelope["zones"])
    except (KeyError, TypeError, ValueError, OverflowError):
        # A malformed runtime override is incompatible and goes through full case validation.
        return None


def eedf_model_kind(cfg: Mapping[str, Any]) -> str:
    """Return the selected EEDF plugin kind for capability checks and reports."""

    return str(cfg["eedf"]["kind"])


def resolve_eedf_plugin_spec(cfg: Mapping[str, Any], zone_idx: int) -> Dict[str, Any]:
    envelope = cfg["eedf"]
    zone = envelope["zones"][zone_idx]
    if not isinstance(zone, Mapping):
        raise ValueError(f"eedf.zones[{zone_idx}] must be a mapping.")
    if "kind" in zone:
        raise ValueError(f"eedf.zones[{zone_idx}] must not define kind; select the model once in eedf.kind.")
    return {**zone, "kind": str(envelope["kind"])}


def build_eedf_for_zone(
    cfg: Mapping[str, Any], zone_idx: int, energy_eV: np.ndarray, *, plugin: EEDFPlugin | None = None,
) -> np.ndarray:
    try:
        spec = resolve_eedf_plugin_spec(cfg, zone_idx)
    except (IndexError, KeyError, TypeError) as exc:
        raise ValueError(f"EEDF configuration has no valid entry for zone {zone_idx}.") from exc
    if plugin is None:
        plugin = EEDF_PLUGINS.get(str(spec["kind"]))
    plugin.validate_config(spec)
    pdf = np.asarray(plugin.build_pdf(spec, energy_eV), dtype=float)
    if pdf.shape != energy_eV.shape or not np.all(np.isfinite(pdf) & (pdf >= 0.0)) or not np.any(pdf > 0.0):
        raise ValueError(f"EEDF '{plugin.kind}' must provide a finite, non-negative PDF on the energy grid.")
    area = float(np.trapezoid(pdf, energy_eV))
    if not np.isclose(area, 1.0, rtol=1.0e-7, atol=0.0):
        raise ValueError(f"EEDF '{plugin.kind}' PDF must integrate to one on the energy grid (got {area:g}).")
    return pdf
