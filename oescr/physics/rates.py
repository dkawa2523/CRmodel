from __future__ import annotations

from abc import abstractmethod
from dataclasses import asdict, dataclass
from typing import Any, Dict, Mapping

import numpy as np
from scipy import constants as const

from ..data.cross_section_db import CrossSection, CrossSectionLibrary
from ..io.yaml_loader import resolve_path
from ..plugins import PluginBase, PluginRegistry

REACTION_RATE_PLUGINS: PluginRegistry["ReactionRatePlugin"] = PluginRegistry("reaction_rate")
_VELOCITY_PER_SQRT_EV = np.sqrt(2.0 * const.e / const.m_e)
_QUADRATURE_NODES, _QUADRATURE_WEIGHTS = np.polynomial.legendre.leggauss(4)
_THRESHOLD_NODES, _THRESHOLD_WEIGHTS = np.polynomial.legendre.leggauss(8)
# In the surrogate coordinate the cross section is proportional to y*exp(1-y).
# Beyond the last knot even that dimensionless shape underflows in float64.
_THRESHOLD_KNOTS = np.arange(0.0, 769.0, 2.0)


@dataclass(frozen=True)
class CrossSectionCoverage:
    path: str
    sha256: str
    data_min_eV: float
    data_max_eV: float
    covered_probability: float
    probability_below_data: float
    probability_above_data: float
    probability_below_threshold: float
    uncovered_probability: float
    threshold_eV: float | None
    lower_extrapolation: str
    metadata: Dict[str, str]

    def as_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _zero_below_threshold_boundary(cross_section: CrossSection) -> float | None:
    mode = str(cross_section.metadata.get("lower_extrapolation", "uncovered")).strip()
    if mode == "uncovered":
        return None
    if mode != "zero_below_threshold":
        raise ValueError(f"Cross section '{cross_section.path}' has unsupported lower_extrapolation '{mode}'.")
    raw_threshold = cross_section.metadata.get("threshold_eV")
    if raw_threshold is None:
        raise ValueError(
            f"Cross section '{cross_section.path}' declares zero_below_threshold but has no threshold_eV metadata."
        )
    threshold_eV = float(raw_threshold)
    data_min_eV = float(cross_section.energy_eV[0])
    if not np.isfinite(threshold_eV) or threshold_eV < 0.0:
        raise ValueError(f"Cross section '{cross_section.path}' threshold_eV must be finite and nonnegative.")
    if not np.isclose(threshold_eV, data_min_eV, rtol=0.0, atol=1.0e-12):
        raise ValueError(f"Cross section '{cross_section.path}' threshold_eV must equal its first tabulated energy.")
    if float(cross_section.sigma_m2[0]) != 0.0:
        raise ValueError(f"Cross section '{cross_section.path}' zero_below_threshold requires zero sigma at threshold.")
    return threshold_eV


@dataclass(frozen=True)
class _TabulatedRate:
    cross_section: CrossSection
    threshold_eV: float | None
    weights: np.ndarray


def _interval_knots(grid: np.ndarray, lower: float, upper: float) -> np.ndarray:
    """Clip a piecewise-linear grid to an interval, retaining both exact ends."""

    lower = max(lower, float(grid[0]))
    upper = min(upper, float(grid[-1]))
    if lower >= upper:
        return np.empty(0)
    return np.concatenate(([lower], grid[(grid > lower) & (grid < upper)], [upper]))


def _rate_weights(
    eedf_grid: np.ndarray, knots: np.ndarray, cross_section: CrossSection
) -> np.ndarray:
    """Compile ∫ v(E) σ(E) f(E) dE as weights on the EEDF sample values."""

    speed_coordinate = np.sqrt(knots)
    lower, upper = speed_coordinate[:-1], speed_coordinate[1:]
    half_width = (upper - lower) / 2.0
    # In x = sqrt(E), v(E)dE is proportional to x²dx. Each interpolated
    # factor is linear in E = x², so the polynomial degree is at most six.
    x = lower[:, None] + half_width[:, None] * (_QUADRATURE_NODES + 1.0)
    nodes = np.square(x).ravel()
    weights = (2.0 * _VELOCITY_PER_SQRT_EV * np.square(x) * half_width[:, None] * _QUADRATURE_WEIGHTS).ravel()
    weights *= np.interp(nodes, cross_section.energy_eV, cross_section.sigma_m2)
    return _weights_on_eedf_grid(eedf_grid, nodes, weights)


def _weights_on_eedf_grid(eedf_grid: np.ndarray, nodes: np.ndarray, weights: np.ndarray) -> np.ndarray:
    left = np.clip(np.searchsorted(eedf_grid, nodes) - 1, 0, len(eedf_grid) - 2)
    fraction = (nodes - eedf_grid[left]) / (eedf_grid[left + 1] - eedf_grid[left])
    return np.bincount(left, weights * (1.0 - fraction), minlength=len(eedf_grid)) + np.bincount(
        left + 1, weights * fraction, minlength=len(eedf_grid)
    )


def _threshold_rate_weights(energy_eV: np.ndarray, threshold_eV: float, width_eV: float) -> np.ndarray:
    """Integrate the surrogate on its own scale and the EEDF's linear segments."""
    with np.errstate(over="ignore"):
        scaled_eedf = (energy_eV - threshold_eV) / width_eV
    knots = _interval_knots(
        np.union1d(scaled_eedf, _THRESHOLD_KNOTS), max(scaled_eedf[0], 0.0),
        min(scaled_eedf[-1], _THRESHOLD_KNOTS[-1]),
    )
    if not knots.size:
        return np.zeros_like(energy_eV)

    # In sqrt(y) the electron speed is smooth even at a zero-energy threshold.
    root = np.sqrt(knots)
    half_width = (np.diff(root) / 2.0)[:, None]
    x = root[:-1, None] + half_width * (_THRESHOLD_NODES + 1.0)
    y = np.square(x)
    nodes = threshold_eV + width_eV * y
    shape = y * np.exp(1.0 - y)
    weights = (2.0 * width_eV * x * half_width * _THRESHOLD_WEIGHTS
               * _VELOCITY_PER_SQRT_EV * np.sqrt(nodes) * shape)
    return _weights_on_eedf_grid(energy_eV, nodes.ravel(), weights.ravel())


class ReactionRatePlugin(PluginBase):
    @abstractmethod
    def rate(self, rate_calc: "RateCalculator", spec: Mapping[str, Any], eedf_pdf: np.ndarray) -> float:
        raise NotImplementedError


class _CrossSectionFileRatePlugin(ReactionRatePlugin):
    kind = "cross_section_file"
    description = "Rate coefficient from an external CSV cross section table."
    config_schema = {
        "type": "object",
        "required": ["kind", "cross_section_file"],
        "properties": {
            "kind": {"const": "cross_section_file"},
            "cross_section_file": {"type": "string", "minLength": 1},
        },
        "additionalProperties": True,
    }

    def rate(self, rate_calc: "RateCalculator", spec: Mapping[str, Any], eedf_pdf: np.ndarray) -> float:
        return rate_calc.rate_from_cross_section_file(str(spec["cross_section_file"]), eedf_pdf)


class _ThresholdModelRatePlugin(ReactionRatePlugin):
    kind = "threshold_model"
    description = "Analytic threshold surrogate for excitation or ionization rates."
    config_schema = {
        "type": "object",
        "required": ["kind", "threshold_eV", "sigma_peak_m2", "epeak_eV"],
        "properties": {
            "kind": {"const": "threshold_model"},
            "threshold_eV": {"type": "number", "minimum": 0},
            "sigma_peak_m2": {"type": "number", "minimum": 0},
            "epeak_eV": {"type": "number", "minimum": 0},
        },
        "additionalProperties": False,
    }

    def _validate_semantics(self, cfg: Mapping[str, Any]) -> None:
        threshold, peak = float(cfg["threshold_eV"]), float(cfg["epeak_eV"])
        if not np.all(np.isfinite([threshold, peak, float(cfg["sigma_peak_m2"])])):
            raise ValueError("Threshold surrogate parameters must be finite.")
        self._validate_peak_order(threshold, peak)

    @staticmethod
    def _validate_peak_order(threshold: float, peak: float) -> None:
        if peak < threshold:
            raise ValueError("Threshold surrogate requires epeak_eV >= threshold_eV.")

    def validate_parameter_box(self, lower: Mapping[str, Any], upper: Mapping[str, Any]) -> None:
        super().validate_parameter_box(lower, upper)
        self._validate_peak_order(float(upper["threshold_eV"]), float(lower["epeak_eV"]))

    def rate(self, rate_calc: "RateCalculator", spec: Mapping[str, Any], eedf_pdf: np.ndarray) -> float:
        return rate_calc.rate_from_threshold_model(
            eedf_pdf,
            float(spec["threshold_eV"]),
            float(spec["sigma_peak_m2"]),
            float(spec["epeak_eV"]),
        )


class _ConstantRatePlugin(ReactionRatePlugin):
    kind = "constant"
    description = "User-specified constant rate coefficient."
    config_schema = {
        "type": "object",
        "required": ["kind", "coefficient_m3_s"],
        "properties": {
            "kind": {"const": "constant"},
            "coefficient_m3_s": {"type": "number", "minimum": 0},
        },
        "additionalProperties": False,
    }

    def rate(self, rate_calc: "RateCalculator", spec: Mapping[str, Any], eedf_pdf: np.ndarray) -> float:
        return float(spec["coefficient_m3_s"])


REACTION_RATE_PLUGINS.register(_CrossSectionFileRatePlugin())
REACTION_RATE_PLUGINS.register(_ThresholdModelRatePlugin())
REACTION_RATE_PLUGINS.register(_ConstantRatePlugin())


@dataclass
class RateCalculator:
    energy_eV: np.ndarray
    cs_library: CrossSectionLibrary

    def __post_init__(self) -> None:
        energy = np.array(self.energy_eV, dtype=float, copy=True)
        if (
            energy.ndim != 1
            or energy.size < 2
            or not np.all(np.isfinite(energy))
            or energy[0] < 0.0
            or np.any(np.diff(energy) <= 0.0)
        ):
            raise ValueError("Rate energy grid requires at least two finite, nonnegative, strictly increasing points.")
        energy.flags.writeable = False
        self.energy_eV = energy
        self._tabulated_rates: dict[str, _TabulatedRate] = {}
        self._threshold_rates: dict[tuple[float, float], np.ndarray] = {}
        self._rate_plugins = {kind: REACTION_RATE_PLUGINS.get(kind) for kind in REACTION_RATE_PLUGINS.list_kinds()}

    def rate_from_spec(
        self, spec: Mapping[str, Any], eedf_pdf: np.ndarray, *, validate: bool = True,
    ) -> float:
        kind = str(spec["kind"])
        try:
            plugin = self._rate_plugins[kind]
        except KeyError as exc:
            raise ValueError(f"Unknown reaction-rate plugin '{kind}'.") from exc
        if validate:
            plugin.validate_config(spec)
        return plugin.rate(self, spec, eedf_pdf)

    @property
    def electron_velocity_m_s(self) -> np.ndarray:
        energy_J = np.maximum(self.energy_eV, 0.0) * const.e
        return np.sqrt(2.0 * energy_J / const.m_e)

    def rate_from_cross_section_file(self, path: str, eedf_pdf: np.ndarray) -> float:
        """Integrate the interpolated rate kernel on the supported energy overlap."""

        return float(self._tabulated_rate(path).weights @ eedf_pdf)

    def _tabulated_rate(self, path: str) -> _TabulatedRate:
        if path not in self._tabulated_rates:
            cs = self.cs_library.load(path)
            threshold_eV = _zero_below_threshold_boundary(cs)
            knots = _interval_knots(
                np.union1d(self.energy_eV, cs.energy_eV),
                max(self.energy_eV[0], cs.energy_eV[0]),
                min(self.energy_eV[-1], cs.energy_eV[-1]),
            )
            weights = _rate_weights(self.energy_eV, knots, cs)
            self._tabulated_rates[path] = _TabulatedRate(cs, threshold_eV, weights)
        return self._tabulated_rates[path]

    def cross_section_coverage(self, path: str, eedf_pdf: np.ndarray) -> CrossSectionCoverage:
        rate = self._tabulated_rate(path)
        cs = rate.cross_section
        data_min, data_max = cs.energy_range_eV
        threshold_eV = rate.threshold_eV
        below_knots = _interval_knots(self.energy_eV, self.energy_eV[0], data_min)
        above_knots = _interval_knots(self.energy_eV, data_max, self.energy_eV[-1])
        below_probability = float(np.trapezoid(np.interp(below_knots, self.energy_eV, eedf_pdf), below_knots))
        above_probability = float(np.trapezoid(np.interp(above_knots, self.energy_eV, eedf_pdf), above_knots))
        uncovered = above_probability + (below_probability if threshold_eV is None else 0.0)

        return CrossSectionCoverage(
            path=cs.path,
            sha256=cs.sha256,
            data_min_eV=data_min,
            data_max_eV=data_max,
            covered_probability=max(0.0, float(np.trapezoid(eedf_pdf, self.energy_eV)) - uncovered),
            probability_below_data=below_probability,
            probability_above_data=above_probability,
            probability_below_threshold=below_probability if threshold_eV is not None else 0.0,
            uncovered_probability=uncovered,
            threshold_eV=threshold_eV,
            lower_extrapolation=("zero_below_threshold" if threshold_eV is not None else "uncovered"),
            metadata=dict(cs.metadata),
        )

    def rate_from_threshold_model(
        self,
        eedf_pdf: np.ndarray,
        threshold_eV: float,
        sigma_peak_m2: float,
        epeak_eV: float,
    ) -> float:
        width = max(epeak_eV - threshold_eV, 1.0e-3)
        key = (threshold_eV, width)
        if key not in self._threshold_rates:
            self._threshold_rates[key] = _threshold_rate_weights(self.energy_eV, threshold_eV, width)
        return float(sigma_peak_m2 * (self._threshold_rates[key] @ eedf_pdf))


def resolve_reaction_rate_spec(
    rxn: Mapping[str, Any],
    *,
    case_cfg: Mapping[str, Any] | None = None,
) -> Dict[str, Any]:
    rate_fields = [
        name for name in ("rate_model", "cross_section_file", "threshold_model", "coefficient_m3_s") if name in rxn
    ]
    if len(rate_fields) != 1:
        reaction_id = rxn.get("id", "<unknown>")
        raise ValueError(
            f"Reaction '{reaction_id}' must define exactly one rate source "
            "(rate_model, cross_section_file, threshold_model, or coefficient_m3_s)."
        )
    if "rate_model" in rxn:
        spec = dict(rxn["rate_model"])
        if "kind" not in spec:
            raise ValueError(f"Reaction '{rxn.get('id', '<unknown>')}' rate_model requires a 'kind'.")
    elif "cross_section_file" in rxn:
        spec = {"kind": "cross_section_file", "cross_section_file": rxn["cross_section_file"]}
    elif "threshold_model" in rxn:
        spec = {**dict(rxn["threshold_model"]), "kind": "threshold_model"}
    else:
        spec = {"kind": "constant", "coefficient_m3_s": float(rxn["coefficient_m3_s"])}
    if case_cfg is not None and "cross_section_file" in spec:
        spec["cross_section_file"] = str(resolve_path(case_cfg, str(spec["cross_section_file"])))
    return spec


def reaction_rate_coefficient(
    rate_calc: RateCalculator,
    rxn: Mapping[str, Any],
    eedf_pdf: np.ndarray,
    *,
    validate: bool = True,
    case_cfg: Mapping[str, Any] | None = None,
) -> float:
    spec = resolve_reaction_rate_spec(rxn, case_cfg=case_cfg)
    return reaction_rate_from_spec(rate_calc, spec, eedf_pdf, validate=validate)


def reaction_rate_from_spec(
    rate_calc: RateCalculator,
    spec: Mapping[str, Any],
    eedf_pdf: np.ndarray,
    *,
    validate: bool = True,
) -> float:
    """Evaluate an already-normalized electron-impact rate specification."""

    return rate_calc.rate_from_spec(spec, eedf_pdf, validate=validate)
