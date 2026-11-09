
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict

import numpy as np

from ..io.pathmap import get_path, path_tokens


def _as_float_array(value: Any) -> np.ndarray:
    arr = np.asarray(value, dtype=float)
    if arr.ndim == 0:
        return arr.reshape(1)
    return arr.reshape(-1)


def _broadcast_prior_array(value: Any, target_shape: tuple[int, ...], field_name: str) -> np.ndarray:
    arr = np.asarray(value, dtype=float)
    if arr.ndim == 0:
        return np.full(target_shape, float(arr), dtype=float)
    if arr.shape != target_shape:
        raise ValueError(f"Prior field '{field_name}' shape {arr.shape} does not match target shape {target_shape}")
    return arr.astype(float, copy=False)


@dataclass(frozen=True)
class _Prior:
    path: str
    logarithmic: bool
    mean: np.ndarray
    sigma: np.ndarray

    def values(self, case_cfg: Dict[str, Any]) -> np.ndarray:
        values = _as_float_array(get_path(case_cfg, self.path))
        if self.logarithmic:
            if np.any(values <= 0.0):
                raise ValueError(f"Log-Gaussian prior '{self.path}' requires positive target values.")
            values = np.log10(values)
        return (values - self.mean) / self.sigma


@dataclass(frozen=True)
class _Smoothing:
    array_path: str | None
    paths: tuple[str, ...]
    order: int
    factor: float

    def values(self, case_cfg: Dict[str, Any]) -> np.ndarray:
        return self.factor * np.diff(_smoothing_values(case_cfg, self.array_path, self.paths), n=self.order)


def _smoothing_values(case_cfg: Dict[str, Any], array_path: str | None, paths: tuple[str, ...]) -> np.ndarray:
    if array_path is not None:
        return np.asarray(get_path(case_cfg, array_path), dtype=float)
    return np.asarray([get_path(case_cfg, path) for path in paths], dtype=float)


@dataclass(frozen=True)
class PreparedConstraints:
    priors: tuple[_Prior, ...]
    smoothing: tuple[_Smoothing, ...]

    def residuals(self, case_cfg: Dict[str, Any]) -> list[float]:
        return [
            value
            for constraint in (*self.priors, *self.smoothing)
            for value in constraint.values(case_cfg).tolist()
        ]


def _prepare_priors(case_cfg: Dict[str, Any], inverse_cfg: Dict[str, Any]) -> tuple[_Prior, ...]:
    priors = []
    for prior in inverse_cfg.get("priors", []):
        path = str(prior["path"])
        values = _as_float_array(get_path(case_cfg, path))
        kind = prior.get("type", "gaussian")
        if kind not in {"gaussian", "log_gaussian"}:
            raise ValueError(f"Unsupported prior type: {kind}")
        logarithmic = kind == "log_gaussian"
        mean_key, sigma_key = ("mean_log10", "sigma_log10") if logarithmic else ("mean", "sigma")
        if mean_key not in prior or sigma_key not in prior:
            raise ValueError(f"Prior '{path}' requires {mean_key} and {sigma_key}.")
        mean = _broadcast_prior_array(prior[mean_key], values.shape, mean_key)
        sigma = _broadcast_prior_array(prior[sigma_key], values.shape, sigma_key)
        if np.any(~np.isfinite(values)) or np.any(~np.isfinite(mean)) or np.any(~np.isfinite(sigma) | (sigma <= 0.0)):
            raise ValueError(f"Prior '{path}' requires finite target and mean values and a finite positive sigma.")
        if logarithmic and np.any(values <= 0.0):
            raise ValueError(f"Log-Gaussian prior '{path}' requires positive target values.")
        if logarithmic:
            path_parts = path_tokens(path)
            for parameter in inverse_cfg.get("parameters", []):
                target = str(parameter["path"])
                if path_tokens(target)[:len(path_parts)] == path_parts and float(parameter["bounds"][0]) <= 0.0:
                    raise ValueError(f"Log-Gaussian prior '{path}' requires positive bounds for '{target}'.")
        priors.append(_Prior(path, logarithmic, mean, sigma))
    return tuple(priors)


def prepare_constraints(case_cfg: Dict[str, Any], inverse_cfg: Dict[str, Any]) -> PreparedConstraints:
    """Bind priors and the smoothing scale to the starting case once."""
    smoothing = []
    for regularizer in inverse_cfg.get("fit", {}).get("regularization", {}).get("smooth_arrays", []):
        array_path = regularizer.get("path")
        paths = tuple(regularizer.get("paths", ()))
        if bool(array_path) == bool(paths):
            raise ValueError("Regularization requires exactly one target path or ordered paths.")
        target = array_path if array_path else ", ".join(paths)
        values = _smoothing_values(case_cfg, array_path, paths)
        order = int(regularizer.get("order", 2))
        weight = float(regularizer["weight"])
        if order not in {1, 2} or values.ndim != 1 or len(values) <= order or np.any(~np.isfinite(values)):
            raise ValueError(f"Regularization target '{target}' requires more than {order} finite array values.")
        if not np.isfinite(weight) or weight < 0.0:
            raise ValueError(f"Regularization target '{target}' requires a finite non-negative weight.")
        if weight == 0.0:
            continue
        # Use a fixed reference amplitude. A zero starting profile can use the
        # declared parameter bounds to set the scale before evaluating any fit.
        scale = float(np.max(np.abs(values)))
        if scale == 0.0:
            targets = tuple(path_tokens(path) for path in ((array_path,) if array_path else paths))
            scale = max(
                (max(abs(float(bound)) for bound in parameter["bounds"])
                 for parameter in inverse_cfg.get("parameters", [])
                 if any(path_tokens(str(parameter["path"]))[:len(parts)] == parts for parts in targets)),
                default=1.0,
            )
        smoothing.append(_Smoothing(array_path, paths, order, float(np.sqrt(weight)) / scale))
    return PreparedConstraints(_prepare_priors(case_cfg, inverse_cfg), tuple(smoothing))
