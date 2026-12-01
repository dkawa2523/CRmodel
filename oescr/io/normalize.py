"""Configuration normalization.

These helpers apply defaults and expand YAML shorthand for the solvers.
"""

from __future__ import annotations

from typing import Any, Dict, List, Mapping

from .pathmap import get_path
from .schema import validate_document
from .species_packs import compose_species_packs
from .yaml_loader import deep_merge, resolve_path

RATIO_INFERENCE_MODES = frozenset({"ratio_diagnostic", "actinometry"})

_CASE_DEFAULTS: Dict[str, Any] = {
    "energy_grid": {"min_eV": 0.0, "max_eV": 50.0, "n_points": 800},
    "numerics": {"wavelength_refinement_factor": 1.0},
    "geometry": {"mode": "axisym_shell", "n_shells": 1},
    "plasma_state": {"metastables": {}, "radicals": {}},
    "residuals": {"mode": "off", "species_density_m3": {}},
    "wall": {"model": "none"},
}

_INVERSE_DEFAULTS: Dict[str, Any] = {
    "inference_mode": "relative_shape",
    "window_selection": {"mode": "full_spectrum"},
    "fit": {
        "objective": {
            "window_baseline_mode": "local_linear",
            "auto_gain_scope": "observation",
            "gain_prior_weight": 0.0,
            "gain_prior_sigma_log10": 1.0,
        },
        "local": {"max_nfev": 200},
        "regularization": {"smooth_arrays": []},
    },
    "measurements": [],
    "parameters": [],
    "parameter_groups": [],
    "priors": [],
}


def resolve_inverse_nuisance_flags(mode: str, objective: Mapping[str, Any]) -> dict[str, bool]:
    """Profile one gain and optional offset in relative spectrum fits."""
    relative = mode == "relative_shape"
    gain = bool(objective.get("auto_gain_fit", relative))
    return {
        "auto_gain_fit": gain,
        "auto_offset_fit": bool(objective.get("auto_offset_fit", relative and gain)),
    }


def normalize_composed_case_config(cfg: Dict[str, Any]) -> Dict[str, Any]:
    """Validate the expanded case structure and apply defaults."""
    validate_document(cfg, "case")
    normalized = deep_merge(_CASE_DEFAULTS, cfg)
    for index, transition in enumerate(normalized["transitions"]):
        transition.setdefault("id", f"transition_{index}")
    return normalized


def normalize_case_config(cfg: Dict[str, Any]) -> Dict[str, Any]:
    """Expand species packs and return the canonical case configuration.

    Use this when pack provenance is unnecessary. The forward compiler keeps
    pack provenance by composing before applying the defaults.
    """

    composed, _ = compose_species_packs(cfg)
    return normalize_composed_case_config(composed)


# ---- inverse normalization helpers -----------------------------------------------------------


def expand_parameter_groups(case_cfg: Dict[str, Any], inv_cfg: Dict[str, Any]) -> List[Dict[str, Any]]:
    explicit = list(inv_cfg.get("parameters", []))
    groups = inv_cfg.get("parameter_groups", [])
    if not groups:
        return explicit

    out = list(explicit)
    for group in groups:
        path = str(group["path"])
        try:
            values = get_path(case_cfg, path)
        except (KeyError, IndexError, TypeError, ValueError) as exc:
            raise ValueError(f"Parameter group cannot resolve array path '{path}'.") from exc
        if not isinstance(values, (list, tuple)):
            raise ValueError(f"Parameter group path '{path}' must reference an array.")
        selection = group.get("indices", "all")
        indices = range(len(values)) if selection == "all" or selection is None else [int(index) for index in selection]
        name_prefix = str(group.get("name_prefix", path.split(".")[-1]))
        scale = str(group.get("scale", "linear"))
        role = str(group.get("role", "target"))
        bounds = [float(group["bounds"][0]), float(group["bounds"][1])]
        for idx in indices:
            if not 0 <= idx < len(values):
                raise ValueError(f"Parameter group path '{path}' has no element at index {idx}.")
            out.append(
                {
                    "name": f"{name_prefix}{idx}",
                    "path": f"{path}[{idx}]",
                    "scale": scale,
                    "role": role,
                    "bounds": bounds,
                }
            )
    return out


_OBSERVATION_TEXT_FIELDS = {
    "condition_id", "state_group_id", "view_id", "output_basis", "output_unit",
}


def _validate_single_inverse_state(items: List[Dict[str, Any]]) -> None:
    """Bind all observations to one condition and one shared state group."""

    condition_ids = {str(item["condition_id"]) for item in items if "condition_id" in item}
    state_group_ids = {str(item["state_group_id"]) for item in items if "state_group_id" in item}
    if len(condition_ids) > 1:
        raise ValueError(
            "One inverse run may contain only one condition_id; found "
            f"{sorted(condition_ids)}. Run conditions separately."
        )
    if len(state_group_ids) > 1:
        raise ValueError(
            "One inverse run may contain only one state_group_id; found "
            f"{sorted(state_group_ids)}. Run state-sharing hypotheses separately."
        )
    if condition_ids:
        condition_id = next(iter(condition_ids))
        for item in items:
            item.setdefault("condition_id", condition_id)
    if state_group_ids:
        state_group_id = next(iter(state_group_ids))
        for item in items:
            item.setdefault("state_group_id", state_group_id)


def normalize_measurement_bindings(inv_cfg: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Resolve file paths without inferring observation or prediction identity."""
    normalized: List[Dict[str, Any]] = []
    seen_ids: set[str] = set()
    for raw_item in inv_cfg.get("measurements", []):
        item = dict(raw_item)
        for field in ("instrument_id", "id", "prediction_key", "file"):
            if field not in item or not str(item[field]).strip():
                raise ValueError(f"Measurement binding requires a non-empty '{field}'.")
            item[field] = str(item[field]).strip()
        if item["id"] in seen_ids:
            raise ValueError(f"Measurement ids must be globally unique; duplicate: '{item['id']}'.")
        seen_ids.add(item["id"])
        for field in _OBSERVATION_TEXT_FIELDS.intersection(item):
            item[field] = str(item[field]).strip()
            if not item[field]:
                raise ValueError(f"Observation metadata field '{field}' must be non-empty.")
        item["file"] = str(resolve_path(inv_cfg, item["file"]))
        if "covariance_file" in item:
            item["covariance_file"] = str(resolve_path(inv_cfg, item["covariance_file"]))
        normalized.append(item)
    _validate_single_inverse_state(normalized)
    return normalized


def normalize_inverse_config(case_cfg: Dict[str, Any], inv_cfg: Dict[str, Any]) -> Dict[str, Any]:
    out = deep_merge(_INVERSE_DEFAULTS, inv_cfg)
    mode = str(out["inference_mode"])
    objective = out["fit"]["objective"]
    objective.update(resolve_inverse_nuisance_flags(mode, objective))
    out["measurements"] = normalize_measurement_bindings(out)
    density_observations = out.get("electron_density_observations", [])
    for observation in density_observations:
        for field in ("id", "condition_id", "state_group_id", "source"):
            if field in observation:
                observation[field] = observation[field].strip()
                if not observation[field]:
                    raise ValueError(f"Electron density observation requires a nonempty '{field}'.")
    if density_observations:
        _validate_single_inverse_state([*out["measurements"], *density_observations])
    out["parameters"] = expand_parameter_groups(case_cfg, out)
    # Groups are input shorthand. A canonical document must be safe to
    # normalize again without expanding its already materialized parameters.
    out.pop("parameter_groups", None)
    return out
