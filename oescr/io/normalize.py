"""Configuration normalization.

These helpers apply defaults and expand YAML shorthand for the solvers.
"""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path
from typing import Any, Dict, List, Mapping

from .pathmap import get_path
from .schema import validate_document
from .species_packs import compose_species_packs
from .yaml_loader import deep_merge, resolve_path

RATIO_INFERENCE_MODES = frozenset({"ratio_diagnostic", "actinometry"})

_CASE_DEFAULTS: Dict[str, Any] = {
    "emission_mode": "physical",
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
            "auto_gain_scope": "chord",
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


def _measurement_source_paths(inv_cfg: Dict[str, Any], item: Dict[str, Any]) -> tuple[List[Path], bool]:
    """Resolve one measurement entry without assigning prediction semantics.

    The boolean identifies the singular ``file`` form.  Keeping the distinction
    makes the user contract unambiguous: singular entries use ``id`` and
    ``prediction_key``; plural entries use ``ids`` and either one shared
    ``prediction_key`` or one ``prediction_keys`` entry per file.
    """

    source_fields = [field for field in ("file", "files", "files_glob") if field in item]
    if len(source_fields) != 1:
        raise ValueError(
            "Measurement entry must define exactly one of file, files, or files_glob; "
            f"found {source_fields or 'none'}."
        )
    base_dir = Path(inv_cfg.get("__base_dir__", "."))
    if "files_glob" in item:
        pattern = Path(str(item["files_glob"]))
        if pattern.is_absolute():
            base_dir = Path(pattern.anchor)
            pattern = pattern.relative_to(base_dir)
        paths = sorted(base_dir.glob(str(pattern)))
        if not paths:
            raise ValueError(f"Measurement files_glob matched no files: {item['files_glob']}")
        return [path.resolve() for path in paths], False
    if "files" in item:
        return [
            (Path(path) if Path(path).is_absolute() else base_dir / path).resolve()
            for path in item["files"]
        ], False
    if "file" in item:
        path = Path(item["file"])
        return [(path if path.is_absolute() else base_dir / path).resolve()], True
    raise AssertionError("unreachable measurement source selection")


def _default_measurement_id(instrument_id: str, path: Path, base_dir: Path) -> str:
    """Return a checkout-independent ID when the observation supplies none.

    The generated ID uses a path
    relative to the inverse document so benchmark fingerprints do not depend on
    the machine's absolute checkout directory.  External files fall back to the
    basename; duplicate basenames are then rejected and require explicit ids.
    """

    try:
        source = path.relative_to(base_dir).as_posix()
    except ValueError:
        source = path.name
    digest = sha256(source.encode("utf-8")).hexdigest()[:10]
    stem = path.stem or "measurement"
    return f"{instrument_id}:{stem}:{digest}"


def _normalize_single_measurement_binding(
    item: Dict[str, Any],
    instrument_id: str,
    path: Path,
    base_dir: Path,
    chord_index: int,
) -> tuple[List[str], List[str]]:
    if "ids" in item or "prediction_keys" in item:
        raise ValueError("A singular measurement file uses id and prediction_key, not ids/prediction_keys.")
    ids = [str(item.get("id") or _default_measurement_id(instrument_id, path, base_dir))]
    prediction_keys = [str(item.get("prediction_key") or f"chord_{chord_index}")]
    return ids, prediction_keys


def _normalize_plural_measurement_bindings(
    item: Dict[str, Any],
    instrument_id: str,
    paths: List[Path],
    base_dir: Path,
    chord_start: int,
) -> tuple[List[str], List[str]]:
    if "id" in item:
        raise ValueError("Plural measurement files use ids, not id.")
    if "prediction_key" in item and "prediction_keys" in item:
        raise ValueError(
            "Plural measurement files accept either one shared prediction_key or "
            "an ordered prediction_keys array, not both."
        )
    ids = [str(value) for value in item.get("ids", [])]
    if not ids:
        ids = [_default_measurement_id(instrument_id, path, base_dir) for path in paths]
    if "prediction_key" in item:
        shared_prediction_key = str(item["prediction_key"])
        prediction_keys = [shared_prediction_key] * len(paths)
    else:
        prediction_keys = [str(value) for value in item.get("prediction_keys", [])]
    if not prediction_keys:
        prediction_keys = [f"chord_{chord_start + index}" for index in range(len(paths))]
    if len(ids) != len(paths):
        raise ValueError("Measurement ids must have the same number and order as the resolved files.")
    if len(prediction_keys) != len(paths):
        raise ValueError(
            "Measurement prediction_keys must have the same number and order as the resolved files."
        )
    return ids, prediction_keys


def _register_measurement_ids(
    ids: List[str],
    prediction_keys: List[str],
    seen_ids: set[str],
) -> None:
    if any(not value.strip() for value in ids):
        raise ValueError("Measurement ids must be non-empty strings.")
    if any(not value.strip() for value in prediction_keys):
        raise ValueError("Measurement prediction keys must be non-empty strings.")
    duplicate_ids = seen_ids.intersection(ids)
    if duplicate_ids:
        raise ValueError(f"Measurement ids must be globally unique; duplicates: {sorted(duplicate_ids)}")
    if len(set(ids)) != len(ids):
        raise ValueError("Measurement ids must be globally unique within a plural entry.")
    seen_ids.update(ids)


def _measurement_covariance_paths(
    inv_cfg: Dict[str, Any], item: Dict[str, Any], count: int, *, singular: bool,
) -> List[Path | None]:
    if "covariance_file" in item and "covariance_files" in item:
        raise ValueError("Measurement may declare covariance_file or covariance_files, not both.")
    if "covariance_file" in item:
        if not singular:
            raise ValueError("covariance_file requires a single measurement file entry.")
        return [resolve_path(inv_cfg, str(item["covariance_file"]))]
    if "covariance_files" in item:
        paths: List[Path | None] = [resolve_path(inv_cfg, str(value)) for value in item["covariance_files"]]
        if len(paths) != count:
            raise ValueError("covariance_files must have the same number and order as the resolved measurement files.")
        return paths
    return [None] * count


_OBSERVATION_TEXT_FIELDS = {
    "condition_id", "state_group_id", "view_id", "replicate_id", "output_basis", "output_unit",
}
_SINGULAR_OBSERVATION_FIELDS = {"view_id", "replicate_id"}


def _normalize_observation_metadata(item: Dict[str, Any], *, singular: bool) -> None:
    """Validate only the observation metadata that the caller supplied.

    Provenance is optional for numerical fitting.  Complete artifact/hash
    verification belongs to the model-ready package adapter rather than the
    core inverse configuration.  A plural entry may share condition, state,
    calibration, and unit metadata, but view/replicate identities remain
    singular so their meaning cannot depend on implicit parallel arrays.
    """

    if not singular and _SINGULAR_OBSERVATION_FIELDS.intersection(item):
        raise ValueError(
            "Plural measurement entries cannot declare scalar view_id or replicate_id; "
            "use singular entries when per-observation provenance is required."
        )
    for field in _OBSERVATION_TEXT_FIELDS.intersection(item):
        value = str(item[field]).strip()
        if not value:
            raise ValueError(f"Observation metadata field '{field}' must be non-empty.")
        item[field] = value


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
    """Expand file collections into one canonical binding per observation.

    Omitted prediction keys use ``chord_0``, ``chord_1``, ... in file order per
    instrument. Declare a shared key explicitly for repeated views.
    """

    normalized: List[Dict[str, Any]] = []
    next_chord: Dict[str, int] = {}
    seen_ids: set[str] = set()
    base_dir = Path(inv_cfg.get("__base_dir__", ".")).resolve()

    for raw_item in inv_cfg.get("measurements", []):
        item = dict(raw_item)
        instrument_id = str(item["instrument_id"])
        paths, singular = _measurement_source_paths(inv_cfg, item)
        count = len(paths)
        if count == 0:
            raise ValueError("A measurement entry must contain at least one file.")
        start = next_chord.get(instrument_id, 0)

        if singular:
            ids, prediction_keys = _normalize_single_measurement_binding(
                item,
                instrument_id,
                paths[0],
                base_dir,
                start,
            )
        else:
            ids, prediction_keys = _normalize_plural_measurement_bindings(
                item,
                instrument_id,
                paths,
                base_dir,
                start,
            )

        _normalize_observation_metadata(item, singular=singular)
        _register_measurement_ids(ids, prediction_keys, seen_ids)
        next_chord[instrument_id] = start + count
        covariance_paths = _measurement_covariance_paths(inv_cfg, item, count, singular=singular)
        shorthand_fields = {
            "file", "files", "files_glob", "id", "ids", "prediction_key", "prediction_keys",
            "covariance_file", "covariance_files",
        }
        shared = {key: value for key, value in item.items() if key not in shorthand_fields}
        for path, observation_id, prediction_key, covariance_path in zip(
            paths, ids, prediction_keys, covariance_paths, strict=True,
        ):
            observation = deep_merge(shared, {
                "file": str(path), "id": observation_id, "prediction_key": prediction_key,
            })
            if covariance_path is not None:
                observation["covariance_file"] = str(covariance_path)
            normalized.append(observation)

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
