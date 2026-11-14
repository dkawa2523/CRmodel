"""Structural and semantic validation for OESCR configurations.

The validation stack is intentionally layered:

- JSON Schema checks for user-facing YAML structure.
- semantic checks for cross-field consistency and plugin contracts.
"""

from __future__ import annotations

from copy import deepcopy
from typing import Any, Dict, Iterable, Mapping

import numpy as np

from ..physics.bands import BAND_EMISSION_PLUGINS, BAND_PROFILE_PLUGINS, BandEmissionPlugin, resolve_band_profile_spec
from ..physics.cr_processes import REACTION_FAMILIES, CompiledReactionProcess, compile_reaction_processes
from ..physics.eedf import EEDF_PLUGINS, resolve_eedf_plugin_spec, validate_energy_grid_limits
from ..physics.rates import REACTION_RATE_PLUGINS, resolve_reaction_rate_spec
from ..physics.residuals import resolve_external_densities
from ..physics.trapping import TRAPPING_PLUGINS, resolve_trapping_spec
from ..physics.wall import WALL_LOSS_PLUGINS, resolve_wall_model_kind
from ..plugins import PluginBase
from .normalize import RATIO_INFERENCE_MODES
from .pathmap import get_path, path_tokens, set_path
from .schema import ConfigSchemaError, validate_document


class ConfigSemanticError(ValueError):
    pass


_RATE_BAND_KINDS = {"effective_excitation_band", "electron_impact_photon_band"}


def _validate_unique_ids(items: Iterable[Mapping[str, Any]], section: str) -> None:
    seen: set[str] = set()
    for item in items:
        item_id = item["id"]
        if item_id in seen:
            raise ConfigSemanticError(f"Duplicate {section} id: {item_id}")
        seen.add(item_id)


def _check_shell_length(name: str, values: Any, expected: int) -> None:
    if not isinstance(values, (list, tuple, np.ndarray)) or (
        isinstance(values, np.ndarray) and values.ndim != 1
    ):
        raise ConfigSemanticError(f"{name} must be an array with one entry per zone.")
    n = len(values)
    if n != expected:
        raise ConfigSemanticError(f"{name} length {n} does not match geometry.n_shells={expected}.")


def prepare_case_runtime_densities(
    cfg: Mapping[str, Any], *, requires_electron_density: bool,
) -> tuple[list[dict[str, float]], dict[str, str]]:
    """Apply the same zone shape and density ownership rules to new and reused state."""
    n_shells = int(cfg.get("geometry", {}).get("n_shells", 1))
    _check_shell_length("eedf.zones", cfg.get("eedf", {}).get("zones", []), n_shells)
    try:
        return resolve_external_densities(cfg, n_shells, requires_electron_density=requires_electron_density)
    except ValueError as exc:
        raise ConfigSemanticError(str(exc)) from exc


def _validate_eedf_plugins(case_cfg: Mapping[str, Any]) -> None:
    n_shells = int(case_cfg.get("geometry", {}).get("n_shells", 1))
    for zone_idx in range(n_shells):
        spec = resolve_eedf_plugin_spec(case_cfg, zone_idx)
        EEDF_PLUGINS.validate(str(spec["kind"]), spec)


def _validate_reaction_references(
    case_cfg: Mapping[str, Any], reactions: tuple[CompiledReactionProcess, ...], external_like: set[str],
) -> None:
    states = {str(item["id"]): bool(item.get("solve", True)) for item in case_cfg.get("states", [])}
    solved_states = {state_id for state_id, solved in states.items() if solved}

    for reaction in reactions:
        reaction_id = reaction.id
        source = reaction.source_state
        target = reaction.target_state
        if source not in solved_states and source not in external_like:
            if source in states:
                detail = "is declared solve=false but has no external density"
            else:
                detail = "is not a solved state or external density"
            raise ConfigSemanticError(
                f"Reaction '{reaction_id}' source_state '{source}' {detail}."
            )
        if target is not None and target not in states and target not in external_like:
            raise ConfigSemanticError(
                f"Reaction '{reaction_id}' target_state '{target}' is not a known state or external density; "
                "omit target_state for an untracked sink."
            )
        if source not in solved_states and target not in solved_states:
            raise ConfigSemanticError(
                f"Reaction '{reaction_id}' must connect to at least one solved state."
            )
        for collider in reaction.colliders:
            if collider not in external_like:
                raise ConfigSemanticError(
                    f"Reaction '{reaction_id}' collider '{collider}' must be an externally supplied density; "
                    "coupling solved-state colliders would make the current CR system nonlinear."
                )


def _validate_transition_plugins(case_cfg: Mapping[str, Any], external_names: set[str]) -> None:
    states = {str(st["id"]): bool(st.get("solve", True)) for st in case_cfg.get("states", [])}
    for tr in case_cfg.get("transitions", []):
        wavelength = float(tr["wavelength_nm"])
        if not np.isfinite(wavelength) or wavelength <= 0.0:
            raise ConfigSemanticError(f"Transition '{tr.get('id', tr['upper'])}' wavelength_nm must be finite and positive.")
        if tr["upper"] not in states:
            raise ConfigSemanticError(f"Transition '{tr.get('id', tr['upper'])}' upper state unknown: {tr['upper']}")
        if not states[tr["upper"]] and tr["upper"] not in external_names:
            raise ConfigSemanticError(
                f"Transition '{tr.get('id', tr['upper'])}' fixed upper state '{tr['upper']}' "
                "requires an externally supplied density."
            )
        if tr["upper"] == tr["lower"]:
            raise ConfigSemanticError(
                f"Transition '{tr.get('id', tr['upper'])}' upper and lower states must differ."
            )
        lower = tr["lower"]
        terminal = tr.get("lower_is_terminal", False)
        if terminal and states.get(lower, False):
            raise ConfigSemanticError(f"Transition '{tr['id']}' cannot declare solved lower state '{lower}' terminal.")
        if lower not in states and lower not in external_names and not terminal:
            raise ConfigSemanticError(
                f"Transition '{tr['id']}' lower state '{lower}' is unknown; "
                "declare lower_is_terminal: true for an intentionally untracked state."
            )
        spec = resolve_trapping_spec(tr)
        TRAPPING_PLUGINS.validate(str(spec["kind"]), spec)
        prof = tr.get("profile")
        if prof is not None:
            if str(prof.get("kind", "gaussian")) != "gaussian":
                raise ConfigSemanticError(
                    f"Transition '{tr.get('id', tr['upper'])}' profile kind must be 'gaussian' in the current implementation."
                )
            if not 0.0 < float(prof.get("fwhm_nm", 0.02)) < np.inf:
                raise ConfigSemanticError(f"Transition '{tr['id']}' profile width must be finite and positive.")


def _validate_band_plugins(case_cfg: Mapping[str, Any], available_sources: set[str]) -> None:
    emission_mode = str(case_cfg.get("emission_mode", "physical"))
    empirical_kinds = {"effective_excitation_band", "effective_density_band"}
    empirical_ids = [
        str(band.get("id", "<unknown>"))
        for band in case_cfg.get("bands", [])
        if str(band.get("kind")) in empirical_kinds
    ]
    if empirical_ids and emission_mode != "empirical":
        raise ConfigSemanticError(
            "Legacy effective bands require emission_mode='empirical'; "
            f"affected bands: {', '.join(empirical_ids)}."
        )

    for band in case_cfg.get("bands", []):
        if str(band["kind"]) in _RATE_BAND_KINDS:
            rate_spec = resolve_reaction_rate_spec(band)
            REACTION_RATE_PLUGINS.validate(str(rate_spec["kind"]), rate_spec)
        profile = resolve_band_profile_spec(band)
        BAND_PROFILE_PLUGINS.validate(str(profile["kind"]), profile)
        src_key = band.get("source_density_key")
        if src_key not in available_sources:
            raise ConfigSemanticError(
                f"Band '{band.get('id')}' source_density_key '{src_key}' has no externally supplied density."
            )


def _validate_case_inventory(cfg: Mapping[str, Any]) -> None:
    states = cfg.get("states", [])
    if not states and not cfg.get("bands", []):
        raise ConfigSemanticError("A case must define at least one atomic state or molecular band.")

    _validate_unique_ids(cfg.get("reactions", []), "reactions")
    _validate_unique_ids(cfg.get("transitions", []), "transitions")
    _validate_unique_ids(cfg.get("bands", []), "bands")
    _validate_unique_ids(cfg.get("instruments", []), "instruments")


def _validate_gas_fractions(cfg: Mapping[str, Any]) -> None:
    gas = cfg.get("gas_mixture", {})
    fractions = gas.get("fractions", {})
    fraction_sum = float(sum(float(value) for value in fractions.values()))
    if not np.isclose(fraction_sum, 1.0, rtol=0.0, atol=1.0e-6):
        raise ConfigSemanticError(f"gas_mixture.fractions must sum to 1.0; got {fraction_sum:.12g}.")


def prepare_case_physics(
    cfg: Dict[str, Any],
) -> tuple[tuple[CompiledReactionProcess, ...], dict[str, BandEmissionPlugin], bool]:
    """Validate the selected physics and resolve its runtime density requirement."""

    _validate_case_inventory(cfg)
    _validate_gas_fractions(cfg)
    try:
        reactions = compile_reaction_processes(cfg)
    except (KeyError, TypeError, ValueError) as exc:
        raise ConfigSemanticError(str(exc)) from exc
    bands = cfg.get("bands", [])
    band_emitters = {str(band["id"]): BAND_EMISSION_PLUGINS.validate(str(band["kind"]), band) for band in bands}
    requires_electron_density = any(
        reaction.family == "electron_impact" or reaction.source_state == "e" or "e" in reaction.colliders
        for reaction in reactions
    ) or any(
        band_emitters[str(band["id"])].requires_electron_density or band.get("source_density_key") == "e"
        for band in bands
    )
    _, density_origins = prepare_case_runtime_densities(cfg, requires_electron_density=requires_electron_density)
    external_names = set(density_origins)
    _validate_eedf_plugins(cfg)
    _validate_reaction_references(cfg, reactions, external_names)
    _validate_transition_plugins(cfg, external_names)
    _validate_band_plugins(cfg, external_names)
    wall_cfg = cfg.get("wall", {})
    WALL_LOSS_PLUGINS.validate(resolve_wall_model_kind(wall_cfg), wall_cfg)
    return reactions, band_emitters, requires_electron_density


def _validate_inverse_required_sections(inv_cfg: Mapping[str, Any]) -> None:
    if not inv_cfg.get("parameters"):
        raise ConfigSemanticError("Inverse config must define at least one parameter or parameter_group.")
    if not inv_cfg.get("measurements"):
        raise ConfigSemanticError("Inverse config must define measurements.")


def _validate_inverse_measurements(case_cfg: Mapping[str, Any], inv_cfg: Mapping[str, Any]) -> None:
    case_inst_ids = {str(item["id"]) for item in case_cfg.get("instruments", [])}
    for measurement in inv_cfg.get("measurements", []):
        if str(measurement["instrument_id"]) not in case_inst_ids:
            raise ConfigSemanticError(
                "Measurement references "
                f"instrument_id='{measurement['instrument_id']}', which is absent from case.instruments."
            )


def _validate_inverse_parameters(case_cfg: Mapping[str, Any], inv_cfg: Mapping[str, Any]) -> None:
    parameters = list(inv_cfg.get("parameters", []))
    names = [str(parameter.get("name", "")) for parameter in parameters]
    duplicate_names = sorted({name for name in names if names.count(name) > 1})
    if duplicate_names:
        raise ConfigSemanticError(
            f"Inverse parameter names must be unique; duplicates: {duplicate_names}."
        )
    absolute = inv_cfg.get("inference_mode") == "calibrated_absolute"
    seen_paths: dict[tuple[str | int, ...], str] = {}
    parameter_bounds: dict[str, tuple[float, float]] = {}
    for parameter in parameters:
        parameter_path = str(parameter["path"])
        try:
            tokens = path_tokens(parameter_path)
            value = get_path(case_cfg, parameter_path)
        except (KeyError, IndexError, TypeError, ValueError) as exc:
            raise ConfigSemanticError(
                f"Inverse parameter '{parameter['name']}' cannot resolve path '{parameter_path}'."
            ) from exc
        if tokens in seen_paths:
            raise ConfigSemanticError(
                "Inverse parameter paths must be unique; "
                f"'{seen_paths[tokens]}' and '{parameter_path}' target the same value."
            )
        seen_paths[tokens] = parameter_path
        parameter_root = tokens[0]
        if parameter_root == "metadata":
            raise ConfigSemanticError(
                f"Inverse parameter '{parameter['name']}' targets reporting-only path "
                f"'{parameter_path}', which cannot change a predicted spectrum."
            )
        if tokens in {("energy_grid", "n_points"), ("geometry", "n_shells")}:
            raise ConfigSemanticError(f"Discrete grid counts are fixed during inversion: {parameter_path}.")
        if tokens[:2] == ("gas_mixture", "fractions"):
            raise ConfigSemanticError(
                f"Gas mixture fractions are fixed during inversion: {parameter_path}. "
                "Independent bounds cannot preserve their unit sum."
            )
        if case_cfg["eedf"]["kind"] == "eedf_tabulated":
            if parameter_root == "eedf":
                raise ConfigSemanticError("Tabulated EEDF samples are prescribed inputs and cannot be fitted as free parameters.")
            if parameter_root == "energy_grid":
                raise ConfigSemanticError(f"The tabulated EEDF defines the energy range, so {parameter_path} cannot be fitted.")
        if parameter_root == "instruments" and len(tokens) > 2:
            instrument_field = tokens[2]
            if instrument_field in {
                "wavelength_grid_nm", "wavelength_grid_file", "wavelength_min_nm", "wavelength_max_nm", "bin_nm",
            }:
                raise ConfigSemanticError(f"The measured detector grid is fixed during inversion: {parameter_path}.")
            if absolute and (
                instrument_field in {"baseline", "throughput", "calibration"} or tokens[2:4] == ("nuisance", "gain")
            ):
                raise ConfigSemanticError(
                    f"calibrated_absolute inference cannot fit an instrument scale or baseline path: {parameter_path}."
                )
        try:
            if isinstance(value, (str, bytes, bool)):
                raise TypeError
            initial = float(value)
        except (TypeError, ValueError) as exc:
            raise ConfigSemanticError(f"Inverse parameter '{parameter['name']}' must target a numeric scalar.") from exc
        if not np.isfinite(initial):
            raise ConfigSemanticError(f"Initial parameter must be finite: {parameter['name']}")
        lo, hi = (float(value) for value in parameter["bounds"])
        if not np.all(np.isfinite([lo, hi])):
            raise ConfigSemanticError(f"Parameter bounds must be finite: {parameter['name']}")
        if lo >= hi:
            raise ConfigSemanticError(f"Parameter bounds must be ordered: {parameter['name']}")
        if str(parameter.get("scale", "linear")) == "log":
            if lo <= 0.0:
                raise ConfigSemanticError(f"Log-scaled parameter bounds must be positive: {parameter['name']}")
            if initial <= 0.0:
                raise ConfigSemanticError(f"Log-scaled initial parameter must be positive: {parameter['name']}")
        parameter_bounds[parameter_path] = (lo, hi)

    eedf_zones = {int(tokens[2]) for tokens in seen_paths if tokens[:2] == ("eedf", "zones")}
    _validate_inverse_parameter_box(case_cfg, parameter_bounds, eedf_zones)


def _validate_inverse_parameter_box(
    case_cfg: Mapping[str, Any], parameter_bounds: Mapping[str, tuple[float, float]], eedf_zones: set[int],
) -> None:
    """Check ordinary bounds and the crossed extrema of coupled model inputs."""
    lower, upper = deepcopy(dict(case_cfg)), deepcopy(dict(case_cfg))
    for path, (lo, hi) in parameter_bounds.items():
        set_path(lower, path, lo)
        set_path(upper, path, hi)
    for side, endpoint in (("lower", lower), ("upper", upper)):
        try:
            validate_document(endpoint, "case")
        except ConfigSchemaError as exc:
            raise ConfigSemanticError(f"Invalid inverse {side} bounds. {exc}") from exc

    if parameter_bounds.keys() & {"energy_grid.min_eV", "energy_grid.max_eV"}:
        narrowest_grid = lower["energy_grid"].copy()
        if "min_eV" in upper["energy_grid"]:
            narrowest_grid["min_eV"] = upper["energy_grid"]["min_eV"]
        try:
            validate_energy_grid_limits(narrowest_grid)
        except ValueError as exc:
            raise ConfigSemanticError(f"Invalid inverse energy_grid bounds. {exc}") from exc

    for zone in sorted(eedf_zones):
        lo_spec = resolve_eedf_plugin_spec(lower, zone)
        hi_spec = resolve_eedf_plugin_spec(upper, zone)
        _validate_plugin_parameter_box(EEDF_PLUGINS.get(str(lo_spec["kind"])), lo_spec, hi_spec, f"eedf.zones[{zone}]")

    for section in ("reactions", "bands"):
        for index, (lo, hi) in enumerate(zip(lower.get(section, []), upper.get(section, []), strict=True)):
            if lo == hi:
                continue
            kind = str(lo["kind"])
            has_rate = REACTION_FAMILIES[kind].electron_driven if section == "reactions" else kind in _RATE_BAND_KINDS
            if has_rate:
                lo_spec = resolve_reaction_rate_spec(lo, case_cfg=lower)
                hi_spec = resolve_reaction_rate_spec(hi, case_cfg=upper)
                _validate_plugin_parameter_box(
                    REACTION_RATE_PLUGINS.get(str(lo_spec["kind"])), lo_spec, hi_spec, f"{section}[{index}] rate",
                )


def _validate_plugin_parameter_box(
    plugin: PluginBase, lower: Mapping[str, Any], upper: Mapping[str, Any], owner: str,
) -> None:
    try:
        plugin.validate_parameter_box(lower, upper)
    except ValueError as exc:
        raise ConfigSemanticError(f"Invalid inverse bounds for {owner}. {exc}") from exc


def _validate_inverse_profiles(inv_cfg: Mapping[str, Any]) -> None:
    profile = inv_cfg.get("fit", {}).get("profile")
    if profile is None:
        return
    requested = profile["parameters"]
    requested_names = [str(item["name"]) for item in requested]
    if len(set(requested_names)) != len(requested_names):
        raise ConfigSemanticError("fit.profile parameter names must be unique.")
    parameters = {str(item["name"]): item for item in inv_cfg.get("parameters", [])}
    for item in requested:
        name = str(item["name"])
        if name not in parameters:
            raise ConfigSemanticError(f"fit.profile references unknown parameter '{name}'.")
        parameter = parameters[name]
        if str(parameter.get("role", "target")) != "target":
            raise ConfigSemanticError(
                f"fit.profile parameter '{name}' must have role='target'."
            )
        profile_low, profile_high = (float(item["range"][0]), float(item["range"][1]))
        bound_low, bound_high = (
            float(parameter["bounds"][0]),
            float(parameter["bounds"][1]),
        )
        if not np.all(np.isfinite([profile_low, profile_high])):
            raise ConfigSemanticError(f"fit.profile range must be finite for '{name}'.")
        if profile_low >= profile_high:
            raise ConfigSemanticError(f"fit.profile range must be ordered for '{name}'.")
        if profile_low < bound_low or profile_high > bound_high:
            raise ConfigSemanticError(
                f"fit.profile range for '{name}' must remain inside its fitted bounds."
            )


def _validate_inverse_constraints(case_cfg: Mapping[str, Any], inv_cfg: Mapping[str, Any]) -> None:
    parameter_paths = {path_tokens(str(parameter["path"])) for parameter in inv_cfg.get("parameters", [])}

    def check_targets(paths: tuple[str, ...], label: str) -> None:
        targets = set()
        for path in paths:
            try:
                target = path_tokens(path)
                get_path(case_cfg, path)
            except (KeyError, IndexError, TypeError, ValueError) as exc:
                raise ConfigSemanticError(f"{label} cannot resolve target '{path}'.") from exc
            if target in targets:
                raise ConfigSemanticError(f"{label} repeats target '{path}'.")
            targets.add(target)
        if not any(parameter[:len(target)] == target for target in targets for parameter in parameter_paths):
            raise ConfigSemanticError(
                f"{label} target '{', '.join(paths)}' does not contain a fitted parameter; "
                "the residual would be constant."
            )

    for prior in inv_cfg.get("priors", []):
        check_targets((str(prior["path"]),), "Prior")
    for reg in inv_cfg.get("fit", {}).get("regularization", {}).get("smooth_arrays", []):
        array_path = reg.get("path")
        paths = tuple(reg.get("paths", ()))
        if bool(array_path) == bool(paths):
            raise ConfigSemanticError("Regularization requires exactly one target path or ordered paths.")
        check_targets((array_path,) if array_path else paths, "Regularization")


def validate_inverse_config(case_cfg: Dict[str, Any], inv_cfg: Dict[str, Any]) -> None:
    """Validate cross-field inverse semantics behind one stable public entry point."""

    _validate_inverse_required_sections(inv_cfg)
    mode = inv_cfg.get("inference_mode")
    if mode not in RATIO_INFERENCE_MODES and inv_cfg.get("fit", {}).get("objective", {}).get("ratio_pairs"):
        raise ConfigSemanticError("ratio_pairs require ratio_diagnostic or actinometry inference.")
    _validate_inverse_measurements(case_cfg, inv_cfg)
    _validate_inverse_parameters(case_cfg, inv_cfg)
    _validate_inverse_profiles(inv_cfg)
    _validate_inverse_constraints(case_cfg, inv_cfg)
