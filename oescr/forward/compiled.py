"""Compilation boundary between user configuration and numerical execution.

The compiled case owns objects whose structure is fixed for a forward solve.
Plasma-state values may change between evaluations without rebuilding those
objects; changes to reactions, states, geometry, instruments, or other static
sections produce a new compiled case.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass
from types import MappingProxyType
from typing import Any, Dict, List

import numpy as np

from ..data.atomic_db import StateRegistry
from ..data.cross_section_db import CrossSectionLibrary
from ..data.emission_kernels import compile_emission_kernel_inventory
from ..instrument.spec import InstrumentSpec
from ..io.normalize import normalize_composed_case_config
from ..io.pathmap import path_tokens
from ..io.schema import validate_document
from ..io.species_packs import compose_species_packs
from ..io.validators import prepare_case_physics
from ..io.yaml_loader import load_yaml, resolve_path
from ..physics.bands import (
    PHYSICAL_EMISSION_BASIS,
    BandEmissionPlugin,
    compile_band_profiles,
    load_tabulated_band_profiles,
)
from ..physics.cr_atomic import AtomicCRSolver
from ..physics.eedf import EEDF_PLUGINS, EEDFPlugin, build_energy_grid, eedf_model_kind, tabulated_eedf_grids
from ..physics.rates import RateCalculator
from .emissivity import compile_atomic_line_bases
from .observe import ObservationPlan

# These sections contain values evaluated for every zone or are reporting-only.
# All other public case sections are structural and trigger recompilation when
# changed. Keeping this list short makes the safe behavior the default.
_RUNTIME_SECTIONS = {"plasma_state", "eedf", "residuals"}
_REPORTING_SECTIONS = {"diagnostics", "metadata", "__path__"}


def _static_case_view(cfg: Dict[str, Any]) -> Dict[str, Any]:
    """Borrow the configuration sections that define compiled structure."""

    return {
        key: value
        for key, value in cfg.items()
        if key not in _RUNTIME_SECTIONS and key not in _REPORTING_SECTIONS
    }


def _load_instruments(cfg: Dict[str, Any]) -> list[InstrumentSpec]:
    out: list[InstrumentSpec] = []
    for item in cfg.get("instruments", []):
        if "yaml_file" in item:
            inst_cfg = load_yaml(resolve_path(cfg, item["yaml_file"]))
            inst_cfg["id"] = item["id"]
            validate_document(inst_cfg, "instrument")
        else:
            inst_cfg = dict(item)
            if "wavelength_grid_file" in inst_cfg:
                inst_cfg["wavelength_grid_file"] = str(resolve_path(cfg, inst_cfg["wavelength_grid_file"]))
        out.append(InstrumentSpec(inst_cfg))
    return out


def _validate_emission_calibration_basis(
    component_bases: Dict[str, str], instrument_cfgs: List[Dict[str, Any]],
) -> None:
    """Require radiant-power emitters before converting chord radiance units."""

    incompatible = [
        f"{component} ({basis})" for component, basis in component_bases.items()
        if basis != PHYSICAL_EMISSION_BASIS
    ]
    if not incompatible:
        return
    for instrument in instrument_cfgs:
        calibration = instrument.get("calibration")
        if calibration is not None:
            raise ValueError(
                f"Instrument '{instrument['id']}' calibration.input_basis='{calibration['input_basis']}' "
                f"is incompatible with emission components: {', '.join(incompatible)}. "
                "Use physical emission or an instrument without dimensional calibration."
            )


def build_fine_wavelength_grid(
    cfg: Dict[str, Any],
    instrument_configs: Sequence[Dict[str, Any] | InstrumentSpec],
    *,
    tabulated_profiles: Dict[str, Dict[str, np.ndarray]] | None = None,
) -> np.ndarray:
    """Build a shared grid that resolves detector bins, LSFs, and atomic lines.

    Compact responses use the padded instrument coverages. Voigt responses also
    require the source support of emitters outside those coverages. Separate
    source regions can contribute without sampling the gaps between them.
    """

    instruments = [item if isinstance(item, InstrumentSpec) else InstrumentSpec(item) for item in instrument_configs]
    coverages: List[tuple[float, float]] = []
    step_candidates: List[float] = []

    for instrument in instruments:
        grid = instrument.wavelength_grid_nm
        coverages.append((float(grid[0]), float(grid[-1])))
        step_candidates.append(float(np.min(np.diff(grid))) / 8.0)

        step_candidates.extend(width / 8.0 for width in instrument.lsf_widths_nm)

    transition_fwhms: List[float] = []
    for transition in cfg.get("transitions", []):
        fwhm = float(transition.get("profile", {}).get("fwhm_nm", 0.02))
        transition_fwhms.append(fwhm)
        step_candidates.append(fwhm / 6.0)
    for band in cfg.get("bands", []):
        if str(band.get("profile_kind", "gaussian")) == "gaussian":
            step_candidates.append(float(band.get("fwhm_nm", 5.0)) / 6.0)
    native_profiles = load_tabulated_band_profiles(cfg) if tabulated_profiles is None else tabulated_profiles
    for native in native_profiles.values():
        step_candidates.append(float(np.min(np.diff(native["wavelength_nm"]))) / 6.0)

    if not coverages or not step_candidates:
        raise ValueError("At least one valid instrument is required to build the wavelength grid.")
    refinement = float(cfg.get("numerics", {}).get("wavelength_refinement_factor", 1.0))
    if not np.isfinite(refinement) or refinement <= 0.0:
        raise ValueError("Wavelength refinement factor must be finite and positive.")
    dx = min(value for value in step_candidates if value > 0.0) / refinement
    padded_coverages: List[tuple[float, float]] = []
    for (start, stop), instrument in zip(coverages, instruments, strict=True):
        padding = instrument.padding_nm(dx)
        padded_coverages.append((start - padding, stop + padding))
    coverages = padded_coverages
    long_wings = any(instrument.has_long_wings for instrument in instruments)
    if long_wings:
        # Gaussian intrinsic contours have negligible mass beyond eight sigma.
        # Voigt wings then carry their represented power even to distant detectors.
        gaussian_extent = 8.0 / 2.35482004503
        for transition, fwhm in zip(cfg.get("transitions", []), transition_fwhms, strict=True):
            center = float(transition["wavelength_nm"])
            coverages.append((center - gaussian_extent * fwhm, center + gaussian_extent * fwhm))
        for band in cfg.get("bands", []):
            if str(band.get("profile_kind", "gaussian")) == "gaussian":
                center = float(band["center_nm"])
                half = gaussian_extent * float(band.get("fwhm_nm", 5.0))
                coverages.append((center - half, center + half))
        for native in native_profiles.values():
            wavelength = native["wavelength_nm"]
            # Keep the boundary cell of each tabulated contour away from a grid gap.
            coverages.append((float(wavelength[0]) - 2.0 * dx, float(wavelength[-1]) + 2.0 * dx))

    # At one fifth of the padding, a Gaussian centered at the edge of an
    # instrument coverage is already below 1e-30 at the padded boundary.
    # Wider atomic profiles and bands can have non-negligible emission between
    # instrument settings, so retain a continuous source axis for those cases.
    broad_atomic_profile = any(fwhm >= 1.0 for fwhm in transition_fwhms)
    if not long_wings and (cfg.get("bands") or broad_atomic_profile):
        start = min(coverage[0] for coverage in coverages)
        stop = max(coverage[1] for coverage in coverages)
        return np.arange(start, stop + 0.5 * dx, dx)

    merged_coverages: List[tuple[float, float]] = []
    merge_padding = 2.0 * dx if long_wings else 0.0
    for start, stop in sorted(coverages):
        if merged_coverages and start <= merged_coverages[-1][1] + merge_padding:
            previous_start, previous_stop = merged_coverages[-1]
            merged_coverages[-1] = (previous_start, max(previous_stop, stop))
        else:
            merged_coverages.append((start, stop))

    segments: List[np.ndarray] = []
    for start, stop in merged_coverages:
        segment = np.arange(start, stop + 0.5 * dx, dx)
        if segment.size:
            segments.append(segment)
    return np.unique(np.concatenate(segments))


@dataclass(frozen=True)
class CompiledCase:
    """Validated static numerical objects for one canonical case structure."""

    _cfg: Dict[str, Any]
    _static_view: Dict[str, Any]
    _state_registry: StateRegistry
    energy_eV: np.ndarray
    _eedf_plugin: EEDFPlugin
    _tabulated_eedf_grids: tuple[tuple[float, ...], ...] | None
    _zone_solvers: tuple[AtomicCRSolver, ...]
    fine_wavelength_nm: np.ndarray
    atomic_line_bases: Mapping[str, np.ndarray]
    band_profiles: Mapping[str, np.ndarray]
    _band_emitters: Mapping[str, BandEmissionPlugin]
    requires_electron_density: bool
    emission_component_bases: Mapping[str, str]
    _species_pack_provenance: List[Dict[str, Any]]
    _emission_kernel_inventory: Dict[str, Any]
    observation_plan: ObservationPlan

    @property
    def cfg(self) -> Dict[str, Any]:
        """Return an editable copy of the configuration used to compile this plan."""
        return deepcopy(self._cfg)

    @property
    def state_registry(self) -> StateRegistry:
        return deepcopy(self._state_registry)

    @property
    def instrument_cfgs(self) -> List[Dict[str, Any]]:
        return [instrument.cfg for instrument in self.observation_plan.instruments]

    @property
    def species_pack_provenance(self) -> List[Dict[str, Any]]:
        return deepcopy(self._species_pack_provenance)

    @property
    def emission_kernel_inventory(self) -> Dict[str, Any]:
        return deepcopy(self._emission_kernel_inventory)

    def is_compatible(self, runtime_cfg: Dict[str, Any]) -> bool:
        eedf = runtime_cfg.get("eedf")
        return (
            isinstance(eedf, dict)
            and eedf.get("kind") == self._eedf_plugin.kind
            and _static_case_view(runtime_cfg) == self._static_view
            and tabulated_eedf_grids(runtime_cfg) == self._tabulated_eedf_grids
        )

    def supports_runtime_parameter_paths(self, paths: Iterable[str]) -> bool:
        """Check whether numeric fit paths can use this compiled case repeatedly."""
        return all(
            tokens[0] in _RUNTIME_SECTIONS
            and not (tokens[0] == "eedf" and self._tabulated_eedf_grids is not None)
            for tokens in map(path_tokens, paths)
        )

    def same_emission_inputs(self, other: CompiledCase) -> bool:
        return all(
            self._static_view.get(section) == other._static_view.get(section)
            for section in ("states", "reactions", "transitions", "emission_kernels", "bands")
        )


def compile_case(cfg: Dict[str, Any]) -> CompiledCase:
    """Normalize and validate a case, then construct its static numerical plan."""

    composed, species_pack_provenance = compose_species_packs(cfg)
    canonical = normalize_composed_case_config(composed)
    registry = StateRegistry(canonical)
    reaction_processes, band_emitters, requires_electron_density = prepare_case_physics(canonical)
    emission_kernel_inventory = compile_emission_kernel_inventory(canonical)

    energy_eV = build_energy_grid(canonical)
    cross_sections = CrossSectionLibrary()
    for process in reaction_processes:
        if process.rate_spec is not None and process.rate_spec.get("kind") == "cross_section_file":
            cross_sections.load(str(process.rate_spec["cross_section_file"]))
    for band in canonical.get("bands", []):
        band_rate = band.get("rate_model")
        if band_rate is not None and band_rate.get("kind") == "cross_section_file":
            cross_sections.load(resolve_path(canonical, str(band_rate["cross_section_file"])))
        elif band_rate is None and "cross_section_file" in band:
            cross_sections.load(resolve_path(canonical, str(band["cross_section_file"])))
    tabulated_grids = tabulated_eedf_grids(canonical)
    zone_grids = tabulated_grids if tabulated_grids is not None else (None,) * int(canonical["geometry"]["n_shells"])
    solvers: dict[tuple[float, ...] | None, AtomicCRSolver] = {}
    for native_grid in dict.fromkeys(zone_grids):
        rate_grid = energy_eV
        if native_grid is not None:
            # Refine across the full prescribed support, retaining exact knots
            # and avoiding artificial ramps to zero beyond the endpoints.
            refinement = np.linspace(native_grid[0], native_grid[-1], energy_eV.size)
            rate_grid = np.union1d(native_grid, refinement)
        solvers[native_grid] = AtomicCRSolver(
            canonical,
            registry,
            RateCalculator(rate_grid, cross_sections),
            reaction_processes,
            validate_plugins=False,
        )
    instruments = _load_instruments(canonical)
    instrument_cfgs = [instrument.cfg for instrument in instruments]
    component_bases = {
        "atomic_lines": PHYSICAL_EMISSION_BASIS,
        **{band_id: plugin.output_basis for band_id, plugin in band_emitters.items()},
    }
    _validate_emission_calibration_basis(component_bases, instrument_cfgs)
    native_band_profiles = load_tabulated_band_profiles(canonical)
    fine_wavelength_nm = build_fine_wavelength_grid(
        canonical, instruments, tabulated_profiles=native_band_profiles
    )
    atomic_line_bases = compile_atomic_line_bases(canonical, fine_wavelength_nm)
    band_profiles = compile_band_profiles(
        canonical, fine_wavelength_nm, tabulated_profiles=native_band_profiles
    )
    observation_plan = ObservationPlan.compile(canonical, instruments, fine_wavelength_nm)
    for values in (energy_eV, fine_wavelength_nm, *atomic_line_bases.values(), *band_profiles.values()):
        values.flags.writeable = False

    return CompiledCase(
        _cfg=canonical,
        _static_view=_static_case_view(canonical),
        _state_registry=registry,
        energy_eV=energy_eV,
        _eedf_plugin=EEDF_PLUGINS.get(eedf_model_kind(canonical)),
        _tabulated_eedf_grids=tabulated_grids,
        _zone_solvers=tuple(solvers[grid] for grid in zone_grids),
        fine_wavelength_nm=fine_wavelength_nm,
        atomic_line_bases=MappingProxyType(atomic_line_bases),
        band_profiles=MappingProxyType(band_profiles),
        _band_emitters=band_emitters,
        requires_electron_density=requires_electron_density,
        emission_component_bases=MappingProxyType(component_bases),
        _species_pack_provenance=species_pack_provenance,
        _emission_kernel_inventory=emission_kernel_inventory,
        observation_plan=observation_plan,
    )
