
from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

from ..data.atomic_db import StateRegistry
from ..instrument.calibration import CalibrationTransform
from ..io.validators import prepare_case_runtime_densities
from ..io.yaml_loader import load_yaml
from ..physics.bands import evaluate_band_components_zone
from ..physics.cr_atomic import CRDiagnostics
from ..physics.cr_processes import StateBalance
from ..physics.eedf import EEDFDiagnostics, build_eedf_for_zone, eedf_model_kind, summarize_eedf
from .compiled import CompiledCase, compile_case
from .emissivity import AtomicLineDetails, atomic_line_spectrum_zone

Spectra = Dict[str, Dict[str, Dict[str, Any]]]


@dataclass
class ZoneDiagnostics:
    eedf: EEDFDiagnostics
    cr: CRDiagnostics
    processes: List[Dict[str, Any]]
    state_balances: Dict[str, StateBalance]
    bands: List[Dict[str, Any]]
    external_densities_m3: Dict[str, float]


@dataclass
class ForwardResult:
    spectra: Spectra
    zone_populations: List[Dict[str, float]]
    fine_wavelength_nm: np.ndarray
    zone_emissivity: np.ndarray
    state_registry: StateRegistry
    zone_atomic_emissivity: np.ndarray
    zone_band_emissivity: np.ndarray
    zone_band_components: List[Dict[str, np.ndarray]]
    atomic_line_details: List[List[AtomicLineDetails]]
    zone_diagnostics: List[ZoneDiagnostics]
    emission_basis: str
    emission_component_bases: Dict[str, str]
    provenance: Dict[str, Any]
    geometry_matrix: np.ndarray


@dataclass
class ZoneState:
    electron_energy_eV: np.ndarray
    electron_pdf_eV_1: np.ndarray
    external_densities_m3: Dict[str, float]
    populations_m3: Dict[str, float]
    density_origins: Dict[str, str]
    mean_electron_energy_eV: float

    @property
    def effective_electron_temperature_eV(self) -> float:
        return (2.0 / 3.0) * self.mean_electron_energy_eV


@dataclass
class StatePrediction:
    spectra: Spectra
    zones: List[ZoneState]
    forward_result: ForwardResult | None


@dataclass
class _ZoneEmission:
    total: np.ndarray
    atomic: np.ndarray
    bands: np.ndarray
    band_components: Dict[str, np.ndarray]
    atomic_line_details: List[AtomicLineDetails]
    populations_m3: Dict[str, float]
    diagnostics: ZoneDiagnostics | None
    state: ZoneState | None


class RuntimeSpectrumModel:
    """Spectrum-only view bound to one compiled case structure.

    The inverse layer selects this view only when every fitted parameter belongs
    to a runtime state section.  Keeping the view here prevents callers from
    reaching into :class:`OESCRModel`'s compiled implementation details.
    """

    def __init__(self, model: "OESCRModel") -> None:
        self._model = model

    def predict_spectra(self, runtime_cfg: Dict[str, Any]) -> Spectra:
        if not self._model.compiled.is_compatible(runtime_cfg):
            raise ValueError(
                "RuntimeSpectrumModel accepts runtime-state changes only; "
                "use OESCRModel.predict_spectra() when structure or instruments change."
            )
        return self._model._predict_spectra(
            runtime_cfg,
            self._model.compiled,
        )


class OESCRModel:
    def __init__(self, cfg: Dict[str, Any]) -> None:
        self.compiled = compile_case(cfg)
        self.cfg = self.compiled.cfg

    @classmethod
    def from_yaml(cls, case_path: str | Path) -> "OESCRModel":
        cfg = load_yaml(case_path)
        return cls(cfg)

    def instrument_configs_for(self, cfg: Dict[str, Any] | None = None) -> List[Dict[str, Any]]:
        """Return validated instrument configurations for a runtime case."""

        _, compiled = self._execution_plan(cfg)
        return compiled.instrument_cfgs

    def prediction_keys(self) -> dict[str, tuple[str, ...]]:
        """Expose configured observation bindings without predicting a spectrum."""
        plan = self.compiled.observation_plan
        keys = plan.chord_keys
        return {instrument.instrument_id: keys for instrument in plan.instruments}

    def calibration_transforms(self) -> dict[str, CalibrationTransform]:
        """Return the dimensional transforms used by the forward observation plan."""

        return {
            instrument.instrument_id: instrument.calibration
            for instrument in self.compiled.observation_plan.instruments
        }

    def emission_kernel_inventory(self) -> Dict[str, Any]:
        """Return the compiled emission-kernel inventory for window binding."""

        return self.compiled.emission_kernel_inventory

    def emission_component_bases(self) -> dict[str, str]:
        return dict(self.compiled.emission_component_bases)

    def runtime_spectrum_model(self) -> RuntimeSpectrumModel:
        """Return the repeated-evaluation view for runtime-state parameters."""

        return RuntimeSpectrumModel(self)

    def supports_runtime_parameter_paths(self, paths: Iterable[str]) -> bool:
        return self.compiled.supports_runtime_parameter_paths(paths)

    def _execution_plan(self, cfg: Dict[str, Any] | None) -> tuple[Dict[str, Any], CompiledCase]:
        runtime_cfg = self.cfg if cfg is None else cfg
        if self.compiled.is_compatible(runtime_cfg):
            return runtime_cfg, self.compiled
        rebuilt = compile_case(runtime_cfg)
        if not rebuilt.species_pack_provenance and rebuilt.same_emission_inputs(self.compiled):
            # Expanded inputs identify their original packs, but this compile
            # did not load those packs or verify their manifests.
            rebuilt = replace(rebuilt, _species_pack_provenance=[
                {**origin, "verified_source_artifacts": []}
                for origin in self.compiled.species_pack_provenance
            ])
        return rebuilt.cfg, rebuilt

    @staticmethod
    def _calculate_zone(
        cfg: Dict[str, Any],
        compiled: CompiledCase,
        zone_index: int,
        external: Dict[str, float],
        density_origins: Dict[str, str],
        *,
        collect_diagnostics: bool,
        collect_state: bool,
    ) -> _ZoneEmission:
        """Evaluate one zone, optionally collecting scientific-audit records."""

        fine_wl = compiled.fine_wavelength_nm
        solver = compiled._zone_solvers[zone_index]
        energy_eV = solver.rate_calc.energy_eV
        eedf_pdf = build_eedf_for_zone(cfg, zone_index, energy_eV, plugin=compiled._eedf_plugin)
        radiative_rates = solver.radiative_rates(external)
        if collect_diagnostics:
            cr = solver.solve_zone(
                zone_index, external, eedf_pdf, radiative_rates_s_1=radiative_rates
            )
            populations = cr.populations_m3
        else:
            cr = None
            populations = solver.solve_populations(
                zone_index, external, eedf_pdf, radiative_rates_s_1=radiative_rates
            )

        atomic = atomic_line_spectrum_zone(
            cfg,
            populations,
            fine_wl,
            zone_context=external,
            line_bases=compiled.atomic_line_bases,
            collect_details=collect_diagnostics,
            radiative_rates_s_1=radiative_rates,
        )
        band_results = evaluate_band_components_zone(
            cfg,
            fine_wl,
            external,
            eedf_pdf,
            solver.rate_calc,
            band_profiles=compiled.band_profiles,
            band_emitters=compiled._band_emitters,
            collect_diagnostics=collect_diagnostics,
        )
        band_components = {name: result.spectrum for name, result in band_results.items()}
        bands = (
            np.sum(list(band_components.values()), axis=0)
            if band_components
            else np.zeros_like(fine_wl)
        )
        diagnostics = None
        state = None
        eedf = summarize_eedf(energy_eV, eedf_pdf) if collect_diagnostics or collect_state else None
        if cr is not None:
            assert eedf is not None
            diagnostics = ZoneDiagnostics(
                eedf=eedf,
                cr=cr.diagnostics,
                processes=cr.process_diagnostics,
                state_balances=cr.state_balances,
                bands=[result.diagnostics for result in band_results.values()],
                external_densities_m3=external,
            )
        if collect_state:
            assert eedf is not None
            state = ZoneState(
                electron_energy_eV=energy_eV.copy(),
                electron_pdf_eV_1=eedf_pdf.copy(),
                external_densities_m3=external.copy(),
                populations_m3=populations.copy(),
                density_origins=density_origins.copy(),
                mean_electron_energy_eV=eedf.mean_energy_eV,
            )
        return _ZoneEmission(
            total=atomic["spectrum"] + bands,
            atomic=atomic["spectrum"],
            bands=bands,
            band_components=band_components,
            atomic_line_details=atomic["lines"],
            populations_m3=populations,
            diagnostics=diagnostics,
            state=state,
        )

    def _zone_emissions(
        self,
        cfg: Dict[str, Any],
        compiled: CompiledCase,
        *,
        collect_diagnostics: bool = False,
        collect_state: bool = False,
    ) -> Iterator[_ZoneEmission]:
        densities, density_origins = prepare_case_runtime_densities(
            cfg, requires_electron_density=compiled.requires_electron_density,
        )
        for zone_index, external in enumerate(densities):
            yield self._calculate_zone(
                cfg, compiled, zone_index, external, density_origins,
                collect_diagnostics=collect_diagnostics, collect_state=collect_state,
            )

    def predict_spectra(
        self,
        cfg_override: Dict[str, Any] | None = None,
    ) -> Spectra:
        """Predict observed spectra without constructing audit diagnostics.

        This is the numerical hot path for inverse residual evaluations. It
        preserves the same EEDF, rate, CR, emissivity, geometry, and instrument
        calculations as :meth:`predict`, while omitting condition estimates,
        coverage tables, state balances and provenance.
        """

        cfg, compiled = self._execution_plan(cfg_override)
        return self._predict_spectra(cfg, compiled)

    def _predict_spectra(
        self,
        cfg: Dict[str, Any],
        compiled: CompiledCase,
    ) -> Spectra:
        zone_emissivity = np.asarray([zone.total for zone in self._zone_emissions(cfg, compiled)])
        return compiled.observation_plan.observe(zone_emissivity)

    def predict_state(
        self, cfg_override: Dict[str, Any] | None = None, *, audit: bool = False,
    ) -> StatePrediction:
        """Return the spectra and the zone states that produced them in one evaluation."""
        cfg, compiled = self._execution_plan(cfg_override)
        zones = list(self._zone_emissions(cfg, compiled, collect_diagnostics=audit, collect_state=True))
        zone_emissivity = np.asarray([zone.total for zone in zones])
        spectra = compiled.observation_plan.observe(zone_emissivity)
        forward_result = self._forward_result(cfg, compiled, zones, zone_emissivity, spectra) if audit else None
        return StatePrediction(
            spectra=spectra,
            zones=[zone.state for zone in zones if zone.state is not None],
            forward_result=forward_result,
        )

    def predict(self, cfg_override: Dict[str, Any] | None = None) -> ForwardResult:
        cfg, compiled = self._execution_plan(cfg_override)
        zones = list(self._zone_emissions(cfg, compiled, collect_diagnostics=True))
        zone_spectra_arr = np.asarray([zone.total for zone in zones])
        spectra = compiled.observation_plan.observe(zone_spectra_arr)
        return self._forward_result(cfg, compiled, zones, zone_spectra_arr, spectra)

    @staticmethod
    def _forward_result(
        cfg: Dict[str, Any],
        compiled: CompiledCase,
        zones: List[_ZoneEmission],
        zone_spectra_arr: np.ndarray,
        spectra: Spectra,
    ) -> ForwardResult:
        component_bases = dict(compiled.emission_component_bases)
        zone_atomic_arr = np.asarray([zone.atomic for zone in zones])
        zone_band_arr = np.asarray([zone.bands for zone in zones])
        unique_bases = set(component_bases.values())
        emission_basis = next(iter(unique_bases)) if len(unique_bases) == 1 else "mixed; inspect emission_component_bases"
        return ForwardResult(
            spectra=spectra,
            zone_populations=[zone.populations_m3 for zone in zones],
            fine_wavelength_nm=compiled.fine_wavelength_nm.copy(),
            zone_emissivity=zone_spectra_arr,
            state_registry=compiled.state_registry,
            zone_atomic_emissivity=zone_atomic_arr,
            zone_band_emissivity=zone_band_arr,
            zone_band_components=[{name: values.copy() for name, values in zone.band_components.items()} for zone in zones],
            atomic_line_details=[zone.atomic_line_details for zone in zones],
            zone_diagnostics=[
                zone.diagnostics for zone in zones if zone.diagnostics is not None
            ],
            emission_basis=emission_basis,
            emission_component_bases=component_bases,
            provenance={
                "species_packs": compiled.species_pack_provenance,
                "emission_kernels": compiled.emission_kernel_inventory,
                "eedf_kind": eedf_model_kind(cfg),
                "geometry_kind": compiled.observation_plan.geometry_kind,
                "geometry_weight_unit": compiled.observation_plan.geometry_weight_unit,
            },
            geometry_matrix=compiled.observation_plan.geometry_matrix.copy(),
        )
