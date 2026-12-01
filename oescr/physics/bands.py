from __future__ import annotations

from abc import abstractmethod
from dataclasses import dataclass
from typing import Any, Dict, Mapping

import numpy as np
from scipy import constants as const

from ..data.band_db import load_profile_csv
from ..io.yaml_loader import resolve_path
from ..plugins import PluginBase, PluginRegistry
from .cr_processes import require_external_density
from .rates import RateCalculator, resolve_reaction_rate_spec

BAND_PROFILE_PLUGINS: PluginRegistry["BandProfilePlugin"] = PluginRegistry("band_profile")
BAND_EMISSION_PLUGINS: PluginRegistry["BandEmissionPlugin"] = PluginRegistry("band_emission")
PHYSICAL_EMISSION_BASIS = "spectral_radiant_power_W_m-3_sr-1_nm-1"


@dataclass
class BandSpectrum:
    spectrum: np.ndarray
    diagnostics: Dict[str, Any]


class BandProfilePlugin(PluginBase):
    @abstractmethod
    def profile(
        self, cfg: Dict[str, Any], band: Mapping[str, Any], wavelength_nm: np.ndarray,
        *, native_profile: Mapping[str, np.ndarray] | None,
    ) -> np.ndarray:
        raise NotImplementedError


class BandEmissionPlugin(PluginBase):
    output_basis = PHYSICAL_EMISSION_BASIS
    requires_electron_density = False

    @abstractmethod
    def emissivity(
        self,
        cfg: Dict[str, Any],
        band: Mapping[str, Any],
        wavelength_nm: np.ndarray,
        external_densities: Dict[str, float],
        eedf_pdf: np.ndarray,
        rate_calc: RateCalculator,
        *,
        profile: np.ndarray,
    ) -> np.ndarray:
        """Evaluate on the supplied, compiled molecular-band contour."""
        raise NotImplementedError


class _GaussianBandProfile(BandProfilePlugin):
    kind = "gaussian"
    description = "Normalized Gaussian molecular band contour."
    config_schema = {
        "type": "object",
        "required": ["kind", "center_nm", "fwhm_nm"],
        "properties": {
            "kind": {"const": "gaussian"},
            "center_nm": {"type": "number"},
            "fwhm_nm": {"type": "number", "exclusiveMinimum": 0},
        },
        "additionalProperties": False,
    }

    def profile(
        self, cfg: Dict[str, Any], band: Mapping[str, Any], wavelength_nm: np.ndarray,
        *, native_profile: Mapping[str, np.ndarray] | None,
    ) -> np.ndarray:
        sigma = max(float(band["fwhm_nm"]) / 2.35482004503, 1.0e-6)
        p = np.exp(-0.5 * ((wavelength_nm - float(band["center_nm"])) / sigma) ** 2)
        return p / (sigma * np.sqrt(2.0 * np.pi))


class _TabulatedBandProfile(BandProfilePlugin):
    kind = "tabulated"
    description = "Band contour read from a tabulated profile CSV file."
    config_schema = {
        "type": "object",
        "required": ["kind", "profile_file"],
        "properties": {
            "kind": {"const": "tabulated"},
            "profile_file": {"type": "string", "minLength": 1},
        },
        "additionalProperties": True,
    }

    def profile(
        self, cfg: Dict[str, Any], band: Mapping[str, Any], wavelength_nm: np.ndarray,
        *, native_profile: Mapping[str, np.ndarray] | None,
    ) -> np.ndarray:
        if native_profile is None:
            raise ValueError(f"Band '{band['id']}' requires its prepared native contour.")
        return _project_tabulated_profile(wavelength_nm, native_profile)


def _project_tabulated_profile(wavelength_nm: np.ndarray, native: Mapping[str, np.ndarray]) -> np.ndarray:
    """Project the native contour onto wavelength cells with exact bin areas."""
    if wavelength_nm.size < 2 or np.any(np.diff(wavelength_nm) <= 0.0):
        raise ValueError("Tabulated band projection requires a strictly increasing wavelength grid with at least two points.")
    edges = np.concatenate((
        wavelength_nm[:1], (wavelength_nm[:-1] + wavelength_nm[1:]) / 2.0, wavelength_nm[-1:],
    ))
    knots = native["wavelength_nm"]
    # Split at both native knots and cell edges so each integrated segment is linear.
    # Integrating local segments also retains small tails beside large band peaks.
    cuts = np.union1d(knots, edges[(edges > knots[0]) & (edges < knots[-1])])
    density = np.interp(cuts, knots, native["relative_intensity"])
    areas = np.diff(cuts) * (density[:-1] + density[1:]) / 2.0
    cells = np.searchsorted(edges, cuts[:-1], side="right") - 1
    inside = (cells >= 0) & (cells < wavelength_nm.size)
    return np.bincount(cells[inside], weights=areas[inside], minlength=wavelength_nm.size) / np.diff(edges)


class _ElectronImpactPhotonBand(BandEmissionPlugin):
    kind = "electron_impact_photon_band"
    description = (
        "Physical electron-impact band in spectral radiant-power units using an explicit photon yield."
    )
    requires_electron_density = True
    config_schema = {
        "type": "object",
        "required": ["kind", "source_density_key", "photon_yield"],
        "properties": {
            "kind": {"const": "electron_impact_photon_band"},
            "id": {"type": "string"},
            "source_density_key": {"type": "string"},
            "cross_section_file": {"type": "string"},
            "coefficient_m3_s": {"type": "number", "minimum": 0},
            "threshold_model": {"type": "object"},
            "rate_model": {"type": "object"},
            "photon_yield": {"type": "number", "minimum": 0},
            "branching_ratio": {"type": "number", "minimum": 0, "maximum": 1},
            "profile_kind": {"type": "string"},
            "center_nm": {"type": "number", "exclusiveMinimum": 0},
            "fwhm_nm": {"type": "number", "exclusiveMinimum": 0},
            "profile_file": {"type": "string"},
        },
        "additionalProperties": False,
    }

    def emissivity(
        self,
        cfg: Dict[str, Any],
        band: Mapping[str, Any],
        wavelength_nm: np.ndarray,
        external_densities: Dict[str, float],
        eedf_pdf: np.ndarray,
        rate_calc: RateCalculator,
        *,
        profile: np.ndarray,
    ) -> np.ndarray:
        ne = require_external_density(external_densities, "e", str(band["id"]))
        nsrc = require_external_density(external_densities, str(band["source_density_key"]), str(band["id"]))
        k = rate_calc.rate_from_spec(resolve_reaction_rate_spec(band, case_cfg=cfg), eedf_pdf)
        photon_energy_J = const.h * const.c / np.maximum(wavelength_nm * 1.0e-9, 1.0e-30)
        photon_rate = (
            ne
            * nsrc
            * k
            * float(band["photon_yield"])
            * float(band.get("branching_ratio", 1.0))
        )
        return photon_rate * profile * photon_energy_J / (4.0 * np.pi)


BAND_PROFILE_PLUGINS.register(_GaussianBandProfile())
BAND_PROFILE_PLUGINS.register(_TabulatedBandProfile())
BAND_EMISSION_PLUGINS.register(_ElectronImpactPhotonBand())


def resolve_band_profile_spec(band: Mapping[str, Any]) -> Dict[str, Any]:
    kind = str(band.get("profile_kind", "gaussian"))
    spec: Dict[str, Any] = {"kind": kind}
    if kind == "gaussian":
        spec["center_nm"] = float(band["center_nm"])
        spec["fwhm_nm"] = float(band.get("fwhm_nm", 5.0))
    elif kind == "tabulated":
        spec["profile_file"] = str(band["profile_file"])
    else:
        spec.update(dict(band))
    return spec


def compile_band_profiles(
    cfg: Dict[str, Any],
    wavelength_nm: np.ndarray,
    *,
    tabulated_profiles: Mapping[str, Dict[str, np.ndarray]],
) -> Dict[str, np.ndarray]:
    """Compile each static molecular-band contour on the model grid once."""

    profiles: Dict[str, np.ndarray] = {}
    for band in cfg.get("bands", []):
        band_id = str(band["id"])
        spec = resolve_band_profile_spec(band)
        plugin = BAND_PROFILE_PLUGINS.get(str(spec["kind"]))
        profiles[band_id] = plugin.profile(
            cfg, band, wavelength_nm, native_profile=tabulated_profiles.get(band_id),
        )
    return profiles


def load_tabulated_band_profiles(cfg: Dict[str, Any]) -> Dict[str, Dict[str, np.ndarray]]:
    """Load native contours once for grid resolution and emissivity compilation."""

    return {
        str(band["id"]): load_profile_csv(resolve_path(cfg, str(band["profile_file"])))
        for band in cfg.get("bands", [])
        if str(band.get("profile_kind", "gaussian")) == "tabulated"
    }


def evaluate_band_components_zone(
    cfg: Dict[str, Any],
    wavelength_nm: np.ndarray,
    external_densities: Dict[str, float],
    eedf_pdf: np.ndarray,
    rate_calc: RateCalculator,
    *,
    band_profiles: Mapping[str, np.ndarray],
    band_emitters: Mapping[str, BandEmissionPlugin],
    collect_diagnostics: bool,
) -> Dict[str, BandSpectrum]:
    """Evaluate each band's prepared emitter and contour for one zone."""
    components: Dict[str, BandSpectrum] = {}
    for band in cfg.get("bands", []):
        band_id = str(band["id"])
        plugin = band_emitters[band_id]
        source = band.get("source_density_key")
        if source is not None and source not in external_densities:
            raise ValueError(f"Band '{band_id}' source_density_key '{source}' has no externally supplied density.")
        diagnostics: Dict[str, Any] = {}
        if collect_diagnostics:
            diagnostics = {"id": band_id, "kind": str(band["kind"]), "output_basis": plugin.output_basis}
            if source is not None:
                diagnostics["source_density_key"] = str(source)
            rate_model = band.get("rate_model")
            if "cross_section_file" in band:
                resolved = str(resolve_path(cfg, str(band["cross_section_file"])))
                diagnostics["cross_section"] = rate_calc.cross_section_coverage(resolved, eedf_pdf).as_dict()
            elif isinstance(rate_model, dict) and rate_model.get("kind") == "cross_section_file":
                resolved = str(resolve_path(cfg, str(rate_model["cross_section_file"])))
                diagnostics["cross_section"] = rate_calc.cross_section_coverage(resolved, eedf_pdf).as_dict()
        spectrum = plugin.emissivity(
            cfg,
            band,
            wavelength_nm,
            external_densities,
            eedf_pdf,
            rate_calc,
            profile=band_profiles[band_id],
        )
        components[band_id] = BandSpectrum(
            spectrum=spectrum,
            diagnostics=diagnostics,
        )
    return components
