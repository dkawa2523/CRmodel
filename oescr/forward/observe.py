from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Dict

import numpy as np

from ..geometry.plugin import get_geometry_plugin
from ..instrument.spec import InstrumentResponse, InstrumentSpec


@dataclass(frozen=True)
class _SpectrumSampling:
    wavelength_nm: np.ndarray
    left_indices: np.ndarray
    right_weights: np.ndarray
    supported: np.ndarray

    @classmethod
    def compile(cls, source: np.ndarray, instrument: InstrumentSpec) -> "_SpectrumSampling":
        # Retain intrinsic resolution until after LSF convolution. Detector-bin
        # spacing alone can completely miss an unresolved line.
        source_step = float(np.min(np.diff(source)))
        target = instrument.fine_grid_nm(max_step_nm=source_step)
        left = np.clip(np.searchsorted(source, target, side="right") - 1, 0, source.size - 2)
        intervals = source[left + 1] - source[left]
        weights = (target - source[left]) / intervals
        # A segmented source grid has no interpolation support across its gaps.
        supported = (target >= source[0]) & (target <= source[-1]) & (
            (intervals <= 1.5 * source_step)
            | np.isclose(weights, 0.0, rtol=0.0, atol=1.0e-8)
            | np.isclose(weights, 1.0, rtol=0.0, atol=1.0e-8)
        )
        for values in (target, left, weights, supported):
            values.flags.writeable = False
        return cls(target, left, weights, supported)

    def apply(self, spectra: np.ndarray) -> np.ndarray:
        sampled = (
            spectra[:, self.left_indices] * (1.0 - self.right_weights)
            + spectra[:, self.left_indices + 1] * self.right_weights
        )
        sampled[:, ~self.supported] = 0.0
        return sampled


@dataclass(frozen=True)
class ObservationPlan:
    geometry_kind: str
    geometry_matrix: np.ndarray
    instruments: tuple[InstrumentSpec, ...]
    sampling: tuple[_SpectrumSampling | None, ...]
    responses: tuple[InstrumentResponse, ...]
    geometry_weight_unit: str

    @classmethod
    def compile(
        cls,
        cfg: Dict[str, Any],
        instruments: Sequence[InstrumentSpec],
        source_wavelength_nm: np.ndarray,
    ) -> "ObservationPlan":
        plugin = get_geometry_plugin(cfg)
        geometry_matrix = np.array(plugin.build_matrix(cfg), dtype=float, copy=True)
        zone_count = int(cfg.get("geometry", {}).get("n_shells", 1))
        if geometry_matrix.ndim != 2 or not geometry_matrix.shape[0] or geometry_matrix.shape[1] != zone_count:
            raise ValueError(f"Geometry '{plugin.kind}' must return one row per chord and {zone_count} zone columns.")
        if not np.all(np.isfinite(geometry_matrix) & (geometry_matrix >= 0.0)):
            raise ValueError(f"Geometry '{plugin.kind}' path weights must be finite and non-negative.")
        geometry_matrix.flags.writeable = False
        weight_unit = plugin.path_weight_unit(cfg)
        if weight_unit not in {"m", "dimensionless"}:
            raise ValueError(f"Geometry '{plugin.kind}' must declare path weights in 'm' or 'dimensionless'.")
        if weight_unit != "m" and any(inst.calibration.kind != "relative" for inst in instruments):
            raise ValueError(
                f"Geometry '{plugin.kind}' has dimensionless weights and cannot supply spectral radiance. "
                "Use a geometry with path lengths in metres for dimensional calibration."
            )
        sampling: list[_SpectrumSampling | None] = []
        responses = []
        for inst in instruments:
            if inst.has_long_wings:
                source_step = float(np.min(np.diff(source_wavelength_nm)))
                target = inst.fine_grid_nm(max_step_nm=source_step)
                sampling.append(None)
                responses.append(inst.prepare_response(target, source_wavelength_nm=source_wavelength_nm))
            else:
                sample = _SpectrumSampling.compile(source_wavelength_nm, inst)
                sampling.append(sample)
                responses.append(inst.prepare_response(sample.wavelength_nm))
        return cls(
            geometry_kind=plugin.kind,
            geometry_matrix=geometry_matrix,
            instruments=tuple(instruments),
            sampling=tuple(sampling),
            responses=tuple(responses),
            geometry_weight_unit=weight_unit,
        )

    @property
    def chord_keys(self) -> tuple[str, ...]:
        return tuple(f"chord_{index}" for index in range(self.geometry_matrix.shape[0]))

    def observe(
        self,
        zone_spectra: np.ndarray,
    ) -> Dict[str, Dict[str, Dict[str, Any]]]:
        out: Dict[str, Dict[str, Dict[str, Any]]] = {}
        for inst, sampling, response in zip(self.instruments, self.sampling, self.responses, strict=True):
            zone_interp = zone_spectra if sampling is None else sampling.apply(zone_spectra)
            chord_spectra = self.geometry_matrix @ zone_interp
            measurements: Dict[str, Dict[str, Any]] = {}
            observed = response.observe(chord_spectra)
            per_chord = {key: observed.pop(key) for key in ("intensity", "calibrated_signal") if key in observed}
            for chord_idx, chord_key in enumerate(self.chord_keys):
                measurements[chord_key] = {
                    **observed,
                    "wavelength_nm": observed["wavelength_nm"].copy(),
                    **{key: values[chord_idx] for key, values in per_chord.items()},
                }
            out[inst.instrument_id] = measurements
        return out
