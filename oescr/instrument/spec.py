from __future__ import annotations

import csv
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict

import numpy as np

from ..io.yaml_loader import resolve_path
from .baseline import BASELINE_PLUGINS, normalize_baseline_config
from .calibration import CalibrationTransform
from .lsf import LSF_PLUGINS, PreparedLSF, normalize_lsf_config
from .throughput import THROUGHPUT_PLUGINS, normalize_throughput_config


class InstrumentSpec:
    """Own detector bins and the selected response implementation."""

    def __init__(self, cfg: Dict[str, Any]) -> None:
        self._cfg = normalize_instrument_config(deepcopy(cfg))
        throughput = self._cfg["throughput"]
        lsf = self._cfg["lsf"]
        baseline = self._cfg["baseline"]
        self._throughput = THROUGHPUT_PLUGINS.validate(str(throughput["kind"]), throughput)
        self._lsf = LSF_PLUGINS.validate(str(lsf["kind"]), lsf)
        self._calibration = CalibrationTransform.from_instrument_config(self._cfg)
        self._wavelength_nm = instrument_wavelength_grid_nm(self._cfg)
        self._edges_nm = detector_bin_edges_nm(self._wavelength_nm)
        if baseline["kind"] == "polynomial":
            baseline.setdefault("reference_nm", float(self._wavelength_nm.mean()))
        self._baseline = BASELINE_PLUGINS.validate(str(baseline["kind"]), baseline)
        if "wavelength_grid_file" in self._cfg:
            # Downstream inverse binding uses the same grid snapshot as prediction.
            del self._cfg["wavelength_grid_file"]
            self._cfg["wavelength_grid_nm"] = self._wavelength_nm.tolist()
        self._wavelength_nm.flags.writeable = False
        self._edges_nm.flags.writeable = False
        nuisance = self._cfg["nuisance"]
        self._gain = float(nuisance.get("gain", 1.0))
        self._shift_nm = float(nuisance.get("wavelength_shift_nm", 0.0))
        if not np.isfinite(self._gain) or self._gain <= 0.0 or not np.isfinite(self._shift_nm):
            raise ValueError("Instrument gain must be finite and positive, and wavelength_shift_nm must be finite.")
        self._lsf_widths_nm = tuple(float(lsf[name]) for name in ("fwhm_nm", "fwhm_g_nm", "fwhm_l_nm") if name in lsf)
        if any(not np.isfinite(width) or width <= 0.0 for width in self._lsf_widths_nm):
            raise ValueError("Instrument LSF widths must be finite and positive.")

    @property
    def cfg(self) -> Dict[str, Any]:
        return deepcopy(self._cfg)

    @property
    def calibration(self) -> CalibrationTransform:
        return self._calibration

    @property
    def instrument_id(self) -> str:
        return str(self._cfg["id"])

    @property
    def wavelength_grid_nm(self) -> np.ndarray:
        return self._wavelength_nm.copy()

    @property
    def has_long_wings(self) -> bool:
        return self._lsf.has_long_wings

    @property
    def sampling_step_nm(self) -> float:
        steps = [float(np.min(np.diff(self._wavelength_nm))) / 8.0]
        steps.extend(width / 8.0 for width in self._lsf_widths_nm)
        throughput_step = self._throughput.max_step_nm(self._cfg["throughput"])
        if throughput_step is not None:
            if not np.isfinite(throughput_step) or throughput_step <= 0.0:
                raise ValueError("Throughput sampling step must be finite and positive.")
            steps.append(throughput_step)
        return min(steps)

    def padding_nm(self, dx_nm: float) -> float:
        """Cover the detector edges, discrete LSF and configured shift."""

        coarse = self._wavelength_nm
        edge_half_width = 0.5 * max(coarse[1] - coarse[0], coarse[-1] - coarse[-2])
        support = self._lsf.padding_radius_nm(self._cfg["lsf"], dx_nm)
        return max(5.0, float(edge_half_width) + support + abs(self._shift_nm) + dx_nm)

    def fine_grid_nm(
        self,
        *,
        max_step_nm: float | None = None,
    ) -> np.ndarray:
        coarse = self._wavelength_nm
        dx = self.sampling_step_nm
        if max_step_nm is not None:
            dx = min(dx, max_step_nm)
        padding = self.padding_nm(dx)
        return np.arange(coarse.min() - padding, coarse.max() + padding + 0.5 * dx, dx)

    def observe(self, fine_wavelength_nm: np.ndarray, fine_intensity: np.ndarray) -> Dict[str, Any]:
        """Predict detector samples for spectra with wavelength on the last axis."""
        return self.prepare_response(fine_wavelength_nm).observe(fine_intensity)

    def prepare_response(
        self, fine_wavelength_nm: np.ndarray, *, source_wavelength_nm: np.ndarray | None = None,
    ) -> InstrumentResponse:
        wavelength = np.array(fine_wavelength_nm, dtype=float, copy=True)
        if wavelength.ndim != 1 or not np.all(np.isfinite(wavelength)):
            raise ValueError("Instrument response requires a finite one-dimensional fine wavelength grid.")
        steps = np.diff(wavelength)
        if steps.size == 0 or not np.all(np.isfinite(steps) & (steps > 0.0)):
            raise ValueError("LSF convolution requires a strictly increasing uniform wavelength grid.")
        if not np.allclose(steps, steps[0], rtol=1.0e-7, atol=1.0e-12):
            raise ValueError("LSF convolution requires a uniform wavelength grid; resample before convolution.")
        source = wavelength
        if source_wavelength_nm is not None:
            if not self.has_long_wings:
                raise ValueError("A separate source grid requires a line-spread response with long wings.")
            source = np.array(source_wavelength_nm, dtype=float, copy=True)
            if source.ndim != 1 or source.size < 2 or not np.all(np.isfinite(source)) or np.any(np.diff(source) <= 0.0):
                raise ValueError("Instrument source wavelengths must be finite and strictly increasing.")
        transmission = np.array(self._throughput.evaluate(self._cfg["throughput"], source), dtype=float, copy=True)
        baseline = np.array(self._baseline.evaluate(self._cfg["baseline"], wavelength), dtype=float, copy=True)
        if transmission.shape != source.shape or not np.all(np.isfinite(transmission) & (transmission >= 0.0)):
            raise ValueError("Instrument throughput must provide one finite, non-negative value per wavelength.")
        if baseline.shape != wavelength.shape or not np.all(np.isfinite(baseline)):
            raise ValueError("Instrument baseline must provide one finite value per wavelength.")
        redistribution = self._lsf.prepare(self._cfg["lsf"], source, wavelength, self._shift_nm)
        for values in (wavelength, source, transmission, baseline):
            values.flags.writeable = False
        return InstrumentResponse(
            wavelength, source, self._wavelength_nm, self._edges_nm, transmission, baseline,
            redistribution, self._calibration, self._gain,
        )


@dataclass(frozen=True)
class InstrumentResponse:
    fine_wavelength_nm: np.ndarray
    source_wavelength_nm: np.ndarray
    detector_centers_nm: np.ndarray
    detector_edges_nm: np.ndarray
    transmission: np.ndarray
    baseline: np.ndarray
    redistribution: PreparedLSF
    calibration: CalibrationTransform
    gain: float

    def observe(self, fine_intensity: np.ndarray) -> Dict[str, Any]:
        fine_wavelength_nm = self.fine_wavelength_nm

        values = np.asarray(fine_intensity, dtype=float)
        if values.ndim == 0 or values.shape[-1] != len(self.source_wavelength_nm):
            raise ValueError("The last intensity axis must match the source wavelength grid.")
        # Transmission and photon conversion use the incident wavelength.
        # A readout wavelength shift or LSF redistribution cannot change the
        # number of photoelectrons produced by a photon of that energy.
        incident_signal = self.calibration.apply(self.source_wavelength_nm, values * self.transmission)
        optical_signal = self.gain * self.redistribution.apply(incident_signal)

        edges = self.detector_edges_nm
        observation = {
            "wavelength_nm": self.detector_centers_nm.copy(),
            "intensity": _bin_average(fine_wavelength_nm, optical_signal + self.baseline, edges),
            "output_basis": self.calibration.output_basis,
            "output_unit": self.calibration.output_unit,
            "calibration_reference": self.calibration.reference,
        }
        if self.calibration.relative_standard_uncertainty > 0.0:
            # Scale uncertainty follows predicted optical signal, excluding additive baseline.
            observation["calibrated_signal"] = _bin_average(fine_wavelength_nm, optical_signal, edges)
        if not all(np.all(np.isfinite(observation[field])) for field in ("intensity", "calibrated_signal")
                   if field in observation):
            raise ValueError("Instrument response produced non-finite detector intensities.")
        return observation


def detector_bin_edges_nm(centers: np.ndarray) -> np.ndarray:
    """Return the native bin edges associated with an instrument's pixel centers."""

    if centers.ndim != 1 or len(centers) < 2 or not np.all(np.isfinite(centers) & (centers > 0.0)) or np.any(np.diff(centers) <= 0.0):
        raise ValueError("Instrument wavelength grid must have at least two finite, positive, strictly increasing centers.")
    midpoints = 0.5 * (centers[:-1] + centers[1:])
    return np.concatenate(
        (
            [centers[0] - 0.5 * (centers[1] - centers[0])],
            midpoints,
            [centers[-1] + 0.5 * (centers[-1] - centers[-2])],
        )
    )


def _bin_average(wavelength: np.ndarray, signal: np.ndarray, edges: np.ndarray) -> np.ndarray:
    steps = np.diff(wavelength)
    interval_area = 0.5 * (signal[..., :-1] + signal[..., 1:]) * steps
    cumulative_area = np.concatenate(
        (np.zeros(signal.shape[:-1] + (1,)), np.cumsum(interval_area, axis=-1)), axis=-1
    )

    # Integrate the piecewise-linear signal at each exact detector edge, with
    # constant extrapolation if a bin extends past the fine grid.
    edge_indices = np.searchsorted(wavelength, edges, side="right") - 1
    interpolation_indices = np.clip(edge_indices, 0, wavelength.size - 2)
    fractions = np.clip((edges - wavelength[interpolation_indices]) / steps[interpolation_indices], 0.0, 1.0)
    edge_signal = (
        signal[..., interpolation_indices] * (1.0 - fractions) + signal[..., interpolation_indices + 1] * fractions
    )
    edge_indices = np.clip(edge_indices, 0, wavelength.size - 1)
    edge_area = cumulative_area[..., edge_indices] + 0.5 * (signal[..., edge_indices] + edge_signal) * (
        edges - wavelength[edge_indices]
    )
    return np.diff(edge_area, axis=-1) / np.diff(edges)


def _read_wavelength_grid_csv(path: Path) -> np.ndarray:
    wavelengths = []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(line for line in stream if line.strip() and not line.lstrip().startswith("#"))
        if (reader.fieldnames or []).count("wavelength_nm") != 1:
            raise ValueError(f"Wavelength grid '{path}' must contain exactly one wavelength_nm column.")
        for row in reader:
            value = row.get("wavelength_nm")
            try:
                wavelengths.append(float(value or ""))
            except ValueError as exc:
                raise ValueError(
                    f"Wavelength grid '{path}' CSV record {reader.line_num} has invalid wavelength_nm={value!r}."
                ) from exc
    return np.asarray(wavelengths, dtype=float)


def instrument_wavelength_grid_nm(cfg: Dict[str, Any]) -> np.ndarray:
    uniform_fields = {"wavelength_min_nm", "wavelength_max_nm", "bin_nm"}
    array_grid = "wavelength_grid_nm" in cfg
    file_grid = "wavelength_grid_file" in cfg
    if sum((array_grid, file_grid, bool(uniform_fields.intersection(cfg)))) != 1:
        raise ValueError("Choose one detector grid source: wavelength_grid_nm, wavelength_grid_file, or uniform bounds.")
    if array_grid:
        return np.asarray(cfg["wavelength_grid_nm"], dtype=float)
    if file_grid:
        return _read_wavelength_grid_csv(resolve_path(cfg, cfg["wavelength_grid_file"]))
    if not uniform_fields.issubset(cfg):
        raise ValueError("Uniform detector grids require wavelength_min_nm, wavelength_max_nm, and bin_nm.")
    wmin = float(cfg["wavelength_min_nm"])
    wmax = float(cfg["wavelength_max_nm"])
    bin_nm = float(cfg["bin_nm"])
    if not np.isfinite([wmin, wmax, bin_nm]).all() or not (0.0 < wmin < wmax and bin_nm > 0.0):
        raise ValueError("Instrument wavelength bounds must be finite, positive and ordered, and bin_nm positive.")
    return np.arange(wmin, wmax + 0.5 * bin_nm, bin_nm)


def normalize_instrument_config(cfg: Dict[str, Any]) -> Dict[str, Any]:
    out = dict(cfg)
    out.setdefault("nuisance", {})
    out["throughput"] = normalize_throughput_config(out)
    out["lsf"] = normalize_lsf_config(out)
    out["baseline"] = normalize_baseline_config(out)
    return out
