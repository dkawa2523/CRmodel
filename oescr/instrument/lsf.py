from __future__ import annotations

import math
from abc import abstractmethod
from dataclasses import dataclass
from typing import Any, Dict, Mapping, Protocol

import numpy as np
from scipy.signal import fftconvolve
from scipy.special import voigt_profile

from ..plugins import PluginBase, PluginRegistry

LSF_PLUGINS: PluginRegistry["LSFPlugin"] = PluginRegistry("lsf")


class PreparedLSF(Protocol):
    def apply(self, values: np.ndarray) -> np.ndarray: ...


class LSFPlugin(PluginBase):
    has_long_wings = False

    @abstractmethod
    def padding_radius_nm(self, spec: Mapping[str, Any], dx_nm: float) -> float:
        """Return the source padding needed around the detector coverage."""
        raise NotImplementedError

    @abstractmethod
    def prepare(
        self, spec: Mapping[str, Any], source: np.ndarray, target: np.ndarray, shift_nm: float,
    ) -> PreparedLSF:
        """Prepare the physical wavelength redistribution used for prediction."""
        raise NotImplementedError


def gaussian_kernel(dx_nm: float, fwhm_nm: float) -> np.ndarray:
    sigma = max(fwhm_nm / 2.35482004503, 1.0e-12)
    half = max(3, math.ceil(5.0 * sigma / max(dx_nm, 1.0e-12)))
    x = np.arange(-half, half + 1, dtype=float) * dx_nm
    k = np.exp(-0.5 * (x / sigma) ** 2)
    return k / np.sum(k)


@dataclass(frozen=True)
class CompactConvolution:
    kernel: np.ndarray
    wavelength_nm: np.ndarray
    shift_nm: float

    def apply(self, values: np.ndarray) -> np.ndarray:
        if self.shift_nm:
            wavelength = self.wavelength_nm
            values = np.asarray([
                np.interp(wavelength, wavelength - self.shift_nm, row, left=0.0, right=0.0)
                for row in values.reshape(-1, wavelength.size)
            ]).reshape(values.shape)
        return convolve_lsf(values, self.kernel)


@dataclass(frozen=True)
class VoigtConvolution:
    """Apply a full Voigt profile from disjoint uniform source blocks to one output grid."""

    blocks: tuple[tuple[slice, float], ...]
    output_size: int
    step_nm: float
    sigma_nm: float
    gamma_nm: float

    def apply(self, values: np.ndarray) -> np.ndarray:
        output = np.zeros((*values.shape[:-1], self.output_size), dtype=float)
        for source_slice, first_offset in self.blocks:
            source = values[..., source_slice].copy()
            if not np.any(source):
                continue
            source[..., 0] *= 0.5
            source[..., -1] *= 0.5
            # Only the source-to-output offsets matter. The array length does
            # not depend on the physical gap between a source block and detector.
            offsets = first_offset + self.step_nm * np.arange(source.shape[-1] + self.output_size - 1)
            weights = voigt_profile(offsets, self.sigma_nm, self.gamma_nm) * self.step_nm
            output += fftconvolve(source, weights.reshape((1,) * (values.ndim - 1) + (-1,)), mode="valid", axes=-1)
        return output


class _GaussianLSF(LSFPlugin):
    kind = "gaussian"
    description = "Gaussian line-spread function."
    config_schema = {
        "type": "object",
        "required": ["kind", "fwhm_nm"],
        "properties": {
            "kind": {"const": "gaussian"},
            "fwhm_nm": {"type": "number", "exclusiveMinimum": 0},
        },
        "additionalProperties": False,
    }

    def padding_radius_nm(self, spec: Mapping[str, Any], dx_nm: float) -> float:
        return 0.5 * (gaussian_kernel(dx_nm, float(spec["fwhm_nm"])).size - 1) * dx_nm

    def prepare(
        self, spec: Mapping[str, Any], source: np.ndarray, target: np.ndarray, shift_nm: float,
    ) -> CompactConvolution:
        kernel = gaussian_kernel(float(target[1] - target[0]), float(spec["fwhm_nm"]))
        kernel.flags.writeable = False
        return CompactConvolution(kernel, target, shift_nm)


class _VoigtLSF(LSFPlugin):
    kind = "voigt"
    description = "Voigt line-spread function with Gaussian and Lorentzian widths."
    has_long_wings = True
    config_schema = {
        "type": "object",
        "required": ["kind", "fwhm_g_nm", "fwhm_l_nm"],
        "properties": {
            "kind": {"const": "voigt"},
            "fwhm_g_nm": {"type": "number", "exclusiveMinimum": 0},
            "fwhm_l_nm": {"type": "number", "exclusiveMinimum": 0},
        },
        "additionalProperties": False,
    }

    def padding_radius_nm(self, spec: Mapping[str, Any], dx_nm: float) -> float:
        # The convolution includes every modeled source block at its actual offset.
        return 0.0

    def prepare(
        self, spec: Mapping[str, Any], source: np.ndarray, target: np.ndarray, shift_nm: float,
    ) -> VoigtConvolution:
        dx_nm = float(target[1] - target[0])
        steps = np.diff(source)
        gaps = steps > 1.5 * dx_nm
        if not np.allclose(steps[~gaps], dx_nm, rtol=1.0e-7, atol=1.0e-12):
            raise ValueError("Voigt convolution requires uniform source blocks at the output grid spacing.")
        breaks = np.concatenate(([0], np.flatnonzero(gaps) + 1, [source.size]))
        if np.any(np.diff(breaks) < 2):
            raise ValueError("Voigt convolution requires at least two samples per source block.")
        blocks = tuple(
            (slice(start, stop), float(target[0] + shift_nm - source[stop - 1]))
            for start, stop in zip(breaks[:-1], breaks[1:], strict=True)
        )
        sigma_nm = float(spec["fwhm_g_nm"]) / 2.35482004503
        gamma_nm = float(spec["fwhm_l_nm"]) / 2.0
        return VoigtConvolution(blocks, target.size, dx_nm, sigma_nm, gamma_nm)


LSF_PLUGINS.register(_GaussianLSF())
LSF_PLUGINS.register(_VoigtLSF())


def normalize_lsf_config(inst_cfg: Mapping[str, Any]) -> Dict[str, Any]:
    lsf = dict(inst_cfg.get("lsf", {"kind": "gaussian", "fwhm_nm": 0.5}))
    lsf.setdefault("kind", "gaussian")
    if lsf["kind"] == "gaussian":
        lsf.setdefault("fwhm_nm", 0.5)
    return lsf


def convolve_lsf(intensity: np.ndarray, kernel: np.ndarray) -> np.ndarray:
    values = np.asarray(intensity, dtype=float)
    # Leading axes are independent spectra, never convolution directions.
    kernel_shape = (1,) * (values.ndim - 1) + (len(kernel),)
    return fftconvolve(values, kernel.reshape(kernel_shape), mode="same", axes=-1)
