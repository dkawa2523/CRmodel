"""Summarize held-out spectra and plot a single-temperature recovery benchmark.

This module owns presentation and result-file concerns that are shared by
Maxwellian recovery scenarios.  Scenario scripts remain responsible for
defining the physical case, generating measurements, running the inverse
solver, and deciding what scientific claim is permitted.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes

from ..inverse.optimize import FitResult, InverseSolver
from ..inverse.spectral_fit import SpectralFit
from ..inverse.window_metrics import window_mask

ScoreMetric = dict[str, float | int | None]
SpectrumSeries = dict[str, np.ndarray]


@dataclass(frozen=True)
class TemperatureRecoveryFigureSpec:
    """Labels and reference values for the fixed 2x2 recovery overview."""

    truth_te_eV: float
    initial_te_eV: float
    channel_order: tuple[str, str]
    channel_titles: tuple[str, str]
    title: str


@dataclass(frozen=True)
class RecoveryBundleResult:
    """Metrics calculated while exporting a recovery result bundle."""

    score_metrics: dict[str, ScoreMetric]
    fit_kernel_ids: set[str]
    distinct_holdout_kernel_ids: set[str]


def _standardized_rmse(residuals: list[np.ndarray]) -> ScoreMetric:
    if not residuals:
        return {"standardized_rmse": None, "pixel_count": 0}
    stacked = np.concatenate(residuals)
    return {
        "standardized_rmse": float(np.sqrt(np.mean(stacked**2))),
        "pixel_count": int(len(stacked)),
    }


def _score_masks(record: SpectralFit, fitted_kernels: set[str]) -> dict[str, np.ndarray]:
    score = record.used_for_score
    if score is None:
        raise ValueError(f"Benchmark observation '{record.observation_id}' has no prepared score selection.")
    if np.any(record.used_for_fit & score):
        raise ValueError(f"Benchmark observation '{record.observation_id}' has fitted pixels in a score window.")
    distinct, branch = np.zeros_like(score), np.zeros_like(score)
    for window in record.windows:
        if window["analysis_role"] != "score" or not window.get("kernel_id"):
            continue
        target = branch if str(window["kernel_id"]) in fitted_kernels else distinct
        target |= window_mask(record.wavelength_nm, window["center_nm"], window["half_width_nm"]) & score
    return {"all": score, "distinct_kernel_holdout": distinct, "branch_holdout": branch}


def _kernel_support(records: list[SpectralFit]) -> tuple[set[str], set[str]]:
    fitted, scored = set(), set()
    for record in records:
        for window in record.windows:
            kernel = window.get("kernel_id")
            if not kernel:
                continue
            if window["analysis_role"] == "fit" and window["fit_selection_pixel_count"] > 0:
                fitted.add(str(kernel))
            elif window["analysis_role"] == "score" and record.used_for_score is not None and np.any(
                window_mask(record.wavelength_nm, window["center_nm"], window["half_width_nm"]) & record.used_for_score
            ):
                scored.add(str(kernel))
    return fitted, scored - fitted


def _compare_spectra(
    solver: InverseSolver,
    fit: FitResult,
    fitted_kernels: set[str],
) -> tuple[dict[str, ScoreMetric], dict[str, SpectrumSeries]]:
    _, initial = solver.evaluate_case(solver.case_cfg, include_constraints=False)
    initial_predictions = {
        (record.instrument_id, record.observation_id): record.predicted for record in initial["spectral_fits"]
    }
    replicate_ids = {
        (instrument, item.id): item.replicate_id
        for instrument, records in solver.measurements.items() for item in records
    }
    score_residuals: dict[str, list[np.ndarray]] = {
        "all": [],
        "distinct_kernel_holdout": [],
        "branch_holdout": [],
    }
    representative_spectra: dict[str, SpectrumSeries] = {}
    for record in fit.spectral_fits:
        sigma = record.sigma
        if sigma is None:
            raise ValueError(f"Benchmark observation '{record.observation_id}' requires pointwise sigma.")
        binding = (record.instrument_id, record.observation_id)
        score_masks = _score_masks(record, fitted_kernels)
        for label, valid in score_masks.items():
            if np.any(valid):
                score_residuals[label].append(record.residual[valid] / sigma[valid])
        if replicate_ids[binding] == "rep_0":
            representative_spectra[record.instrument_id] = {
                "wavelength_nm": record.wavelength_nm,
                "measured": record.measured,
                "sigma": sigma,
                "initial": initial_predictions[binding],
                "optimized": record.predicted,
            }
    return (
        {label: _standardized_rmse(values) for label, values in score_residuals.items()},
        representative_spectra,
    )


def _profile_points(fit: FitResult) -> list[dict[str, Any]]:
    profiles = (fit.parameter_profiles or {}).get("profiles", {})
    return list(profiles.get("electron_temperature_eV", {}).get("points", []))


def _shade_windows(axis: Axes, windows: list[dict[str, Any]]) -> None:
    labels_used: set[str] = set()
    for window in windows:
        role = str(window.get("analysis_role", "fit"))
        if role not in {"fit", "score"}:
            continue
        center = float(window["center_nm"])
        half_width = float(window.get("half_width_nm", 1.0))
        label = "fit windows" if role == "fit" else "held-out windows"
        axis.axvspan(
            center - half_width,
            center + half_width,
            color="#4c78a8" if role == "fit" else "#f2a900",
            alpha=0.09 if role == "fit" else 0.14,
            linewidth=0.0,
            label=label if label not in labels_used else None,
        )
        labels_used.add(label)


def _plot_spectrum_panel(
    axis: Axes,
    spectrum: SpectrumSeries,
    title: str,
    initial_te_eV: float,
    fitted_te_eV: float,
    windows: list[dict[str, Any]],
) -> None:
    scale = max(float(np.max(np.abs(spectrum["measured"]))), 1.0e-30)
    wavelength = spectrum["wavelength_nm"]
    axis.fill_between(
        wavelength,
        (spectrum["measured"] - spectrum["sigma"]) / scale,
        (spectrum["measured"] + spectrum["sigma"]) / scale,
        color="0.75",
        alpha=0.35,
        linewidth=0.0,
        label=r"measurement $\pm1\sigma$",
    )
    axis.scatter(
        wavelength,
        spectrum["measured"] / scale,
        s=11.0,
        color="black",
        alpha=0.68,
        linewidths=0.0,
        label="synthetic measurement",
        zorder=4,
    )
    axis.plot(
        wavelength,
        spectrum["initial"] / scale,
        color="#777777",
        linewidth=1.7,
        linestyle="--",
        label=f"initial ({initial_te_eV:.1f} eV)",
    )
    axis.plot(
        wavelength,
        spectrum["optimized"] / scale,
        color="#d62728",
        linewidth=2.0,
        label=f"optimized ({fitted_te_eV:.3f} eV)",
    )
    _shade_windows(axis, windows)
    axis.set_title(title, loc="left", fontweight="bold")
    axis.set_xlabel("Wavelength (nm)")
    axis.set_ylabel("Normalized signal")
    axis.set_ylim(bottom=-0.035)
    axis.grid(alpha=0.18)
    axis.legend(fontsize=7.5, ncol=2, loc="upper right")


def _plot_profile_panel(axis: Axes, fit: FitResult, truth_te_eV: float) -> None:
    points = _profile_points(fit)
    profile_te = np.asarray([float(point["value"]) for point in points], dtype=float)
    profile_delta = np.asarray(
        [float(point["delta_measurement_sum_squares"]) for point in points],
        dtype=float,
    )
    order = np.argsort(profile_te)
    axis.semilogy(
        profile_te[order],
        np.maximum(profile_delta[order], 1.0e-3),
        marker="o",
        markersize=5.5,
        linewidth=1.8,
        color="#4c78a8",
    )
    axis.axvline(truth_te_eV, color="black", linewidth=1.5, label="truth")
    axis.axvline(
        float(fit.x_opt[0]),
        color="#d62728",
        linewidth=1.7,
        linestyle="--",
        label="estimate",
    )
    axis.set_title("(c) Conditional temperature profile", loc="left", fontweight="bold")
    axis.set_xlabel("Maxwellian effective $T_e$ (eV)")
    axis.set_ylabel(r"$\Delta\chi^2_{measurement}$")
    axis.grid(alpha=0.2, which="both")
    axis.legend()


def _write_overview_figure(
    output_dir: Path,
    fit: FitResult,
    representative_spectra: dict[str, SpectrumSeries],
    spec: TemperatureRecoveryFigureSpec,
) -> None:
    figure, axes = plt.subplot_mosaic(
        [["first", "second"], ["profile", "profile"]], figsize=(12.0, 7.8), constrained_layout=True,
    )
    windows_by_channel = {record.instrument_id: record.windows for record in fit.spectral_fits}
    for axis, instrument_id, title in zip(
        (axes["first"], axes["second"]), spec.channel_order, spec.channel_titles, strict=True,
    ):
        _plot_spectrum_panel(
            axis,
            representative_spectra[instrument_id],
            title,
            spec.initial_te_eV,
            float(fit.x_opt[0]),
            windows_by_channel[instrument_id],
        )
    _plot_profile_panel(axes["profile"], fit, spec.truth_te_eV)
    figure.suptitle(spec.title, fontweight="bold")
    figure_dir = output_dir / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)
    figure.savefig(figure_dir / "benchmark_overview.png", dpi=220)
    plt.close(figure)


def write_single_temperature_recovery_bundle(
    output_dir: Path,
    solver: InverseSolver,
    fit: FitResult,
    figure_spec: TemperatureRecoveryFigureSpec,
) -> RecoveryBundleResult:
    """Score held-out spectra and write the benchmark-specific overview.

    The caller writes the spectra and audits through the standard result writer.
    """

    fitted, distinct = _kernel_support(fit.spectral_fits)
    score_metrics, representative_spectra = _compare_spectra(solver, fit, fitted)
    _write_overview_figure(
        output_dir,
        fit,
        representative_spectra,
        figure_spec,
    )
    return RecoveryBundleResult(score_metrics, fitted, distinct)
