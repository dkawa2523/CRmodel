#!/usr/bin/env python
"""Run the focused six-upper-state Maxwellian Ar benchmark.

The benchmark is deliberately small: one plasma condition, two broad spectral
channels, three deterministic repeats per channel, and one fitted parameter
(the Maxwellian effective electron temperature).  It exercises the real
forward/inverse path while keeping the scientific claim separate from the
software recovery result.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.forward.model import OESCRModel
from oescr.inverse.optimize import InverseSolver
from oescr.inverse.reporting import write_fit_result
from oescr.inverse.spectral_fit import SpectralFit
from oescr.inverse.window_metrics import window_mask
from oescr.io.yaml_loader import load_yaml, save_yaml

ROOT = Path(__file__).resolve().parents[1]
BENCHMARK_DIR = ROOT / "examples" / "benchmarks" / "ar_six_kernel_candidate"
TRUTH_TE_EV = 4.0
INITIAL_TE_EV = 2.5
REPEAT_COUNT = 3


def _deterministic_repeat(
    intensity: np.ndarray,
    repeat_index: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Return a reproducible measurement-like repeat without a random seed."""

    peak = max(float(np.max(np.abs(intensity))), 1.0e-30)
    sigma = 0.007 * np.maximum(np.abs(intensity), 0.015 * peak)
    sample = np.arange(intensity.size, dtype=float)
    standardized_perturbation = 0.55 * np.sin(2.0 * np.pi * (sample + 7.0 * repeat_index) / 37.0) + 0.30 * np.cos(
        2.0 * np.pi * (sample + 11.0 * repeat_index) / 83.0
    )
    return intensity + sigma * standardized_perturbation, sigma


def _write_measurements(
    output_dir: Path,
    truth_spectra: dict[str, dict[str, dict[str, Any]]],
) -> list[dict[str, Any]]:
    directory = output_dir / "measurements"
    directory.mkdir(exist_ok=True)
    measurements = []

    for instrument_id, chord_map in truth_spectra.items():
        spectrum = chord_map["chord_0"]
        for repeat_index in range(REPEAT_COUNT):
            observation_id = f"{instrument_id}_rep_{repeat_index}"
            measured, sigma = _deterministic_repeat(spectrum["intensity"], repeat_index)
            path = directory / f"{observation_id}.csv"
            with path.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(["wavelength_nm", "intensity", "sigma"])
                writer.writerows(zip(spectrum["wavelength_nm"], measured, sigma, strict=True))
            measurements.append({
                "instrument_id": instrument_id,
                "id": observation_id,
                "prediction_key": "chord_0",
                "file": path.relative_to(output_dir).as_posix(),
                "output_basis": spectrum["output_basis"],
                "output_unit": spectrum["output_unit"],
            })
    return measurements


def _inverse_config(output_dir: Path, measurements: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "__base_dir__": str(output_dir.resolve()),
        "inference_mode": "relative_shape",
        "window_selection": {
            "mode": "window_union",
            "registry": str((BENCHMARK_DIR / "windows.yaml").resolve()),
        },
        "measurements": measurements,
        "fit": {
            "objective": {
                "auto_offset_fit": False,
                "auto_gain_scope": "instrument",
            },
            "local": {"max_nfev": 100},
            "profile": {
                "max_nfev": 60,
                "parameters": [
                    {
                        "name": "electron_temperature_eV",
                        "range": [1.5, 7.0],
                        "points": 13,
                    }
                ],
            },
        },
        "parameters": [
            {
                "name": "electron_temperature_eV",
                "path": "eedf.zones[0].te_eV",
                "scale": "linear",
                "role": "target",
                "bounds": [1.5, 7.0],
            }
        ],
    }


def _fit_kernel_ids(records: list[SpectralFit]) -> set[str]:
    return {
        str(window["kernel_id"])
        for record in records
        for window in record.windows
        if window["analysis_role"] == "fit" and window["fit_selection_pixel_count"] > 0 and window.get("kernel_id")
    }


def _score_holdout(
    records: list[SpectralFit],
    fitted_kernels: set[str],
) -> tuple[dict[str, dict[str, float | int | None]], set[str]]:
    residuals: dict[str, list[np.ndarray]] = {"all": [], "distinct_kernel_holdout": [], "branch_holdout": []}
    heldout_kernels = set()
    for record in records:
        score = record.used_for_score
        if score is None or record.sigma is None or np.any(record.used_for_fit & score):
            raise ValueError(f"Benchmark observation '{record.observation_id}' requires disjoint score pixels and sigma.")
        masks = {name: np.zeros_like(score) for name in residuals if name != "all"}
        for window in record.windows:
            kernel = window.get("kernel_id")
            if window["analysis_role"] != "score" or not kernel:
                continue
            selected = window_mask(record.wavelength_nm, window["center_nm"], window["half_width_nm"]) & score
            if kernel in fitted_kernels:
                masks["branch_holdout"] |= selected
            elif np.any(selected):
                masks["distinct_kernel_holdout"] |= selected
                heldout_kernels.add(kernel)
        for name, selected in {"all": score, **masks}.items():
            if np.any(selected):
                residuals[name].append(record.residual[selected] / record.sigma[selected])
    metrics = {}
    for name, blocks in residuals.items():
        values = np.concatenate(blocks) if blocks else np.empty(0)
        metrics[name] = {
            "standardized_rmse": float(np.sqrt(np.mean(values**2))) if values.size else None,
            "pixel_count": int(values.size),
        }
    return metrics, heldout_kernels


def run_benchmark(output_dir: Path) -> dict[str, Any]:
    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    truth_model = OESCRModel.from_yaml(BENCHMARK_DIR / "case_truth.yaml")
    truth_spectra = truth_model.predict_spectra()
    measurements = _write_measurements(output_dir, truth_spectra)
    inverse_config = _inverse_config(output_dir, measurements)
    case_initial = load_yaml(BENCHMARK_DIR / "case_initial.yaml")
    solver = InverseSolver(case_initial, inverse_config)
    fit = solver.fit(audit=True)

    estimate_te_eV = float(fit.x_opt[0])
    relative_error = abs(estimate_te_eV - TRUTH_TE_EV) / TRUTH_TE_EV
    fitted_kernels = _fit_kernel_ids(fit.spectral_fits)
    score_metrics, heldout_kernels = _score_holdout(fit.spectral_fits, fitted_kernels)
    score_standardized_rmse = score_metrics["all"]["standardized_rmse"]
    distinct_holdout_rmse = score_metrics["distinct_kernel_holdout"]["standardized_rmse"]
    software_recovery_pass = bool(
        fit.success and fit.measurement_defined and relative_error <= 0.03
        and score_standardized_rmse is not None and score_standardized_rmse <= 2.0
        and distinct_holdout_rmse is not None and distinct_holdout_rmse <= 2.0
    )
    summary = {
        "benchmark": "ar_six_kernel_candidate",
        "interpretation": "generated_self_consistency",
        "truth_te_eV": TRUTH_TE_EV,
        "initial_te_eV": INITIAL_TE_EV,
        "estimated_te_eV": estimate_te_eV,
        "relative_te_error": relative_error,
        "score_metrics": score_metrics,
        "measurement_count": len(measurements),
        "spectral_channel_count": len(truth_spectra),
        "fit_distinct_kernel_count": len(fitted_kernels),
        "heldout_distinct_kernel_count": len(heldout_kernels),
        "fit_kernel_ids": sorted(fitted_kernels),
        "heldout_distinct_kernel_ids": sorted(heldout_kernels),
        "software_recovery_pass": software_recovery_pass,
    }
    save_yaml(inverse_config, output_dir / "inverse_config.yaml")
    save_yaml(summary, output_dir / "fit_summary.yaml")
    write_fit_result(fit, output_dir)
    return {"summary": summary, "output_dir": str(output_dir)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / ".local_outputs" / "ar_six_kernel_candidate",
    )
    args = parser.parse_args()
    result = run_benchmark(args.out)
    summary = result["summary"]
    print(f"output: {result['output_dir']}")
    print(
        "Te: "
        f"initial={summary['initial_te_eV']:.3f} eV, "
        f"truth={summary['truth_te_eV']:.3f} eV, "
        f"estimated={summary['estimated_te_eV']:.6f} eV"
    )
    print(f"software recovery: {summary['software_recovery_pass']}")
    print(f"interpretation: {summary['interpretation']}")
    raise SystemExit(0 if summary["software_recovery_pass"] else 1)


if __name__ == "__main__":
    main()
