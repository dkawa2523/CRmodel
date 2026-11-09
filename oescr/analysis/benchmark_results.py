"""Numerical analysis of canonical fit bundles against generated benchmark truth."""

from __future__ import annotations

import csv
import hashlib
import io
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

from oescr.analysis.benchmark_metrics import spectral_correlation
from oescr.analysis.benchmark_renderers import write_flat_csv, write_markdown_report, write_spectral_comparisons
from oescr.inverse.optimize import InverseSolver
from oescr.inverse.reporting import load_fit_result
from oescr.inverse.spectral_fit import SpectralFit
from oescr.inverse.window_metrics import supported_ratio_pair_indices, window_ratio_log_error
from oescr.io.normalize import normalize_case_config
from oescr.io.pathmap import get_path
from oescr.io.run_output import resolve_result_file
from oescr.io.yaml_loader import load_yaml, save_yaml

BENCH_ROOT = Path(__file__).resolve().parents[2] / "examples" / "benchmarks"


def resolve_benchmark_dir(value: str) -> Path:
    path = Path(value)
    if path.is_absolute():
        return path
    candidate = (BENCH_ROOT / value).resolve()
    if candidate.exists():
        return candidate
    return path.resolve()


def _load_benchmark_case(path: Path) -> Dict[str, Any]:
    return normalize_case_config(load_yaml(path))


def _validate_result_case_consistency(
    solver: InverseSolver,
    result: Dict[str, Any],
    optimized_case: Dict[str, Any] | None,
) -> Dict[str, float]:
    """Read recorded fit values and reject mixed result/case files for replay."""

    reported = result.get("parameters")
    expected_names = solver.params.names()
    if not isinstance(reported, dict) or set(reported) != set(expected_names):
        raise ValueError(
            "result.yaml parameters do not match the inverse parameter definition; "
            "regenerate result.yaml and case_opt.yaml together."
        )
    values = {name: float(reported[name]) for name in expected_names}
    if not all(np.isfinite(list(values.values()))):
        raise ValueError("result.yaml contains non-finite parameter values.")
    if optimized_case is not None:
        for parameter in solver.params.params:
            case_value = float(get_path(optimized_case, parameter.path))
            if not np.isclose(case_value, values[parameter.name], rtol=1.0e-10, atol=0.0):
                raise ValueError(f"result.yaml parameter '{parameter.name}' disagrees with the optimized case.")
    return values


def _read_saved_spectrum(path: Path, entry: Dict[str, Any], content: bytes) -> SpectralFit:
    reader = csv.DictReader(io.StringIO(content.decode("utf-8"), newline=""))
    required = {
        "wavelength_nm", "measured", "predicted", "sigma", "used_for_fit", "pixel_status",
        "pixel_width_nm", "valid_pixels", "detector_indices",
    }
    if not required.issubset(reader.fieldnames or ()):
        raise ValueError(f"Saved spectrum lacks detector support in {path}. Regenerate the fit or request --replay.")
    rows = list(reader)
    if not rows:
        raise ValueError(f"Saved spectrum has no detector rows: {path}.")

    def column(name: str) -> np.ndarray:
        return np.asarray([float(row[name]) if row[name] else np.nan for row in rows])

    def mask(name: str) -> np.ndarray:
        values = [row.get(name, "0") for row in rows]
        if any(value not in {"0", "1"} for value in values):
            raise ValueError(f"Invalid detector mask '{name}' in {path}.")
        return np.asarray([value == "1" for value in values])

    return SpectralFit(
        instrument_id=str(entry["instrument_id"]),
        observation_id=str(entry["observation_id"]),
        prediction_key=str(entry["prediction_key"]),
        output_basis=str(entry["output_basis"]),
        output_unit=str(entry["output_unit"]),
        wavelength_nm=column("wavelength_nm"),
        measured=column("measured"),
        predicted=column("predicted"),
        sigma=column("sigma") if any(row["sigma"] for row in rows) else None,
        used_for_fit=mask("used_for_fit"),
        pixel_status=np.asarray([row["pixel_status"] for row in rows]),
        pixel_width_nm=column("pixel_width_nm"),
        windows=entry.get("windows", []),
        detector_indices=np.asarray([int(row["detector_indices"]) for row in rows]),
        valid_pixels=mask("valid_pixels"),
        used_for_score=mask("used_for_score"),
    )


def _saved_spectra(result_dir: Path, result: Dict[str, Any]) -> list[SpectralFit]:
    entries = result.get("spectral_fits")
    if not entries:
        raise ValueError("result.yaml has no saved spectra. Regenerate the fit or request --replay.")
    records: list[SpectralFit] = []
    seen: set[str] = set()
    for entry in entries:
        path = resolve_result_file(result_dir, entry["file"])
        content = path.read_bytes()
        if entry.get("sha256") is None:
            raise ValueError(f"Saved spectrum lacks a content hash in {path}. Regenerate the fit or request --replay.")
        if hashlib.sha256(content).hexdigest() != entry["sha256"]:
            raise ValueError(f"Saved spectrum differs from the published fit: {path}.")
        record = _read_saved_spectrum(path, entry, content)
        if record.observation_id in seen:
            raise ValueError(f"Duplicate saved observation '{record.observation_id}'.")
        records.append(record)
        seen.add(record.observation_id)
    return records


def _scenario_analysis(
    scenario_name: str,
    case_cfg: Dict[str, Any],
    solver: InverseSolver,
) -> Dict[str, Any]:
    residuals, aux = solver.evaluate_case(case_cfg)
    return _score_spectra(
        scenario_name,
        aux["spectral_fits"],
        solver.windows,
        cost=0.5 * float(np.dot(residuals, residuals)),
        corrections=aux.get("gain_offset", {}),
        origin="recomputed",
    )


def _score_spectra(
    scenario_name: str,
    spectral_fits: list[SpectralFit],
    windows: List[Dict[str, Any]],
    *,
    cost: float,
    corrections: dict,
    origin: str,
) -> Dict[str, Any]:
    windows_by_name = {str(window["name"]): window for window in windows}
    chord_metrics: List[Dict[str, Any]] = []
    window_entries: List[Dict[str, Any]] = []
    for fit in spectral_fits:
        inst_id, observation_id = fit.instrument_id, fit.observation_id
        valid = fit.valid_pixels
        if valid is None or fit.used_for_score is None or fit.pixel_width_nm is None:
            raise ValueError("Benchmark analysis requires the bound detector pixels and their selection.")
        measured = fit.measured[valid]
        predicted = fit.predicted[valid]
        if not np.all(np.isfinite(predicted)):
            raise ValueError(f"Non-finite predictions on valid detector pixels for {inst_id}/{observation_id}.")
        correction = corrections.get((inst_id, observation_id), {})
        binding = {
            "scenario": scenario_name,
            "instrument_id": inst_id,
            "observation_id": observation_id,
            "prediction_key": fit.prediction_key,
        }
        if len(measured):
            rmse = float(np.sqrt(np.mean((predicted - measured) ** 2)))
            signal_std = float(np.std(measured))
            metrics = {
                "correlation": spectral_correlation(measured, predicted),
                "rmse": rmse,
                "nrmse_std": rmse / signal_std if signal_std > 0.0 else None,
            }
        else:
            metrics = {"correlation": None, "rmse": None, "nrmse_std": None}
        chord_metrics.append(
            {
                **binding,
                **metrics,
                "gain": float(correction.get("gain", 1.0)),
                "offset": float(correction.get("offset", 0.0)),
                "valid_pixel_count": int(np.sum(valid)),
                "fit_pixel_count": int(np.count_nonzero(fit.used_for_fit)),
                "score_pixel_count": int(np.count_nonzero(fit.used_for_score)),
                "excluded_pixel_count": int(len(valid) - np.sum(valid)),
            }
        )
        for comparison in fit.windows:
            name = comparison["name"]
            window = windows_by_name[name]
            row = {
                **binding,
                "window_name": name,
                "family": str(window.get("family", "")),
                "kind": str(window.get("kind", "")),
                "species": str(window.get("species", "")),
                "center_nm": comparison["center_nm"],
                "half_width_nm": comparison["half_width_nm"],
                "analysis_role": comparison["analysis_role"],
                "observed_pixel_count": comparison["observed_pixel_count"],
            }
            if "measured_peak" in comparison:
                row["peak_shift_nm"] = (
                    comparison["predicted_peak_wavelength_nm"] - comparison["measured_peak_wavelength_nm"]
                )
            for metric in ("area", "peak"):
                if f"measured_{metric}" in comparison:
                    observed = comparison[f"measured_{metric}"]
                    modeled = comparison[f"predicted_{metric}"]
                    row[f"measurement_{metric}"] = observed
                    row[f"prediction_{metric}"] = modeled
                    row[f"{metric}_ratio"] = modeled / max(abs(observed), 1.0e-30)
            window_entries.append(row)
    return {
        "cost": cost,
        "origin": origin,
        "chord_metrics": chord_metrics,
        "window_metrics": window_entries,
        "spectral_fits": spectral_fits,
    }


def _parameter_rows(solver: InverseSolver, truth: Dict[str, Any], optimized: Dict[str, float]) -> List[Dict[str, Any]]:
    """Use normalized parameters for both explicit and compact-array inputs."""
    rows = []
    for parameter in solver.params.params:
        initial = float(get_path(solver.case_cfg, parameter.path))
        reference = float(get_path(truth, parameter.path))
        value = optimized[parameter.name]
        denominator = abs(reference)
        rows.append(
            {
                "name": parameter.name,
                "path": parameter.path,
                "role": parameter.role,
                "initial": initial,
                "optimized": value,
                "truth": reference,
                "initial_absolute_error": abs(initial - reference),
                "optimized_absolute_error": abs(value - reference),
                "initial_relative_error": abs(initial - reference) / denominator if denominator else None,
                "optimized_relative_error": abs(value - reference) / denominator if denominator else None,
            }
        )
    return rows


def _validate_comparison_pixels(scenarios: Dict[str, Dict[str, Any]]) -> None:
    """Require the same QC, detector coordinates, and fit/score selections as truth."""

    def records(scenario: str) -> dict:
        return {(fit.instrument_id, fit.observation_id, fit.prediction_key): fit
                for fit in scenarios[scenario]["spectral_fits"]}

    truth = records("truth")
    for scenario in ("init", "opt"):
        candidate = records(scenario)
        if candidate.keys() != truth.keys():
            raise ValueError(f"Benchmark scenario '{scenario}' has different observation bindings than truth.")
        for key, reference in truth.items():
            fit = candidate[key]
            valid = reference.valid_pixels
            if (
                not np.array_equal(fit.valid_pixels, valid)
                or not np.array_equal(fit.used_for_fit, reference.used_for_fit)
                or not np.array_equal(fit.used_for_score, reference.used_for_score)
                or not np.array_equal(fit.detector_indices, reference.detector_indices)
                or not np.array_equal(fit.pixel_status, reference.pixel_status)
                or not np.array_equal(fit.measured, reference.measured, equal_nan=True)
                or ((fit.sigma is None) != (reference.sigma is None))
                or (fit.sigma is not None and not np.array_equal(fit.sigma, reference.sigma, equal_nan=True))
                or (fit.output_basis, fit.output_unit) != (reference.output_basis, reference.output_unit)
                or fit.wavelength_nm.shape != reference.wavelength_nm.shape
                or not np.allclose(fit.wavelength_nm, reference.wavelength_nm, rtol=0.0, atol=1.0e-8)
                or not np.allclose(fit.pixel_width_nm, reference.pixel_width_nm, rtol=0.0, atol=1.0e-8)
            ):
                raise ValueError(f"Benchmark scenario '{scenario}' has different observations or detector support for {key}.")
            measured_window_keys = (
                "name", "center_nm", "half_width_nm", "analysis_role", "observed_pixel_count", "observed_width_nm",
                "measured_area", "measured_peak", "measured_peak_wavelength_nm",
            )
            measured_windows = [{key: window.get(key) for key in measured_window_keys} for window in fit.windows]
            reference_windows = [{key: window.get(key) for key in measured_window_keys} for window in reference.windows]
            if measured_windows != reference_windows:
                raise ValueError(f"Benchmark scenario '{scenario}' has different measured window support for {key}.")


def _scenario_overview_rows(scenarios: Dict[str, Dict[str, Any]]) -> List[Dict[str, Any]]:
    rows = []
    for name, data in scenarios.items():
        supported = [row for row in data["chord_metrics"] if row["valid_pixel_count"] > 0]
        rows.append(
            {
                "scenario": name,
                "cost": data["cost"],
                "prediction_source": data["origin"],
                "observation_count": len(supported),
                **{
                    f"mean_{key}": (
                        sum(float(row[key]) for row in supported) / len(supported)
                        if supported and all(row[key] is not None for row in supported)
                        else None
                    )
                    for key in ("correlation", "nrmse_std")
                },
            }
        )
    return rows


def _metric_values_from_window_row(row: Dict[str, Any], metric: str) -> Tuple[float, float]:
    if metric not in {"area", "peak"}:
        raise ValueError(f"Unsupported pair metric: {metric}")
    return float(row.get(f"prediction_{metric}", np.nan)), float(row[f"measurement_{metric}"])


def _ratio_rows(
    window_rows: List[Dict[str, Any]],
    ratio_pairs: List[Dict[str, Any]],
) -> List[Dict[str, Any]]:
    grouped: Dict[Tuple[str, str, str], List[Dict[str, Any]]] = {}
    for row in window_rows:
        if row["analysis_role"] == "fit":
            key = (row["scenario"], row["instrument_id"], row["observation_id"])
            grouped.setdefault(key, []).append(row)

    out_rows: List[Dict[str, Any]] = []
    for (scenario, instrument_id, observation_id), rows in grouped.items():
        by_window = {str(row["window_name"]): row for row in rows}
        measured_features = {
            name: {metric: float(row[f"measurement_{metric}"])
                   for metric in ("area", "peak") if f"measurement_{metric}" in row}
            for name, row in by_window.items()
        }
        supported_pairs = set(supported_ratio_pair_indices(measured_features, ratio_pairs))
        for index, pair in enumerate(ratio_pairs):
            numerator = str(pair["numerator"])
            denominator = str(pair["denominator"])
            metric = str(pair.get("metric", "peak"))
            if numerator not in by_window or denominator not in by_window:
                continue
            row = {
                "scenario": scenario,
                "instrument_id": instrument_id,
                "observation_id": observation_id,
                "prediction_key": rows[0]["prediction_key"],
                "pair_name": str(pair.get("name", f"pair_{index}")),
                "numerator": numerator,
                "denominator": denominator,
                "metric": metric,
                "status": "measurement_unavailable",
            }
            if metric in measured_features[numerator] and metric in measured_features[denominator]:
                row["status"] = "unsupported_measurement"
                if index in supported_pairs:
                    pred_num, meas_num = _metric_values_from_window_row(by_window[numerator], metric)
                    pred_den, meas_den = _metric_values_from_window_row(by_window[denominator], metric)
                    row.update(status="prediction_undefined", measured_ratio=meas_num / meas_den)
                    log_error = window_ratio_log_error(pred_num, pred_den, meas_num, meas_den)
                    if log_error is not None:
                        row.update(status="compared", predicted_ratio=pred_num / pred_den, log_ratio_error=log_error)
            out_rows.append(row)
    return out_rows


def analyze_one(bench_dir: Path, result_dir_name: str, out_name: str, *, replay: bool = False) -> Path:
    """Score saved fitted spectra by default; replay only when explicitly requested."""
    bench_dir = bench_dir.resolve()
    result_dir = (bench_dir / "runs" / result_dir_name).resolve()
    out_dir = resolve_result_file(result_dir, out_name)
    result_path = result_dir / "result.yaml"
    result_summary = load_fit_result(result_path)
    benchmark_meta = load_yaml(bench_dir / "benchmark_meta.yaml")
    truth_cfg = _load_benchmark_case(bench_dir / "case_truth.yaml")
    solver = InverseSolver.from_yaml(bench_dir / "case_init.yaml", bench_dir / "inverse.yaml")
    opt_cfg = (
        _load_benchmark_case(resolve_result_file(result_dir, result_summary["case_opt"]))
        if replay else None
    )
    parameters = _validate_result_case_consistency(solver, result_summary, opt_cfg)
    scenarios = {
        name: _scenario_analysis(name, cfg, solver)
        for name, cfg in (("init", solver.case_cfg), ("truth", truth_cfg))
    }
    if opt_cfg is None:
        saved_spectra = _saved_spectra(result_dir, result_summary)
        corrections = {
            (record["instrument_id"], record["observation_id"]): record
            for record in result_summary.get("gain_offset", [])
        }
        scenarios["opt"] = _score_spectra(
            "opt", saved_spectra, solver.windows,
            cost=float(result_summary["cost"]), corrections=corrections, origin="saved",
        )
    else:
        scenarios["opt"] = _scenario_analysis("opt", opt_cfg, solver)
    _validate_comparison_pixels(scenarios)
    scenarios = {name: scenarios[name] for name in ("init", "opt", "truth")}
    window_rows = [row for data in scenarios.values() for row in data["window_metrics"]]
    pair_rows = _ratio_rows(window_rows, list(benchmark_meta.get("score_ratio_pairs", [])))
    summary = {
        "benchmark_id": str(benchmark_meta.get("benchmark_id", bench_dir.name)),
        "title": str(benchmark_meta.get("title", bench_dir.name)),
        "interpretation": "generated_self_consistency",
        "source_citation": str(benchmark_meta.get("source", {}).get("citation", "")),
        "saved_fit": {"success": bool(result_summary["success"]), "cost": float(result_summary["cost"])},
        "scenario_summary": _scenario_overview_rows(scenarios),
        "parameter_recovery": _parameter_rows(solver, truth_cfg, parameters),
    }
    save_yaml(summary, out_dir / "analysis_summary.yaml")
    write_markdown_report(out_dir / "analysis_report.md", summary)
    write_flat_csv(out_dir / "scenario_metrics.csv", summary["scenario_summary"])
    write_flat_csv(out_dir / "parameter_recovery.csv", summary["parameter_recovery"])
    write_flat_csv(out_dir / "chord_metrics.csv", [row for data in scenarios.values() for row in data["chord_metrics"]])
    write_flat_csv(out_dir / "window_metrics.csv", window_rows)
    write_flat_csv(out_dir / "ratio_metrics.csv", pair_rows)
    write_spectral_comparisons(out_dir / "spectral_comparisons.csv", scenarios)
    return out_dir
