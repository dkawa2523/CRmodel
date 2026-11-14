from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from oescr.analysis.benchmark_results import _ratio_rows, analyze_one
from oescr.inverse.optimize import FitResult, InverseSolver
from oescr.inverse.reporting import write_fit_result
from oescr.io.yaml_loader import load_yaml, save_yaml

ROOT = Path(__file__).resolve().parents[1]
NF3_BENCHMARK = ROOT / "examples" / "benchmarks" / "nf3_ar_ccp_clean_2023"


def test_ratio_comparison_distinguishes_undefined_prediction_from_missing_measurement() -> None:
    binding = {"scenario": "opt", "instrument_id": "uvvis", "observation_id": "obs", "prediction_key": "chord_0"}
    windows: list[dict[str, Any]] = [
        {**binding, "analysis_role": "fit", "window_name": "a", "measurement_peak": 2.0, "prediction_peak": 1.0},
        {**binding, "analysis_role": "fit", "window_name": "b", "measurement_peak": 1.0, "prediction_peak": 0.0},
        {**binding, "analysis_role": "score", "window_name": "held_out", "measurement_peak": 1000.0},
    ]
    pairs = [{"numerator": "a", "denominator": "b"}]
    row, = _ratio_rows(windows, pairs)
    assert row["status"] == "prediction_undefined"
    assert row["measured_ratio"] == 2.0
    assert "predicted_ratio" not in row

    del windows[1]["measurement_peak"]
    row, = _ratio_rows(windows, pairs)
    assert row["status"] == "measurement_unavailable"
    assert "measured_ratio" not in row


def test_benchmark_report_generation_writes_expected_artifacts(tmp_path: Path) -> None:
    result_directory = tmp_path / "inverse_result"
    result_directory.mkdir()
    previous_analysis = result_directory / "analysis"
    (previous_analysis / "plots").mkdir(parents=True)
    note = previous_analysis / "plots" / "user_note.txt"
    note.write_text("retain this note", encoding="utf-8")
    solver = InverseSolver.from_yaml(
        NF3_BENCHMARK / "case_init.yaml",
        NF3_BENCHMARK / "inverse.yaml",
    )
    x_initial = solver.params.initial_vector(solver.case_cfg)
    residual, details = solver.evaluate_case(solver.case_cfg)
    cost = 0.5 * float(np.dot(residual, residual))
    write_fit_result(
        FitResult(
            x_opt=np.asarray(x_initial, dtype=float),
            case_opt=solver.case_cfg,
            cost=cost,
            success=True,
            message="fixture",
            aux=details,
            parameters=solver.params.physical_values(x_initial),
            spectral_fits=details["spectral_fits"],
        ),
        result_directory,
    )

    output_directory = analyze_one(
        NF3_BENCHMARK,
        str(result_directory),
        "analysis",
    )

    for relative_path in (
        "analysis_summary.yaml",
        "analysis_report.md",
        "scenario_metrics.csv",
        "parameter_recovery.csv",
        "chord_metrics.csv",
        "window_metrics.csv",
        "ratio_metrics.csv",
        "spectral_comparisons.csv",
    ):
        output = output_directory / relative_path
        assert output.is_file()
        assert output.stat().st_size > 0

    summary = load_yaml(output_directory / "analysis_summary.yaml")
    assert summary["saved_fit"] == {"success": True, "measurement_defined": True, "cost": cost}
    optimized = next(row for row in summary["scenario_summary"] if row["scenario"] == "opt")
    assert optimized["cost"] == cost
    assert optimized["prediction_source"] == "saved"
    assert note.read_text(encoding="utf-8") == "retain this note"
    assert [row["name"] for row in summary["parameter_recovery"]] == solver.params.names()
    assert all(np.isclose(row["initial"], row["optimized"], rtol=1.0e-12, atol=0.0)
               for row in summary["parameter_recovery"])
    with (output_directory / "spectral_comparisons.csv").open(encoding="utf-8", newline="") as stream:
        comparisons = list(csv.DictReader(stream))
    assert {row["scenario"] for row in comparisons} == {"init", "opt", "truth"}
    assert len(comparisons) == 3 * sum(len(item.intensity) for items in solver.measurements.values() for item in items)
    first = comparisons[0]
    assert np.isclose(float(first["residual"]), float(first["predicted"]) - float(first["measured"]))
    assert float(first["pixel_width_nm"]) > 0.0
    assert first["pixel_status"] == "valid"

    replay_directory = analyze_one(NF3_BENCHMARK, str(result_directory), "replay", replay=True)
    before = load_yaml(replay_directory / "analysis_summary.yaml")
    assert next(row for row in before["scenario_summary"] if row["scenario"] == "opt")["cost"] == pytest.approx(cost)
    manifest = load_yaml(result_directory / "result.yaml")
    case_path = result_directory / manifest["case_opt"]
    case = load_yaml(case_path)
    band = next(band for band in case["bands"] if band["id"] == "F704")
    band["amplitude_scale"] = 2.0 * float(band.get("amplitude_scale", 1.0))
    save_yaml(case, case_path)

    saved_again = analyze_one(NF3_BENCHMARK, str(result_directory), "analysis")
    after_saved = load_yaml(saved_again / "analysis_summary.yaml")
    assert after_saved["scenario_summary"] == summary["scenario_summary"]

    analyze_one(NF3_BENCHMARK, str(result_directory), "replay", replay=True)
    after_replay = load_yaml(replay_directory / "analysis_summary.yaml")
    replayed = next(row for row in after_replay["scenario_summary"] if row["scenario"] == "opt")
    assert replayed["prediction_source"] == "recomputed"
    assert replayed["cost"] != cost

    spectrum_path = result_directory / manifest["spectral_fits"][0]["file"]
    with spectrum_path.open("ab") as stream:
        stream.write(b"\n")
    with pytest.raises(ValueError, match="differs from the published fit"):
        analyze_one(NF3_BENCHMARK, str(result_directory), "analysis")
