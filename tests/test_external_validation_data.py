from __future__ import annotations

from math import isclose
from pathlib import Path

from scripts.check_argon_line_benchmark import run_benchmark as run_argon_line_benchmark
from scripts.check_argon_population_benchmark import run_benchmark as run_argon_population_benchmark
from scripts.check_measured_oes import compare_frames

ROOT = Path(__file__).resolve().parents[1]


def test_measured_oes_comparison_reuses_native_pixels_and_keeps_scope() -> None:
    validation = ROOT / "examples" / "validation"
    spoes = compare_frames(validation / "yuk_2026_spoes" / "source.yaml")
    bosch = compare_frames(validation / "sayyed_2025_bosch_oes" / "source.yaml")

    assert spoes["common_valid_bins"] == 1934
    assert isclose(spoes["mean_relative_l2_from_reference"]["leak"], 0.0553511, abs_tol=1.0e-7)
    assert bosch["common_valid_bins"] == 3648
    assert isclose(bosch["mean_relative_l2_from_reference"]["Wafer_02"], 0.2876327, abs_tol=1.0e-7)
    first, second = bosch["groups"].values()
    assert min(first["feature_net_area_signal_nm"]["feature_684.39"]) > max(
        second["feature_net_area_signal_nm"]["feature_684.39"]
    )
    assert max(first["feature_net_area_signal_nm"]["feature_515.14"]) < min(
        second["feature_net_area_signal_nm"]["feature_515.14"]
    )


def test_argon_population_benchmark_separates_interval_overlap_from_central_disagreement() -> None:
    result = run_argon_population_benchmark()
    cases = result["conditions"]

    assert len(cases) == 6
    assert all(len(case["levels"]) == 6 and len(case["unmodeled_levels"]) == 4 for case in cases)
    assert all(isclose(case["interval_expansion_factor"], 1.0) for case in cases)
    assert all(case["central_expansion_factor_after_digitization"] > 1.1 for case in cases)
    assert isclose(cases[-1]["central_expansion_factor_after_digitization"], 1.942, abs_tol=0.005)
    assert 750.3869 in result["modeled_wavelengths_nm_by_level"]["Ar_2p1"]


def test_alexis_comparison_keeps_unmodeled_lines_and_separates_branch_checks() -> None:
    result = run_argon_line_benchmark()
    assert result["compared_upper_state_count_including_reference"] == 5
    assert result["unmodeled_transitions"] == ["Ar_2p4_794", "Ar_2p4_852", "Ar_2p5_751"]
    assert sum(not line["within_envelope"] for line in result["line_ratios"]) == 4
    branches = result["same_upper_branch_checks"]
    assert len(branches) == 2 and all(line["within_envelope"] for line in branches)
