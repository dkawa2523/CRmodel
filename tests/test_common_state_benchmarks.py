from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from scripts.run_common_state_benchmarks import (
    CASES,
    BenchmarkCase,
    run_case,
)

from oescr.forward.model import OESCRModel
from oescr.inverse.optimize import InverseSolver
from oescr.inverse.reporting import load_fit_result
from oescr.io.yaml_loader import load_yaml

ROOT = Path(__file__).resolve().parents[1]
BENCHMARK_ROOT = ROOT / "examples" / "benchmarks"


def test_cl_pack_declares_effective_emitter_limit() -> None:
    pack = load_yaml(ROOT / "examples" / "data" / "species_packs" / "cl_effective_lines.yaml")
    assert len(pack["states"]) == 3
    assert len(pack["reactions"]) == 3
    assert len(pack["transitions"]) == 3

    registry = load_yaml(BENCHMARK_ROOT / "common_state_ar_cl2" / "windows.yaml")
    cl_windows = [window for window in registry["windows"] if window["family"].startswith("Cl")]
    assert cl_windows
    assert all(window["analysis_role"] == "score" for window in cl_windows)
    assert all(window["model_coverage"] == "empirical" for window in cl_windows)
    assert all(window["evidence_status"] == "illustrative" for window in cl_windows)


def test_benchmark_distinguishes_fit_kernels_from_modeled_pathways() -> None:
    counts = {
        case.key: (len(case.fit_excitation_kernel_ids), len(case.modeled_pathway_ids))
        for case in CASES
    }

    assert counts == {"ar_o2": (3, 3), "ar_cl2": (2, 5)}

    case = OESCRModel.from_yaml(BENCHMARK_ROOT / "common_state_ar_o2" / "case_truth.yaml").cfg
    ar_lines = {
        upper: {line["id"]: line for line in case["transitions"] if line["upper"] == upper}
        for upper in ("Ar_2p1", "Ar_2p6")
    }
    assert set(ar_lines["Ar_2p1"]) == {"Ar667", "Ar750"}
    assert set(ar_lines["Ar_2p6"]) == {"Ar763", "Ar800", "Ar922"}
    assert ar_lines["Ar_2p6"]["Ar763"]["lower"] == "Ar_1s5"
    assert sum(line["A_s-1"] for line in ar_lines["Ar_2p1"].values()) == pytest.approx(4.5236e7)
    assert sum(line["A_s-1"] for line in ar_lines["Ar_2p6"].values()) == pytest.approx(3.42e7)


def test_common_state_runner_writes_the_standard_fit_bundle(tmp_path: Path) -> None:
    result = run_case(CASES[0], tmp_path)
    persisted = load_fit_result(tmp_path / result["fit_result"])
    assert result["status"] == "pass"
    assert persisted["parameters"] == result["parameters"]["oescr"]
    assert (tmp_path / CASES[0].key / persisted["case_opt"]).is_file()
    assert len(persisted["spectral_fits"]) == len(CASES[0].feature_labels)
    assert persisted["cost"] == result["objective"]["oescr"]
    assert result["objective"]["oescr"] <= result["objective"]["truth"] < result["objective"]["initial"]
    assert result["spectral_metrics"]["truth"]["held_out_nrmse_vs_truth"] == pytest.approx(0.0, abs=1.0e-12)


@pytest.mark.parametrize("case", CASES, ids=lambda item: item.key)
def test_common_state_score_spectra_are_excluded_from_optimization(case: BenchmarkCase) -> None:
    solver = InverseSolver.from_yaml(case.init_path, case.inverse_path)
    _residual, aux = solver.evaluate_case(solver.case_cfg)
    selected_by_instrument = {
        record.instrument_id: np.count_nonzero(record.used_for_fit)
        for record in aux["spectral_fits"]
    }
    fit_ids = set(case.feature_labels).difference(case.held_out_spectra)

    assert set(solver.measurements) == set(case.feature_labels)
    assert all(selected_by_instrument[item] == 0 for item in case.held_out_spectra)
    assert all(selected_by_instrument[item] > 0 for item in fit_ids)
    assert all(
        np.any(record.used_for_score)
        for record in aux["spectral_fits"]
        if record.instrument_id in case.held_out_spectra
    )
