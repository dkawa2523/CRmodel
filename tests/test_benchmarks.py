from __future__ import annotations

from pathlib import Path

import numpy as np

from oescr.inverse.optimize import InverseSolver

BENCH_ROOT = Path(__file__).resolve().parents[1] / "examples" / "benchmarks"


def test_physical_mixed_gas_example_computes_residuals_for_all_five_views() -> None:
    examples = BENCH_ROOT.parent
    solver = InverseSolver.from_yaml(examples / "case_init_cf4_o2_ar.yaml", examples / "inverse_cf4_o2_ar.yaml")

    residual, result = solver.evaluate_case(solver.case_cfg)

    assert residual.size and np.isfinite(residual).all()
    records = result["spectral_fits"]
    assert {record.prediction_key for record in records} == {f"chord_{index}" for index in range(5)}
    assert all(record.used_for_fit.any() for record in records)
