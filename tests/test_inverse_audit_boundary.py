from __future__ import annotations

from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

import oescr.inverse.optimize as optimize_module
from oescr.inverse.optimize import InverseSolver
from oescr.io.validators import ConfigSemanticError
from oescr.io.yaml_loader import load_yaml

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE_DIR = ROOT / "examples" / "use_cases" / "two_band"


def _absolute_solver() -> InverseSolver:
    return InverseSolver.from_yaml(
        EXAMPLE_DIR / "case_absolute_init.yaml",
        EXAMPLE_DIR / "inverse_absolute.yaml",
    )


def test_global_search_supplies_a_start_for_local_fit() -> None:
    case = load_yaml(EXAMPLE_DIR / "case_absolute_init.yaml")
    case["plasma_state"]["ne_shells_m3"][0] = 1.0e15
    inverse = load_yaml(EXAMPLE_DIR / "inverse_absolute.yaml")
    inverse["fit"]["global"] = {"maxiter": 0, "popsize": 1}

    result = InverseSolver(case, inverse).fit()

    assert result.success
    assert result.parameters["electron_density_m3"] == pytest.approx(3.0e16)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("outside_bounds", "Initial values outside the fitted bounds"),
        ("nonfinite_bound", "Parameter bounds must be finite"),
        ("nonpositive_log_bound", "Log-scaled parameter bounds must be positive"),
        ("collapsed_log_bounds", "finite, positive span in optimizer coordinates"),
        ("duplicate_path", "target the same value"),
        ("missing_path", "cannot resolve path"),
        ("discrete_grid", "Discrete grid counts are fixed"),
        ("crossed_energy_limits", "Invalid inverse energy_grid bounds"),
        ("mixture_fraction", "Gas mixture fractions are fixed"),
        ("invalid_scalar_bound", r"Invalid inverse lower bounds.*[\s\S]*gas_mixture\.total_pressure_Pa"),
        ("unknown_feature", "references unavailable residuals"),
    ],
)
def test_inverse_preparation_rejects_invalid_problem(change: str, message: str) -> None:
    case = load_yaml(EXAMPLE_DIR / "case_absolute_init.yaml")
    inverse = load_yaml(EXAMPLE_DIR / "inverse_absolute.yaml")
    parameter = inverse["parameters"][0]
    if change == "outside_bounds":
        parameter["bounds"] = [2.0e16, 6.0e16]
    elif change == "nonfinite_bound":
        parameter["bounds"] = [5.0e15, float("inf")]
    elif change == "nonpositive_log_bound":
        parameter["bounds"] = [0.0, 6.0e16]
    elif change == "collapsed_log_bounds":
        parameter["bounds"] = [1.0e16, float(np.nextafter(1.0e16, np.inf))]
    elif change == "duplicate_path":
        inverse["parameters"].append({**parameter, "name": "alias", "path": "plasma_state.ne_shells_m3[00]"})
    elif change == "missing_path":
        parameter["path"] = "plasma_state.ne_shells_m3[2]"
    elif change == "discrete_grid":
        parameter.update(path="energy_grid.n_points", bounds=[100, 300])
    elif change == "crossed_energy_limits":
        inverse["parameters"].extend([
            {"name": "energy_min", "path": "energy_grid.min_eV", "bounds": [0.0, 18.0]},
            {"name": "energy_max", "path": "energy_grid.max_eV", "bounds": [16.0, 22.0]},
        ])
    elif change == "mixture_fraction":
        case["gas_mixture"]["fractions"] = {"Ar": 0.6, "Cl2": 0.4}
        parameter.update(path="gas_mixture.fractions.Ar", bounds=[0.3, 0.9])
        inverse["fit"]["global"] = {"maxiter": 0}
    elif change == "invalid_scalar_bound":
        parameter.update(path="gas_mixture.total_pressure_Pa", bounds=[-0.5, 2.0], scale="linear")
    elif change == "unknown_feature":
        inverse["measurements"][0]["feature_covariance"] = {"names": ["window:missing:area"], "matrix": [[1.0]]}

    with pytest.raises(ValueError, match=message):
        InverseSolver(case, inverse)


def test_default_fit_reports_support_without_detailed_audit(monkeypatch: pytest.MonkeyPatch) -> None:
    solver = _absolute_solver()

    def unexpected_audit(*_args, **_kwargs):
        raise AssertionError("the default fit path must not run scientific audits")

    monkeypatch.setattr(solver.model, "predict", unexpected_audit)
    monkeypatch.setattr(optimize_module, "summarize_laplace", unexpected_audit)
    monkeypatch.setattr(optimize_module, "evaluate_parameter_profiles", unexpected_audit)

    result = solver.fit()

    assert result.success
    assert result.identifiability is None
    assert result.uncertainty is None
    assert result.forward_diagnostics is None
    assert result.parameter_profiles is None
    assert result.parameters["electron_density_m3"] == pytest.approx(3.0e16)
    assert result.assessment is not None
    assert result.assessment["targets"]["electron_density_m3"]["local_measurement_support"] == "no_local_null_direction"


def test_audit_adds_configured_results_without_changing_optimum_or_cost() -> None:
    solver = _absolute_solver()
    core = solver.fit()

    audited = solver.fit(audit=True)

    assert audited is not core
    assert np.array_equal(audited.x_opt, core.x_opt)
    assert audited.case_opt == core.case_opt
    assert audited.cost == core.cost
    assert audited.success == core.success
    assert audited.message == core.message
    assert core.identifiability is None
    assert core.uncertainty is None
    assert audited.identifiability is not None
    assert audited.uncertainty is not None
    assert audited.forward_diagnostics is not None
    assert audited.assessment == core.assessment
    assert audited.forward_diagnostics["zones"][0]["external_densities_m3"]["e"] == pytest.approx(3.0e16)


def test_unavailable_local_sensitivity_preserves_fit(monkeypatch: pytest.MonkeyPatch) -> None:
    solver = _absolute_solver()

    def unavailable(*_args, **_kwargs):
        raise np.linalg.LinAlgError("SVD did not converge")

    monkeypatch.setattr(optimize_module, "analyze_measurement_jacobian", unavailable)
    result = solver.fit(audit=True)

    assert result.success
    assert result.parameters["electron_density_m3"] == pytest.approx(3.0e16)
    assert result.identifiability is None
    assert result.uncertainty == {"status": "not_evaluated", "reason": "SVD did not converge"}
    assert result.assessment is not None
    assert result.assessment["targets"]["electron_density_m3"]["reason"] == "local_sensitivity_unavailable"


def test_inverse_preparation_checks_crossed_extrema_for_coupled_parameters() -> None:
    case = load_yaml(EXAMPLE_DIR / "case_absolute_init.yaml")
    case["eedf"] = {
        "kind": "te_bimaxwell",
        "zones": [{"Tc_eV": 3.0, "Th_eV": 4.0, "hot_fraction": 0.1}],
    }
    inverse = load_yaml(EXAMPLE_DIR / "inverse_absolute.yaml")
    inverse["parameters"].extend([
        {"name": "cold_temperature", "path": "eedf.zones[0].Tc_eV", "bounds": [2.0, 5.0]},
        {"name": "hot_temperature", "path": "eedf.zones[0].Th_eV", "bounds": [3.7, 6.0], "scale": "log"},
    ])
    inverse["fit"]["global"] = {"maxiter": 0}

    with pytest.raises(ConfigSemanticError, match=r"eedf\.zones\[0\].*Th_eV >= Tc_eV"):
        InverseSolver(case, inverse)

    # A valid box can touch the physical boundary, including on a log-scaled axis.
    inverse["parameters"][1]["bounds"][1] = 3.7
    solver = InverseSolver(case, inverse)
    lower, upper = solver.params.bounds()
    corner = solver.params.physical_values(np.array([lower[0], upper[1], lower[2]]))
    assert corner["cold_temperature"] == corner["hot_temperature"] == 3.7
    result = solver.fit()
    assert result.success
    assert result.parameters["electron_density_m3"] == pytest.approx(3.0e16)


@pytest.mark.parametrize("field", ["threshold_model", "rate_model"])
def test_inverse_preparation_checks_the_rate_models_coupled_extrema(field: str) -> None:
    case = load_yaml(EXAMPLE_DIR / "case_absolute_init.yaml")
    inverse = load_yaml(EXAMPLE_DIR / "inverse_absolute.yaml")
    band = case["bands"][0]
    del band["coefficient_m3_s"]
    rate = {"threshold_eV": 10.0, "epeak_eV": 12.0, "sigma_peak_m2": 1.0e-20}
    band[field] = {"kind": "threshold_model", **rate} if field == "rate_model" else rate
    inverse["fit"]["global"] = {"maxiter": 0}
    inverse["parameters"].extend([
        {"name": "threshold", "path": f"bands[0].{field}.threshold_eV", "bounds": [8.0, 13.0]},
        {"name": "peak", "path": f"bands[0].{field}.epeak_eV", "bounds": [11.0, 15.0]},
    ])
    with pytest.raises(ConfigSemanticError, match=r"bands\[0\] rate.*epeak_eV >= threshold_eV"):
        InverseSolver(case, inverse)

    inverse["parameters"][1]["bounds"][1] = 11.0
    InverseSolver(case, inverse)


def test_runtime_objective_reuses_static_preparation_without_changing_residuals(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    solver = _absolute_solver()
    x = solver.params.initial_vector(solver.case_cfg)
    runtime_case = deepcopy(solver.case_cfg)
    solver.params.apply_to_case(runtime_case, x)
    expected, _ = solver.evaluate_case(runtime_case)

    def unexpected_static_preparation(*_args, **_kwargs):
        raise AssertionError("static objective preparation must not repeat")

    monkeypatch.setattr(
        optimize_module,
        "_compile_objective_plan",
        unexpected_static_preparation,
    )

    monkeypatch.setattr("oescr.forward.model.compile_case", unexpected_static_preparation)
    first = solver._objective_residual(x)
    second = solver._objective_residual(x)

    assert np.array_equal(first, expected)
    assert np.array_equal(second, expected)


def test_reporting_only_parameter_paths_are_rejected() -> None:
    case_cfg = load_yaml(EXAMPLE_DIR / "case_absolute_init.yaml")
    inverse_cfg = load_yaml(EXAMPLE_DIR / "inverse_absolute.yaml")
    case_cfg.setdefault("metadata", {})["dummy"] = 1.0
    inverse_cfg["parameters"][0]["path"] = "metadata.dummy"

    with pytest.raises(ConfigSemanticError, match="reporting-only path"):
        InverseSolver(case_cfg, inverse_cfg)
