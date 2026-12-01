from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import oescr.inverse.identifiability as identifiability_module
from oescr.inverse.identifiability import analyze_measurement_jacobian, jacobian_modes
from oescr.inverse.laplace import summarize_laplace
from oescr.inverse.measurements import load_measurement_csv
from oescr.inverse.optimize import InverseSolver
from oescr.io.yaml_loader import load_yaml

ROOT = Path(__file__).resolve().parents[1]


def _measurement_report(
    jacobian: np.ndarray,
    *,
    parameter_names: list[str] | None = None,
    parameter_roles: list[str] | None = None,
    parameter_scales: np.ndarray | None = None,
) -> dict:
    count = jacobian.shape[1]
    _, _, report = analyze_measurement_jacobian(
        jacobian,
        parameter_names=parameter_names or [f"parameter_{i}" for i in range(count)],
        parameter_roles=parameter_roles or ["target"] * count,
        parameter_scales=np.ones(count) if parameter_scales is None else parameter_scales,
        detailed=True,
    )
    assert report is not None
    return report


def test_audit_derivative_stays_inside_a_parameter_bound() -> None:
    def bounded_residual(point: np.ndarray) -> np.ndarray:
        value = point[0]
        if not 0.0 <= value <= 1.0:
            raise ValueError("mixture fraction must stay within its physical bounds")
        return np.asarray([value**2])

    jacobian = identifiability_module.residual_jacobian(
        bounded_residual, np.asarray([1.0]), np.asarray([0.0]), np.asarray([1.0]),
    )

    assert jacobian.item() == pytest.approx(2.0, rel=1.0e-4)


def test_derivative_handles_coupled_physical_bounds_and_preserves_base_errors() -> None:
    lower, upper = np.asarray([0.5]), np.asarray([2.0])
    fitted = np.asarray([1.0])
    error = ValueError("hot temperature must be at least the cold temperature")

    def coupled_residual(point: np.ndarray) -> np.ndarray:
        if point[0] < 1.0:
            raise error
        return point**2

    differentiate = identifiability_module.residual_jacobian
    assert differentiate(coupled_residual, fitted, lower, upper).item() == pytest.approx(2.0)

    with pytest.raises(ValueError) as invalid_base:
        differentiate(coupled_residual, np.asarray([0.9]), lower, upper)
    assert invalid_base.value is error

    def isolated_residual(point: np.ndarray) -> np.ndarray:
        if point[0] != 1.0:
            raise error
        return point**2

    with pytest.raises(identifiability_module.DerivativeUnavailable, match="optimizer coordinate 0") as unavailable:
        differentiate(isolated_residual, fitted, lower, upper)
    assert unavailable.value.__cause__ is error


def test_sensitivity_step_is_local_even_for_small_linear_physical_units() -> None:
    x = np.asarray([1.0e-14])
    lower, upper = np.asarray([0.5e-14]), np.asarray([3.0e-14])
    jacobian = identifiability_module.residual_jacobian(lambda point: ((point - x) / x) ** 3, x, lower, upper)

    summary = _measurement_report(
        jacobian, parameter_names=["coefficient"], parameter_roles=["target"], parameter_scales=upper - lower
    )

    assert summary["unresolved_parameters"] == ["coefficient"]


def test_tall_spectrum_jacobian_does_not_allocate_a_square_pixel_basis(monkeypatch) -> None:
    original_svd = np.linalg.svd
    allocated_left_sizes = []

    def recorded_svd(matrix, *args, **kwargs):
        result = original_svd(matrix, *args, **kwargs)
        allocated_left_sizes.append(result[0].size)
        return result

    monkeypatch.setattr(np.linalg, "svd", recorded_svd)
    summary = _measurement_report(np.column_stack([np.ones(1000), np.linspace(0.0, 1.0, 1000)]))

    assert summary["rank_estimate"] == 2
    assert max(allocated_left_sizes) <= 2000

    wide = _measurement_report(np.asarray([[1.0, 1.0, 0.0]]))
    assert wide["rank_estimate"] == 1
    assert len(wide["singular_directions"]) == 3


def test_singular_directions_name_the_unobservable_parameter_combination() -> None:
    jacobian = np.asarray([[1.0, 1.0], [2.0, 2.0]])

    summary = _measurement_report(jacobian, parameter_names=["te", "density"])

    assert summary["rank_estimate"] == 1
    assert summary["n_parameters"] == 2
    assert summary["condition_number"] == float("inf")
    weak = summary["singular_directions"][-1]
    assert summary["singular_values"][-1] == pytest.approx(0.0, abs=1.0e-12)
    assert set(weak) == {"te", "density"}


def test_measurement_observability_excludes_priors_and_regularization() -> None:
    benchmark = ROOT / "examples" / "benchmarks" / "common_state_ar_o2"
    inverse = load_yaml(benchmark / "inverse.yaml")
    parameter = inverse["parameters"][0]
    case = load_yaml(benchmark / "case_init.yaml")
    inverse["priors"] = [{"type": "gaussian", "path": parameter["path"], "mean": 3.0, "sigma": 1.0}]
    solver = InverseSolver(case, inverse)

    data_residual, _ = solver.evaluate_case(solver.case_cfg, include_constraints=False)
    objective_residual, _ = solver.evaluate_case(solver.case_cfg)

    assert len(data_residual) > 0
    assert len(objective_residual) > len(data_residual)


def test_nuisance_projection_removes_collinear_target_direction() -> None:
    jacobian = 1.0e10 * np.asarray([[1.0, 1.0], [2.0, 2.0], [3.0, 3.0]])

    summary = _measurement_report(
        jacobian,
        parameter_names=["target", "scale"],
        parameter_roles=["target", "nuisance"],
    )

    assert summary["rank_estimate"] == 1
    assert summary["projected_target"]["rank_estimate"] == 0
    assert summary["projected_target"]["unresolved_parameters"] == ["target"]


def test_nuisance_projection_preserves_orthogonal_target_direction() -> None:
    jacobian = np.asarray([[1.0, 0.0], [0.0, 1.0]])

    summary = _measurement_report(
        jacobian,
        parameter_names=["target", "offset"],
        parameter_roles=["target", "nuisance"],
    )

    assert summary["projected_target"]["rank_estimate"] == 1
    assert summary["projected_target"]["singular_values"] == pytest.approx([1.0])


@pytest.mark.parametrize("fit_actinometer", [False, True])
def test_solver_reports_explicit_nuisance_projected_identifiability(fit_actinometer: bool) -> None:
    example = ROOT / "examples" / "use_cases" / "two_band"
    case_cfg = load_yaml(example / "case_absolute_init.yaml")
    inv_cfg = load_yaml(example / "inverse_absolute.yaml")
    inv_cfg["parameters"][0]["role"] = "target"
    nuisance_names = ["Target", "Actinometer"] if fit_actinometer else ["Target"]
    inv_cfg["parameters"].extend(
        {
            "name": name,
            "path": f"plasma_state.radicals.{name}[0]",
            "scale": "log",
            "role": "nuisance",
            "bounds": [5.0e17, 4.0e18],
        }
        for name in nuisance_names
    )

    fit = InverseSolver(case_cfg, inv_cfg).fit(audit=True)

    assert fit.success
    assert fit.identifiability is not None
    assert fit.identifiability["projected_target"]["rank_estimate"] == int(not fit_actinometer)
    assert fit.uncertainty is not None
    if fit_actinometer:
        assert fit.identifiability["projected_target"]["unresolved_parameters"] == ["electron_density_m3"]
        assert fit.uncertainty["std_opt_space"]["electron_density_m3"] is None
    else:
        assert fit.uncertainty["std_opt_space"]["electron_density_m3"] > 0.0


@pytest.mark.parametrize("scale", ["linear", "log"])
def test_profiled_gain_leaves_pure_density_scale_unresolved(scale: str) -> None:
    example = ROOT / "examples" / "use_cases" / "two_band"
    inv_cfg = load_yaml(example / "inverse_absolute.yaml")
    inv_cfg["inference_mode"] = "relative_shape"
    inv_cfg["fit"]["objective"] = {"auto_gain_fit": True, "auto_offset_fit": False}
    inv_cfg["parameters"][0]["scale"] = scale

    solver = InverseSolver(load_yaml(example / "case_absolute_init.yaml"), inv_cfg)
    assert solver.inspect_sensitivity()["rank_estimate"] == 0
    fit = solver.fit(audit=True)

    assert fit.identifiability is not None
    assert fit.identifiability["unresolved_parameters"] == ["electron_density_m3"]
    assert fit.uncertainty is not None
    assert fit.uncertainty["std_opt_space"]["electron_density_m3"] is None


def test_profiled_gain_keeps_shape_information_separate_from_gain_prior() -> None:
    example = ROOT / "examples" / "use_cases" / "two_band"
    inv_cfg = load_yaml(example / "inverse_absolute.yaml")
    inv_cfg["inference_mode"] = "relative_shape"
    inv_cfg["fit"]["objective"] = {"auto_gain_fit": True, "auto_offset_fit": True, "gain_prior_weight": 1.0}
    inv_cfg["parameters"].append({
        "name": "target_density",
        "path": "plasma_state.radicals.Target[0]",
        "scale": "log",
        "bounds": [5.0e17, 4.0e18],
    })

    fit = InverseSolver(load_yaml(example / "case_truth.yaml"), inv_cfg).fit(audit=True)

    assert fit.success
    assert fit.identifiability is not None
    assert fit.identifiability["rank_estimate"] == 1
    assert fit.identifiability["unresolved_parameters"] == ["electron_density_m3"]
    assert fit.uncertainty is not None
    assert fit.uncertainty["rank_estimate"] == 2
    assert fit.uncertainty["std_opt_space"]["electron_density_m3"] > 0.0


@pytest.mark.parametrize("gain_scope", ["observation", "instrument"])
def test_profiled_gain_resolves_roundoff_with_mixed_whitening(tmp_path: Path, gain_scope: str) -> None:
    example = ROOT / "examples" / "use_cases" / "two_band"
    inv_cfg = load_yaml(example / "inverse_absolute.yaml")
    inv_cfg["inference_mode"] = "relative_shape"
    inv_cfg["fit"]["objective"] = {"auto_gain_fit": True, "auto_offset_fit": True, "auto_gain_scope": gain_scope}
    inv_cfg["parameters"][0].update(scale="linear", bounds=[1.5e16 - 1.0e9, 1.5e16 + 1.0e9])

    measurement = load_measurement_csv(example / "measurement.csv")
    assert measurement.sigma is not None
    sigma = measurement.sigma * 1.0e-6
    observed = np.column_stack((measurement.wavelength_nm, measurement.intensity))
    sigma_file = tmp_path / "sigma.csv"
    cov_observation = tmp_path / "correlated.csv"
    cov_file = tmp_path / "covariance.csv"
    np.savetxt(sigma_file, np.column_stack((observed, sigma)), delimiter=",", header="wavelength_nm,intensity,sigma", comments="")
    np.savetxt(cov_observation, observed, delimiter=",", header="wavelength_nm,intensity", comments="")
    np.savetxt(cov_file, 0.8 * np.diag(sigma**2) + 0.2 * np.outer(sigma, sigma), delimiter=",")
    inv_cfg["measurements"][0]["file"] = str(sigma_file)
    inv_cfg["measurements"].append({
        **inv_cfg["measurements"][0], "id": "correlated", "file": str(cov_observation), "covariance_file": str(cov_file),
    })

    solver = InverseSolver(load_yaml(example / "case_absolute_init.yaml"), inv_cfg)
    assert solver.inspect_sensitivity()["rank_estimate"] == 0


def test_laplace_retains_uncertainty_of_coordinates_orthogonal_to_null_space() -> None:
    jacobian = np.asarray([[2.0, 0.0, 0.0], [0.0, 3.0, 3.0]])

    summary = summarize_laplace(jacobian_modes(jacobian), ["temperature", "scale", "density"], np.ones(3))

    assert summary["std_opt_space"] == {"temperature": 0.5, "scale": None, "density": None}
    assert summary["correlation_matrix"] == [[1.0, None, None], [None, None, None], [None, None, None]]
