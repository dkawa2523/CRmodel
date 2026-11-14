from __future__ import annotations

from pathlib import Path

import pytest

from oescr.cli import main
from oescr.inverse.optimize import InverseSolver
from oescr.inverse.reporting import write_fit_result
from oescr.inverse.window_metrics import emission_ratio_residual
from oescr.io.yaml_loader import load_yaml, rebase_config_paths, save_yaml

EXAMPLE_DIR = Path(__file__).resolve().parents[1] / "examples" / "use_cases" / "two_band"


@pytest.mark.parametrize("mode", ["ratio_diagnostic", "actinometry"])
def test_ratio_configuration_cannot_succeed_without_an_effective_measurement(mode: str) -> None:
    case = load_yaml(EXAMPLE_DIR / "case_ratio_init.yaml")
    inverse = load_yaml(EXAMPLE_DIR / "inverse_ratio.yaml")
    inverse["fit"]["objective"]["ratio_pairs"][0]["numerator"] = "target_typo"
    with pytest.raises(ValueError, match="unknown or non-fit window"):
        InverseSolver(case, inverse).fit()

    inverse = load_yaml(EXAMPLE_DIR / "inverse_ratio.yaml")
    inverse["inference_mode"] = mode
    inverse["fit"]["objective"]["ratio_pairs"][0]["min_relative_signal"] = 2.0
    with pytest.raises(ValueError, match="no contributing measured ratio"):
        InverseSolver(case, inverse)


def test_ratio_pair_names_must_be_unique() -> None:
    case = load_yaml(EXAMPLE_DIR / "case_ratio_init.yaml")
    inverse = load_yaml(EXAMPLE_DIR / "inverse_ratio.yaml")
    pairs = inverse["fit"]["objective"]["ratio_pairs"]
    pairs[0]["name"] = "pair_1"
    pairs.append({key: value for key, value in pairs[0].items() if key != "name"})
    with pytest.raises(ValueError, match="Ratio pair names must be non-empty and unique"):
        InverseSolver(case, inverse)


@pytest.mark.parametrize("numerator, denominator", [(0.0, 1.0), (-2.0, -1.0)])
def test_nonpositive_predicted_line_remains_a_ratio_discrepancy(numerator: float, denominator: float) -> None:
    residual, defined = emission_ratio_residual(numerator, denominator, 2.0, 1.0)
    assert not defined
    assert abs(residual) > 100.0


@pytest.mark.parametrize(
    ("inverse_name", "mode"),
    [
        ("inverse_ratio.yaml", "ratio_diagnostic"),
        ("inverse_actinometry.yaml", "actinometry"),
    ],
)
def test_ratio_based_vertical_slices_recover_target_density(
    inverse_name: str,
    mode: str,
    tmp_path: Path,
) -> None:
    solver = InverseSolver.from_yaml(
        EXAMPLE_DIR / "case_ratio_init.yaml",
        EXAMPLE_DIR / inverse_name,
    )

    fit = solver.fit(audit=True)

    assert fit.success
    assert fit.case_opt["plasma_state"]["radicals"]["Target"][0] == pytest.approx(2.0e18, rel=1.0e-6)
    assert fit.assessment is not None
    assert fit.assessment["mode"] == mode
    assert fit.identifiability is not None
    assert fit.identifiability["rank_estimate"] == 1
    assert fit.identifiability["n_observations"] == 1
    assert fit.uncertainty is not None
    assert fit.uncertainty["status"] == "not_evaluated"
    assert "std_opt_space" not in fit.uncertainty
    assert [window["name"] for window in fit.spectral_fits[0].windows if window["fit_selection_pixel_count"]] == [
        "target_500",
        "actinometer_510",
    ]

    write_fit_result(fit, tmp_path)
    saved = load_yaml(tmp_path / "result.yaml")
    assert saved["spectral_fits"][0]["ratio_pairs_used"] == ["target_over_actinometer"]


def test_calibrated_absolute_vertical_slice_recovers_electron_density() -> None:
    solver = InverseSolver.from_yaml(
        EXAMPLE_DIR / "case_absolute_init.yaml",
        EXAMPLE_DIR / "inverse_absolute.yaml",
    )

    fit = solver.fit(audit=True)

    assert fit.success
    assert fit.case_opt["plasma_state"]["ne_shells_m3"][0] == pytest.approx(3.0e16, rel=1.0e-6)
    assert fit.assessment is not None
    assert fit.assessment["mode"] == "calibrated_absolute"
    assert fit.assessment["targets"]["electron_density_m3"]["local_measurement_support"] == "no_local_null_direction"
    assert fit.identifiability is not None
    assert fit.identifiability["rank_estimate"] == 1
    assert fit.calibration_uncertainty == {"two_band_radiance": 0.01}


def test_inverse_validation_rejects_an_incomplete_prior() -> None:
    case = load_yaml(EXAMPLE_DIR / "case_absolute_init.yaml")
    inverse = load_yaml(EXAMPLE_DIR / "inverse_absolute.yaml")
    inverse["priors"] = [{"type": "gaussian", "path": inverse["parameters"][0]["path"], "sigma": 1.0}]
    with pytest.raises(ValueError, match="'mean' is a required property"):
        InverseSolver(case, inverse)


def test_absolute_mode_requires_spectrum_instead_of_ratio_pairs() -> None:
    case = load_yaml(EXAMPLE_DIR / "case_ratio_init.yaml")
    inverse = load_yaml(EXAMPLE_DIR / "inverse_ratio.yaml")
    inverse["inference_mode"] = "calibrated_absolute"
    with pytest.raises(ValueError, match="ratio_pairs require"):
        InverseSolver(case, inverse)


def test_undefined_ratio_at_fit_saves_results_but_fails_cli(tmp_path: Path) -> None:
    case = load_yaml(EXAMPLE_DIR / "case_ratio_init.yaml")
    case["bands"][0]["coefficient_m3_s"] = 0.0
    solver = InverseSolver(case, load_yaml(EXAMPLE_DIR / "inverse_ratio.yaml"))
    with pytest.raises(ValueError, match="measurement objective is undefined"):
        solver.inspect_sensitivity()

    case_path = tmp_path / "case.yaml"
    save_yaml(rebase_config_paths(case, tmp_path), case_path)
    output = tmp_path / "result"
    assert main([
        "inverse", str(case_path), str(EXAMPLE_DIR / "inverse_ratio.yaml"), "--audit", "--out", str(output),
    ]) == 1

    result = load_yaml(output / "result.yaml")
    assert result["success"]  # The optimizer terminated on the fallback penalty.
    assert result["measurement_defined"] is False
    assert result["assessment"]["measurement_objective"] == "undefined"
    assert result["assessment"]["targets"]["target_density_m3"]["reason"] == "measurement_objective_undefined"
    assert any("Predicted emission ratios are undefined" in warning for warning in result["warnings"])
    assert "identifiability" not in result["audit"]


def test_ratio_profile_does_not_report_search_penalty_as_measurement_loss() -> None:
    case = load_yaml(EXAMPLE_DIR / "case_ratio_init.yaml")
    inverse = load_yaml(EXAMPLE_DIR / "inverse_ratio.yaml")
    inverse["parameters"][0].update(scale="linear", bounds=[0.0, 4.0e18])
    inverse["fit"]["profile"] = {
        "parameters": [{"name": "target_density_m3", "range": [0.0, 4.0e18], "points": 5}],
    }

    fit = InverseSolver(case, inverse).fit(audit=True)
    assert fit.success and fit.measurement_defined
    assert fit.parameter_profiles is not None
    assert fit.parameter_profiles["status"] == "not_evaluated"
    assert "measurement objective is undefined" in fit.parameter_profiles["reason"]
