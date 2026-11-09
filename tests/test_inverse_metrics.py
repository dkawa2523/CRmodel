import numpy as np
import pytest

from oescr.inverse.priors import prepare_constraints
from oescr.inverse.window_metrics import (
    emission_ratio_residual,
    supported_ratio_pair_indices,
    window_features,
)


def test_window_features_baseline_corrected_area_positive():
    wl = np.linspace(700.0, 710.0, 41)
    y = 0.2 + 0.02 * (wl - wl.mean()) + 2.0 * np.exp(-0.5 * ((wl - 703.7) / 0.3) ** 2)
    feats = window_features(wl, y, center_nm=703.7, half_width_nm=1.0, baseline_mode="local_linear")
    assert feats["area"] > 0.0
    assert feats["peak"] > 0.0


@pytest.mark.parametrize("count, step", [(3, 0.1), (4, 0.1), (5, 0.001)])
def test_local_baseline_keeps_an_interior_line_on_coarse_and_fine_grids(count, step):
    wavelength = 750.0 + np.arange(count) * step
    intensity = 10.0 + 100.0 * (wavelength - 750.0)
    intensity[count // 2] += 100.0
    features = window_features(wavelength, intensity, 750.0, 1.0, pixel_width_nm=np.full(count, step))

    assert features["area"] == pytest.approx(100.0 * step)
    assert features["peak"] == pytest.approx(100.0)


def test_single_detector_pixel_reports_its_area_when_baseline_is_disabled():
    wavelength = np.array([750.0])
    intensity = np.array([5.0])
    assert "area" not in window_features(wavelength, intensity, 750.0, 1.0, baseline_mode="none")
    features = window_features(
        wavelength, intensity, 750.0, 1.0, baseline_mode="none", pixel_width_nm=np.array([0.2]),
    )
    assert features["area"] == pytest.approx(1.0)


def test_ratio_support_uses_the_explicit_measured_pair():
    measured = {"line_a": {"peak": 2.0}, "line_b": {"peak": 1.0}}
    pair = [{"name": "a_over_b", "numerator": "line_a", "denominator": "line_b", "metric": "peak"}]
    assert supported_ratio_pair_indices(measured, pair) == [0]
    measured["line_b"]["peak"] = 0.001
    assert supported_ratio_pair_indices(measured, pair) == []
    assert emission_ratio_residual(4.0, 2.0, 2.0, 1.0) == (0.0, True)
    penalty, defined = emission_ratio_residual(0.0, 0.0, 2.0, 1.0)
    assert penalty > 0.0
    assert not defined


def test_log_gaussian_array_prior_zero_when_values_match():
    case_cfg = {"plasma_state": {"ne_shells_m3": [1.0e16, 8.0e15, 6.0e15]}}
    inv_cfg = {
        "priors": [
            {
                "type": "log_gaussian",
                "path": "plasma_state.ne_shells_m3",
                "mean_log10": [16.0, np.log10(8.0e15), np.log10(6.0e15)],
                "sigma_log10": 0.2,
            }
        ]
    }
    r = prepare_constraints(case_cfg, inv_cfg).residuals(case_cfg)
    assert np.allclose(r, 0.0, atol=1.0e-12)


def test_smoothing_uses_the_same_scale_as_the_profile_changes() -> None:
    path = "plasma_state.ne_shells_m3"
    inverse = {"fit": {"regularization": {"smooth_arrays": [{"path": path, "order": 1, "weight": 0.5}]}}}
    constraints = prepare_constraints({"plasma_state": {"ne_shells_m3": [1.0e17, 1.0e17]}}, inverse)
    small = constraints.residuals({"plasma_state": {"ne_shells_m3": [1.0e17, 1.0e17 + 1.0e12]}})
    large = constraints.residuals({"plasma_state": {"ne_shells_m3": [1.0e17, 1.0e17 + 1.0e16]}})
    assert large[0] == pytest.approx(10_000 * small[0])
