from __future__ import annotations

import numpy as np
import pytest

from oescr.analysis.benchmark_metrics import (
    aggregate_spectral_relative_l2,
    spectral_correlation,
    spectral_relative_l2,
)


def test_spectral_correlation_requires_variation() -> None:
    reference = np.array([1.0e-12, 2.0e-12])
    assert spectral_correlation(reference, reference[::-1]) == pytest.approx(-1.0)
    assert spectral_correlation(reference, np.ones(2)) is None


def test_spectral_relative_l2_requires_matching_detector_bins() -> None:
    prediction = {
        "wavelength_nm": np.array([700.0, 701.0, 702.0]),
        "intensity": np.array([0.0, 2.0, 0.0]),
    }
    reference = {
        "wavelength_nm": np.array([700.0, 700.5, 701.0, 701.5, 702.0]),
        "intensity": np.array([0.0, 1.0, 2.0, 1.0, 0.0]),
    }

    with pytest.raises(ValueError, match="detector-bin centers must match"):
        spectral_relative_l2(prediction, reference)
    with pytest.raises(ValueError, match="detector-bin centers must match"):
        aggregate_spectral_relative_l2({"held_out": prediction}, {"held_out": reference}, ["held_out"])
    assert spectral_relative_l2(prediction, prediction) == 0.0


def test_aggregate_spectral_relative_l2_requires_declared_spectrum() -> None:
    with pytest.raises(ValueError, match="At least one spectrum"):
        aggregate_spectral_relative_l2({}, {}, [])
