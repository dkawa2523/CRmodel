#!/usr/bin/env python
"""Compare paired measured OES frames on their common detector pixels."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.analysis.benchmark_metrics import spectral_relative_l2
from oescr.instrument.spec import detector_bin_edges_nm
from oescr.inverse.measurements import combined_residual_mask, load_measurement_csv
from oescr.inverse.window_metrics import window_features, window_mask
from oescr.io.yaml_loader import load_yaml


def compare_frames(source_path: Path) -> dict[str, Any]:
    source = load_yaml(source_path)
    groups = {}
    for name, entries in source["frames"].items():
        measurements = []
        for entry in entries:
            path = source_path.with_name(entry["file"])
            content = path.read_text(encoding="utf-8").encode("utf-8")
            if hashlib.sha256(content).hexdigest() != entry["sha256_lf"]:
                raise ValueError(f"Measured frame differs from the recorded extract: {path}")
            measurements.append(load_measurement_csv(path))
        groups[name] = measurements

    frames = [frame for group in groups.values() for frame in group]
    wavelength = frames[0].wavelength_nm
    if any(not np.array_equal(frame.wavelength_nm, wavelength) for frame in frames):
        raise ValueError("The measured frames have different native detector grids.")
    valid = np.logical_and.reduce([combined_residual_mask(frame) for frame in frames])
    widths = np.diff(detector_bin_edges_nm(wavelength))
    windows = []
    for feature in source["feature_windows"]:
        window = window_mask(wavelength, feature["center_nm"], feature["half_width_nm"])
        if not np.any(window) or not np.all(valid[window]):
            raise ValueError(f"Window '{feature['label']}' needs complete valid detector support.")
        windows.append({**feature, "detector_bins": int(np.count_nonzero(window))})

    def spectrum(intensity: np.ndarray) -> dict[str, np.ndarray]:
        return {"wavelength_nm": wavelength[valid], "intensity": intensity[valid]}

    summary = {}
    means = {}
    for name, (first, second) in groups.items():
        means[name] = spectrum((first.intensity + second.intensity) / 2.0)
        summary[name] = {
            "within_pair_relative_l2": spectral_relative_l2(spectrum(second.intensity), spectrum(first.intensity)),
            "feature_net_area_signal_nm": {
                window["label"]: [
                    window_features(
                        wavelength[valid], frame.intensity[valid], window["center_nm"], window["half_width_nm"],
                        pixel_width_nm=widths[valid],
                    )["area"]
                    for frame in (first, second)
                ]
                for window in windows
            },
            "excluded_pixels_per_frame": [
                int(np.count_nonzero(~combined_residual_mask(frame))) for frame in (first, second)
            ],
        }

    reference = source["reference_group"]
    return {
        "dataset_id": source["dataset_id"],
        "dataset_doi": source["source"]["doi"],
        "measurement_basis": source["measurement_basis"],
        "detector_bins": len(wavelength),
        "common_valid_bins": int(np.count_nonzero(valid)),
        "feature_windows": windows,
        "groups": summary,
        "reference_group": reference,
        "mean_relative_l2_from_reference": {
            name: spectral_relative_l2(mean, means[reference])
            for name, mean in means.items() if name != reference
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(compare_frames(args.source), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(args.out)


if __name__ == "__main__":
    main()
