#!/usr/bin/env python
from __future__ import annotations

import argparse
import csv
import shutil
import sys
from pathlib import Path
from typing import Iterable

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.data.provenance import file_sha256
from oescr.forward.model import OESCRModel
from oescr.io.spectrum_csv import write_spectrum_csv
from oescr.io.yaml_loader import load_yaml, save_yaml

BENCH_ROOT = Path(__file__).resolve().parents[1] / "examples" / "benchmarks"
DEFAULT_OUTPUT = BENCH_ROOT.parents[1] / ".local_outputs" / "fixture_candidates"


def iter_benchmark_dirs(selection: list[str] | None) -> Iterable[Path]:
    if not selection:
        for p in sorted(BENCH_ROOT.iterdir()):
            if p.is_dir() and (p / "benchmark_meta.yaml").exists():
                yield p
        return
    for item in selection:
        p = (BENCH_ROOT / item).resolve() if not Path(item).is_absolute() else Path(item)
        if not (p / "benchmark_meta.yaml").exists():
            raise FileNotFoundError(f"No benchmark_meta.yaml in {p}")
        yield p


def apply_measurement_model(wl: np.ndarray, y: np.ndarray, cfg: dict, rng: np.random.Generator, chord_idx: int) -> np.ndarray:
    shift = float(cfg.get("global_wavelength_shift_nm", 0.0)) + rng.normal(0.0, 0.01)
    gain = float(cfg.get("global_gain", 1.0)) * (1.0 + rng.normal(0.0, 0.015))
    y_shift = np.interp(wl, wl - shift, y, left=0.0, right=0.0)

    x = (wl - wl.mean()) / max((wl.max() - wl.min()) / 2.0, 1.0e-12)
    maxy = max(float(np.max(np.abs(y_shift))), 1.0)
    offset = float(cfg.get("baseline_offset_fraction_of_max", 0.0)) * maxy
    slope = float(cfg.get("baseline_slope_fraction_of_max", 0.0)) * maxy
    curvature = 0.25 * slope * (0.4 + 0.2 * chord_idx)
    baseline = offset + slope * x + curvature * (x ** 2 - np.mean(x ** 2))

    smooth_gain = 1.0 + 0.01 * x + 0.006 * np.sin(2.0 * np.pi * (x + 0.1 * chord_idx))
    y_work = gain * smooth_gain * y_shift + baseline

    sigma = (
        float(cfg.get("relative_noise_sigma", 0.0)) * np.maximum(np.abs(y_work), 0.1 * maxy)
        + float(cfg.get("additive_noise_fraction_of_max", 0.0)) * maxy
    )
    noise = rng.normal(0.0, sigma)
    return y_work + noise



def write_measurement_csv(path: Path, wl: np.ndarray, y: np.ndarray, comments: list[str]) -> None:
    metadata = dict(line.split(": ", 1) for line in comments)
    write_spectrum_csv(path, wl, y, metadata=metadata, wavelength_digits=6)



def build_one(bench_dir: Path, destination: Path) -> None:
    meta = load_yaml(bench_dir / "benchmark_meta.yaml")
    if destination.resolve().is_relative_to(bench_dir.resolve()):
        raise ValueError("Fixture candidates must be written outside their source directory.")
    case_truth = bench_dir / "case_truth.yaml"
    model = OESCRModel.from_yaml(case_truth)
    spectra = model.predict_spectra()

    mm = meta.get("measurement_model", {})
    seed = int(mm.get("seed", 0))
    rng = np.random.default_rng(seed)

    meas_dir = destination / "measurements"
    truth_dir = destination / "forward_truth"
    meas_dir.mkdir(parents=True, exist_ok=True)
    truth_dir.mkdir(parents=True, exist_ok=True)

    generated_files = []
    for inst_id, chord_map in spectra.items():
        for chord_key, spec in chord_map.items():
            wl = np.asarray(spec["wavelength_nm"], dtype=float)
            y = np.asarray(spec["intensity"], dtype=float)
            chord_idx = int(chord_key.split("_")[-1])
            y_meas = apply_measurement_model(wl, y, mm, rng, chord_idx)

            comments = [
                f"benchmark_id: {meta.get('benchmark_id')}",
                f"title: {meta.get('title')}",
                f"source: {meta.get('source', {}).get('citation', '')}",
                f"kind: {meta.get('benchmark_kind')}",
                f"chord: {chord_key}",
                "note: synthetic measurement-like spectrum using the benchmark's declared evidence, not redistributed raw experimental data",
                f"output_basis: {spec['output_basis']}",
                f"output_unit: {spec['output_unit']}",
            ]
            measured_path = meas_dir / f"{chord_key}.csv"
            truth_path = truth_dir / f"{inst_id}_{chord_key}.csv"
            write_measurement_csv(measured_path, wl, y_meas, comments)
            write_measurement_csv(
                truth_path,
                wl,
                y,
                comments[:4]
                + [
                    "kind: noise-free forward truth",
                    f"output_basis: {spec['output_basis']}",
                    f"output_unit: {spec['output_unit']}",
                ],
            )
            generated_files.extend((measured_path, truth_path))
    save_yaml({"files": [
        {"file": path.relative_to(destination).as_posix(), "sha256": file_sha256(path)}
        for path in sorted(generated_files)
    ]}, destination / "fixture_hashes.yaml")
    print(f"Built benchmark fixture candidates in {destination}")



def build_two_band(output: Path) -> None:
    """Build candidates for the noiseless minimal inverse example and adapter input."""
    source = BENCH_ROOT.parent / "use_cases" / "two_band"
    spectrum = OESCRModel.from_yaml(source / "case_truth.yaml").predict_spectra()["two_band_radiance"]["chord_0"]
    directory = output / "two_band"
    directory.mkdir(parents=True, exist_ok=True)
    sigma = 0.01 * float(np.max(spectrum["intensity"]))
    with (directory / "measurement.csv").open("w", encoding="utf-8", newline="") as stream:
        for key in ("output_basis", "output_unit", "calibration_reference"):
            stream.write(f"# {key}: {spectrum[key]}\n")
        writer = csv.writer(stream)
        writer.writerow(["wavelength_nm", "intensity", "sigma"])
        writer.writerows(
            (f"{wavelength:.8f}", f"{value:.12e}", f"{sigma:.12e}")
            for wavelength, value in zip(spectrum["wavelength_nm"], spectrum["intensity"], strict=True)
        )
    # This checked-in package is the same synthetic two-band example in a
    # device-style CSV envelope; it is not an external experimental artifact.
    package_dir = output / "model_ready_project"
    package_dir.mkdir(parents=True, exist_ok=True)
    package_source = package_dir / "external_calibrated.csv"
    with package_source.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["Wavelength", "Radiance", "StdUncertainty", "Flag"])
        writer.writerows(
            (f"{wavelength:.8f}", f"{value:.12e}", f"{sigma:.12e}", "GOOD")
            for wavelength, value in zip(spectrum["wavelength_nm"], spectrum["intensity"], strict=True)
        )
    package_input = BENCH_ROOT.parent / "model_ready_project"
    manifest = load_yaml(package_input / "package_manifest.yaml")
    manifest["source"]["sha256"] = file_sha256(package_source)
    calibration_file = manifest["calibration_artifact"]["file"]
    shutil.copyfile(package_input / calibration_file, package_dir / calibration_file)
    save_yaml(manifest, package_dir / "package_manifest.yaml")
    print(f"Built minimal two-band fixture candidates in {directory}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate benchmark fixture candidates for review.")
    ap.add_argument("benchmarks", nargs="*", help="Benchmark directory names under examples/benchmarks")
    ap.add_argument("--two-band", action="store_true", help="Generate only the minimal two-band candidates.")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUTPUT)
    args = ap.parse_args()
    output = args.out.resolve()
    if output.is_relative_to(BENCH_ROOT.parent):
        ap.error("Fixture candidates must be written outside examples/.")
    if args.two_band:
        if args.benchmarks:
            ap.error("--two-band cannot be combined with benchmark directory names.")
        build_two_band(output)
        return
    for bench in iter_benchmark_dirs(args.benchmarks):
        build_one(bench, output / bench.name)


if __name__ == "__main__":
    main()
