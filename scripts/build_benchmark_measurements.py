#!/usr/bin/env python
from __future__ import annotations

import argparse
import csv
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.data.provenance import file_sha256
from oescr.forward.model import OESCRModel
from oescr.io.spectrum_csv import write_spectrum_csv
from oescr.io.yaml_loader import load_yaml, save_yaml

BENCH_ROOT = Path(__file__).resolve().parents[1] / "examples" / "benchmarks"
DEFAULT_OUTPUT = BENCH_ROOT.parents[1] / ".local_outputs" / "fixture_candidates"


def build_multigas(output: Path) -> None:
    """Generate the physical mixed-gas example's noiseless detector observations."""
    spectra = OESCRModel.from_yaml(BENCH_ROOT.parent / "case_truth_cf4_o2_ar.yaml").predict_spectra()
    for instrument_id, chords in spectra.items():
        for chord_key, spectrum in chords.items():
            write_spectrum_csv(
                output / "multigas" / "measurements" / f"{instrument_id}_{chord_key}.csv",
                spectrum["wavelength_nm"], spectrum["intensity"],
                metadata={
                    "source": "Generated from examples/case_truth_cf4_o2_ar.yaml; no independent experiment",
                    "output_basis": spectrum["output_basis"],
                    "output_unit": spectrum["output_unit"],
                },
            )
    print(f"Built mixed-gas fixture candidates in {output / 'multigas'}")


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
    ap = argparse.ArgumentParser(description="Generate the maintained mixed-gas and two-band fixture candidates.")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUTPUT)
    args = ap.parse_args()
    output = args.out.resolve()
    if output.is_relative_to(BENCH_ROOT.parent):
        ap.error("Fixture candidates must be written outside examples/.")
    build_two_band(output)
    build_multigas(output)


if __name__ == "__main__":
    main()
