#!/usr/bin/env python
"""Check shared Maxwellian-state recovery on committed synthetic narrow spectra.

This checks numerical recovery, held-out channels and grid refinement. It does
not validate experimental Te/ne or independently reconstruct an EEDF. All run
artifacts use the ordinary fit-result format and stay under --out.
"""
from __future__ import annotations

import argparse
import csv
import sys
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.analysis.benchmark_metrics import aggregate_spectral_relative_l2, spectral_relative_l2
from oescr.forward.model import OESCRModel
from oescr.inverse.optimize import FitResult, InverseSolver
from oescr.inverse.reporting import write_fit_result
from oescr.inverse.spectral_fit import SpectralFit
from oescr.io.pathmap import get_path
from oescr.io.yaml_loader import save_yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = REPO_ROOT / ".local_outputs" / "common_state_benchmarks"
MEASUREMENT_SEED = 20261002


@dataclass(frozen=True)
class BenchmarkCase:
    key: str
    title: str
    directory: Path
    feature_labels: dict[str, str]
    fit_excitation_kernel_ids: tuple[str, ...]
    modeled_pathway_ids: tuple[str, ...]
    held_out_spectra: tuple[str, ...]
    limitation: str

    @property
    def truth_path(self) -> Path:
        return self.directory / "case_truth.yaml"

    @property
    def init_path(self) -> Path:
        return self.directory / "case_init.yaml"

    @property
    def inverse_path(self) -> Path:
        return self.directory / "inverse.yaml"


CASES = (
    BenchmarkCase(
        key="ar_o2",
        title="Ar/O$_2$ common-state recovery",
        directory=REPO_ROOT / "examples" / "benchmarks" / "common_state_ar_o2",
        feature_labels={
            "ar750": "Ar I 750.4 nm",
            "ar763": "Ar I 763.5 nm",
            "o777": "O I 777.4 nm",
            "ar800": "Ar I 800.6 nm",
            "ar922": "Ar I 922.4 nm",
        },
        fit_excitation_kernel_ids=(
            "ArI_750.4_direct",
            "ArI_763.5_direct",
            "OI_777.4_multiplet",
        ),
        modeled_pathway_ids=(
            "ArI_750.4_direct",
            "ArI_763.5_800.6_922.4_shared_upper",
            "OI_777.4_multiplet",
        ),
        held_out_spectra=("ar800", "ar922"),
        limitation="Ar branches share two upper states; O I 844.6 nm is not yet covered.",
    ),
    BenchmarkCase(
        key="ar_cl2",
        title="Ar/Cl$_2$ common-state recovery",
        directory=REPO_ROOT / "examples" / "benchmarks" / "common_state_ar_cl2",
        feature_labels={
            "cl725": "Cl I 725.7 nm",
            "ar750": "Ar I 750.4 nm",
            "cl755": "Cl I 754.7 nm",
            "ar763": "Ar I 763.5 nm",
            "ar800": "Ar I 800.6 nm",
            "cl822": "Cl I 822.2 nm",
            "ar922": "Ar I 922.4 nm",
        },
        fit_excitation_kernel_ids=(
            "ArI_750.4_direct",
            "ArI_763.5_800.6_922.4_shared_upper",
        ),
        modeled_pathway_ids=(
            "ArI_750.4_direct",
            "ArI_763.5_800.6_922.4_shared_upper",
            "ClI_725.7_effective_emitter",
            "ClI_754.7_effective_emitter",
            "Cl2_822.2_dissociative_effective_emitter",
        ),
        held_out_spectra=("cl725", "cl755", "cl822"),
        limitation="The three Cl channels use illustrative effective-emitter curves, not state-resolved data.",
    ),
)


def generate_measurements(case: BenchmarkCase, rng: np.random.Generator, output: Path | None) -> None:
    """Generate candidates while retaining the original shared seed sequence."""
    spectra = OESCRModel.from_yaml(case.truth_path).predict_spectra()
    for instrument_id, chords in spectra.items():
        spectrum = chords["chord_0"]
        truth = np.asarray(spectrum["intensity"], dtype=float)
        sigma = np.sqrt((0.015 * truth) ** 2 + (0.0015 * max(float(np.max(truth)), 1.0e-30)) ** 2)
        measured = truth + rng.normal(0.0, sigma)
        if output is None:
            continue
        destination = output / case.key / "measurements" / f"{instrument_id}.csv"
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open("w", encoding="utf-8", newline="") as stream:
            for key in ("output_basis", "output_unit", "calibration_reference"):
                stream.write(f"# {key}: {spectrum[key]}\n")
            stream.write("# generator: OESCR truth case with 1.5% point noise and 0.15% peak floor\n")
            stream.write(f"# measurement_seed: {MEASUREMENT_SEED}\n")
            writer = csv.writer(stream)
            writer.writerow(["wavelength_nm", "intensity", "sigma"])
            writer.writerows(
                (f"{wavelength:.8f}", f"{value:.12e}", f"{uncertainty:.12e}")
                for wavelength, value, uncertainty in zip(
                    spectrum["wavelength_nm"], measured, sigma, strict=True,
                )
            )


def _acceptance_assessment(
    *, fit_success: bool, target_full_rank: bool,
    fit_errors: dict[str, float],
    held_out_truth_nrmse: float, numerical_difference: float,
) -> dict[str, Any]:
    checks: dict[str, dict[str, Any]] = {
        "optimizer_success": {"value": fit_success, "passed": fit_success},
        "projected_target_jacobian_full_rank": {
            "value": target_full_rank, "passed": target_full_rank,
        },
    }
    for name, value in (
        ("te_relative", fit_errors["te_relative"]),
        ("ne_relative", fit_errors["ne_relative"]),
        ("held_out_truth_nrmse", held_out_truth_nrmse),
    ):
        checks[f"oescr_{name}"] = {
            "value": value, "operator": "<", "threshold": 0.05,
            "passed": value < 0.05,
        }
    checks["numerical_refinement_relative_l2"] = {
        "value": numerical_difference, "operator": "<", "threshold": 0.01,
        "passed": numerical_difference < 0.01,
    }
    return {"passed": all(check["passed"] for check in checks.values()), "checks": checks}


def _validated_fit_spectra(case: BenchmarkCase, fit: FitResult) -> list[str]:
    selected = {
        record.instrument_id for record in fit.spectral_fits if np.any(record.used_for_fit)
    }
    scored = {
        record.instrument_id for record in fit.spectral_fits
        if record.used_for_score is not None and np.any(record.used_for_score)
    }
    expected = set(case.feature_labels).difference(case.held_out_spectra)
    if selected != expected or scored != set(case.held_out_spectra):
        raise RuntimeError(
            f"Benchmark role mismatch for {case.key}: "
            f"fit {sorted(selected)} versus {sorted(expected)}, "
            f"score {sorted(scored)} versus {sorted(case.held_out_spectra)}."
        )
    return [name for name in case.feature_labels if name in selected]


def _numerical_refinement(truth: dict[str, Any], predictions: dict[str, Any]) -> dict[str, float]:
    differences: dict[str, float] = {}
    for name in ("energy_grid", "wavelength_grid"):
        cfg = deepcopy(truth)
        if name == "energy_grid":
            cfg["energy_grid"]["n_points"] = 1201
        else:
            cfg.setdefault("numerics", {})["wavelength_refinement_factor"] = 2.0
        refined = OESCRModel(cfg).predict_spectra()
        differences[name] = max(
            spectral_relative_l2(predictions[instrument][key], reference)
            for instrument, chords in refined.items() for key, reference in chords.items()
        )
    return differences


def _observation_errors(
    records: list[SpectralFit], truth: dict[str, Any],
) -> dict[str, float]:
    fit, score, measured_fit, measured_score, true_score = {}, {}, {}, {}, {}
    for record in records:
        selected, held_out = record.used_for_fit, record.used_for_score
        if held_out is None or record.detector_indices is None:
            raise ValueError("Recovery scoring requires the prepared detector observation.")
        key = record.observation_id
        if np.any(selected):
            fit[key] = {"wavelength_nm": record.wavelength_nm[selected], "intensity": record.predicted[selected]}
            measured_fit[key] = {"wavelength_nm": record.wavelength_nm[selected], "intensity": record.measured[selected]}
        if np.any(held_out):
            score[key] = {"wavelength_nm": record.wavelength_nm[held_out], "intensity": record.predicted[held_out]}
            measured_score[key] = {
                "wavelength_nm": record.wavelength_nm[held_out], "intensity": record.measured[held_out],
            }
            reference = truth[record.instrument_id][record.prediction_key]
            indices = record.detector_indices[held_out]
            true_score[key] = {"wavelength_nm": reference["wavelength_nm"][indices],
                               "intensity": reference["intensity"][indices]}
    return {
        "fit_nrmse_vs_measurement": aggregate_spectral_relative_l2(fit, measured_fit, list(fit)),
        "held_out_nrmse_vs_truth": aggregate_spectral_relative_l2(score, true_score, list(score)),
        "held_out_nrmse_vs_measurement": aggregate_spectral_relative_l2(score, measured_score, list(score)),
    }


def run_case(case: BenchmarkCase, output_dir: Path) -> dict[str, Any]:
    solver = InverseSolver.from_yaml(case.init_path, case.inverse_path)
    truth_model = OESCRModel.from_yaml(case.truth_path)
    truth = truth_model.cfg
    fit = solver.fit(audit=True)
    case_output = output_dir / case.key
    write_fit_result(fit, case_output)
    configs = {"truth": truth, "initial": solver.case_cfg, "oescr": fit.case_opt}
    parameters = {
        name: {parameter.name: float(get_path(cfg, parameter.path)) for parameter in solver.params.params}
        for name, cfg in configs.items()
    }
    errors = {
        name: {
            "te_relative": abs(values["electron_temperature_eV"] / parameters["truth"]["electron_temperature_eV"] - 1.0),
            "ne_relative": abs(values["electron_density_m3"] / parameters["truth"]["electron_density_m3"] - 1.0),
        }
        for name, values in parameters.items() if name != "truth"
    }
    fit_spectra = _validated_fit_spectra(case, fit)
    initial_residual, initial = solver.evaluate_case(solver.case_cfg)
    truth_residual, truth_comparison = solver.evaluate_case(truth)
    truth_spectra = truth_model.predict_spectra()
    metrics = {
        "truth": _observation_errors(truth_comparison["spectral_fits"], truth_spectra),
        "initial": _observation_errors(initial["spectral_fits"], truth_spectra),
        "oescr": _observation_errors(fit.spectral_fits, truth_spectra),
    }
    refinement = _numerical_refinement(truth, truth_spectra)
    identifiability = fit.identifiability or {}
    targets = identifiability.get("projected_target", identifiability)
    target_full_rank = bool(targets and targets["rank_estimate"] == targets["n_parameters"])
    acceptance = _acceptance_assessment(
        fit_success=fit.success and fit.measurement_defined,
        target_full_rank=target_full_rank, fit_errors=errors["oescr"],
        held_out_truth_nrmse=metrics["oescr"]["held_out_nrmse_vs_truth"],
        numerical_difference=max(refinement.values()),
    )
    summary = {
        "case": case.key, "status": "pass" if acceptance["passed"] else "fail",
        "interpretation": "synthetic_same_model_recovery",
        "measurement_input": "committed_synthetic_narrow_spectra",
        "fit_result": f"{case.key}/result.yaml",
        "fit_spectra": fit_spectra, "held_out_spectra": list(case.held_out_spectra),
        "fit_excitation_kernel_ids": list(case.fit_excitation_kernel_ids),
        "modeled_excitation_pathway_ids": list(case.modeled_pathway_ids),
        "parameters": parameters, "relative_errors": errors, "spectral_metrics": metrics,
        "objective": {
            "truth": float(0.5 * np.dot(truth_residual, truth_residual)),
            "initial": float(0.5 * np.dot(initial_residual, initial_residual)),
            "oescr": fit.cost,
        },
        "numerical_refinement": refinement,
        "acceptance": acceptance, "limitation": case.limitation,
    }
    return summary


def _write_run_summary(results: list[dict[str, Any]], output: Path) -> None:
    save_yaml({"cases": results}, output / "summary.yaml")
    with (output / "summary.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=[
            "case", "method", "status", "te_relative_error", "ne_relative_error",
            "held_out_nrmse_vs_truth", "cost",
        ])
        writer.writeheader()
        for result in results:
            errors = result["relative_errors"]["oescr"]
            writer.writerow({
                "case": result["case"], "method": "oescr", "status": result["status"],
                "te_relative_error": errors["te_relative"],
                "ne_relative_error": errors["ne_relative"],
                "held_out_nrmse_vs_truth": result["spectral_metrics"]["oescr"]["held_out_nrmse_vs_truth"],
                "cost": result["objective"]["oescr"],
            })


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--case", choices=[case.key for case in CASES], action="append")
    parser.add_argument(
        "--generate-fixtures", action="store_true",
        help="Generate fixture candidates under --out/fixture_candidates for review.",
    )
    args = parser.parse_args()
    cases = [case for case in CASES if args.case is None or case.key in args.case]
    if args.generate_fixtures:
        candidate_dir = (args.out / "fixture_candidates").resolve()
        if candidate_dir.is_relative_to(REPO_ROOT / "examples"):
            parser.error("Fixture candidates must be written outside examples/.")
        rng = np.random.default_rng(MEASUREMENT_SEED)
        for case in CASES:
            generate_measurements(case, rng, candidate_dir if case in cases else None)
        print(f"Built common-state fixture candidates in {candidate_dir}")
        return
    results = []
    for case in cases:
        result = run_case(case, args.out)
        results.append(result)
        print(f"{case.key}: {result['status']} ({args.out / case.key / 'result.yaml'})")
    _write_run_summary(results, args.out)
    if any(result["status"] != "pass" for result in results):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
