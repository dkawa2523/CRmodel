#!/usr/bin/env python
"""Compare probe-conditioned Ar CR line ratios with the ALEXIS experiment."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import sys
from collections import defaultdict
from math import isfinite
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.data.atomic_db import StateRegistry
from oescr.data.cross_section_db import CrossSectionLibrary
from oescr.data.emission_kernels import compile_emission_kernel_inventory
from oescr.data.provenance import file_sha256
from oescr.io.species_packs import compose_species_packs
from oescr.io.yaml_loader import load_yaml, resolve_path
from oescr.physics.cr_atomic import AtomicCRSolver
from oescr.physics.eedf import maxwell_energy_pdf
from oescr.physics.rates import RateCalculator

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "examples/validation/williamson_2026_alexis/source.yaml"
PACKS = ROOT / "examples/data/species_packs"
REFERENCE = "Ar_2p6_763"


def _line_ratio(
    numerator: dict[str, Any], denominator: dict[str, Any], photon_rates: dict[str, float]
) -> dict[str, Any]:
    first, second = numerator["transition_id"], denominator["transition_id"]
    measured = float(numerator["relative_intensity"]) / float(denominator["relative_intensity"])
    modeled = photon_rates[first] / photon_rates[second]
    numerator_width = numerator["relative_uncertainty"]
    denominator_width = denominator["relative_uncertainty"]
    interval = [
        measured * (1.0 - numerator_width) / (1.0 + denominator_width),
        measured * (1.0 + numerator_width) / (1.0 - denominator_width),
    ]
    return {
        "numerator": first,
        "denominator": second,
        "numerator_upper_state": numerator["upper_state"],
        "denominator_upper_state": denominator["upper_state"],
        "measured": measured,
        "predicted": modeled,
        "relative_error": modeled / measured - 1.0,
        "published_margin_envelope": interval,
        "within_envelope": interval[0] <= modeled <= interval[1],
    }


def run_benchmark(source_path: Path = SOURCE) -> dict[str, Any]:
    source = load_yaml(source_path)
    artifact = source["artifact"]
    table = resolve_path(source, artifact["file"]).read_text(encoding="utf-8")
    if hashlib.sha256(table.encode("utf-8")).hexdigest() != artifact["sha256_lf"]:
        raise ValueError("ALEXIS line ratios do not match the pinned source artifact.")
    rows: list[dict[str, Any]] = []
    for row in csv.DictReader(io.StringIO(table)):
        intensity = float(row["relative_intensity"])
        is_normalizer = row["transition_id"] == source["normalization_transition_id"]
        margin = float(row["relative_uncertainty"] or (0.0 if is_normalizer else "nan"))
        if not isfinite(intensity) or intensity <= 0.0 or not 0.0 <= margin < 1.0:
            raise ValueError(f"Invalid ALEXIS intensity or relative margin for {row['transition_id']}.")
        rows.append({**row, "relative_intensity": intensity, "relative_uncertainty": margin})
    by_id = {row["transition_id"]: row for row in rows}
    if len(by_id) != len(rows):
        raise ValueError("The ALEXIS table has duplicate transition IDs.")

    packs = [PACKS / name for name in ("ar_4p_six_kernel_candidate.yaml", "ar_4p_alexis_extension.yaml")]
    case, _ = compose_species_packs({"species_packs": [{"yaml_file": str(path)} for path in packs]})
    cross_sections = CrossSectionLibrary()
    inventory = compile_emission_kernel_inventory(case, cross_sections)
    registry = StateRegistry(case)
    if any(
        reaction["kind"] != "electron_excitation" or reaction["source_state"] != "Ar" for reaction in case["reactions"]
    ) or any(
        registry.is_solved(transition["lower"]) or transition.get("trapping") for transition in case["transitions"]
    ):
        raise ValueError("The ALEXIS comparison assumes optically thin independent direct excitation.")
    electron = source["electron_reference"]
    energy = np.linspace(0.0, 160.0, 3201)
    eedf = maxwell_energy_pdf(energy, float(electron["electron_temperature_eV"]))
    solver = AtomicCRSolver(case, registry, RateCalculator(energy, cross_sections))
    # The arbitrary ground density cancels in all ratios of this direct, thin model.
    population = solver.solve_populations({"Ar": 1.0, "e": float(electron["electron_density_m3"])}, eedf)
    transitions = {transition["id"]: transition for transition in case["transitions"]}

    modeled_rows = [row for row in rows if row["transition_id"] in transitions]
    rates = {}
    upper_states = defaultdict(list)
    for row in modeled_rows:
        transition = transitions[row["transition_id"]]
        upper, lower = row["upper_state"], row["lower_state"]
        if (transition["upper"], transition["lower"]) != (upper, lower):
            raise ValueError(f"Incompatible thin transition for ALEXIS comparison: {row['transition_id']}.")
        rates[row["transition_id"]] = population[upper] * float(transition["A_s-1"])
        upper_states[upper].append(row)
    if REFERENCE not in rates or rates[REFERENCE] <= 0.0:
        raise ValueError(f"ALEXIS comparison requires a positive measured and modeled reference line {REFERENCE}.")
    reference = by_id[REFERENCE]
    compared = [_line_ratio(row, reference, rates) for row in modeled_rows if row is not reference]
    branches = [
        _line_ratio(row, same_upper[0], rates) for same_upper in upper_states.values() for row in same_upper[1:]
    ]
    return {
        "dataset_id": source["dataset_id"],
        "measured_source_doi": source["source"]["doi"],
        "measurement_sha256_lf": artifact["sha256_lf"],
        "electron_input": electron,
        "model": "optically thin direct excitation with a Maxwellian at the independent probe temperature",
        "model_packs_sha256": {path.name: file_sha256(path) for path in packs},
        "excitation_artifacts": {
            kernel["id"]: kernel["evidence"]["process_artifacts"] for kernel in inventory["records"]
        },
        "published_reference": source["normalization_transition_id"],
        "comparison_reference": REFERENCE,
        "comparison_basis": source["comparison_basis"],
        "compared_upper_state_count_including_reference": len(upper_states),
        "line_ratios": compared,
        "same_upper_branch_checks": branches,
        "unmodeled_transitions": sorted(by_id.keys() - rates.keys()),
        "interpretation": (
            "Published margins are propagated as separate numerator and denominator ranges. "
            "The ratios share a reference and are not independent tests. The comparison conditions on the probe "
            "and reports relative integrated line emission. Electron and ground-state densities cancel from the "
            "thin direct line ratios; the probe density records the condition."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(".local_outputs/argon_line_benchmark.json"))
    args = parser.parse_args()
    result = run_benchmark()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for line in result["line_ratios"]:
        print(f"{line['numerator']}/{line['denominator']}: relative error {line['relative_error']:+.1%}")
    print(args.out)


if __name__ == "__main__":
    main()
