#!/usr/bin/env python
"""Compare the reduced Ar model with independent, published 4p populations."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.data.cross_section_db import CrossSectionLibrary
from oescr.data.emission_kernels import compile_emission_kernel_inventory
from oescr.data.provenance import file_sha256
from oescr.io.species_packs import compose_species_packs
from oescr.io.yaml_loader import load_yaml, resolve_path
from oescr.physics.rates import resolve_reaction_rate_spec

SOURCE = Path(__file__).resolve().parents[1] / "examples/validation/tsagkaridis_2025_ar_ccp/source.yaml"


def _direct_population_response(
    pack: dict[str, Any], library: CrossSectionLibrary,
) -> tuple[np.ndarray, np.ndarray, dict[str, str]]:
    """Return the cone generators for independent, optically thin coronal states."""

    states = {state["id"] for state in pack["states"]}
    reactions = {reaction["target_state"]: reaction for reaction in pack["reactions"]}
    if (
        states != reactions.keys()
        or len(reactions) != len(pack["reactions"])
        or any(not state.get("solve", True) for state in pack["states"])
        or any(
            reaction["kind"] != "electron_excitation" or reaction["source_state"] != "Ar"
            for reaction in reactions.values()
        )
    ):
        raise ValueError("The population check requires one direct ground-state source per modeled level.")
    if any(transition["lower"] in states or transition.get("trapping") for transition in pack["transitions"]):
        raise ValueError("The population check requires optically thin, independent radiative losses.")

    state_ids = [state["id"] for state in pack["states"]]
    rate_specs = [resolve_reaction_rate_spec(reactions[state], case_cfg=pack) for state in state_ids]
    if any(spec["kind"] != "cross_section_file" for spec in rate_specs):
        raise ValueError("The population check requires tabulated direct excitation cross sections.")
    curves = [library.load(spec["cross_section_file"]) for spec in rate_specs]
    if any(
        curve.metadata.get("lower_extrapolation") != "zero_below_threshold"
        or float(curve.metadata.get("threshold_eV", "nan")) != curve.energy_eV[0]
        or curve.sigma_m2[0] != 0.0
        for curve in curves
    ):
        raise ValueError("The population check requires known-zero cross sections below the tabulated thresholds.")
    support_end_eV = min(curve.energy_eV[-1] for curve in curves)
    knots = np.unique(np.concatenate([curve.energy_eV for curve in curves]))
    knots = knots[knots <= support_end_eV]
    inverse_lifetimes = np.asarray([
        sum(float(line["A_s-1"]) for line in pack["transitions"] if line["upper"] == state["id"])
        for state in pack["states"]
    ])
    if np.any(inverse_lifetimes <= 0.0):
        raise ValueError("The population check requires radiative losses for every modeled level.")
    cross_sections = np.stack([np.interp(knots, curve.energy_eV, curve.sigma_m2, left=0.0) for curve in curves])
    cross_section_hashes = {state: curve.sha256 for state, curve in zip(state_ids, curves, strict=True)}
    return knots, cross_sections / inverse_lifetimes[:, np.newaxis], cross_section_hashes


def _smallest_interval_expansion(
    response: np.ndarray, lower: np.ndarray, upper: np.ndarray
) -> tuple[float, np.ndarray]:
    """Find the smallest m >= 1 with lower/m <= a cone point <= upper*m."""

    column_max = np.max(response, axis=0)
    nonzero = column_max > 0.0
    rays = response[:, nonzero] / column_max[nonzero]
    n_levels, n_rays = rays.shape
    # If a cone point lies within the widened box, multiplying it by m
    # preserves cone membership and gives linear constraints lower <= z <= m^2*upper.
    result = linprog(
        np.r_[np.zeros(n_rays), 1.0],
        A_ub=np.block([[-rays, np.zeros((n_levels, 1))], [rays, -upper[:, np.newaxis]]]),
        b_ub=np.r_[-lower, np.zeros(n_levels)],
        bounds=[(0.0, None)] * n_rays + [(1.0, None)],
        method="highs",
    )
    if not result.success:
        raise RuntimeError(f"Population comparison optimization failed: {result.message}")
    factor = float(np.sqrt(result.x[-1]))
    return factor, (rays @ result.x[:-1]) / factor


def run_benchmark(source_path: Path = SOURCE) -> dict[str, Any]:
    source = load_yaml(source_path)
    artifact = source["artifact"]
    data_file = resolve_path(source, artifact["file"])
    # read_text normalizes checkout line endings before hashing and parsing.
    table = data_file.read_text(encoding="utf-8")
    if hashlib.sha256(table.encode("utf-8")).hexdigest() != artifact["sha256_lf"]:
        raise ValueError(f"Population data do not match their source record: {data_file}")
    pack_path = resolve_path(source, source["model_pack"])
    pack, _ = compose_species_packs({"species_packs": [{"yaml_file": str(pack_path)}]})
    cross_sections = CrossSectionLibrary()
    compile_emission_kernel_inventory(pack, cross_sections)
    knots, response, cross_section_hashes = _direct_population_response(pack, cross_sections)
    state_ids = [state["id"] for state in pack["states"]]
    conditions: dict[tuple[float, int], dict[str, dict[str, str]]] = defaultdict(dict)
    for row in csv.DictReader(io.StringIO(table)):
        key = (float(row["pressure_torr"]), int(row["voltage_pp_V"]))
        if row["state_id"] in conditions[key]:
            raise ValueError(f"Duplicate population for {row['state_id']} at {key}.")
        conditions[key][row["state_id"]] = row
    if not conditions:
        raise ValueError("The population table contains no conditions.")

    evaluations = []
    for (pressure, voltage), measured in sorted(conditions.items()):
        rows = [measured[state] for state in state_ids]
        nominal = np.asarray([float(row["population_m3"]) for row in rows])
        lower = np.asarray([float(row["lower_m3"] or 0.0) for row in rows])
        upper = np.asarray([float(row["upper_m3"]) for row in rows])
        digitization = np.asarray([
            10 ** (5 * artifact["digitization_margin_px"] / (int(row["y_1e10_px"]) - int(row["y_1e15_px"])))
            for row in rows
        ])
        response_relative_to_nominal = response / nominal[:, np.newaxis]
        interval_factor, _ = _smallest_interval_expansion(
            response_relative_to_nominal, lower / digitization / nominal, upper * digitization / nominal
        )
        # Apply the same digitization allowance to the central points.
        central_factor, central_witness = _smallest_interval_expansion(
            response_relative_to_nominal, 1.0 / digitization, digitization
        )
        evaluations.append({
            "pressure_torr": pressure,
            "voltage_pp_V": voltage,
            "interval_expansion_factor": interval_factor,
            "central_expansion_factor_after_digitization": central_factor,
            "levels": {
                state: {
                    "central_m3": float(nominal[i]),
                    "published_lower_m3": float(lower[i]) if rows[i]["lower_m3"] else None,
                    "published_upper_m3": float(upper[i]),
                    "closest_cone_population_m3": float(nominal[i] * central_witness[i]),
                }
                for i, state in enumerate(state_ids)
            },
            "unmodeled_levels": sorted(measured.keys() - set(state_ids)),
        })
    return {
        "dataset_id": source["dataset_id"],
        "measurement_basis": source["measurement_basis"],
        "measurement_reference": source["source"]["doi"],
        "measurement_sha256_lf": artifact["sha256_lf"],
        "model_pack_sha256": file_sha256(pack_path),
        "cross_section_sha256_by_level": cross_section_hashes,
        "energy_support_eV": [0.0, float(knots[-1])],
        "scope": "Conditional consistency of six state populations with the direct-excitation cone.",
        "interpretation": (
            "A factor of 1 means a cone point fits the stated bounds. Published intervals are marginal. "
            "The closest cone point represents geometric agreement under the stated model."
        ),
        "modeled_wavelengths_nm_by_level": {
            state: [float(line["wavelength_nm"]) for line in pack["transitions"] if line["upper"] == state]
            for state in state_ids
        },
        "conditions": evaluations,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(".local_outputs/argon_population_benchmark.json"))
    args = parser.parse_args()
    result = run_benchmark()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for case in result["conditions"]:
        print(
            f"{case['pressure_torr']:g} Torr, {case['voltage_pp_V']} Vpp | "
            f"published-interval factor {case['interval_expansion_factor']:.3f}, "
            f"central factor {case['central_expansion_factor_after_digitization']:.3f}"
        )
    print(args.out)


if __name__ == "__main__":
    main()
