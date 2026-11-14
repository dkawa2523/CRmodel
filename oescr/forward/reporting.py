"""Serialization of forward spectra, diagnostics, and provenance."""

from __future__ import annotations

import csv
from collections.abc import Iterator, Mapping
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, Sequence
from urllib.parse import quote

from ..io.pathmap import path_tokens
from ..io.run_output import publish_result
from ..io.spectrum_csv import write_spectrum_csv
from ..io.yaml_loader import save_yaml
from ..physics.eedf import resolve_eedf_plugin_spec
from .model import ForwardResult, ZoneState


def write_plasma_state(
    run: Path, zones: Sequence[ZoneState], case: Mapping[str, Any], fitted_paths: Sequence[str] = (),
) -> dict[str, Any]:
    """Publish the state used in the final prediction and its evaluated EEDF."""
    fitted = {path_tokens(path) for path in fitted_paths}
    fitted_energy_grid = any(path[0] == "energy_grid" for path in fitted)
    eedf_path = run / "eedf.csv"
    gas = case["gas_mixture"]
    gas_conditions = {
        name: {
            "value": gas[name],
            "role": "fitted_parameter" if ("gas_mixture", name) in fitted else "fixed_input",
        }
        for name in ("total_pressure_Pa", "gas_temperature_K")
    }
    summary = []
    with eedf_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["zone_index", "energy_eV", "f_E_eV^-1"])
        for index, zone in enumerate(zones):
            writer.writerows(
                (index, float(energy), float(pdf))
                for energy, pdf in zip(zone.electron_energy_eV, zone.electron_pdf_eV_1, strict=True)
            )
            eedf_spec = resolve_eedf_plugin_spec(case, index)
            eedf_kind = eedf_spec.pop("kind")
            eedf_paths = ("eedf", "zones", index)
            fitted_eedf_fields = sorted(
                {str(path[3]) for path in fitted if path[:3] == eedf_paths and len(path) > 3}
            )
            record: dict[str, Any] = {
                "zone_index": index,
                "eedf": {
                    "kind": eedf_kind,
                    "role": "derived_from_fitted_parameters" if fitted_eedf_fields or fitted_energy_grid else "fixed_input",
                    "mean_energy_eV": zone.mean_electron_energy_eV,
                    "effective_temperature_eV": zone.effective_electron_temperature_eV,
                },
                "solved_populations_m3": zone.populations_m3,
            }
            if fitted_eedf_fields:
                record["eedf"]["fitted_fields"] = fitted_eedf_fields
            if eedf_kind == "te_maxwell":
                record["eedf"]["maxwellian_temperature_eV"] = eedf_spec["te_eV"]
            elif eedf_kind == "te_druyvesteyn":
                record["eedf"]["energy_scale_eV"] = eedf_spec["te_eV"]
            if "e" in zone.external_densities_m3:
                record["electron_density"] = {
                    "value_m3": zone.external_densities_m3["e"],
                    "role": (
                        "fitted_parameter"
                        if ("plasma_state", "ne_shells_m3", index) in fitted else "fixed_input"
                    ),
                }
            particle_densities = {}
            for name, density in zone.external_densities_m3.items():
                if name == "e":
                    continue
                origin = zone.density_origins[name]
                input_path = (*path_tokens(origin), name)
                if origin == "gas_mixture.fractions":
                    role = "derived_from_gas_conditions"
                elif input_path in fitted or (*input_path, index) in fitted:
                    role = "fitted_parameter"
                else:
                    role = "fixed_input"
                particle_densities[name] = {"value_m3": density, "role": role, "source": origin}
            if particle_densities:
                record["particle_densities"] = particle_densities
            summary.append(record)
    return {"gas_conditions": gas_conditions, "zones": summary, "eedf_file": f"{run.name}/{eedf_path.name}"}


def forward_diagnostics_payload(result: ForwardResult) -> Dict[str, Any]:
    """Link the emitted wavelengths to zone densities and CR source/loss records."""

    zones = []
    for zone_index, diagnostics in enumerate(result.zone_diagnostics):
        zones.append(
            {
                "zone_index": zone_index,
                "external_densities_m3": diagnostics.external_densities_m3,
                "solved_populations_m3": result.zone_populations[zone_index],
                "eedf": asdict(diagnostics.eedf),
                "cr": asdict(diagnostics.cr),
                "processes": diagnostics.processes,
                "state_balances": {
                    state_id: balance.as_dict()
                    for state_id, balance in diagnostics.state_balances.items()
                },
                "atomic_lines": result.atomic_line_details[zone_index],
                "bands": diagnostics.bands,
            }
        )
    return {
        "emission_basis": result.emission_basis,
        "emission_component_bases": result.emission_component_bases,
        "provenance": result.provenance,
        "zones": zones,
        "chord_zone_weights": {
            f"chord_{index}": row.tolist()
            for index, row in enumerate(result.geometry_matrix)
        },
    }


def write_forward_spectra(
    spectra: Dict[str, Dict[str, Dict[str, Any]]],
    directory: str | Path,
    *,
    diagnostics: ForwardResult | None = None,
    state: Sequence[ZoneState] = (),
    case: Dict[str, Any] | None = None,
) -> None:
    """Publish spectra and optional diagnostics for one forward execution."""

    def write_artifacts(run: Path) -> dict[str, Any]:
        records = []
        for instrument_id, chord_map in spectra.items():
            for chord_key, spectrum in chord_map.items():
                filename = f"{len(records):02d}_{quote(instrument_id, safe='')}_{quote(chord_key, safe='')}.csv"
                metadata = {name: spectrum[name] for name in ("output_basis", "output_unit", "calibration_reference")}
                write_spectrum_csv(run / filename, spectrum["wavelength_nm"], spectrum["intensity"], metadata=metadata)
                records.append({
                    "instrument_id": instrument_id,
                    "prediction_key": chord_key,
                    **metadata,
                    "file": f"{run.name}/{filename}",
                })
        summary: dict[str, Any] = {"spectra": records}
        if state and case is not None:
            summary["plasma_state"] = write_plasma_state(run, state, case)
        if diagnostics is not None:
            save_yaml(forward_diagnostics_payload(diagnostics), run / "diagnostics.yaml")
            summary["diagnostics"] = f"{run.name}/diagnostics.yaml"
        return summary

    publish_result(directory, "forward_result.yaml", write_artifacts, _forward_artifact_references)


def _forward_artifact_references(summary: Mapping[str, Any]) -> Iterator[str]:
    if isinstance(state := summary.get("plasma_state"), Mapping) and isinstance(state.get("eedf_file"), str):
        yield state["eedf_file"]
    if isinstance(diagnostics := summary.get("diagnostics"), str):
        yield diagnostics
    for entry in summary.get("spectra", []):
        if isinstance(entry, Mapping) and isinstance(entry.get("file"), str):
            yield entry["file"]
