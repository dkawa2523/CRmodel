"""Serialization of forward spectra, diagnostics, and provenance."""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict
from urllib.parse import quote

from ..io.run_output import publish_result
from ..io.spectrum_csv import write_spectrum_csv
from ..io.yaml_loader import save_yaml
from .model import ForwardResult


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
        if diagnostics is not None:
            save_yaml(forward_diagnostics_payload(diagnostics), run / "diagnostics.yaml")
            summary["diagnostics"] = f"{run.name}/diagnostics.yaml"
        return summary

    publish_result(directory, "forward_result.yaml", write_artifacts, _forward_artifact_references)


def _forward_artifact_references(summary: Mapping[str, Any]) -> Iterator[str]:
    if isinstance(diagnostics := summary.get("diagnostics"), str):
        yield diagnostics
    for entry in summary.get("spectra", []):
        if isinstance(entry, Mapping) and isinstance(entry.get("file"), str):
            yield entry["file"]
