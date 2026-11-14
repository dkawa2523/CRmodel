"""Small, stable serialization boundary for inverse results.

The numerical solver returns Python objects.  Command-line entry points should
not each decide which fields constitute the public result, so this module owns
the one YAML summary used by both direct and project-based runs.
"""

from __future__ import annotations

import csv
import hashlib
import io
import re
from collections.abc import Iterator, Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, Sequence

import numpy as np

from ..data.provenance import file_sha256
from ..forward.reporting import write_plasma_state
from ..io.normalize import RATIO_INFERENCE_MODES
from ..io.run_output import load_result_mapping, publish_result, resolve_result_file
from ..io.yaml_loader import rebase_config_paths, save_yaml
from .spectral_fit import SpectralFit

if TYPE_CHECKING:
    from .optimize import FitResult


_SAFE_STEM = re.compile(r"[^A-Za-z0-9_.-]+")

_AUDIT_ARTIFACTS = (
    ("uncertainty", "uncertainty.yaml"),
    ("identifiability", "identifiability.yaml"),
    ("forward_diagnostics", "forward_diagnostics.yaml"),
    ("parameter_profiles", "parameter_profiles.yaml"),
)

_AUDIT_FIELDS = tuple(field for field, _ in _AUDIT_ARTIFACTS)


def load_fit_result(
    path: str | Path,
    *,
    include_audit: bool = False,
) -> dict[str, Any]:
    """Load a persisted inverse result.

    The default read returns the compact ``result.yaml`` document.  Set
    ``include_audit=True`` when a caller needs optional scientific-audit
    payloads. Each manifest-backed artifact is then restored under its field name.

    Audit references must stay below the directory containing the result.
    Report files are deliberately read as plain YAML rather than as OESCR
    configuration, so configuration-only features such as ``include`` cannot
    redirect an artifact read.
    """

    result_path = Path(path).resolve()
    result = load_result_mapping(result_path)
    if "success" in result and "measurement_defined" not in result:
        assessment = result.get("assessment") or {}
        result["measurement_defined"] = assessment.get("measurement_objective") != "undefined"
    if not include_audit:
        return result

    manifest = result.get("audit")
    if manifest is None:
        return result
    if not isinstance(manifest, Mapping):
        raise ValueError("result.yaml 'audit' must be a mapping.")

    result_dir = result_path.parent.resolve()
    for field in _AUDIT_FIELDS:
        _restore_audit_field(result, manifest, result_dir, field)
    return result


def _read_saved_spectrum(path: Path, entry: Dict[str, Any], content: bytes) -> SpectralFit:
    reader = csv.DictReader(io.StringIO(content.decode("utf-8"), newline=""))
    required = {
        "wavelength_nm", "measured", "predicted", "sigma", "used_for_fit", "pixel_status",
        "pixel_width_nm", "valid_pixels", "detector_indices",
    }
    if not required.issubset(reader.fieldnames or ()):
        raise ValueError(f"Saved spectrum lacks detector support in {path}. Regenerate the fit.")
    rows = list(reader)
    if not rows:
        raise ValueError(f"Saved spectrum has no detector rows: {path}.")

    def column(name: str) -> np.ndarray:
        return np.asarray([float(row[name]) if row[name] else np.nan for row in rows])

    def mask(name: str) -> np.ndarray:
        values = [row.get(name, "0") for row in rows]
        if any(value not in {"0", "1"} for value in values):
            raise ValueError(f"Invalid detector mask '{name}' in {path}.")
        return np.asarray([value == "1" for value in values])

    return SpectralFit(
        instrument_id=str(entry["instrument_id"]),
        observation_id=str(entry["observation_id"]),
        prediction_key=str(entry["prediction_key"]),
        output_basis=str(entry["output_basis"]),
        output_unit=str(entry["output_unit"]),
        wavelength_nm=column("wavelength_nm"),
        measured=column("measured"),
        predicted=column("predicted"),
        sigma=column("sigma") if any(row["sigma"] for row in rows) else None,
        used_for_fit=mask("used_for_fit"),
        pixel_status=np.asarray([row["pixel_status"] for row in rows]),
        pixel_width_nm=column("pixel_width_nm"),
        windows=entry.get("windows", []),
        detector_indices=np.asarray([int(row["detector_indices"]) for row in rows]),
        valid_pixels=mask("valid_pixels"),
        used_for_score=mask("used_for_score"),
        ratio_pairs_used=entry.get("ratio_pairs_used"),
    )


def load_fit_spectra(result_dir: str | Path, result: Mapping[str, Any]) -> list[SpectralFit]:
    """Read the published detector records for an already loaded inverse result."""
    result_dir = Path(result_dir).resolve()
    entries = result.get("spectral_fits")
    if not entries:
        raise ValueError("result.yaml has no saved spectra. Regenerate the fit.")
    records: list[SpectralFit] = []
    seen: set[str] = set()
    for entry in entries:
        path = resolve_result_file(result_dir, entry["file"])
        content = path.read_bytes()
        if entry.get("sha256") is None:
            raise ValueError(f"Saved spectrum lacks a content hash in {path}. Regenerate the fit.")
        if hashlib.sha256(content).hexdigest() != entry["sha256"]:
            raise ValueError(f"Saved spectrum differs from the published fit: {path}.")
        record = _read_saved_spectrum(path, entry, content)
        if record.observation_id in seen:
            raise ValueError(f"Duplicate saved observation '{record.observation_id}'.")
        records.append(record)
        seen.add(record.observation_id)
    return records


def _restore_audit_field(
    result: dict[str, Any],
    manifest: Mapping[str, Any],
    result_dir: Path,
    field: str,
) -> None:
    entry = manifest.get(field)
    if entry is None:
        return
    if not isinstance(entry, Mapping) or not isinstance(entry.get("file"), str):
        raise ValueError(f"result.yaml audit.{field} must contain a string 'file'.")

    artifact_path = resolve_result_file(result_dir, entry["file"])
    result[field] = load_result_mapping(artifact_path)


def _gain_offset_records(raw: Mapping[tuple[str, str], Mapping[str, float]]) -> list[dict[str, Any]]:
    return [
        {"instrument_id": instrument_id, "observation_id": observation_id, **correction}
        for (instrument_id, observation_id), correction in sorted(raw.items())
    ]


def _public_assessment(
    assessment: Any,
) -> tuple[list[str], dict[str, Any] | Any | None, str | None]:
    """Separate prominent warnings from compact interpretation metadata."""

    if not isinstance(assessment, Mapping):
        return [], assessment, None

    warnings = [str(value) for value in assessment.get("warnings", [])]
    compact: dict[str, Any] = {}
    for key, value in assessment.items():
        if key == "warnings" or value is None:
            continue
        if isinstance(value, (list, dict)) and not value:
            continue
        compact[key] = value
    mode = str(assessment["mode"]) if assessment.get("mode") is not None else None
    return warnings, compact or None, mode


def fit_result_summary(
    fit: "FitResult",
) -> dict[str, Any]:
    """Return the compact, user-facing summary of one inverse fit.

    Optional scientific audits stay out of
    this mapping. :func:`write_fit_result` stores those payloads separately
    and adds only their file manifest to the persisted summary.
    """

    warnings, assessment, mode = _public_assessment(fit.assessment)
    summary: dict[str, Any] = {
        "success": bool(fit.success),
        "measurement_defined": fit.measurement_defined,
        "message": str(fit.message),
        "cost": float(fit.cost),
        "parameters": {name: float(value) for name, value in fit.parameters.items()},
    }
    if warnings:
        summary["warnings"] = warnings

    if mode != "calibrated_absolute" and mode not in RATIO_INFERENCE_MODES:
        if gain_offset := _gain_offset_records(fit.aux.get("gain_offset", {})):
            summary["gain_offset"] = gain_offset

    if assessment is not None:
        summary["assessment"] = assessment
    if fit.calibration_uncertainty:
        summary["supplied_calibration_relative_standard_uncertainty"] = fit.calibration_uncertainty
    return summary


def write_fit_result(
    fit: "FitResult",
    out_dir: str | Path,
) -> None:
    """Publish the result and paths to the artifacts belonging to the run."""

    def write_artifacts(run: Path) -> dict[str, Any]:
        summary = fit_result_summary(fit)
        if fit.zones:
            summary["plasma_state"] = write_plasma_state(run, fit.zones, fit.case_opt, fit.fitted_paths)
        if fit.electron_density_comparisons:
            summary["electron_density_observations"] = fit.electron_density_comparisons
        if fit.spectral_fits:
            summary["spectral_fits"] = _write_spectral_fits(fit.spectral_fits, run)
        audit_manifest = _write_audit_artifacts(fit, run)
        if audit_manifest:
            summary["audit"] = audit_manifest
        save_yaml(rebase_config_paths(fit.case_opt, run), run / "case_opt.yaml")
        summary["case_opt"] = f"{run.name}/case_opt.yaml"
        return summary

    publish_result(out_dir, "result.yaml", write_artifacts, _fit_artifact_references)


def _fit_artifact_references(summary: Mapping[str, Any]) -> Iterator[str]:
    if isinstance(state := summary.get("plasma_state"), Mapping) and isinstance(state.get("eedf_file"), str):
        yield state["eedf_file"]
    if isinstance(case_opt := summary.get("case_opt"), str):
        yield case_opt
    for entry in [*(summary.get("spectral_fits") or []), *(summary.get("audit") or {}).values()]:
        if isinstance(entry, Mapping) and isinstance(entry.get("file"), str):
            yield entry["file"]


def _write_audit_artifacts(fit: "FitResult", run: Path) -> dict[str, dict[str, str]]:
    """Write optional diagnostics outside the normal result document."""

    manifest: dict[str, dict[str, str]] = {}
    out_dir = run / "audit"
    for field, filename in _AUDIT_ARTIFACTS:
        payload = getattr(fit, field, None)
        if payload is None:
            continue

        out_dir.mkdir(parents=True, exist_ok=True)
        save_yaml(payload, out_dir / filename)
        manifest[field] = {"file": f"{run.name}/audit/{filename}"}
    return manifest


def _write_spectral_fits(
    records: Sequence["SpectralFit"],
    run: Path,
) -> list[dict[str, Any]]:
    out_dir = run / "spectra"
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, Any]] = []
    for index, record in enumerate(records):
        safe_id = _SAFE_STEM.sub("_", record.observation_id).strip("._") or "observation"
        filename = f"{index:02d}_{safe_id}.csv"
        path = out_dir / filename
        score_pixels = record.used_for_score
        if score_pixels is not None and not score_pixels.any() and not any(
            window.get("analysis_role") == "score" for window in record.windows
        ):
            score_pixels = None
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(
                [
                    "wavelength_nm",
                    "measured",
                    "predicted",
                    "residual",
                    "sigma",
                    "used_for_fit",
                    "pixel_status",
                    "pixel_width_nm",
                    "detector_indices",
                    "valid_pixels",
                    *(["used_for_score"] if score_pixels is not None else []),
                ]
            )
            sigma = record.sigma
            residual = record.residual
            for row_index, wavelength_nm in enumerate(record.wavelength_nm):
                writer.writerow(
                    [
                        float(wavelength_nm),
                        float(record.measured[row_index]),
                        float(record.predicted[row_index]),
                        float(residual[row_index]),
                        "" if sigma is None else float(sigma[row_index]),
                        int(record.used_for_fit[row_index]),
                        "" if record.pixel_status is None else str(record.pixel_status[row_index]),
                        "" if record.pixel_width_nm is None else float(record.pixel_width_nm[row_index]),
                        "" if record.detector_indices is None else int(record.detector_indices[row_index]),
                        "" if record.valid_pixels is None else int(record.valid_pixels[row_index]),
                        *([int(score_pixels[row_index])] if score_pixels is not None else []),
                    ]
                )
        manifest.append(
            {
                "observation_id": record.observation_id,
                "instrument_id": record.instrument_id,
                "prediction_key": record.prediction_key,
                "output_basis": record.output_basis,
                "output_unit": record.output_unit,
                "selected_pixel_comparison": record.selected_pixel_comparison(),
                "file": f"{run.name}/spectra/{filename}",
                "sha256": file_sha256(path),
            }
        )
        if record.windows:
            manifest[-1]["windows"] = record.windows
        if record.ratio_pairs_used is not None:
            manifest[-1]["ratio_pairs_used"] = record.ratio_pairs_used
    return manifest
