"""Publish a run only after all of its result files have been written."""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from pathlib import Path
from shutil import rmtree
from tempfile import mkdtemp
from typing import Any

import yaml

from .yaml_loader import save_yaml


def load_result_mapping(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as stream:
        data = yaml.safe_load(stream)
    if not isinstance(data, Mapping):
        raise ValueError(f"Result YAML must contain a top-level mapping: {path}")
    return dict(data)


def resolve_result_file(result_dir: Path, value: str) -> Path:
    """Resolve a manifest reference within its result directory."""
    relative = Path(value)
    if not relative.parts or relative.anchor or ".." in relative.parts:
        raise ValueError("Result file must be a relative path below the result directory.")
    root = result_dir.resolve()
    candidate = (root / relative).resolve()
    if candidate == root or not candidate.is_relative_to(root):
        raise ValueError("Result file resolves outside the result directory.")
    return candidate


def publish_result(
    directory: str | Path,
    manifest_name: str,
    write_artifacts: Callable[[Path], dict[str, Any]],
    artifact_references: Callable[[Mapping[str, Any]], Iterable[str]],
) -> None:
    """Write into a private run directory, then atomically replace the manifest."""
    root = Path(directory).resolve()
    root.mkdir(parents=True, exist_ok=True)
    manifest = root / manifest_name
    if manifest.is_symlink():
        raise ValueError(f"Result manifest is a symbolic link: {manifest}")
    previous = list(artifact_references(load_result_mapping(manifest))) if manifest.is_file() else []
    run = Path(mkdtemp(prefix="run-", dir=root))
    try:
        summary = write_artifacts(run)
        staged_manifest = run / manifest_name
        save_yaml(summary, staged_manifest)
        staged_manifest.replace(manifest)
    except BaseException:
        rmtree(run, ignore_errors=True)
        raise

    # Only prior manifest references in run directories are eligible for cleanup.
    for reference in previous:
        relative = Path(reference)
        if len(relative.parts) < 2 or not relative.parts[0].startswith("run-") or relative.parts[0] == run.name:
            continue
        try:
            path = resolve_result_file(root, reference)
            if path != root / relative:
                continue
            path.unlink(missing_ok=True)
            for parent in path.parents:
                if parent == root:
                    break
                parent.rmdir()
        except (OSError, ValueError):
            continue
