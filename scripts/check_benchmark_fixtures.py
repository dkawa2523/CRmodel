#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.data.provenance import file_sha256
from oescr.io.run_output import load_result_mapping, resolve_result_file

BENCHMARK_ROOT = Path(__file__).resolve().parents[1] / "examples" / "benchmarks"


def fixture_mismatches(manifest: Path) -> list[str]:
    """Check the bytes of the declared generated benchmark files."""
    files = load_result_mapping(manifest).get("files")
    if not isinstance(files, list) or not files:
        raise ValueError(f"Fixture manifest lists no files: {manifest}")
    mismatches = []
    for item in files:
        path = resolve_result_file(manifest.parent, item["file"])
        if not path.is_file():
            mismatches.append(f"Missing {path}")
        elif file_sha256(path) != item["sha256"]:
            mismatches.append(f"SHA-256 mismatch for {path}")
    return mismatches


def main() -> None:
    parser = argparse.ArgumentParser(description="Check the SHA-256 digests of generated benchmark files.")
    parser.add_argument("manifests", nargs="*", type=Path)
    args = parser.parse_args()
    manifests = args.manifests or sorted(BENCHMARK_ROOT.glob("*/fixture_hashes.yaml"))
    if not manifests:
        parser.error("no benchmark fixture manifests found")
    failed = False
    for manifest in manifests:
        mismatches = fixture_mismatches(manifest)
        if mismatches:
            print("\n".join(mismatches), file=sys.stderr)
            failed = True
        else:
            print(f"Fixture files verified for {manifest.parent.name}")
    raise SystemExit(int(failed))


if __name__ == "__main__":
    main()
