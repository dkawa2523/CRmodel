"""Run the paper's generated-data cases through the maintained OESCR commands."""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import scipy
import yaml

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTPUT = ROOT / ".local_outputs/paper_benchmarks_current"
MULTICHORD = {"nf3": "nf3_ar_ccp_clean_2023", "cl2": "cl2_ar_icp_fuller2001"}


def benchmark_commands(out: Path) -> dict[str, list[str]]:
    commands = {
        name: ["-m", "oescr", "run", f"examples/benchmarks/{directory}/project.yaml", "--out", str(out / name), "--audit"]
        for name, directory in MULTICHORD.items()
    }
    commands.update({
        "common_state": ["scripts/run_common_state_benchmarks.py", "--out", str(out / "common_state")],
        "ar_six_kernel": ["scripts/run_argon_six_kernel_candidate.py", "--out", str(out / "ar_six_kernel")],
        "analytic": ["-m", "oescr", "forward", "examples/benchmarks/physical_band_analytic/combined_case.yaml",
                     "--out", str(out / "analytic"), "--audit"],
    })
    for mode in ("ratio", "actinometry", "absolute"):
        directory = "examples/use_cases/two_band"
        initial = "case_absolute_init.yaml" if mode == "absolute" else "case_ratio_init.yaml"
        name = f"two_band_{mode}"
        commands[name] = ["-m", "oescr", "inverse", f"{directory}/{initial}", f"{directory}/inverse_{mode}.yaml",
                          "--out", str(out / name), "--audit"]
    return commands


def source_input_hash() -> str:
    roots = ("oescr", "scripts", "examples/benchmarks", "examples/data", "examples/use_cases/two_band")
    files = [ROOT / "pyproject.toml"]
    for name in roots:
        files.extend(path for path in (ROOT / name).rglob("*")
                     if path.is_file() and path.suffix in {".py", ".yaml", ".csv", ".json"} and "runs" not in path.parts)
    digest = hashlib.sha256()
    for path in sorted(files):
        digest.update(path.relative_to(ROOT).as_posix().encode("utf-8"))
        digest.update(b"\0")
        digest.update(hashlib.sha256(path.read_bytes()).digest())
    return digest.hexdigest()


def run(name: str, args: list[str], out: Path) -> dict[str, object]:
    print(f"Running {name}", flush=True)
    with (out / f"{name}.log").open("w", encoding="utf-8") as stream:
        result = subprocess.run([sys.executable, "-B", *args], cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT,
                                check=False)
    print(f"{name}: exit {result.returncode}", flush=True)
    return {"name": name, "args": args, "exit_status": result.returncode}


def expected_status(record: dict[str, object], out: Path) -> bool:
    if record["name"] != "common_state":
        return record["exit_status"] == 0
    summary = out / "common_state/summary.yaml"
    if record["exit_status"] not in {0, 1} or not summary.is_file():
        return False
    cases = yaml.safe_load(summary.read_text(encoding="utf-8"))["cases"]
    status = {case["case"]: case["status"] for case in cases}
    return status.get("ar_o2") == "pass" and (
        (status.get("ar_cl2") == "fail" and record["exit_status"] == 1)
        or (status.get("ar_cl2") == "pass" and record["exit_status"] == 0)
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT, help="New directory for standard results and logs.")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    started = datetime.now(timezone.utc).isoformat()
    source_hash = source_input_hash()
    with ThreadPoolExecutor(max_workers=2) as executor:
        tasks = [executor.submit(run, name, command, out) for name, command in benchmark_commands(out).items()]
        records = [task.result() for task in tasks]
    manifest = {
        "scope": "Analytic conservation and generated same-model recovery",
        "started_utc": started,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "source_input_sha256": source_hash,
        "source_input_unchanged_during_run": source_hash == source_input_hash(),
        "runs": records,
    }
    (out / "run_execution.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    if not manifest["source_input_unchanged_during_run"] or any(not expected_status(record, out) for record in records):
        raise SystemExit(f"A benchmark did not complete as expected. Inspect {out}.")
    print(f"Standard benchmark results: {out}")


if __name__ == "__main__":
    main()
