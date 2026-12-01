#!/usr/bin/env python
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.analysis.benchmark_results import analyze_one, resolve_benchmark_dir


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Score a generated benchmark's saved fitted spectra against its reference cases."
    )
    parser.add_argument(
        "benchmark",
        help="Benchmark directory name under examples/benchmarks or an explicit path",
    )
    parser.add_argument(
        "--result-dir",
        required=True,
        type=Path,
        help="Directory containing the standard result.yaml to analyze",
    )
    parser.add_argument(
        "--out-name",
        default="analysis",
        help="Subdirectory to write analysis outputs into",
    )
    parser.add_argument("--replay", action="store_true", help="Recompute the optimized prediction with the current model.")
    args = parser.parse_args()

    output_directory = analyze_one(
        resolve_benchmark_dir(args.benchmark),
        args.result_dir,
        args.out_name,
        replay=args.replay,
    )
    print(f"Analysis written to: {output_directory}")


if __name__ == "__main__":
    main()
