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
        "benchmarks",
        nargs="+",
        help="Benchmark directory names under examples/benchmarks or absolute paths",
    )
    parser.add_argument(
        "--result-dir-name",
        default="default",
        help="Directory under runs/, or absolute directory containing result.yaml",
    )
    parser.add_argument(
        "--out-name",
        default="analysis",
        help="Subdirectory to write analysis outputs into",
    )
    parser.add_argument("--replay", action="store_true", help="Recompute the optimized prediction with the current model.")
    args = parser.parse_args()

    for benchmark in args.benchmarks:
        output_directory = analyze_one(
            resolve_benchmark_dir(benchmark),
            args.result_dir_name,
            args.out_name,
            replay=args.replay,
        )
        print(f"Analysis written to: {output_directory}")


if __name__ == "__main__":
    main()
