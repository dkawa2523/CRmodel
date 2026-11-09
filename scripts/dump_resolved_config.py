#!/usr/bin/env python
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import argparse

from oescr.io.normalize import normalize_case_config, normalize_inverse_config
from oescr.io.schema import validate_document
from oescr.io.yaml_loader import load_yaml, rebase_config_paths, save_yaml


def main() -> None:
    ap = argparse.ArgumentParser(description="Dump normalized YAML after include expansion.")
    ap.add_argument("case_yaml")
    ap.add_argument("inverse_yaml", nargs='?')
    ap.add_argument("--out", default="resolved_config")
    args = ap.parse_args()

    out_dir = Path(args.out)
    case_cfg = normalize_case_config(load_yaml(args.case_yaml))
    exports = {"case_resolved.yaml": rebase_config_paths(case_cfg, out_dir)}
    if args.inverse_yaml:
        inverse = load_yaml(args.inverse_yaml)
        validate_document(inverse, "inverse")
        inverse = normalize_inverse_config(case_cfg, inverse)
        exports["inverse_resolved.yaml"] = rebase_config_paths(inverse, out_dir)

    out_dir.mkdir(parents=True, exist_ok=True)
    for name, config in exports.items():
        save_yaml(config, out_dir / name)
    print(f"Resolved configuration written to: {out_dir}")


if __name__ == '__main__':
    main()
