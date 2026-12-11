# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""Command-line examples and single-snapshot NPZ analysis."""
import argparse
import json
from pathlib import Path
from . import __version__
from .analysis import analyze_snapshot, json_ready, load_snapshot, write_result
from .synthetic import fcc_slab, occupation


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="mt-lod " + __version__)
    commands = parser.add_subparsers(dest="command", required=True)
    demo = commands.add_parser("demo", help="generate and analyze a synthetic FCC slab")
    demo.add_argument("--facet", choices=["100", "110", "111"], default="100")
    demo.add_argument("--pattern", choices=["l10", "l12", "l11", "random", "skin", "antiphase", "mixed", "pure"], default="l10")
    demo.add_argument("--layers", type=int, default=8)
    demo.add_argument("--pt-fraction", type=float, default=0.5)
    run = commands.add_parser("analyze", help="analyze one NPZ with q, cell, layer, pt")
    run.add_argument("input", type=Path)
    for child in (demo, run):
        child.add_argument("--output", type=Path, required=True)
        child.add_argument("--seed", type=int, default=42)
        child.add_argument("--global-permutations", type=int, default=64)
        child.add_argument("--layer-permutations", type=int, default=16,
                           help="0 to skip layer diagnostics; otherwise >=2 (default: 16)")
    args = parser.parse_args(argv)
    try:
        if args.output.exists() and (not args.output.is_dir() or any(args.output.iterdir())):
            raise FileExistsError("output must be a new or empty directory")
        if args.command == "demo":
            slab = fcc_slab(args.facet, layers=args.layers)
            pt = occupation(slab, args.pattern, seed=args.seed, pt_fraction=args.pt_fraction)
            snapshot = dict(q=slab.q, cell=slab.cell, layer=slab.layer, pt=pt, a=slab.a)
        else:
            snapshot = load_snapshot(args.input)
        result = analyze_snapshot(**snapshot, seed=args.seed,
                                  global_permutations=args.global_permutations,
                                  layer_permutations=args.layer_permutations)
        write_result(result, args.output, snapshot=snapshot)
    except (OSError, ValueError, TypeError) as exc:
        parser.error(str(exc))
    view = {k: result["metrics"][k] for k in
            ("L10_fraction", "L12_fraction", "L11_fraction", "ordered_fraction", "domain_count")}
    print(json.dumps(json_ready(view), indent=2, allow_nan=False))
    print("Results:", args.output)
    return 0
