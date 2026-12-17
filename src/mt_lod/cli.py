# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""Command-line examples and single-snapshot NPZ analysis."""
import argparse
import json
from pathlib import Path
from . import __version__
from .analysis import analyze_snapshot, compare_template_sets, json_ready, load_snapshot, write_result
from .synthetic import fcc_bulk, fcc_slab, occupation


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="mt-lod " + __version__)
    commands = parser.add_subparsers(dest="command", required=True)
    demo = commands.add_parser("demo", help="generate and analyze a synthetic FCC slab or bulk")
    demo.add_argument("--facet", choices=["100", "110", "111"], default="100")
    demo.add_argument("--pattern", choices=["l10", "l12", "l11", "l13", "random", "skin", "antiphase", "mixed", "pure"], default="l10")
    demo.add_argument("--layers", type=int, default=8)
    demo.add_argument("--pt-fraction", type=float, default=0.5)
    run = commands.add_parser("analyze", help="analyze one NPZ with q, cell, layer, pt")
    run.add_argument("input", type=Path)
    for child in (demo, run):
        child.add_argument("--template-set", choices=["legacy22", "extended70", "compare"],
                           help="default legacy22; demo --pattern l13 defaults to extended70")
        child.add_argument("--boundary", choices=["slab", "bulk"],
                           help="slab wraps the first two cell vectors; bulk wraps all three")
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
            slab = fcc_bulk() if args.boundary == "bulk" else fcc_slab(args.facet, layers=args.layers)
            pt = occupation(slab, args.pattern, seed=args.seed, pt_fraction=args.pt_fraction)
            snapshot = dict(q=slab.q, cell=slab.cell, layer=slab.layer, pt=pt, a=slab.a)
        else:
            snapshot = load_snapshot(args.input)
        saved_mode = snapshot.pop("template_set", None)
        mode = args.template_set or saved_mode or ("extended70" if getattr(args, "pattern", None) == "l13" else "legacy22")
        boundary = args.boundary or snapshot.pop("boundary", "slab")
        inputs = dict(snapshot, seed=args.seed, boundary=boundary,
                      global_permutations=args.global_permutations,
                      layer_permutations=args.layer_permutations)
        results = (compare_template_sets(**inputs) if mode == "compare" else
                   {mode: analyze_snapshot(**inputs, template_set=mode)})
        for name, result in results.items():
            destination = args.output / name if mode == "compare" else args.output
            write_result(result, destination, snapshot=snapshot)
            view = {k: v for k, v in result["metrics"].items()
                    if k in ("domain_count", "ordered_fraction", "strict_ordered_fraction")
                    or (k.endswith("_fraction") and k.startswith(("L1", "strict_L1")))}
            if mode == "compare":
                print(name)
            print(json.dumps(json_ready(view), indent=2, allow_nan=False))
    except (OSError, ValueError, TypeError) as exc:
        parser.error(str(exc))
    print("Results:", args.output)
    return 0
