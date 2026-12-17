# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""Run a paired, synthetic M-rich bulk comparison without input files."""
import numpy as np
from mt_lod.analysis import compare_template_sets
from mt_lod.synthetic import fcc_bulk, occupation


def main():
    lattice = fcc_bulk((4, 4, 8))
    a = occupation(lattice, "l12")
    b = occupation(lattice, "l13")
    state = np.where(lattice.q[:, 2] < 8, a, b)
    results = compare_template_sets(q=lattice.q, cell=lattice.cell, layer=lattice.layer,
                                    a=lattice.a, pt=state, boundary="bulk",
                                    seed=19, global_permutations=32, layer_permutations=0)
    for mode, result in results.items():
        m = result["metrics"]
        print(mode, "strict core (before domain growth)")
        for key in ("strict_L12_fraction", "strict_L13_fraction", "strict_L12_L13_fraction",
                    "strict_ordered_fraction"):
            print("  ", key, f"{m[key]:.2%}" if key in m else "not tested")
    m = results["extended70"]["metrics"]
    assert m["strict_L12_sites"] + m["strict_L13_sites"] == m["strict_L12_L13_sites"]


if __name__ == "__main__":
    main()
