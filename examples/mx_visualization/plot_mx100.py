# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""Visualize MT-LOD labels on three synthetic M–X(100) slab snapshots."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

from mt_lod import NAMES, SlabOrder
from mt_lod.synthetic import fcc_slab, occupation


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="mx100_layers.png", type=Path)
    args = parser.parse_args()
    slab = fcc_slab("100", layers=10, lateral_repeats=8)
    engine = SlabOrder(slab.q, slab.cell, slab.layer, a=slab.a)
    a_id, b_id = NAMES.index("L10_1_0"), NAMES.index("L10_1_1")
    random_pt = occupation(slab, "random", seed=42)
    ideal_pt = occupation(slab, variant=a_id)
    anti_pt = np.where(slab.q[:, 2] >= 8, 1 - ideal_pt, ideal_pt)
    cases = (("Random alloy", random_pt), ("Antiphase domains", anti_pt),
             ("Single variant", ideal_pt))
    cal = engine.null_thresholds(random_pt, np.random.default_rng(43), permutations=64)
    xyz = slab.q * slab.a / 2
    mid = slab.layer == 4
    colors = {"a": "#2365a6", "b": "#ce6f32", "none": "#bdc8d3", "other": "#337f73"}

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    fig, axes = plt.subplots(2, 3, figsize=(10.2, 6.4),
                             gridspec_kw={"height_ratios": [1.65, 1]},
                             sharex="row", sharey="row")
    fig.subplots_adjust(left=.087, right=.975, bottom=.14, top=.80, hspace=.47, wspace=.28)
    fig.text(.087, .952, r"M–X(100): from site labels to layer profiles",
             fontsize=19, weight="bold", color="#172a3b")
    fig.text(.087, .903, "Constructed snapshots at the same composition. Site maps show layer 5; columns are not time steps.",
             fontsize=10.5, color="#455769")

    for col, (title, pt) in enumerate(cases):
        assert pt.sum() == random_pt.sum()
        metrics, local = engine.classify(pt, cal)
        layers, _ = engine.layer_profiles(pt, local)
        labels = local["label"]
        layer_ids = np.array([item["layer"] for item in layers], dtype=int)
        l10 = np.array([item["L10_fraction"] for item in layers])
        layers_a = np.array([(labels[slab.layer == z] == a_id).mean() for z in layer_ids])
        layers_b = np.array([(labels[slab.layer == z] == b_id).mean() for z in layer_ids])
        assert np.allclose(l10, layers_a + layers_b)
        assert np.isclose((labels >= 0).mean(), metrics["ordered_fraction"])

        ax = axes[0, col]
        fill = np.full(len(labels), colors["other"], dtype="U7")
        fill[labels == a_id] = colors["a"]
        fill[labels == b_id] = colors["b"]
        fill[labels < 0] = colors["none"]
        ax.scatter(xyz[mid, 2], xyz[mid, 1], c=fill[mid], s=17, linewidths=0)
        count = metrics["domain_count"]
        domain_word = "domain" if count == 1 else "domains"
        ax.set_title(title + "\n" +
                     f"{metrics['L10_fraction']:.0%} assigned L1$_0$; {count} {domain_word}",
                     fontsize=11.0, pad=10)
        ax.set_aspect("equal", adjustable="box")
        ax.set(xlim=(-1, 30), ylim=(-1, 30), xlabel="[001] coordinate (Å)")
        ax.set_xticks([0, 10, 20, 30])
        ax.set_yticks([0, 10, 20, 30])
        ax.tick_params(labelbottom=True)
        if col == 0:
            ax.set_ylabel("[010] coordinate (Å)")

        ax = axes[1, col]
        ax.bar(layer_ids + 1, 100 * layers_a, width=.78, color=colors["a"])
        ax.bar(layer_ids + 1, 100 * layers_b, bottom=100 * layers_a, width=.78, color=colors["b"])
        ax.set(xlabel="Layer along [100]", xlim=(.65, 10.35), ylim=(-4, 104),
               xticks=[1, 3, 5, 7, 10], yticks=[0, 50, 100])
        ax.grid(axis="y", color="#e1e7ec", lw=.75)
        ax.set_axisbelow(True)
        if col == 0:
            ax.set_ylabel("Assigned sites (%)")
        print(f"{title:18}  L10={metrics['L10_fraction']:.6f}  domains={metrics['domain_count']}")

    for ax in axes.ravel():
        for spine in ax.spines.values():
            spine.set_color("#9aabb8")
    handles = [Patch(color=colors["a"], label=r"L1$_0$ variant A"),
               Patch(color=colors["b"], label=r"L1$_0$ variant B"),
               Patch(color=colors["none"], label="Unassigned in maps")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.52, .025), ncol=3, frameon=False)
    fig.savefig(args.output, dpi=180, facecolor="white")


if __name__ == "__main__":
    main()
