# Visualizing local order in M–X

[中文](README.zh-CN.md) · [Back to MT-LOD](../../README.md)

## Run the M–X(100) example

Three constructed configurations share one composition and one lattice: a random occupancy, two L1_0 antiphase domains, and a single ordered L1_0 variant. The top row shows the site assignments in one layer. The stacked bars show the fraction assigned to each variant in every layer. Blue and orange denote opposite sublattice registries of the same ordering orientation, not different elements.

![Synthetic M–X(100) site assignments and layer profiles](mx100_layers.png)

With MT-LOD installed, run from the source directory (Matplotlib is only needed for the example):

    python -m pip install matplotlib
    python examples/mx_visualization/plot_mx100.py --output mx100_layers.png

The three synthetic configurations give **0, 2, and 1** connected domains, respectively. They are separate inputs, not successive frames.

## Gallery: bulk ordering

**L1_0 variant competition.** Three bulk KMC sequences illustrate how several initially ordered regions grow and compete. The three faces are sections through the same periodic box. The displayed columns are selected stages, not equal time intervals.

![M–X L1_0 variant competition](mx_bulk_l10_domains.png)

**L1_2 antiphase-domain shrinkage.** The same corner is cut away at each stage to expose the interior. The B domain shrinks, and the A variant grows into the original region.

![M–X L1_2 antiphase-domain cutaway](mx_bulk_l12_antiphase.png)

The gallery consists of de-identified figures from a separate bulk KMC postprocessing workflow. The metals are represented by generic symbols; the alloy identities and simulation conditions are omitted. The figures are visual examples, not direct outputs of this package's single-snapshot analysis. No source trajectories, occupation arrays or fitted models are included.
