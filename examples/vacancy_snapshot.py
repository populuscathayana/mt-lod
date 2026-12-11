# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""Treat a vacancy as an absent site, not as a site occupied by any other species."""
import numpy as np
from mt_lod import SlabOrder
from mt_lod.synthetic import fcc_slab, occupation

slab = fcc_slab("100")
pt_full = occupation(slab, "l10")
keep = np.arange(len(pt_full)) != len(pt_full) // 2
engine = SlabOrder(slab.q[keep], slab.cell, slab.layer[keep], a=slab.a)
pt = pt_full[keep]
thresholds = engine.null_thresholds(pt, np.random.default_rng(42), 64)
metrics, _ = engine.classify(pt, thresholds)
print("Present sites:", engine.n)
print("Full-classification ordered fraction:", metrics["ordered_fraction"])
print("The denominator is the present-site count, not the original lattice count.")
