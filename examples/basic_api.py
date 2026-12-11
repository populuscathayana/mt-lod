# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""Run after installing mt-lod. All geometry and occupation data are synthetic."""
import numpy as np
from mt_lod import SlabOrder
from mt_lod.synthetic import fcc_slab, occupation

slab = fcc_slab("111")
pt = occupation(slab, "l11")
engine = SlabOrder(slab.q, slab.cell, slab.layer, a=slab.a)
calibration = engine.null_thresholds(pt, np.random.default_rng(42), permutations=64)
metrics, local = engine.classify(pt, calibration)
print("L11 fraction:", metrics["L11_fraction"])
print("Connected domains:", metrics["domain_count"])
print("Labels:", len(local["label"]))
assert metrics["L11_fraction"] == 1.0

# The optional diagnostic does not replace or veto the main labels.
diagnostics, references = engine.layer_reference(
    pt, calibration, np.random.default_rng(43), permutations=16)
print("Layer-reference L11 mean:", diagnostics["layer_ref_L11_fraction_mean"])
