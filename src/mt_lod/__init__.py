# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""MT-LOD: local order of a reference metal against all other species on a fixed FCC slab lattice."""
from .core import (
    ALGORITHM_VERSION, Calibration, NAMES, SlabOrder, SlabOrderV2,
    canonical_geometry, canonical_pt, connected_domains,
)

__version__ = "0.2.0.dev0"
__all__ = [
    "ALGORITHM_VERSION", "Calibration", "NAMES", "SlabOrder", "SlabOrderV2",
    "canonical_geometry", "canonical_pt", "connected_domains", "__version__",
]
