# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""MT-LOD: local M/X order on fixed FCC slabs and periodic bulk lattices."""
from ._legacy import L13_VARIANTS, NAMES_70
from .core import (
    ALGORITHM_VERSION, EXTENDED_ALGORITHM_VERSION, Calibration, NAMES, SlabOrder, SlabOrderV2,
    canonical_geometry, canonical_pt, connected_domains,
)

__version__ = "0.3.0.dev0"
__all__ = [
    "ALGORITHM_VERSION", "Calibration", "NAMES", "SlabOrder", "SlabOrderV2",
    "canonical_geometry", "canonical_pt", "connected_domains", "__version__",
    "EXTENDED_ALGORITHM_VERSION", "NAMES_70", "L13_VARIANTS",
]
