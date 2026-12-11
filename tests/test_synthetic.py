# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
import unittest
import numpy as np
from mt_lod import SlabOrder
from mt_lod.synthetic import fcc_slab, occupation


class SyntheticTests(unittest.TestCase):
    def test_surface_coordination(self):
        for facet, cn in (("100", 8), ("110", 7), ("111", 9)):
            s = fcc_slab(facet)
            e = SlabOrder(s.q, s.cell, s.layer)
            self.assertEqual(min(map(len, e.neighbors)), cn)
            self.assertEqual(max(map(len, e.neighbors)), 12)
            self.assertEqual(len(np.unique(e.layer)), 8)

    def test_random_composition_and_reproducibility(self):
        s = fcc_slab("110")
        for fraction in (0., .25, .5, .75, 1.):
            a = occupation(s, "random", seed=77, pt_fraction=fraction)
            b = occupation(s, "random", seed=77, pt_fraction=fraction)
            np.testing.assert_array_equal(a, b)
            self.assertAlmostEqual(a.mean(), fraction)

    def test_geometry_and_pattern_validation(self):
        for kwargs in (dict(facet="999"), dict(layers=2), dict(lateral_repeats=3), dict(a=-1)):
            with self.assertRaises(ValueError):
                fcc_slab(**kwargs)
        s = fcc_slab()
        for kwargs in (dict(pattern="unknown"), dict(variant=22), dict(pt_fraction=1.1)):
            with self.assertRaises(ValueError):
                occupation(s, **kwargs)


if __name__ == "__main__":
    unittest.main()
