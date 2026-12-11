# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
import unittest
import numpy as np
from mt_lod import Calibration, NAMES, SlabOrder, SlabOrderV2, connected_domains
from mt_lod._legacy import SlabOrder as Legacy
from mt_lod.synthetic import fcc_slab, occupation


class CoreTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.slabs = {f: fcc_slab(f) for f in ("100", "110", "111")}
        cls.engines = {f: SlabOrder(s.q, s.cell, s.layer, s.a) for f, s in cls.slabs.items()}
        cls.thresholds = {}
        for f, e in cls.engines.items():
            for fraction in (.25, .5, .75):
                count = int(e.n * fraction)
                reference = np.r_[np.ones(count), np.zeros(e.n-count)]
                cls.thresholds[f, count] = e.null_thresholds(reference, np.random.default_rng(42), 64)

    def assert_same_classification(self, old, new):
        a, x = old
        b, y = new
        for key in ("label", "eta", "gain", "gap"):
            np.testing.assert_array_equal(x[key], y[key])
        for key in a:
            if key not in ("domain_count", "largest_domain_fraction", "mean_domain_sites"):
                np.testing.assert_equal(a[key], b[key])
        self.assertLessEqual(b["domain_count"], a["domain_count"])
        self.assertGreaterEqual(b["largest_domain_fraction"], a["largest_domain_fraction"])

    def test_all_22_variants_on_three_facets(self):
        for facet, e in self.engines.items():
            old = Legacy(e.q, e.cell, e.layer, e.a)
            for v, name in enumerate(NAMES):
                with self.subTest(facet=facet, variant=name):
                    pt = e.template[v]
                    th = self.thresholds[facet, int(pt.sum())]
                    result = e.classify(pt, th)
                    self.assert_same_classification(old.classify(pt, th), result)
                    self.assertTrue(np.all(result[1]["label"] == v))
                    self.assertEqual(result[0]["domain_count"], 1)

    def test_periodic_coordinate_invariance(self):
        for facet, e in self.engines.items():
            shift = np.rint(2 * e.cell[:2] / e.a).astype(int)
            rng = np.random.default_rng(87)
            for moved in (e.q + shift[0], e.q + rng.integers(-3, 4, (e.n, 2)) @ shift):
                candidate = SlabOrder(moved, e.cell, e.layer, e.a)
                np.testing.assert_array_equal(candidate.q, e.q)
                self.assertEqual(candidate.neighbors, e.neighbors)
                pt = e.template[0]
                th = self.thresholds[facet, int(pt.sum())]
                self.assert_same_classification(e.classify(pt, th), candidate.classify(pt, th))

    def test_coordinates_reject_fractional_and_duplicate_sites(self):
        e = self.engines["100"]
        with self.assertRaises(ValueError):
            SlabOrder(e.q + .2, e.cell, e.layer)
        q = e.q.copy()
        q[1] = q[0] + np.rint(e.cell[0] * 2 / e.a).astype(int)
        with self.assertRaises(ValueError):
            SlabOrder(q, e.cell, e.layer)
        with self.assertRaises(ValueError):
            SlabOrder(e.q, np.zeros((3, 3)), e.layer)

    def test_calibration_bound_to_geometry_and_composition(self):
        e = self.engines["100"]
        with self.assertRaises(ValueError):
            e.classify(np.ones(e.n), self.thresholds["100", e.n // 2])
        with self.assertRaises(ValueError):
            e.classify(e.template[0], self.thresholds["110", self.engines["110"].n // 2])
        with self.assertRaises(TypeError):
            e.classify(e.template[0], self.thresholds["100", e.n // 2].values)

    def test_layer_calibration_bound_to_layer_composition(self):
        e = self.engines["100"]
        pt = e.template[0]
        th = e.null_thresholds(pt, np.random.default_rng(42), 8, layer_preserving=True)
        changed = pt.copy()
        ones, zeros = np.flatnonzero(pt == 1), np.flatnonzero(pt == 0)
        changed[ones[0]], changed[zeros[0]] = 0, 1
        with self.assertRaises(ValueError):
            e.classify(changed, th)

    def test_random_antisites_and_mixed_preserve_labels(self):
        for f, e in self.engines.items():
            old = Legacy(e.q, e.cell, e.layer)
            rng = np.random.default_rng(102)
            states = [rng.permutation(e.template[0]) for _ in range(4)]
            states.extend(occupation(self.slabs[f], p) for p in ("mixed", "antiphase"))
            defect = e.template[0].copy()
            defect[rng.choice(np.flatnonzero(defect == 1), 8, replace=False)] = 0
            defect[rng.choice(np.flatnonzero(e.template[0] == 0), 8, replace=False)] = 1
            states.append(defect)
            for pt in states:
                th = e.null_thresholds(pt, np.random.default_rng(42), 32)
                result = e.classify(pt, th)
                self.assert_same_classification(old.classify(pt, th), result)
                self.assertAlmostEqual(result[0]["disordered_fraction"], 1-result[0]["strong_signal_fraction"])

    def test_connected_components_do_not_merge_antiphases(self):
        graph = [[1], [0, 2], [1, 3], [2]]
        np.testing.assert_array_equal(connected_domains([0, 0, 1, 1], graph), [0, 0, 1, 1])
        np.testing.assert_array_equal(connected_domains([0, -1, 0, 0], graph), [0, -1, 1, 1])

    def test_domain_relabeling_keeps_legacy_growth_holes(self):
        for bridge in (1, 2):
            n = bridge + 6
            e = object.__new__(SlabOrderV2)
            e.n = n
            e.geometry_key = ("unit_graph", n)
            e.neighbors = [[j for j in (i-1, i+1) if 0 <= j < n] for i in range(n)]
            core = np.r_[np.ones(3, bool), np.zeros(bridge, bool), np.ones(3, bool)]
            def scores(pt, scale):
                gain = np.zeros((22, n))
                gain[0] = np.where(core, 2., 1.2 if scale == 1 else .6)
                return gain, np.full((22, n), .5)
            e.scores = scores
            th = Calibration(tuple((np.full(n, 1.5), np.full(n, .5)) for _ in range(2)), e.geometry_key, 0, 8)
            result = e.classify(np.zeros(n), th)
            self.assert_same_classification(Legacy.classify(e, np.zeros(n), th), result)
            self.assertEqual(result[0]["legacy_seed_domain_count"], 2)
            self.assertEqual(result[0]["domain_count"], 2 if bridge == 1 else 1)
            if bridge == 1:
                self.assertEqual(result[1]["label"][3], -1)

    def test_layer_reference_does_not_veto_normal_order(self):
        for facet, family in (("100", "L10"), ("111", "L11")):
            s = fcc_slab(facet, layers=4)
            e = SlabOrder(s.q, s.cell, s.layer)
            v = next(i for i, name in enumerate(NAMES) if name.startswith(family)
                     and all(np.unique(e.template[i, sites]).size == 1 for sites in e.layer_sites))
            for pt in (e.template[v], occupation(s, "skin")):
                th = e.null_thresholds(pt, np.random.default_rng(42), 64)
                before = e.classify(pt, th)
                diagnostics, records = e.layer_reference(pt, th, np.random.default_rng(43), 16)
                self.assert_same_classification(before, e.classify(pt, th))
                self.assertEqual(diagnostics["layer_excess_site_fraction"], 0.)
                self.assertEqual(diagnostics["layer_ref_ordered_fraction_observed_minus_mean"], 0.)
                self.assertEqual(len(records), 16)
            self.assertEqual(e.classify(e.template[v], e.null_thresholds(e.template[v], np.random.default_rng(42), 64))[0]["ordered_fraction"], 1.)

    def test_global_fields_preserve_legacy_semantics(self):
        e = self.engines["111"]
        result = e.global_order(e.template[14])
        self.assertEqual(result["global_LRO_max"], 0.)
        self.assertEqual(result["global_LRO_all_max"], 1.)
        l10 = e.global_order(e.template[0])
        self.assertEqual(l10["global_L10"], l10["global_L12"])
        for v in range(22):
            pt = e.template[v]
            result = e.global_order(pt)
            mean = sum(result[f"fcc_sublattice_{h}_Pt_fraction"] * result[f"fcc_sublattice_{h}_sites"] for h in range(4)) / e.n
            self.assertAlmostEqual(mean, pt.mean())
        self.assertTrue(np.isnan(e.global_order(np.ones(e.n))["global_LRO_all_max"]))

    def test_vacancy_is_an_absent_site(self):
        s = self.slabs["100"]
        keep = np.arange(len(s.q)) != len(s.q) // 2
        e = SlabOrder(s.q[keep], s.cell, s.layer[keep])
        pt = occupation(s, "l10")[keep]
        result, local = e.classify(pt, e.null_thresholds(pt, np.random.default_rng(42), 64))
        self.assertEqual(e.n, len(s.q)-1)
        self.assertEqual(len(local["label"]), e.n)
        self.assertAlmostEqual(result["ordered_fraction"], np.mean(local["label"] >= 0))

    def test_species_and_layer_labels(self):
        e = self.engines["100"]
        z = (1-e.template[0]).astype(int)
        relabeled = SlabOrder(e.q, e.cell, e.layer * 10 + 9)
        np.testing.assert_equal(e.sro(z), relabeled.sro(z))
        self.assertTrue(np.isnan(e.sro(np.zeros(e.n, int))["SRO_Pt_X"]))
        with self.assertRaises(ValueError):
            e.sro(np.full(e.n, 4))


if __name__ == "__main__":
    unittest.main()
