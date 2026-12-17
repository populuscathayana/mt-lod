# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
"""Only synthetic fixtures. No project models, archives, or preset cutoffs."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from mt_lod import L13_VARIANTS, NAMES, NAMES_70, SlabOrder
from mt_lod.analysis import analyze_snapshot, compare_template_sets, load_snapshot
from mt_lod.cli import main
from mt_lod.synthetic import fcc_bulk, fcc_slab, occupation


def engine(s, boundary="slab", mode="extended70"):
    return SlabOrder(s.q, s.cell, s.layer, s.a, boundary=boundary, template_set=mode)


class L13Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bulk = fcc_bulk()
        cls.e = engine(cls.bulk, "bulk")

    def test_c_centered_basis_and_minority_neighbors(self):
        e = self.e
        self.assertEqual(NAMES_70[:22], NAMES)
        self.assertEqual(len(set(NAMES_70)), 70)
        self.assertEqual(len(L13_VARIANTS), 24)
        self.assertEqual(len(np.unique(e.template, axis=0)), 70)
        for scale, size in enumerate((19, 43)):
            index, mask = e.windows[scale][:2]
            self.assertTrue(mask.all())
            self.assertEqual(index.shape, (e.n, size))
            self.assertEqual(len(np.unique(e.template[:, index[0]], axis=0)), 70)
        for t, (k, sign, _, _) in enumerate(L13_VARIANTS):
            i, j = [u for u in range(3) if u != k]
            matrix = np.zeros((3, 3), int)
            matrix[0, [i, j]] = (2, 2 * sign)
            matrix[1, k] = 4
            matrix[2, [i, j]] = (-1, sign)
            mask = e.template[22 + 2*t].astype(bool)
            self.assertEqual(mask.sum(), e.n // 4)
            frac = (e.q - e.q[mask][0]) @ np.linalg.inv(matrix)
            centered = np.zeros(e.n, bool)
            for origin in (np.zeros(3), np.array([.5, .5, 0])):
                delta = frac - origin
                centered |= np.all(np.isclose(delta, np.rint(delta)), axis=1)
            np.testing.assert_array_equal(centered, mask)
            np.testing.assert_array_equal(e.template[23 + 2*t], ~mask)
            self.assertTrue(np.all(mask[np.asarray(e.neighbors)[mask]].sum(1) == 2))
        minority = e.template[6].astype(bool)
        self.assertFalse(minority[np.asarray(e.neighbors)[minority]].any())

    def test_all_70_on_bulk_and_three_facets(self):
        for facet in ("bulk", "100", "110", "111"):
            e = self.e if facet == "bulk" else engine(fcc_slab(facet))
            cache = {}
            for variant, pt in enumerate(e.template):
                with self.subTest(facet=facet, variant=variant):
                    count = int(pt.sum())
                    if count not in cache:
                        cache[count] = e.null_thresholds(pt, np.random.default_rng(42), 32)
                    m, local = e.classify(pt, cache[count])
                    self.assertTrue(np.all(local["label"] == variant))
                    self.assertTrue(np.all(np.isin(local["strict_label"], [-1, variant])))
                    self.assertGreater(m["strict_ordered_sites"], 0)
                    self.assertEqual(m["domain_count"], 1)
                    if facet == "bulk":
                        self.assertEqual(m["strict_ordered_sites"], e.n)
                    if variant >= 22:
                        self.assertEqual(m["L13_sites"], e.n)
                        self.assertEqual(m["L12_sites"], 0)
                        self.assertAlmostEqual(e.global_order(pt)["global_L13"], 1)

    def test_mixture_and_exclusive_union(self):
        s = fcc_bulk((4, 4, 8))
        pt = np.where(s.q[:, 2] < 8, occupation(s, "l12"), occupation(s, "l13"))
        result = analyze_snapshot(s.q, s.cell, s.layer, pt, boundary="bulk",
                                  template_set="extended70", seed=19, global_permutations=32,
                                  layer_permutations=2)
        m = result["metrics"]
        for prefix in ("", "strict_"):
            labels = result["local"][prefix+"label"]
            self.assertEqual(set(np.unique(labels)), {-1, 7, 23})
            for row in [m, *result["layer_profiles"], *result["layer_reference"]]:
                self.assertAlmostEqual(row[prefix+"L12_L13_fraction"],
                                       row[prefix+"L12_fraction"] + row[prefix+"L13_fraction"])
            self.assertEqual(m[prefix+"L12_L13_sites"], np.count_nonzero(labels >= 0))
        self.assertEqual({row["template"] for row in result["domain_layer_profiles"]},
                         {NAMES_70[7], NAMES_70[23]})
        self.assertIn("layer_ref_strict_L12_L13_fraction_mean", m)

    def test_recalibration_uses_all_active_templates(self):
        e = self.e
        pt = e.template[23]
        old = engine(self.bulk, "bulk", "legacy22")
        new_cal = e.null_thresholds(pt, np.random.default_rng(21), 16)
        old_cal = old.null_thresholds(pt, np.random.default_rng(21), 16)
        rng = np.random.default_rng(21)
        trials = [rng.permutation(pt) for _ in range(16)]
        for scale in range(2):
            all_scores = np.array([e.scores(x, scale)[0] for x in trials])
            for count, cal in ((22, old_cal), (70, new_cal)):
                maxima = all_scores[:, :count].max(axis=1)
                for p, values in zip((.99, .95), cal[scale]):
                    np.testing.assert_allclose(values, np.quantile(maxima, p), atol=1e-12)
        self.assertTrue(any(np.any(new_cal[m][0] > old_cal[m][0]) for m in range(2)))
        for eng, cal in ((e, old_cal), (old, new_cal), (engine(self.bulk), new_cal)):
            with self.assertRaisesRegex(ValueError, "recalibrate"):
                eng.classify(pt, cal)

    def test_wrapping_variants_and_nonperiodic_axis(self):
        e = self.e
        shift = np.rint(e.cell * 2 / e.a).astype(int)
        moved = e.q + np.random.default_rng(3).integers(-5, 6, (e.n, 3)) @ shift
        other = SlabOrder(moved, e.cell, e.layer, boundary="bulk", template_set="extended70")
        np.testing.assert_array_equal(other.q, e.q)
        self.assertEqual(other.neighbors, e.neighbors)
        pt = e.template[69]
        cal = e.null_thresholds(pt, np.random.default_rng(20), 8)
        self.assertTrue(np.all(other.classify(pt, cal)[1]["label"] == 69))
        self.assertEqual(min(map(len, engine(self.bulk).neighbors)), 8)
        self.assertEqual(min(map(len, e.neighbors)), 12)
        self.assertTrue(np.isnan(e.sro(1 - pt)["surface_Pt_fraction"]))
        cell = e.cell.copy()
        cell[2] *= 1.25
        SlabOrder(e.q, cell, e.layer, template_set="extended70")
        with self.assertRaisesRegex(ValueError, "commensurate"):
            SlabOrder(e.q, cell, e.layer, template_set="extended70", boundary="bulk")
        with self.assertRaisesRegex(ValueError, "alias"):
            small = e.q[e.q[:, 0] < 4]
            SlabOrder(small, np.diag([4, 8, 8]) * e.a/2, small[:, 2],
                      template_set="extended70", boundary="bulk")

    def test_missing_site_and_pure_limit(self):
        s = self.bulk
        pt = occupation(s, variant=69, template_set="extended70")
        keep = np.ones(len(pt), bool)
        keep[np.flatnonzero(pt)[-1]] = False
        e = SlabOrder(s.q[keep], s.cell, s.layer[keep], boundary="bulk", template_set="extended70")
        self.assertEqual(min(map(len, e.neighbors)), 11)
        for x in (pt[keep], np.ones(e.n), np.zeros(e.n)):
            cal = e.null_thresholds(x, np.random.default_rng(14), 32)
            m, loc = e.classify(x, cal)
            self.assertEqual(len(loc["label"]), e.n)
            self.assertEqual(m["L13_sites"], e.n if np.ptp(x) else 0)
            self.assertEqual(m["L13_fraction"], m["L13_sites"]/e.n)
            if not np.ptp(x):
                self.assertTrue(np.isnan(e.global_order(x)["global_L13"]))

    def test_mismatched_polarity_cannot_seed_or_grow(self):
        s = self.bulk
        e = engine(s, "bulk")
        p = e.template[23]
        cal = e.null_thresholds(p, np.random.default_rng(5), 4)
        def scores(pt, scale):
            score = np.zeros((70, e.n))
            score[23] = 20
            if scale == 0:
                score[22, 0] = 25
                score[22, 1] = 20
            return score, np.ones_like(score)
        e.scores = scores
        m, loc = e.classify(p, cal)
        self.assertEqual(m["L13_sites"], e.n - 2)
        for key in ("strict_label", "label"):
            np.testing.assert_array_equal(loc[key][:2], [-1, -1])

    def test_old_fields_and_names_are_stable(self):
        s = self.bulk
        pt = occupation(s, "l13")
        pair = compare_template_sets(q=s.q, cell=s.cell, layer=s.layer, pt=pt, boundary="bulk",
                                     global_permutations=8, layer_permutations=0)
        a, b = pair["legacy22"], pair["extended70"]
        self.assertEqual(a["geometry"]["template_names"], NAMES)
        self.assertEqual(b["geometry"]["template_names"], NAMES_70)
        self.assertNotIn("L13_fraction", a["metrics"])
        for key in ("global_L10", "global_L11", "global_L12", "global_LRO_max"):
            self.assertEqual(a["metrics"][key], b["metrics"][key])
        self.assertEqual(b["metrics"]["strict_L13_fraction"], 1)

    def test_demo_compare_and_reload(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            dest = Path(tmp) / "pair"
            params = ["--global-permutations", "8", "--layer-permutations", "0"]
            main(["demo", "--pattern", "l13", "--boundary", "bulk", "--template-set",
                  "compare", "--output", str(dest)] + params)
            for mode in ("legacy22", "extended70"):
                folder = dest / mode
                fresh = Path(tmp) / mode
                src = folder / "input.npz"
                self.assertEqual(load_snapshot(src)["boundary"], "bulk")
                main(["analyze", str(src), "--output", str(fresh)] + params)
                a, b = [json.loads((p / "summary.json").read_text(encoding="utf-8"))
                        for p in (folder, fresh)]
                self.assertEqual(a, b)
                self.assertEqual(a["metadata"]["template_set"], mode)
                with np.load(folder / "labels.npz") as data:
                    self.assertIn("strict_label", data)


if __name__ == "__main__":
    unittest.main()
