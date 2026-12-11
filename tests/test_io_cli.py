# Copyright (C) 2026 populuscathayana
# SPDX-License-Identifier: AGPL-3.0-only
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from mt_lod.analysis import analyze_snapshot, load_snapshot, write_result
from mt_lod.cli import main
from mt_lod.synthetic import fcc_slab, occupation


class IOTests(unittest.TestCase):
    def setUp(self):
        self.slab = fcc_slab("100", layers=4)
        s = self.slab
        self.snapshot = dict(q=s.q, cell=s.cell, layer=s.layer, a=s.a, pt=occupation(s, "l10"))

    def test_snapshot_round_trip(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "input.npz"
            np.savez_compressed(path, **self.snapshot)
            loaded = load_snapshot(path)
            for name in self.snapshot:
                np.testing.assert_array_equal(self.snapshot[name], loaded[name])

    def test_missing_input_and_pickle_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "bad.npz"
            np.savez(path, q=np.zeros((1, 3)))
            with self.assertRaises(ValueError):
                load_snapshot(path)
            np.savez(path, q=np.array([object()], dtype=object), cell=np.eye(3), layer=[0], pt=[1])
            with self.assertRaises(ValueError):
                load_snapshot(path)

    def test_result_json_has_no_nan_or_local_path(self):
        s = dict(self.snapshot, pt=np.ones(len(self.slab.q)))
        result = analyze_snapshot(**s, global_permutations=8, layer_permutations=0)
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder) / "result"
            write_result(result, out, snapshot=s)
            text = (out / "summary.json").read_text(encoding="utf-8")
            parsed = json.loads(text, parse_constant=lambda x: self.fail("invalid JSON constant: " + x))
            self.assertIsNone(parsed["metrics"]["global_LRO_all_max"])
            self.assertNotIn(str(out), text)
            self.assertEqual(parsed["metadata"]["classification"], "core_plus_growth")
            with np.load(out / "labels.npz", allow_pickle=False) as labels:
                self.assertEqual(len(labels["label"]), len(s["pt"]))
            with self.assertRaises(FileExistsError):
                write_result(result, out)

    def test_optional_reference_and_species(self):
        result = analyze_snapshot(**self.snapshot, species=(1-self.snapshot["pt"]).astype(int),
                                  global_permutations=8, layer_permutations=2)
        self.assertEqual(len(result["layer_reference"]), 2)
        self.assertIn("SRO_Pt_Fe", result["metrics"])
        self.assertEqual(len(result["layer_profiles"]), 4)
        with self.assertRaises(ValueError):
            analyze_snapshot(**self.snapshot, species=np.zeros(len(self.snapshot["pt"])), global_permutations=8)

    def test_cli_demo_then_analyze(self):
        with tempfile.TemporaryDirectory() as folder, contextlib.redirect_stdout(io.StringIO()):
            demo = Path(folder) / "demo with spaces"
            args = ["--global-permutations", "8", "--layer-permutations", "2"]
            self.assertEqual(main(["demo", "--facet", "111", "--pattern", "l11", "--output", str(demo)] + args), 0)
            analyzed = Path(folder) / "analyzed"
            self.assertEqual(main(["analyze", str(demo / "input.npz"), "--output", str(analyzed)] + args), 0)
            a = json.loads((demo / "summary.json").read_text(encoding="utf-8"))
            b = json.loads((analyzed / "summary.json").read_text(encoding="utf-8"))
            self.assertEqual(a, b)

    def test_cli_existing_output_not_overwritten(self):
        with tempfile.TemporaryDirectory() as folder, contextlib.redirect_stderr(io.StringIO()):
            marker = Path(folder) / "keep.txt"
            marker.write_text("keep", encoding="utf-8")
            with self.assertRaises(SystemExit) as caught:
                main(["demo", "--output", folder])
            self.assertEqual(caught.exception.code, 2)
            self.assertEqual(marker.read_text(), "keep")

    def test_bad_counts_and_seed(self):
        for kw in (dict(seed=-1), dict(global_permutations=1), dict(layer_permutations=1)):
            with self.assertRaises(ValueError):
                analyze_snapshot(**self.snapshot, **kw)


if __name__ == "__main__":
    unittest.main()
