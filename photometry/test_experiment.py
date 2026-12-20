"""Run with python -m unittest discover -s photometry from the repository root."""

import json
import tempfile
import unittest
from pathlib import Path

import experiment as ex
import numpy as np


class PhotometryTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.base = self.root / "base"
        self.generated = self.root / "generated"
        self.answer = self.root / "answer.json"
        self.seal = self.root / "frozen.json"
        self.output = self.root / "report.json"
        ex._synthetic(self.base)

    def test_positions_and_all_240_cases(self):
        _, tables, _ = ex._load(self.base)
        states, xy, _, radius = ex._placements(tables, np.random.default_rng(50), 240)
        self.assertEqual([(s["distance"], s["r"]) for s in states], ex.CELLS * 20)
        dates, earth = ex._cadence(tables)
        for i, state in enumerate(states):
            pos = ex._orbit(state, np.array([state["epoch"]]))
            self.assertAlmostEqual(
                float(np.linalg.norm(pos)), state["distance"], places=7
            )
            np.testing.assert_allclose(
                ex._coordinates(tables, dates, earth, state), xy[i], equal_nan=True
            )
        for j in range(len(dates)):
            pts = xy[:, j]
            pts = pts[np.isfinite(pts[:, 0])].astype(int)
            sep = np.abs(pts[None, :, :] - pts[:, None, :]).max(axis=2)
            self.assertTrue(np.all(sep[np.triu_indices(len(pts), 1)] > 2 * radius[j]))

    def test_subpixel_signal_and_intersected_mask(self):
        original = np.full((6, 8), 10, dtype=np.int8)
        injected = original.copy()
        injected[1, 1] += 40
        original[3, 4] = ex.INVALID
        injected[4, 6] = ex.INVALID
        xy = np.array([[1.5, 1.25], [3.0, 2.0], [5.0, 3.0], [np.nan, np.nan]])
        a, b, w = ex._sample(original, injected, xy, 2.0)
        np.testing.assert_allclose(a, [1, 0, 0, 0])
        np.testing.assert_allclose(b, [2.5, 0, 0, 0])
        np.testing.assert_allclose(w, [4, 0, 0, 0])
        ex._draw(injected, 6, 4, 1, 1.0, 4)
        self.assertEqual(injected[4, 6], ex.INVALID)

    def test_full_chain_and_output_scope(self):
        before = ex._sha(self.base / "demo.npy")
        ex.make(self.base, self.generated, self.answer, 12)
        self.assertEqual(before, ex._sha(self.base / "demo.npy"))
        ex.freeze(self.base, self.generated, self.seal)
        result = ex.measure(
            self.base, self.generated, self.seal, self.answer, self.output
        )
        self.assertFalse(result["blind_recovery_measured"])
        self.assertEqual(result["injected"], 12)
        self.assertEqual(len(result["cells"]["raw_train"]), 12)
        self.assertEqual(result, json.loads(self.output.read_text()))
        for row in result["cells"]["raw_all"]:
            if row["measurable"]:
                self.assertGreaterEqual(row["snr_delta"]["median"], 0.0)
        for forbidden in ('"seed"', '"states"', '"tangent"', '"epoch"', '"mjd"'):
            self.assertNotIn(forbidden, self.output.read_text())

    def test_freeze_detects_tampering_before_answer_access(self):
        ex.make(self.base, self.generated, self.answer)
        ex.freeze(self.base, self.generated, self.seal)
        cube = np.load(self.generated / "demo.npy", mmap_mode="r+")
        cube[0, 3, 3] = 100
        cube.flush()
        del cube
        with self.assertRaisesRegex(ValueError, "changed"):
            ex.measure(
                self.base, self.generated, self.seal, self.root / "absent", self.output
            )

    def test_wrong_answers_and_bad_count(self):
        with self.assertRaises(ValueError):
            ex.make(self.base, self.generated, self.answer, 241)
        with self.assertRaises(ValueError):
            ex.make(self.base, self.generated, self.generated / "answer.json")
        ex.make(self.base, self.generated, self.answer)
        ex.freeze(self.base, self.generated, self.seal)
        with self.assertRaisesRegex(ValueError, "answer"):
            ex.measure(self.base, self.generated, self.seal, self.seal, self.output)

    def test_training_maps_and_held_out_nights(self):
        ex.make(self.base, self.generated, self.answer)
        prepared = []
        for parent in (self.base, self.generated):
            meta, tables, fingerprint = ex._load(parent)
            field = meta["fields"][0]
            reserve = ex._nights(np.asarray(field["mjd"])) % 4 == 0
            field["sw"] = np.where(reserve, 0.0, field["sw"]).tolist()
            child = self.root / (parent.name + "-train")
            child.mkdir()
            ex._save(
                child / "maps.json",
                {"parent_sha256": fingerprint, "method": "pass", "fields": [field]},
            )
            np.save(child / "demo.npy", tables[0][1], allow_pickle=False)
            prepared.append(child)
        ex.freeze(self.base, self.generated, self.seal, *prepared)
        report = ex.measure(
            self.base, self.generated, self.seal, self.answer, self.output, *prepared
        )
        self.assertEqual(
            report["cells"]["raw_train"], report["cells"]["prepared_train"]
        )


if __name__ == "__main__":
    unittest.main()
