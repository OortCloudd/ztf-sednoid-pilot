"""Synthetic-only checks of map noise and the physical-night split."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from noise import spatial


class Measure(unittest.TestCase):
    def setUp(self):
        self.frame = np.rint(
            np.random.default_rng(13).normal(0, 20, (384, 384))
        ).astype("i1")

    def test_white(self):
        stats = spatial.measure_frame(self.frame)
        self.assertAlmostEqual(stats["sigma_1x"], 1.0, delta=0.07)
        self.assertAlmostEqual(stats["sigma_2x"], 1.0, delta=0.07)
        self.assertAlmostEqual(stats["variance_ratio"], 1.0, delta=0.04)
        self.assertAlmostEqual(
            stats["predicted_variance_ratio"], stats["variance_ratio"], delta=0.002
        )
        for key in ("rho_x", "rho_y", "rho_diagonal"):
            self.assertLess(abs(stats[key]), 0.025)

    def test_fully_correlated(self):
        same = np.repeat(np.repeat(self.frame[::2, ::2], 2, axis=0), 2, axis=1)
        stats = spatial.measure_frame(same)
        self.assertAlmostEqual(stats["sigma_ratio"], 2.0)
        self.assertAlmostEqual(stats["variance_ratio"], 4.0)
        self.assertAlmostEqual(stats["predicted_variance_ratio"], 4.0)

    def test_correlated_x(self):
        horizontal = np.repeat(self.frame[:, ::2], 2, axis=1)
        stats = spatial.measure_frame(horizontal)
        self.assertAlmostEqual(stats["rho_x"], 1.0)
        self.assertAlmostEqual(stats["variance_ratio"], 2.0, delta=0.04)
        self.assertLess(abs(stats["rho_y"]), 0.025)
        self.assertLess(abs(stats["rho_diagonal"]), 0.025)

    def test_mask_and_zero_dispersion(self):
        self.frame[0, 1] = spatial.INVALID
        stats = spatial.measure_frame(self.frame)
        self.assertEqual(stats["complete_blocks"], 384**2 // 4 - 1)
        self.assertEqual(stats["valid_pixels"], 384**2 - 1)
        for value in (0, spatial.INVALID):
            self.frame.fill(value)
            self.assertNotIn("sigma_ratio", spatial.measure_frame(self.frame))

    def test_boundaries(self):
        self.assertEqual(spatial._starts(1540, 128), [0, 706, 1412])
        with self.assertRaises(ValueError):
            spatial.measure_frame(self.frame, tile=17)


class Inputs(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.root = Path(t.name)
        self.key = "ztf_f000001_c01_q1"
        sub = self.root / self.key
        sub.mkdir()
        self.ready = sub / "ready.json"
        self.ready.write_text(json.dumps({"key": self.key, "frames": 6}))
        # 59000 and 59004 belong to the reserved class; 59003.9 is 59004 locally.
        (sub / "visits.csv").write_text(
            "mjd,sw,filtercode\n59000.1,1,zg\n59001.1,1,zg\n59001.2,1,zr\n"
            "59002.2,0,zr\n59003.1,1,zg\n59003.9,1,zr\n"
        )
        self.cube = sub / "planes.i8"
        self.img = np.rint(np.random.default_rng(71).normal(0, 18, (6, 48, 48))).astype(
            "i1"
        )
        self.img.tofile(self.cube)

    def run_analysis(self):
        with patch.multiple(spatial, HEIGHT=48, WIDTH=48):
            return spatial.analyze(self.root, [self.key], tile=16, stride=2)

    def test_split_and_stride(self):
        report = self.run_analysis()
        out = report["by_filter"]
        self.assertEqual(out["zg"]["eligible_frames"], 2)
        self.assertEqual(out["zr"]["eligible_frames"], 1)
        self.assertEqual(out["combined"]["measured_frames"], 2)
        self.img[[0, 3, 4, 5]] = spatial.INVALID
        self.img.tofile(self.cube)
        self.assertEqual(report, self.run_analysis())
        self.assertNotIn(self.key, json.dumps(report, allow_nan=False))

    def test_reject_derived_or_injected(self):
        for field in (
            "parent_planes",
            "sed_prep",
            "injection_planes",
            "injection_challenge",
        ):
            self.ready.write_text(
                json.dumps({"key": self.key, "frames": 6, field: True})
            )
            with self.assertRaisesRegex(ValueError, "uninjected"):
                self.run_analysis()

    def test_truncation(self):
        self.img[:-1].tofile(self.cube)
        with self.assertRaisesRegex(ValueError, "size mismatch"):
            self.run_analysis()
