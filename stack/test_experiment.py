"""CPU-only tests for the synthetic search."""

import unittest

import numpy as np

from stack.experiment import catalogue, demo, make_scene, search


class SamplingTest(unittest.TestCase):
    def test_recover_unknown_motion_and_controls(self):
        report = demo()
        for step in ("step_1", "step_2"):
            win = report["injected"][step]
            self.assertEqual(win["motion"], (1, -1, 1))
            np.testing.assert_allclose(win["center_yx"], (54, 58), atol=0.5, rtol=0)
            self.assertTrue(win["selected"])
            self.assertFalse(report["no_source"][step]["selected"])
            self.assertFalse(report["shuffled"][step]["selected"])
        self.assertEqual(
            report["injected"]["step_1"]["trials"],
            4 * report["injected"]["step_2"]["trials"],
        )

    def test_threshold_only_changes_selection(self):
        bank = catalogue()
        mov = (-2, 2, 0)
        images, reference, _ = make_scene(bank, mov, seed=8)
        original = images.copy()
        for step in (1, 2):
            low = search(images, reference, bank, step=step, threshold=0)
            high = search(images, reference, bank, step=step, threshold=100)
            self.assertTrue(low.selected)
            self.assertFalse(high.selected)
            self.assertEqual(high.motion, mov)
            self.assertEqual(low.motion, high.motion)
            self.assertEqual(low.center_yx, high.center_yx)
            self.assertEqual(low.contrast, high.contrast)
        np.testing.assert_array_equal(images, original)

    def test_perfectly_correlated_block_does_not_inflate_contrast(self):
        rng = np.random.default_rng(112)
        bank = {(0, 0, 0): np.zeros((3, 2), dtype=int)}

        # Every 2x2 block is four copies of a single random variable.
        def repeated():
            x = rng.normal(7, 3, size=(3, 16, 16))
            return x.repeat(2, axis=1).repeat(2, axis=2)

        image, reference = repeated(), repeated()
        fine = search(image, reference, bank, step=1)
        coarse = search(image, reference, bank, step=2)
        self.assertAlmostEqual(fine.contrast, coarse.contrast, places=12)

    def test_no_wraparound_from_outside_common_footprint(self):
        bank = {(1, 0, 0): np.array([[0, 0], [2, 0]])}
        rng = np.random.default_rng(23)
        ref = rng.normal(size=(2, 12, 12))
        images = np.zeros_like(ref)
        contaminated = images.copy()
        contaminated[1, 0] = 1e9
        for step in (1, 2):
            self.assertEqual(
                search(images, ref, bank, step=step),
                search(contaminated, ref, bank, step=step),
            )

    def test_bad_geometry_and_uncalibrated_background(self):
        maps = np.zeros((1, 8, 8))
        for shift in (1, 4):
            bank = {(0, 0, 0): np.array([[0, shift]])}
            with self.assertRaises(ValueError):
                search(maps, maps, bank, step=2)
        with self.assertRaisesRegex(ValueError, "calibrate"):
            search(maps, maps, {(0, 0, 0): np.array([[0, 0]])}, step=1)


if __name__ == "__main__":
    unittest.main()
