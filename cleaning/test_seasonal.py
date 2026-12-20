"""Synthetic checks, runnable with the standard unittest runner and NumPy."""

import tempfile
import unittest
from pathlib import Path

import numpy as np

from cleaning import clean_training_maps


def cadence(visits=12, seasons=5):
    return (60000.0 + 365 * np.arange(seasons)[:, None] + np.arange(visits)).ravel()


def run_case(images, dates, *, labels=None, sw=None, reserve=None, **opts):
    n = len(dates)
    dest = np.full_like(images, 99.0)
    weights, report = clean_training_maps(
        images,
        dates,
        ["r"] * n if labels is None else labels,
        np.ones(n) if sw is None else sw,
        np.zeros(n, dtype=bool) if reserve is None else reserve,
        dest,
        **opts,
    )
    return dest, weights, report


class TestSeasonal(unittest.TestCase):
    def test_two_colours_with_different_flux_residuals(self):
        dates = cadence(20)
        labels = np.tile(["g", "r"], len(dates) // 2)
        images = np.zeros((len(dates), 3, 3))
        images[labels == "g"] = 0.2
        images[labels == "r"] = -0.7
        images[0, 1, 1] += 1.5
        images[3, 1, 2] = np.nan
        saved = images.copy()
        clean, _, report = run_case(images, dates, labels=labels)
        self.assertEqual(report["corrected_bands"], 2)
        np.testing.assert_allclose(clean[:, 2, :], 0, atol=1e-12)
        self.assertAlmostEqual(clean[0, 1, 1], 1.5)
        self.assertTrue(np.isnan(clean[3, 1, 2]))
        np.testing.assert_array_equal(saved, images)

    def test_outside_variance_and_outside_support(self):
        dates = cadence(8)
        images = np.zeros((len(dates), 1, 2))
        images[0] = 3.0
        images[8::2, 0, 0] = 2.0
        images[9::2, 0, 0] = -2.0
        images[8:, 0, 1] = 0.5
        images[8:11, 0, 1] = np.nan
        clean, _, _ = run_case(images, dates)
        # Pixel 0 is whitened by two. Only 29 external bins on pixel 1.
        np.testing.assert_allclose(clean[0, 0], [1.5, 3.0])
        images[1:8] = -4.0
        other, _, _ = run_case(images, dates)
        np.testing.assert_array_equal(clean[0], other[0])

    def test_reservation_independent_of_held_out_signal_and_weight(self):
        dates = cadence()
        reserve = dates.astype(int) % 4 == 0
        images = np.random.default_rng(3).normal(size=(len(dates), 7, 4))
        sw = np.ones(len(dates))
        active, weights, counts = run_case(images, dates, reserve=reserve, sw=sw)
        sw[reserve] = 1e6
        images[reserve] = 10
        changed, w, diag = run_case(images, dates, reserve=reserve, sw=sw)
        np.testing.assert_array_equal(active, changed)
        np.testing.assert_array_equal(w, weights)
        self.assertTrue(np.isnan(active[reserve]).all())
        self.assertTrue((w[reserve] == 0).all())
        self.assertEqual(counts, diag)

    def test_bins_and_dominant_season_preserve_signal_units(self):
        dates = cadence(4)
        dates[1] = dates[0] + 1.0 / 48
        sw = np.ones(len(dates))
        sw[:4] = 2
        images = sw[:, None, None] * 0.75
        clean, weights, diag = run_case(images, dates, sw=sw)
        self.assertEqual(diag["bins"], len(dates) - 1)
        self.assertEqual(diag["corrected_bands"], 0)
        self.assertLessEqual(np.sum(weights[:2] ** 2), 3.0)
        self.assertAlmostEqual(np.sum(weights[:4] ** 2) / np.sum(weights**2), 0.25)
        np.testing.assert_allclose(clean[:, 0, 0], 0.75 * weights)

    def test_tiles_have_consistent_mask_across_seams(self):
        dates = cadence()
        images = np.zeros((len(dates), 32, 32), dtype=np.float32)
        _, _, report = run_case(images, dates, memory_mib=1)
        k = report["tile_side"]
        self.assertLess(k, 32)
        images[::12, k, k] = 5
        small, _, stats = run_case(images, dates, memory_mib=1)
        large, _, _ = run_case(images, dates, memory_mib=16)
        self.assertEqual(stats["static_pixels"], 9)
        self.assertTrue(np.isnan(small[:, k - 1 : k + 2, k - 1 : k + 2]).all())
        np.testing.assert_array_equal(small, large)

    def test_uncorrelated_order_and_clipped_motion_bin(self):
        dates = cadence()
        dates[:8] = dates[0] + np.arange(8) / 1440
        data = np.random.default_rng(5).normal(size=(len(dates), 3, 3))
        a, w, diag = run_case(data, dates)
        order = np.random.default_rng(8).permutation(len(dates))
        b, wb, diag_b = run_case(data[order], dates[order])
        self.assertEqual(diag["bins"], len(dates) - 7)
        self.assertAlmostEqual(np.sum(w[:8] ** 2), 3.0)
        np.testing.assert_allclose(a[order], b)
        np.testing.assert_allclose(w[order], wb)
        self.assertEqual(diag, diag_b)

    def test_memmap_source_stays_immutable(self):
        dates = cadence()
        n = len(dates)
        with tempfile.TemporaryDirectory() as folder:
            shape = (n, 12, 9)
            source = np.memmap(Path(folder) / "in", mode="w+", dtype="f4", shape=shape)
            source[:] = 1
            target = np.memmap(Path(folder) / "out", mode="w+", dtype="f4", shape=shape)
            args = (source, dates, ["r"] * n, np.ones(n), [False] * n)
            clean_training_maps(*args, target)
            self.assertTrue((source == 1).all())
            self.assertTrue((target == 0).all())
            alias = np.memmap(Path(folder) / "in", mode="r+", dtype="f4", shape=shape)
            with self.assertRaisesRegex(ValueError, "independent"):
                clean_training_maps(*args, alias)
            del args, source, target, alias

    def test_incomplete_holdout_and_alias_are_rejected(self):
        dates = cadence()
        dates[1] = dates[0] + 0.1
        images = np.zeros((len(dates), 1, 1))
        with self.assertRaisesRegex(ValueError, "nights"):
            run_case(images, dates, reserve=np.arange(len(dates)) == 0)
        with self.assertRaisesRegex(ValueError, "independent"):
            clean_training_maps(
                images,
                dates,
                ["g"] * len(dates),
                np.ones(len(dates)),
                [False] * len(dates),
                images,
            )
        with self.assertRaisesRegex(ValueError, "training"):
            run_case(images, dates, sw=np.zeros(len(dates)))


if __name__ == "__main__":
    unittest.main()
