import unittest

import numpy as np

from noise.retention import measure


class Sampling(unittest.TestCase):
    @staticmethod
    def frames(scale):
        rng = np.random.default_rng(142)
        for j in range(20):
            a = (
                rng.integers(-30, 31, (64, 64), dtype=np.int8)
                .repeat(2, axis=0)
                .repeat(2, axis=1)
            )
            b = a.copy()
            b[64:66, 64:66] += scale
            yield a, b, np.array([[64.5, 64.5]]), 1.0, 59000.0 + j * 25

    def test_equal_response(self):
        out = measure(self.frames(10), [{"mag": 22.0, "d": 120}])
        self.assertEqual(out["covered"]["calibrated"], 1)
        self.assertAlmostEqual(
            out["covered"]["retention_2x_over_1x_mad"]["median"], 1.0
        )

    def test_empty(self):
        with self.assertRaises(ValueError):
            measure([], [{"mag": 22.0, "d": 120}])

    def test_null(self):
        report = measure(self.frames(0), [{"mag": 23.0, "d": 90}])
        self.assertEqual(report["covered"]["positive_1x"], 0)
        self.assertIsNone(report["covered"]["retention_2x_over_1x_mad"])
