"""Small, synthetic geometry fixture. No survey data or credentials required."""

import hashlib
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from coverage_ztf import simulate


class Coverage(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.index = self.root / "input.csv"
        rows = []
        for i in [1, 2]:
            # Same visits and identical footprints deliberately exercise deduplication.
            key = f"ztf_f000001_c01_q{i}"
            t = np.arange(59000, 60001, 10, dtype=float)
            df = pd.DataFrame(
                {
                    "mjd": t,
                    "filefracday": t.astype(int),
                    "crval1": 87.0,
                    "crval2": 22.0,
                    "maglimit": 21.0,
                    "filtercode": "zr",
                }
            )
            for j, (dx, dy) in enumerate([(-1, -1), (1, -1), (1, 1), (-1, 1)], 1):
                df[f"ra{j}"] = 87.0 + dx
                df[f"dec{j}"] = 22.0 + dy
            path = self.root / (key + ".parquet")
            df.to_parquet(path)
            rows.append((key, hashlib.sha256(path.read_bytes()).hexdigest()))
        pd.DataFrame(rows, columns=["quad", "manifest_sha"]).to_csv(
            self.index, index=False
        )

    def test_shared_visits(self):
        result = simulate(self.index, self.root, power=3)
        self.assertEqual(len(result), 6)
        self.assertEqual(result.gain02.max(), 0)
        self.assertTrue(result.median_limit.between(18, 24).all())

    def test_bad_checksum(self):
        next(self.root.glob("*.parquet")).write_bytes(b"corrupt")
        with self.assertRaisesRegex(ValueError, "mismatch"):
            simulate(self.index, self.root, power=3)


if __name__ == "__main__":
    unittest.main()
