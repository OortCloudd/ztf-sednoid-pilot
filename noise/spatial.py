"""Spatial noise in unstacked, masked image maps. NumPy and Python 3.10+."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

HEIGHT, WIDTH = 1540, 1536
INVALID = -128
PIXEL_STEP = 0.05
MIN_BLOCKS = 64
COLUMNS = (
    "sigma_1x",
    "sigma_2x",
    "sigma_ratio",
    "mad_variance_ratio",
    "rho_x",
    "rho_y",
    "rho_diagonal",
    "variance_ratio",
    "predicted_variance_ratio",
)


def _mad(samples):
    return float(1.4826 * np.median(np.abs(samples - np.median(samples))))


def _correlation(a, b):
    x = a - a.mean()
    y = b - b.mean()
    scale = np.sqrt(np.mean(x * x) * np.mean(y * y))
    return float(np.mean(x * y) / scale) if scale else None


def _starts(length, width):
    if width < 16 or width % 2 or length < 3 * width:
        raise ValueError("Need an even tile width >=16 fitting three times per axis")
    # Even origins preserve the phase of a full-frame, non-overlapping 2x2 sum.
    return [int((length - width) * j // 4) * 2 for j in range(3)]


def measure_frame(frame, tile=128):
    """Compare both scales using exactly the same complete, disjoint blocks."""
    if frame.ndim != 2 or frame.dtype != np.int8:
        raise ValueError("Expected a two-dimensional signed int8 map")
    blocks = []
    valid = 0
    for y in _starts(frame.shape[0], tile):
        for x in _starts(frame.shape[1], tile):
            pixels = frame[y : y + tile, x : x + tile]
            valid += int((pixels != INVALID).sum())
            # One row per block, columns TL, TR, BL, BR.
            rows = (
                pixels.reshape(tile // 2, 2, tile // 2, 2)
                .transpose(0, 2, 1, 3)
                .reshape(-1, 4)
            )
            good = rows[np.all(rows != INVALID, axis=1)]
            if len(good):
                z = good.astype(np.float64) * PIXEL_STEP
                blocks.append(z - np.median(z))
    count = sum(len(z) for z in blocks)
    result = {
        "sampled_pixels": 9 * tile**2,
        "valid_pixels": valid,
        "complete_blocks": count,
    }
    if count < MIN_BLOCKS:
        return result
    z = np.concatenate(blocks)
    native = z.ravel()
    summed = z.sum(axis=1) / 2
    s1 = _mad(native)
    s2 = _mad(summed)
    if not s1 > 0:
        return result
    rx = _correlation(z[:, [0, 2]].ravel(), z[:, [1, 3]].ravel())
    ry = _correlation(z[:, [0, 1]].ravel(), z[:, [2, 3]].ravel())
    rd = _correlation(z[:, [0, 1]].ravel(), z[:, [3, 2]].ravel())
    pred = None if None in (rx, ry, rd) else 1 + rx + ry + rd
    result.update(
        sigma_1x=s1,
        sigma_2x=s2,
        sigma_ratio=s2 / s1,
        mad_variance_ratio=(s2 / s1) ** 2,
        rho_x=rx,
        rho_y=ry,
        rho_diagonal=rd,
        variance_ratio=float(summed.var() / native.var()),
        predicted_variance_ratio=pred,
    )
    return result


def _read_index(folder):
    if not re.fullmatch(r"ztf_f[0-9]{6}_c(?:0[1-9]|1[0-6])_q[1-4]", folder.name):
        raise ValueError("Unexpected quadrant key")
    info = json.loads((folder / "ready.json").read_text())
    if (
        info.get("key") != folder.name
        or "sed_prep" in info
        or "parent_planes" in info
        or any(k.startswith("injection_") for k in info)
    ):
        raise ValueError("Expected an original, uninjected cache")
    with (folder / "visits.csv").open(newline="", encoding="utf-8-sig") as source:
        rows = list(csv.DictReader(source))
    if (
        not rows
        or len(rows) != info["frames"]
        or (folder / "planes.i8").stat().st_size != len(rows) * HEIGHT * WIDTH
    ):
        raise ValueError("Frame count or mapped file size mismatch")
    selected = defaultdict(list)
    for i, row in enumerate(rows):
        mjd = float(row["mjd"])
        sw = float(row["sw"])
        if not math.isfinite(mjd) or not math.isfinite(sw) or sw < 0:
            raise ValueError("Invalid date or exposure weight")
        if sw == 0 or math.floor(mjd + 4 / 24) % 4 == 0:
            continue
        band = row["filtercode"]
        if band not in ("zg", "zr"):
            raise ValueError("Only zg and zr are supported")
        selected[band].append(i)
    return selected


def _summarize(samples, eligible):
    result = {
        "eligible_frames": eligible,
        "sampled_frames": len(samples),
        "measured_frames": sum("sigma_1x" in row for row in samples),
    }
    for key in ("sampled_pixels", "valid_pixels", "complete_blocks"):
        result[key] = sum(row[key] for row in samples)
    for key in COLUMNS:
        values = [row[key] for row in samples if row.get(key) is not None]
        result[key] = None
        if values:
            p10, med, p90 = np.percentile(values, [10, 50, 90]).tolist()
            result[key] = {"n": len(values), "median": med, "p10": p10, "p90": p90}
    return result


def analyze(cache, quadrants, *, stride=17, tile=128):
    if not quadrants or len(set(quadrants)) != len(quadrants) or stride < 1:
        raise ValueError("Require distinct quadrants and positive stride")
    acc = {"zg": [], "zr": []}
    eligible = {"zg": 0, "zr": 0}
    for key in quadrants:
        if Path(key).name != key:
            raise ValueError("Expected a basename")
        folder = Path(cache) / key
        groups = _read_index(folder)
        requests = []
        for band, indices in groups.items():
            eligible[band] += len(indices)
            requests.extend((i, band) for i in indices[::stride])
        with (folder / "planes.i8").open("rb") as stream:
            for i, band in sorted(requests):
                stream.seek(i * HEIGHT * WIDTH)
                frame = np.fromfile(stream, dtype="i1", count=HEIGHT * WIDTH).reshape(
                    HEIGHT, WIDTH
                )
                acc[band].append(measure_frame(frame, tile))
    summaries = {k: _summarize(v, eligible[k]) for k, v in acc.items()}
    summaries["combined"] = _summarize(acc["zg"] + acc["zr"], sum(eligible.values()))
    return {
        "diagnostic": "spatial_input_maps_only_v1",
        "quadrant_count": len(quadrants),
        "stride_per_filter": stride,
        "tiles_per_frame": 9,
        "tile_width": tile,
        "min_complete_blocks": MIN_BLOCKS,
        "training_only": True,
        "by_filter": summaries,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--quadrants", nargs="+", required=True)
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument("--stride", type=int, default=17)
    cli.add_argument("--tile", type=int, default=128)
    args = cli.parse_args()
    result = analyze(args.cache, args.quadrants, stride=args.stride, tile=args.tile)
    with args.output.open("x") as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write("\n")
    print(json.dumps(result["by_filter"]["combined"], allow_nan=False))


if __name__ == "__main__":
    main()
