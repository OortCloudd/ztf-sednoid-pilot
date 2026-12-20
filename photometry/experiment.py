"""Inject into local matched-filter maps and report forced photometry on CPU.

The answer key is read only by measure, after checking the frozen map hashes.
The synthetic demo uses a temporary directory. Nothing is downloaded.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import mmap
import os
import re
import secrets
import shutil
import tempfile
from pathlib import Path

import numpy as np
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

CELLS = [(d, mag) for mag in (22.0, 22.5, 23.0, 23.5) for d in (90, 120, 150)]
GM = 39.4769264  # AU, Julian years
INVALID = -128
SCHEMA = "forced_photometry_v1"


def _sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _bytes(data):
    return json.dumps(data, sort_keys=True, allow_nan=False).encode("utf-8")


def _save(path, data):
    # Create new outputs only. Use owner-only access even in shared workspaces.
    encoded = _bytes(data)
    with os.fdopen(
        os.open(path, os.O_EXCL | os.O_CREAT | os.O_WRONLY, 0o600), "wb"
    ) as out:
        out.write(encoded)


def _load(root):
    meta = json.loads((root / "maps.json").read_text())
    fields = meta["fields"]
    if not 1 <= len(fields) <= 6:
        raise ValueError("Expected one to six fields")
    fingerprint = hashlib.sha256(_bytes(meta))
    tables = []
    seen = set()
    start = 0
    for field in fields:
        key = field["id"]
        if not re.fullmatch("[A-Za-z0-9_-]{1,80}", key) or key in seen:
            raise ValueError("Expected distinct field names")
        seen.add(key)
        path = root / (key + ".npy")
        cube = np.load(path, mmap_mode="r", allow_pickle=False)
        if cube.ndim != 3 or cube.dtype != np.int8 or not cube.flags.c_contiguous:
            raise ValueError("Expected a C-order int8 cube")
        n, height, width = cube.shape
        if (
            not 1 <= n <= 4096 - start
            or min(width, height) < 2
            or max(height, width) > 4096
        ):
            raise ValueError("Invalid cube size")
        dates, sw = (np.array(field[k], dtype=float) for k in ("mjd", "sw"))
        seeing = np.broadcast_to(np.array(field["seeing_arcsec"], dtype=float), (n,))
        if (
            dates.shape != (n,)
            or sw.shape != (n,)
            or not np.isfinite([dates, sw, seeing]).all()
        ):
            raise ValueError("Invalid visit vectors")
        if (
            np.any(sw < 0)
            or (np.diff(dates) < 0).any()
            or np.any((seeing < 0.5) | (seeing > 10))
        ):
            raise ValueError("Invalid visit metadata")
        ra, dec, scale = (float(field[k]) for k in ("ra", "dec", "scale_arcsec"))
        if not (0 <= ra < 360 and -90 < dec < 90 and 0.5 <= scale <= 10):
            raise ValueError("Invalid tangent map")
        fingerprint.update(_sha(path).encode())
        tables.append((slice(start, start + n), cube, sw, seeing, field))
        start += n
    return meta, tables, fingerprint.hexdigest()


def _observer(dates):
    # All time and ephemeris operations use the local Astropy data bundle.
    with iers.conf.set_temp("auto_download", False):
        t = Time(dates, format="mjd", scale="utc")
        location = EarthLocation.from_geodetic(-116.86, 33.36, 1706)
        earth = get_body_barycentric("earth", t, ephemeris="builtin")
        return (earth + location.get_gcrs(t).cartesian).xyz.to_value("AU").T


def _geometry(field, cube):
    lon, lat = np.deg2rad([field["ra"], field["dec"]])
    u = np.array([np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)])
    west = np.array([np.sin(lon), -np.cos(lon), 0.0])
    axes = np.array([west, np.cross(west, u), u])
    center = (np.array(cube.shape[:0:-1]) - 1) / 2
    return axes, center, np.deg2rad(field["scale_arcsec"] / 3600)


def _state(rng, tables, dates, earth, d, mag):
    sl, cube, _, _, field = tables[rng.integers(len(tables))]
    _, first = np.unique(_nights(dates[sl]), return_index=True)
    slot = sl.start + rng.choice(first)
    axes, center, scale = _geometry(field, cube)
    ray = np.r_[rng.uniform(-center, center) * scale, 1.0] @ axes
    ray /= np.linalg.norm(ray)
    obs = earth[slot]
    dot = obs @ ray
    radial = (obs + ray * (np.sqrt(d * d - obs @ obs + dot * dot) - dot)) / d
    eps = np.deg2rad(23.4393)
    prograde = np.cross([0.0, -np.sin(eps), np.cos(eps)], radial)
    prograde /= np.linalg.norm(prograde)
    angle = np.deg2rad(rng.normal(0, 15))
    tang = np.cos(angle) * prograde + np.sin(angle) * np.cross(radial, prograde)
    return {
        "distance": d,
        "r": mag,
        "epoch": float(dates[slot]),
        "a": rng.uniform(250, 1000),
        "q": rng.uniform(65, 85),
        "sign": int(rng.choice([-1, 1])),
        "radial": radial.tolist(),
        "tangent": tang.tolist(),
    }


def _orbit(state, dates):
    a = state["a"]
    e = 1.0 - state["q"] / a
    e0 = state["sign"] * np.arccos((1 - state["distance"] / a) / e)
    m = e0 - e * np.sin(e0) + np.sqrt(GM / a**3) * (dates - state["epoch"]) / 365.25
    ecc = np.full_like(m, e0)
    for _ in range(8):
        ecc -= (ecc - e * np.sin(ecc) - m) / (1.0 - e * np.cos(ecc))
    if np.max(abs(ecc - e * np.sin(ecc) - m)) > 1e-10:
        raise ValueError("Orbit solver did not converge")
    u, v = np.asarray(state["radial"]), np.asarray(state["tangent"])
    x = a * (np.cos(ecc) - e)
    y = a * np.sqrt(1.0 - e * e) * np.sin(ecc)
    c = a * (np.cos(e0) - e) / state["distance"]
    s = a * np.sqrt(1.0 - e * e) * np.sin(e0) / state["distance"]
    return x[:, None] * (c * u - s * v) + y[:, None] * (s * u + c * v)


def _coordinates(tables, dates, earth, state):
    rel = _orbit(state, dates) - earth
    xy = np.full((len(dates), 2), np.nan)
    for sl, cube, sw, _, field in tables:
        axes, center, scale = _geometry(field, cube)
        ray = rel[sl] @ axes.T
        inside = (ray[:, 2] > 0) & (sw > 0)
        pix = ray[inside, :2] / ray[inside, 2, None] / scale + center
        pix[~((pix >= 0) & (pix < 2 * center)).all(axis=1)] = np.nan
        xy[sl][inside] = pix
    return xy


def _nights(dates):
    return np.floor(dates + 4.0 / 24.0).astype(np.int64)


def _cadence(tables):
    dates = np.concatenate([np.asarray(f["mjd"], float) for *_, f in tables])
    if np.ptp(dates) > 3652.5:
        raise ValueError("Pilot limited to ten years")
    return dates, _observer(dates)


def _placements(tables, rng, count):
    dates, earth = _cadence(tables)
    sigmas = np.concatenate(
        [
            seeing * np.sqrt(2) / (2.35482 * field["scale_arcsec"])
            for _, _, _, seeing, field in tables
        ]
    )
    radius = np.ceil(4 * sigmas).astype(int)
    positions = np.full((count, len(dates), 2), np.nan)
    states = []
    for i, (distance, mag) in enumerate((CELLS * 20)[:count]):
        for _ in range(100):
            state = _state(rng, tables, dates, earth, distance, mag)
            xy = _coordinates(tables, dates, earth, state)
            slots = np.isfinite(xy[:, 0])
            if not slots.any():
                continue
            prev = positions[:i, slots]
            if (
                (np.abs(prev - xy[slots]) <= (2 * radius[slots, None] + 1))
                .all(axis=2)
                .any()
            ):
                continue
            states.append(state)
            positions[i] = xy
            break
        else:
            raise ValueError(
                "No separated placements found. Reduce count or use larger maps."
            )
    return states, positions, sigmas, radius


def _draw(frame, x, y, amp, sigma, radius):
    a, b = int(x), int(y)
    ys = slice(max(0, b - radius), min(frame.shape[0], b + radius + 1))
    xs = slice(max(0, a - radius), min(frame.shape[1], a + radius + 1))
    patch = frame[ys, xs]
    ok = patch != INVALID
    yy, xx = np.ogrid[ys, xs]
    response = amp * np.exp(-0.5 * ((xx - x) ** 2 + (yy - y) ** 2) / sigma**2)
    patch[ok] = np.rint(np.clip(patch[ok] + 20.0 * response[ok], -100, 100)).astype(
        np.int8
    )


def _release(cube):
    if hasattr(mmap, "MADV_DONTNEED") and hasattr(cube._mmap, "madvise"):
        cube._mmap.madvise(mmap.MADV_DONTNEED)


def make(base, injected, truth, count=12):
    """Generate a new cache, writing the private answer separately."""
    base, injected, truth = (Path(x).resolve() for x in (base, injected, truth))
    if any(p in truth.parents or truth == p for p in (base, injected)):
        raise ValueError("Keep the answer key separate from both map sets")
    if (
        not 1 <= count <= 240
        or injected.exists()
        or truth.exists()
        or base in injected.parents
    ):
        raise ValueError("Need 1–240 cases and new, separate output paths")
    meta, tables, source = _load(base)
    if "answer_sha256" in meta or "parent_sha256" in meta:
        raise ValueError("Expected raw maps")
    injected.parent.mkdir(parents=True, exist_ok=True)
    truth.parent.mkdir(parents=True, exist_ok=True)
    if (
        shutil.disk_usage(injected.parent).free
        < sum(t[1].nbytes for t in tables) + 16 * 2**20
    ):
        raise OSError("Insufficient free space")
    seed = secrets.randbits(128)
    states, positions, sigmas, radius = _placements(
        tables, np.random.default_rng(seed), count
    )
    flux = 10 ** (0.4 * (25.0 - np.array([s["r"] for s in states])))
    with tempfile.TemporaryDirectory(dir=injected.parent) as tmp:
        for sl, cube, sw, _, field in tables:
            out = np.lib.format.open_memmap(
                Path(tmp) / (field["id"] + ".npy"),
                mode="w+",
                shape=cube.shape,
                dtype="i1",
            )
            for j, weight in enumerate(sw):
                slot = sl.start + j
                out[j] = cube[j]
                for i in np.flatnonzero(np.isfinite(positions[:, slot, 0])):
                    _draw(
                        out[j],
                        *positions[i, slot],
                        weight * flux[i],
                        sigmas[slot],
                        radius[slot],
                    )
                if (j + 1) % 32 == 0 or j + 1 == len(cube):
                    out.flush()
                    _release(out)
                    _release(cube)
            del out
        _save(truth, {"states": states, "seed": seed})
        _save(
            Path(tmp) / "maps.json",
            {**meta, "parent_sha256": source, "answer_sha256": _sha(truth)},
        )
        os.rename(tmp, injected)
    return {"injected": count, "answer_sha256": _sha(truth)}


def _pair(clean, injected, parents=None):
    m0, t0, h0 = _load(clean)
    m1, t1, h1 = _load(injected)
    if m0["fields"] != m1["fields"] or [t[1].shape for t in t0] != [
        t[1].shape for t in t1
    ]:
        raise ValueError("Unmatched maps, times or weights")
    if parents is None:
        if m1["parent_sha256"] != h0 or "parent_sha256" in m0 or "answer_sha256" in m0:
            raise ValueError("Wrong source maps")
    else:
        raw, _, hashes = parents
        if (
            m0["parent_sha256"] != hashes[0]
            or m1["parent_sha256"] != hashes[1]
            or not m0.get("method")
            or m0["method"] != m1["method"]
        ):
            raise ValueError("Different reductions")
        for (_, original, _, _, src), (_, cube, sw, _, field) in zip(
            raw, t0, strict=True
        ):
            if original.shape != cube.shape or any(
                field[k] != src[k] for k in src if k != "sw"
            ):
                raise ValueError("Reduction changed visit geometry")
            if (sw[_nights(np.asarray(field["mjd"])) % 4 == 0] > 0).any():
                raise ValueError("Reduced maps must omit reserved visits")
    return t0, t1, [h0, h1]


def _snapshot(base, injected, base_prep=None, injected_prep=None):
    if (base_prep is None) != (injected_prep is None):
        raise ValueError("Both reductions are required")
    pairs = {"raw": _pair(base, injected)}
    if base_prep is not None:
        pairs["prepared"] = _pair(base_prep, injected_prep, pairs["raw"])
    seal = {
        "schema": SCHEMA,
        "code": _sha(Path(__file__)),
        "maps": {name: pair[2] for name, pair in pairs.items()},
    }
    return seal, pairs


def freeze(base, injected, commitment, base_prep=None, injected_prep=None):
    seal, _ = _snapshot(base, injected, base_prep, injected_prep)
    _save(commitment, seal)
    return {"commitment_sha256": _sha(commitment), "maps": seal["maps"]}


def _sample(clean, injected, xy, sw):
    """Apply the same four-pixel support to both images."""
    ids = np.flatnonzero(np.isfinite(xy).all(axis=1))
    x, y = xy[ids].T
    a, b = x.astype(int), y.astype(int)
    terms = np.zeros((3, len(xy)))
    valid = np.ones(len(ids), bool)
    for dx in (0, 1):
        for dy in (0, 1):
            col, row = a + dx, b + dy
            v0, v1 = clean[row, col], injected[row, col]
            valid &= (v0 != INVALID) & (v1 != INVALID)
            k = 0.05 * sw * (1 - np.abs(x - col)) * (1 - np.abs(y - row))
            terms[0, ids] += k * v0
            terms[1, ids] += k * v1
    terms[2, ids[valid]] = sw**2
    terms[:, ids[~valid]] = 0.0
    return terms


def _stats(values):
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if not len(x):
        return None
    p10, med, p90 = np.percentile(x, [10, 50, 90]).tolist()
    return {"p10": p10, "median": med, "p90": p90}


def _summary(states, dates, terms, mask):
    nights = _nights(dates)
    rows = []
    for d, mag in CELLS:
        ids = [i for i, s in enumerate(states) if (s["distance"], s["r"]) == (d, mag)]
        if not ids:
            continue
        clean, inj, weight = terms[:, ids, :]
        hits = (weight > 0) & mask
        poses = hits.sum(axis=1)
        n_nights = np.array([len(np.unique(nights[ok])) for ok in hits])
        spans = np.array([np.ptp(dates[ok]) if ok.any() else 0 for ok in hits])
        scale = np.sqrt(weight[:, mask].sum(axis=1))
        scale[scale == 0] = np.nan
        bg = clean[:, mask].sum(axis=1) / scale
        measured = inj[:, mask].sum(axis=1) / scale
        delta = measured - bg
        rows.append(
            {
                "distance": d,
                "r": mag,
                "injected": len(ids),
                "measurable": int((poses > 0).sum()),
                "with_12_poses_10_nights_240_days": int(
                    ((poses >= 12) & (n_nights >= 10) & (spans >= 240)).sum()
                ),
                "poses": _stats(poses),
                "nights": _stats(n_nights),
                "snr_clean": _stats(bg),
                "snr_injected": _stats(measured),
                "snr_delta": _stats(delta),
                "delta_ge_8": int((delta >= 8).sum()),
                "injected_ge_8": int((measured >= 8).sum()),
                "delta_ge_9_5": int((delta >= 9.5).sum()),
                "injected_ge_9_5": int((measured >= 9.5).sum()),
            }
        )
    return rows


def measure(
    base, injected, commitment, truth, output, base_prep=None, injected_prep=None
):
    seal, pairs = _snapshot(base, injected, base_prep, injected_prep)
    if seal != json.loads(commitment.read_text()):
        raise ValueError("Maps or software changed after freeze")
    answer = truth.read_bytes()
    if (
        hashlib.sha256(answer).hexdigest()
        != json.loads((injected / "maps.json").read_text())["answer_sha256"]
    ):
        raise ValueError("Different answer key")
    states = json.loads(answer)["states"]
    if not 1 <= len(states) <= 240:
        raise ValueError("Expected 1–240 synthetic objects")
    raw = pairs["raw"][0]
    dates, earth = _cadence(raw)
    xy = np.stack([_coordinates(raw, dates, earth, s) for s in states])
    train = _nights(dates) % 4 != 0
    cells = {}
    for name, (left, right, _) in pairs.items():
        terms = np.zeros((3, len(states), len(dates)))
        for (sl, cube, sw, _, _), (_, other, *_) in zip(left, right, strict=True):
            for j, weight in enumerate(sw):
                slot = sl.start + j
                if weight > 0:
                    terms[:, :, slot] = _sample(cube[j], other[j], xy[:, slot], weight)
                if (j + 1) % 32 == 0 or j + 1 == len(cube):
                    _release(cube)
                    _release(other)
        cells[name + "_train"] = _summary(states, dates, terms, train)
        if name == "raw":
            cells["raw_holdout"] = _summary(states, dates, terms, ~train)
            cells["raw_all"] = _summary(states, dates, terms, np.ones(len(train), bool))
        del terms
    report = {
        "schema": SCHEMA,
        "commitment_sha256": _sha(commitment),
        "diagnostic": "forced_at_known_positions_only",
        "blind_recovery_measured": False,
        "injected": len(states),
        "frames": len(dates),
        "cells": cells,
    }
    _save(output, report)
    return report


def _synthetic(base):
    base.mkdir()
    dates = np.r_[59000.0 + np.arange(16), 59365.0 + np.arange(16)]
    field = {
        "id": "demo",
        "ra": 94.0,
        "dec": 23.0,
        "scale_arcsec": 2.024,
        "mjd": dates.tolist(),
        "sw": [0.05] * len(dates),
        "seeing_arcsec": 2.6,
    }
    _save(base / "maps.json", {"fields": [field]})
    rng = np.random.default_rng(9932)
    cube = rng.integers(-34, 35, size=(len(dates), 384, 384), dtype=np.int8)
    cube[:, :, 0:2] = INVALID
    np.save(base / "demo.npy", cube, allow_pickle=False)


def demo():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        base, injected, truth, seal = [
            tmp / f for f in ("base", "injected", "key.json", "seal.json")
        ]
        _synthetic(base)
        make(base, injected, truth)
        freeze(base, injected, seal)
        report = measure(base, injected, seal, truth, tmp / "summary.json")
        return {
            "synthetic": True,
            "blind_recovery_measured": False,
            "frames": report["frames"],
            "injected": report["injected"],
            "raw_train": report["cells"]["raw_train"],
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="action", required=True)
    subs.add_parser("demo")
    for name in ("make", "freeze", "measure"):
        p = subs.add_parser(name)
        p.add_argument("--base", type=Path, required=True)
        p.add_argument("--injected", type=Path, required=True)
        if name != "freeze":
            p.add_argument("--truth", type=Path, required=True)
        if name == "make":
            p.add_argument("--count", type=int, default=12)
        else:
            p.add_argument("--commitment", type=Path, required=True)
            p.add_argument("--base-prep", type=Path)
            p.add_argument("--injected-prep", type=Path)
        if name == "measure":
            p.add_argument("--output", type=Path, required=True)
    options = vars(parser.parse_args())
    command = {"make": make, "freeze": freeze, "measure": measure, "demo": demo}[
        options.pop("action")
    ]
    print(json.dumps(command(**options), allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
