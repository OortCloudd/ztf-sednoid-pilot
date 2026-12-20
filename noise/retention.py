"""Spatial response at known positions on paired, already filtered maps."""

import numpy as np

INVALID = -128
CELLS = tuple((d, mag) for mag in (22.0, 22.5, 23.0, 23.5) for d in (90, 120, 150))


def _stats(v):
    finite = v[np.isfinite(v)]
    if not len(finite):
        return None
    return dict(
        zip(("p10", "median", "p90"), np.percentile(finite, [10, 50, 90]).tolist())
    )


def palomar_night_id(mjd):
    return np.floor(mjd + 4 / 24).astype(int)


def _offsets():
    # An even number of 1x pixels preserves both phases, including the 2x origin.
    angles = np.arange(16) * np.pi / 8
    rings = [
        2
        * np.rint(r * np.array([np.cos(angles + theta), np.sin(angles + theta)]).T / 2)
        for r, theta in ((26, 0), (36, np.pi / 16), (42, 0))
    ]
    return np.vstack(([0, 0], *rings)).astype(np.int32)


OFFSETS = _offsets()
MIN_CONTROLS = 24
MIN_FRACTION = 0.85


def _weights(xy):
    """Linear weights on the same 4×4 stencil. The 2x cells are centred at 2i+0.5."""
    origin = 2 * np.floor((xy - 0.5) / 2).astype(int)
    phase = xy - origin
    grid = np.arange(4)
    native = np.maximum(1.0 - np.abs(phase[:, :, None] - grid), 0.0)
    coarse = np.maximum(1.0 - np.abs((phase[:, :, None] - 0.5) / 2 - grid // 2), 0.0)
    coeff = np.stack([native, coarse])
    return origin, coeff[:, :, 0, None, :] * coeff[:, :, 1, :, None]


def _sample(clean, injected, xy):
    """Return clean weighted sums, nominal squared weights and paired target deltas.

    Array shape is (objects, 49, 2) for the score and weight, (objects, 2) for delta.
    Pixel reads are local to one frame. Never sample the injected map at a control.
    """
    start, coeff = _weights(xy)
    origin = start[:, None, :] + OFFSETS
    inside = ((origin >= 0) & (origin + 3 < clean.shape[::-1])).all(axis=2)
    origin[~inside] = 0
    dx = np.arange(4)
    cols = origin[:, :, 0, None, None] + dx
    rows = origin[:, :, 1, None, None] + dx[:, None]
    raw = clean[rows, cols]
    altered = injected[rows[:, 0], cols[:, 0]]
    live = raw != INVALID
    live[:, 0] &= altered != INVALID
    # The native interpolator requires all four neighbours. Retain partial
    # coarse blocks and sum only their valid pixels, with the same mask for
    # before and after injection. An invalid target excludes all its controls.
    sub = np.floor(xy).astype(int) - start
    index = np.arange(len(xy))[:, None]
    for i in (0, 1):
        for j in (0, 1):
            inside &= live[
                index, np.arange(len(OFFSETS)), sub[:, 1, None] + j, sub[:, 0, None] + i
            ]
    inside &= inside[:, :1].copy()
    live &= inside[:, :, None, None]
    z = 0.05 * np.einsum("qnij,nkij->nkq", coeff, np.where(live, raw, 0))
    w = np.einsum("qnij,nkij->nkq", coeff**2, live)
    signal = np.where(live[:, 0], altered.astype(float) - raw[:, 0], 0)
    delta = 0.05 * np.einsum("qnij,nij->nq", coeff, signal)
    return z, w, delta


def measure(frames, states):
    """Stream (base, injected, xy, weight, MJD) records for training nights only.

    Input maps are signed bytes with a 0.05 step and -128 as missing.
    xy holds one projected (column, row) position for every injection.
    The weight is the square root of inverse variance. Pass the same
    visits and geometry to both methods.
    """
    n = len(states)
    if not 1 <= n <= 240 or any((s["d"], s["mag"]) not in CELLS for s in states):
        raise ValueError("Use one to 240 states in the supported cells")
    sums = np.zeros((n, len(OFFSETS), 2))
    weights = np.zeros_like(sums)
    support = np.zeros(sums.shape[:2])
    delta = np.zeros((n, 2))
    poses = []
    times = []
    for base, altered, xy, sw, mjd in frames:
        if (
            base.shape != altered.shape
            or base.ndim != 2
            or min(base.shape) < 4
            or base.dtype != np.int8
            or altered.dtype != np.int8
        ):
            raise ValueError("Need matching two-dimensional int8 planes")
        if np.shape(xy) != (n, 2) or not np.isfinite([sw, mjd]).all() or sw <= 0:
            raise ValueError("Bad visit")
        active = np.zeros(n, dtype=bool)
        selected = np.flatnonzero(
            ((xy >= 0) & (xy < np.array(base.shape[::-1]) - 1)).all(axis=1)
        )
        if len(selected):
            z, w, change = _sample(base, altered, xy[selected])
            sums[selected] += sw * z
            weights[selected] += sw**2 * w
            support[selected] += sw**2 * (w[:, :, 0] > 0)
            active[selected] = w[:, 0, 0] > 0
            delta[selected] += sw * change
        times.append(mjd)
        poses.append(active)
    if not times:
        raise ValueError("No visits")
    return _summarize(
        states, np.asarray(times), (sums, weights, support, delta, np.array(poses).T)
    )


def _summarize(states, dates, arrays):
    sums, weights, support, delta, poses = arrays
    nights = palomar_night_id(dates)
    count = poses.sum(axis=1)
    distinct = np.array([len(np.unique(nights[ok])) for ok in poses])
    span = np.array([np.ptp(dates[ok]) if ok.any() else 0.0 for ok in poses])
    covered = (count >= 12) & (distinct >= 10) & (span >= 240)
    denom = np.sqrt(weights)
    denom[denom == 0] = np.nan
    nominal = delta / denom[:, 0]
    controls = sums[:, 1:] / denom[:, 1:]
    good = (support[:, 1:] >= MIN_FRACTION * support[:, :1]) & np.isfinite(
        controls
    ).all(axis=2)
    n_ctrl = good.sum(axis=1)
    mad = np.full_like(delta, np.nan)
    std = np.full_like(delta, np.nan)
    for i in np.flatnonzero(n_ctrl >= MIN_CONTROLS):
        samples = controls[i, good[i]]
        mad[i] = 1.4826 * np.median(abs(samples - np.median(samples, axis=0)), axis=0)
        std[i] = np.std(samples, axis=0, ddof=1)
    mad[mad <= 0] = np.nan
    std[std <= 0] = np.nan
    calibrated = nominal / mad
    by_sd = nominal / std
    valid = np.isfinite(calibrated).all(axis=1) & np.isfinite(by_sd).all(axis=1)

    def aggregate(mask):
        pick = mask & valid
        ratio_mask = pick & (nominal[:, 0] > 0)

        def stats(values, which=pick):
            return _stats(values[which])

        def retention(values):
            subset = values[ratio_mask]
            return _stats(subset[:, 1] / subset[:, 0])

        return {
            "objects": int(mask.sum()),
            "calibrated": int(pick.sum()),
            "positive_1x": int(ratio_mask.sum()),
            "poses": stats(count, mask),
            "nights": stats(distinct, mask),
            "controls": stats(n_ctrl, mask),
            "noise_mad_1x": stats(mad[:, 0]),
            "noise_mad_2x": stats(mad[:, 1]),
            "nominal_delta_1x": stats(nominal[:, 0]),
            "nominal_delta_2x": stats(nominal[:, 1]),
            "calibrated_delta_1x": stats(calibrated[:, 0]),
            "calibrated_delta_2x": stats(calibrated[:, 1]),
            "retention_2x_over_1x_mad": retention(calibrated),
            "retention_2x_over_1x_sd": retention(by_sd),
            "wins_1x_mad": int((calibrated[pick, 0] > calibrated[pick, 1]).sum()),
            "wins_2x_mad": int((calibrated[pick, 1] > calibrated[pick, 0]).sum()),
        }

    return {
        "all": aggregate(np.ones(len(states), bool)),
        "covered": aggregate(covered),
        "cells": [
            {
                "distance": d,
                "r": r,
                **aggregate(np.array([(s["d"], s["mag"]) == (d, r) for s in states])),
            }
            for d, r in CELLS
        ],
    }
