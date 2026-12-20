"""NumPy experiment for correcting recurring residuals in a time series."""

from __future__ import annotations

import os

import numpy as np


def _season_scales(weight):
    """Clip the largest totals until no season carries more than one quarter."""
    if weight.size < 5:
        return np.ones_like(weight)
    # If k seasons saturate at X then X = (sum(rest) + k X) / 4.
    ordered = np.sort(weight)
    for k in range(1, 4):
        ceiling = ordered[:-k].sum() / (4 - k)
        if ceiling >= ordered[-k - 1]:
            return np.minimum(1.0, ceiling / weight)
    raise ArithmeticError("Cannot cap season weights")


def _cadence(t, night, band, sensitivity):
    # All arrays contain only active exposures in chronological order.
    first = []
    slots = np.empty(len(t), dtype=int)
    last = {}
    for i, key in enumerate(zip(night, band, strict=True)):
        b = last.get(key)
        if b is None or t[i] - t[first[b]] > 90 / 1440:
            b = len(first)
            first.append(i)
            last[key] = b
        slots[i] = b
    mass = np.bincount(slots, weights=sensitivity**2)
    times = np.bincount(slots, weights=t * sensitivity**2) / mass
    order = np.argsort(times)
    seasons = np.empty_like(order)
    seasons[order] = np.cumsum(np.r_[False, np.diff(times[order]) >= 45])
    limited = np.minimum(mass, 3 * np.median(mass)) if len(mass) >= 4 else mass
    totals = np.bincount(seasons, weights=limited)
    adjusted = limited * _season_scales(totals)[seasons]
    factors = np.sqrt(adjusted / mass)[slots]

    schedules = []
    for colour in np.unique(band):
        ids = np.flatnonzero(band == colour)
        distinct = np.unique(slots[ids])
        season_ids = np.unique(seasons[distinct])
        if len(season_ids) < 3 or np.ptp(times[distinct]) < 700:
            continue
        windows = []
        for s in season_ids:
            rows = ids[seasons[slots[ids]] == s]
            starts = np.r_[0, 1 + np.flatnonzero(np.diff(slots[rows]))]
            windows.append((rows, starts))
        if len(distinct) - min(len(start) for _, start in windows) >= 30:
            schedules.append(windows)
    return factors, schedules, len(first), len(totals)


def _persistent(tile, night_starts, nights, cutoff):
    above = np.abs(tile) >= cutoff
    hit = np.logical_or.reduceat(above, night_starts, axis=0)
    first = nights[hit.argmax(axis=0)]
    last = nights[::-1][hit[::-1].argmax(axis=0)]
    return (hit.sum(axis=0) >= 3) & (last - first >= 15)


def _static(tile, night_starts, nights):
    bad = _persistent(tile, night_starts, nights, 4.5)
    core = _persistent(tile, night_starts, nights, 4.9)
    if core.any():
        padded = np.pad(core, 1)
        for i in range(3):
            for j in range(3):
                bad |= padded[i : i + core.shape[0], j : j + core.shape[1]]
    return bad


def _season_stats(data, sensitivity, ids, starts):
    """Sufficient statistics of short exposure groups in a single season."""
    a = data[ids]
    s = sensitivity[ids, None, None]
    present = np.isfinite(a)
    a[~present] = 0
    z = np.add.reduceat(a * s, starts, axis=0)
    w = np.add.reduceat(present * s**2, starts, axis=0)
    power = np.divide(z**2, w, out=np.zeros_like(z), where=w > 0)
    return np.stack((z.sum(0), w.sum(0), power.sum(0), (w > 0).sum(0)))


def _correct(data, sensitivity, schedules):
    for windows in schedules:
        values = [_season_stats(data, sensitivity, *win) for win in windows]
        for i, (ids, _) in enumerate(windows):
            # Sum the other seasons directly to exclude the current one
            # even in the presence of a large outlier in that season.
            z, w, power, count = sum(v for j, v in enumerate(values) if j != i)
            reference = np.divide(
                z, w, out=np.zeros_like(z), where=(count >= 30) & (w > 0)
            )
            chi2 = np.maximum(0, power - reference * z)
            n = np.maximum(count, 1)
            var = chi2 / n
            noisy = (count >= 20) & (var > 1 + 2 * np.sqrt(2 / n))
            scale = np.sqrt(np.where(noisy, var, 1.0))
            data[ids] = (data[ids] - sensitivity[ids, None, None] * reference) / scale


def _file(array):
    while array is not None:
        if isinstance(array, np.memmap):
            return array.filename
        array = getattr(array, "base", None)
    return None


def clean_training_maps(
    samples,
    mjd,
    bands,
    inv_sigma,
    held_out,
    destination,
    *,
    memory_mib=64,
    mask_persistent=True,
):
    """Write normalized training samples and return the corrected sensitivities.

    samples and destination are disjoint floating-point arrays, possibly
    file-backed, of shape (exposure, y, x). Invalid samples are NaN. Supply
    UTC modified Julian dates, filter labels, inverse flux uncertainties
    and a Boolean mask of complete reserved nights. The caller owns the
    destination and must discard it on error. No file or network access
    is needed for standard in-memory arrays.
    """
    if not isinstance(samples, np.ndarray) or not isinstance(destination, np.ndarray):
        raise TypeError("Expected array or memmap input and output")
    if (
        samples.ndim != 3
        or samples.shape != destination.shape
        or min(samples.shape) < 1
    ):
        raise ValueError("Expected matching nonempty three-dimensional maps")
    if any(a.dtype not in (np.float32, np.float64) for a in (samples, destination)):
        raise TypeError("Expected float32 or float64 normalized samples")
    src, out = _file(samples), _file(destination)
    if np.may_share_memory(samples, destination) or (
        src is not None and out is not None and os.path.samefile(src, out)
    ):
        raise ValueError("Input and output must be independent")
    if not destination.flags.writeable:
        raise ValueError("Read-only destination")
    if not isinstance(memory_mib, int) or memory_mib < 1:
        raise ValueError("Expected a positive integer workspace in MiB")
    n, h, width = samples.shape
    dates = np.asarray(mjd, dtype=float)
    colours = np.asarray(bands)
    sw = np.asarray(inv_sigma, dtype=float)
    reserve = np.asarray(held_out)
    if any(a.shape != (n,) for a in (dates, colours, sw, reserve)):
        raise ValueError("Expected one metadata record per exposure")
    if reserve.dtype != np.bool_ or not np.isfinite(dates).all():
        raise ValueError("Expected a Boolean reservation mask and finite dates")
    if not np.isfinite(sw).all() or (sw < 0).any():
        raise ValueError("Invalid inverse uncertainty")
    nights = np.floor(dates + 4 / 24).astype(np.int64)
    if np.intersect1d(nights[reserve], nights[~reserve]).size:
        raise ValueError("Entire observing nights must be reserved together")
    ids = np.flatnonzero((sw > 0) & ~reserve)
    if not len(ids):
        raise ValueError("No training visits")
    ids = ids[np.argsort(dates[ids], kind="stable")]
    labels = colours[ids]
    if labels.dtype.kind == "O" and all(isinstance(x, str) for x in labels):
        labels = labels.astype(str)
    if (
        labels.dtype.kind not in "US"
        or (np.char.str_len(np.char.strip(labels)) == 0).any()
    ):
        raise ValueError("Use nonempty filter names")
    labels = np.char.strip(labels)
    sensitivity = sw[ids]
    factors, schedules, bins, seasons = _cadence(
        dates[ids], nights[ids], labels, sensitivity
    )
    if not np.isfinite(factors).all() or (factors <= 0).any():
        raise ValueError("Ill-conditioned weights")
    weights = np.zeros(n)
    weights[ids] = sensitivity * factors
    unique, starts = np.unique(nights[ids], return_index=True)

    # Bound NumPy tile storage independently of image area. A single-pixel
    # halo supports dilation even when a source crosses a tile boundary.
    bytes_per_pixel = 64 * len(ids) + 64 * seasons + 512
    area = memory_mib * 2**20 // bytes_per_pixel
    if area < 9:
        raise ValueError("Workspace too small for one tile")
    side = int(np.sqrt(area)) - 2
    count = 0
    excluded = np.flatnonzero(weights == 0)
    for y in range(0, h, side):
        for x in range(0, width, side):
            top, left = max(0, y - 1), max(0, x - 1)
            bottom, right = min(h, y + side), min(width, x + side)
            block = samples[ids, top : bottom + 1, left : right + 1].astype(
                np.float64, copy=False
            )
            block[~np.isfinite(block)] = np.nan
            region = (slice(y - top, bottom - top), slice(x - left, right - left))
            data = block[(slice(None), *region)]
            if mask_persistent:
                bad = _static(block, starts, unique)[region]
                count += int(bad.sum())
                data[:, bad] = np.nan
            _correct(data, sensitivity, schedules)
            data *= factors[:, None, None]
            destination[ids, y:bottom, x:right] = data
            destination[excluded, y:bottom, x:right] = np.nan
            del data, block
    return weights, {
        "active": len(ids),
        "bins": bins,
        "seasons": seasons,
        "corrected_bands": len(schedules),
        "static_pixels": count,
        "tile_side": side,
    }
