"""Compare two sampling grids in an independent synthetic shift-and-stack experiment."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from itertools import product

import numpy as np


@dataclass(frozen=True)
class Peak:
    """The highest local contrast before applying the reporting threshold."""

    motion: tuple[int, int, int]
    center_yx: tuple[float, float]
    contrast: float
    trials: int
    selected: bool


def catalogue():
    """A bank of toy paths parameterized by two slopes and a periodic term."""
    time = np.arange(-5, 6)
    wobble = np.array([-2, 1, 3, -2, 2, 0, 1, 3, -2, 2, -3])
    return {
        (vy, vx, a): 2 * np.column_stack((vy * time, vx * time + a * wobble))
        for vy, vx, a in product(range(-2, 3), range(-2, 3), range(3))
    }


def _pool(maps, step):
    if step == 1:
        return maps
    n, h, w = maps.shape
    return maps.reshape(n, h // 2, 2, w // 2, 2).sum(axis=(2, 4))


def _aligned_sum(maps, path, margin):
    """Each output position has full coverage in every subepoch."""
    _, h, w = maps.shape
    size_y, size_x = h - 2 * margin, w - 2 * margin
    total = np.zeros((size_y, size_x))
    for image, (dy, dx) in zip(maps, path, strict=True):
        y, x = margin + dy, margin + dx
        total += image[y : y + size_y, x : x + size_x]
    return total


def search(maps, reference, bank, *, step, threshold=6.0):
    """Search over both location and motion without a single-image cut.

    reference is an independent source-free cube with the same noise law.
    Each path has its own calibration after pooling and stacking. The
    resulting contrast is a local score, not a global false-alarm rate.
    """
    maps = np.asarray(maps, dtype=float)
    reference = np.asarray(reference, dtype=float)
    if step not in (1, 2) or not bank or not np.isfinite(threshold):
        raise ValueError("Need a valid step, bank and threshold")
    if maps.ndim != 3 or maps.shape != reference.shape:
        raise ValueError("Expected two matching (epoch, y, x) cubes")
    n, h, w = maps.shape
    if (
        not n
        or h % 2
        or w % 2
        or not np.isfinite(maps).all()
        or not np.isfinite(reference).all()
    ):
        raise ValueError("Need finite, even-sized maps")
    paths = {key: np.asarray(path) for key, path in bank.items()}
    for path in paths.values():
        if path.shape != (n, 2) or path.dtype.kind not in "iu" or np.any(path % 2):
            raise ValueError("Provide even integer pixel shifts at every epoch")
        if np.any(path >= min(h, w) / 2) or np.any(path <= -(min(h, w) / 2)):
            raise ValueError("No common interior")
    margin = max(int(np.abs(path).max()) for path in paths.values()) // step
    science = _pool(maps, step)
    blank = _pool(reference, step)
    best = None
    for key, path in paths.items():
        offsets = path // step
        background = _aligned_sum(blank, offsets, margin)
        sigma = background.std()
        if sigma <= 0 or not np.isfinite(sigma):
            raise ValueError("Cannot calibrate a constant or invalid background")
        signal = _aligned_sum(science, offsets, margin)
        score = (signal - background.mean()) / sigma
        peak = float(score.max())
        if best is None or peak > best[0]:
            index = np.unravel_index(score.argmax(), score.shape)
            center = tuple(float((i + margin) * step + (step - 1) / 2) for i in index)
            best = peak, key, center
    peak, key, center = best
    return Peak(key, center, peak, len(bank) * score.size, peak >= threshold)


def _background(rng, n, size):
    """Correlate neighboring pixels by a separable [1, 2, 1] smoothing."""
    x = rng.normal(size=(n, size + 2, size + 2))
    y = x[:, :-2] + 2 * x[:, 1:-1] + x[:, 2:]
    return (y[:, :, :-2] + 2 * y[:, :, 1:-1] + y[:, :, 2:]) / 6


def make_scene(bank, motion, *, seed=47, amplitude=3.4):
    """Only this generator sees which motion to inject."""
    rng = np.random.default_rng(seed)
    path = bank[motion]
    reference = _background(rng, len(path), 112)
    blank = _background(rng, len(path), 112)
    images = blank.copy()
    y, x = np.ogrid[:112, :112]
    for frame, (dy, dx) in zip(images, path, strict=True):
        r2 = (y - 54 - dy) ** 2 + (x - 58 - dx) ** 2
        frame += amplitude * np.exp(-r2 / (2 * 1.05**2))
    return images, reference, blank


def demo():
    bank = catalogue()
    images, ref, blank = make_scene(bank, (1, -1, 1))
    shuffled = np.random.default_rng(901).permutation(len(images))
    scenes = {
        "injected": (images, ref),
        "no_source": (blank, ref),
        "shuffled": (images[shuffled], ref[shuffled]),
    }
    return {
        name: {
            f"step_{step}": asdict(search(scene, calibration, bank, step=step))
            for step in (1, 2)
        }
        for name, (scene, calibration) in scenes.items()
    }


if __name__ == "__main__":
    print(json.dumps(demo(), indent=2, allow_nan=False))
