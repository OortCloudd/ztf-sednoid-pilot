"""Projection géométrique depuis les manifestes de production. Aucun pixel lu."""

import argparse
import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from scipy.interpolate import CubicSpline
from scipy.special import ndtri
from scipy.stats import qmc

iers.conf.auto_download = False


def vec(ra, dec):
    c, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.stack((np.cos(c) * np.cos(d), np.sin(c) * np.cos(d), np.sin(d)), axis=-1)


def simulate(index, folder, *, orbit=(300.0, 80.0), power=7, cap=2):
    """Return one conditional sensitivity estimate per pair, starting quadrant and distance."""
    r = (
        pd.read_csv(index, usecols=["quad", "manifest_sha"])
        .sort_values("quad")
        .reset_index(drop=True)
    )
    if (
        not 2 <= len(r) <= 300
        or r.quad.duplicated().any()
        or not 1 <= power <= 8
        or not 1 <= cap <= 5
    ):
        raise ValueError("Need 2–300 distinct inputs and bounded sampling")
    if not (60 <= orbit[1] <= 90 and 200 <= orbit[0] <= 2000):
        raise ValueError("Unsupported orbit")
    tgrid = np.arange(58000, 61500, 2)
    earth = CubicSpline(
        tgrid,
        get_body_barycentric("earth", Time(tgrid, format="mjd", scale="utc"))
        .xyz.to_value("au")
        .T,
    )
    mu = 39.4769264
    pole = np.array([0.0, -np.sin(0.40909), np.cos(0.40909)])
    geo = []
    meta = []
    for row in r.itertuples():
        if not re.fullmatch(r"ztf_f[0-9]{6}_c[0-9]{2}_q[1-4]", row.quad):
            raise ValueError("Invalid quadrant")
        f = folder / (row.quad + ".parquet")
        if hashlib.sha256(f.read_bytes()).hexdigest() != row.manifest_sha:
            raise ValueError("Manifest mismatch")
        m = pd.read_parquet(f).sort_values("mjd")
        if (
            not 1 <= len(m) <= 2048
            or m.filefracday.duplicated().any()
            or not m.mjd.between(58000, 61498).all()
            or not m.filtercode.isin(["zr", "zg"]).all()
            or not m.maglimit.between(10, 30).all()
        ):
            raise ValueError("Invalid cadence")
        for col in [
            "crval1",
            "crval2",
            "ra1",
            "dec1",
            "ra2",
            "dec2",
            "ra3",
            "dec3",
            "ra4",
            "dec4",
        ]:
            if not np.isfinite(m[col]).all():
                raise ValueError("Invalid geometry")
        ra, dec = m.crval1.median(), m.crval2.median()
        night = np.floor(m.mjd.values + 4 / 24)
        c = vec(
            m[["ra1", "ra2", "ra3", "ra4"]].values,
            m[["dec1", "dec2", "dec3", "dec4"]].values,
        )
        edge = np.cross(c, np.roll(c, -1, axis=1))
        edge *= np.sign((edge * c.mean(1, keepdims=True)).sum(2, keepdims=True))
        w = (
            np.where(m.filtercode == "zr", 1.0, 0.6) * 10 ** (0.4 * (m.maglimit - 21))
        ) ** 2
        geo.append(
            (
                edge,
                w.values,
                earth(m.mjd.values),
                night,
                m.mjd.values,
                m.filefracday.values,
            )
        )
        meta.append(
            (
                ra,
                dec,
                len(np.unique(night)),
                np.unique(night, return_counts=True)[1].max() / len(night),
            )
        )
    r[["ra", "dec", "nuits", "part_nuit_max"]] = meta
    co = SkyCoord(r.ra, r.dec, unit="deg")
    r["b"] = co.galactic.b.deg
    r["beta"] = co.barycentrictrueecliptic.lat.deg
    cen = vec(r.ra.values, r.dec.values)
    rows = []
    for i, row in enumerate(r.itertuples()):
        rand = qmc.Sobol(5, scramble=True, seed=8711 + i).random_base2(power)
        d = np.repeat([90.0, 120.0, 150.0], len(rand))
        n = len(d)
        g = np.tile(rand, (3, 1))
        night = geo[i][3]
        _, ind = np.unique(night, return_index=True)
        t0 = geo[i][4][ind[(g[:, 0] * len(ind)).astype(int)]]
        u = vec(
            row.ra + (g[:, 1] - 0.5) * 0.8 / np.cos(np.deg2rad(row.dec)),
            row.dec + (g[:, 2] - 0.5) * 0.8,
        )
        e0 = earth(t0)
        dot = (u * e0).sum(1)
        radius = np.sqrt(dot**2 + d**2 - (e0 * e0).sum(1)) - dot
        x = e0 + radius[:, None] * u
        radial = x / d[:, None]
        east = np.cross(pole, radial)
        east /= np.linalg.norm(east, axis=1)[:, None]
        tilt = ndtri(g[:, 3])[:, None] * np.deg2rad(15)
        tang = np.cos(tilt) * east + np.sin(tilt) * np.cross(radial, east)
        a, q = orbit
        vt = np.sqrt(mu * q * (2 - q / a)) / d
        vr = np.sqrt(np.maximum(mu * (2 / d - 1 / a) - vt**2, 0)) * np.where(
            g[:, 4] < 0.5, -1.0, 1.0
        )
        v = vt[:, None] * tang + vr[:, None] * radial
        acc = -mu * radial / d[:, None] ** 2
        jerk = -mu * (v - 3 * vr[:, None] * radial) / d[:, None] ** 3

        def hits(k, t0=t0, x=x, v=v, acc=acc, jerk=jerk):
            ed, w, obs, night, mjd, ff = geo[k]
            t = (mjd[None, :, None] - t0[:, None, None]) / 365.25
            rho = (
                x[:, None, :]
                + t
                * (v[:, None, :] + t * (acc[:, None, :] / 2 + t * jerk[:, None, :] / 6))
                - obs
            )
            inside = np.ones(rho.shape[:2], bool)
            for side in range(4):
                inside &= np.einsum("nfi,fi->nf", rho, ed[:, side]) > 0
            ii, jj = np.nonzero(inside)
            return pd.DataFrame(
                {"it": ii, "ff": ff[jj], "w": w[jj], "night": night[jj], "k": k}
            )

        A = hits(i)
        for k in np.where(np.linalg.norm(cen - cen[i], axis=1) < np.deg2rad(1.6))[0]:
            if k == i:
                continue
            B = hits(k)
            df = (
                pd.concat([A, B], ignore_index=True)
                .sort_values("w", ascending=False)
                .drop_duplicates(["it", "ff"])
            )
            # Cap exposures per night across both detectors after deduplication.
            df = df[df.groupby(["it", "night"]).cumcount() < cap]
            by = df.groupby(["it", "k"]).w.sum()
            W = by.groupby(level=0).sum().reindex(range(n), fill_value=0).values
            best = by.groupby(level=0).max().reindex(range(n), fill_value=0).values
            score = 21 + 1.25 * np.log10(W.clip(1e-6)) + 2.5 * np.log10(5 / 9.5)
            gain = 1.25 * np.log10(W.clip(1e-6) / best.clip(1e-6))
            for j in (90, 120, 150):
                a0, b0 = sorted([i, k])
                rows.append(
                    {
                        "A": r.quad[a0],
                        "B": r.quad[b0],
                        "centre": row.quad,
                        "ua": j,
                        "median_limit": np.median(score[d == j]),
                        "lower_quartile": np.percentile(score[d == j], 25),
                        "gain02": (gain[d == j] >= 0.2).mean(),
                        "n23": (score[d == j] >= 23).mean(),
                        "n235": (score[d == j] >= 23.5).mean(),
                    }
                )

    if not rows:
        raise ValueError("No close pair")
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("index", type=Path)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--cap", type=int, default=2)
    p.add_argument("--power", type=int, default=7)
    p.add_argument(
        "--orbit", type=float, nargs=2, metavar=("A", "Q"), default=(300.0, 80.0)
    )
    args = p.parse_args()
    result = simulate(
        args.index, args.folder, orbit=args.orbit, cap=args.cap, power=args.power
    )
    result.to_csv(args.output, mode="x", index=False)


if __name__ == "__main__":
    main()
