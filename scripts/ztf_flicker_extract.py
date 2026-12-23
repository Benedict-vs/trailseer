"""Brightness series and spectra along every usable Starlink-2022 streak quadrant (docs/spec_flicker_check.md).
Writes data/ztf/flicker_spectra.pkl. `--limit N` for a timing/sanity run."""
import argparse, csv, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import map_coordinates, median_filter
from scipy.signal import welch

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import pipeline, stitch, streak  # noqa: E402

iers.conf.auto_download = False; iers.conf.auto_max_age = None
HALF, SKY, OFF, TRIM = 6, (10, 20), 28, 40
SETS = (("v2_quadrants_starlink2022.csv", ["manifest_starlink2022.csv"]),
        ("v2_quadrants_starlink2022c.csv", ["manifest_starlink2022c.csv", "manifest_starlink2022c_iwr.csv"]))


def psd(y: np.ndarray, dt: float, seg_s: float) -> tuple[np.ndarray, np.ndarray, int]:
    """As spectra.psd, but the median over segments (amendment 1: robust against a star in one segment)."""
    n = int(round(seg_s / dt)); f, P = welch(y, fs=1 / dt, nperseg=n, detrend="linear", average="median")
    return f[1:], P[1:], 0


def clip(y: np.ndarray) -> tuple[np.ndarray, int]:
    med = median_filter(y, 31, mode="nearest"); r = y - med
    bad = np.abs(r) > 5 * 1.4826 * np.median(np.abs(r))
    return np.where(bad, med, y), int(bad.sum())


def quadrant(row: dict) -> dict:
    warnings.simplefilter("ignore")
    out = dict(pass_id=row["pass_id"], ccd=row["ccd"], qid=row["qid"], error="")
    try:
        d = ROOT / row["dir"]; h = fits.getheader(d / row["sci"]); hm = fits.getheader(d / row["msk"])
        fs = pickle.load(open(d / f"framespectrum_v2_{row['name']}.pkl", "rb"))
        jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
        gain, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7))
        jd, c = stitch.track_icrs(row["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(row["tle1"], row["tle2"]))
        trk = stitch.quadrant_track(hm, jd, stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"])))
        sel, _ = stitch.select_mask(fits.getdata(d / row["msk"]), trk, 150.0)
        img = fits.getdata(d / row["sci"]).astype(float)
        g = streak.refine_geometry(img, streak.geometry_from_mask(sel), gain=gain, read_noise_e=rn)
        w0, w1 = fs.meta["s_window"]
        s = np.arange(w0, w1)[TRIM:-TRIM]; p = np.arange(-OFF - HALF, OFF + HALF + 1)
        x = g.centre[0] + s[:, None] * g.u[0] + p[None] * g.n[0]; y = g.centre[1] + s[:, None] * g.u[1] + p[None] * g.n[1]
        ny, nx = img.shape; near = np.abs(p) <= SKY[1]
        ok = ((x[:, near] >= 1) & (x[:, near] <= nx - 2) & (y[:, near] >= 1) & (y[:, near] <= ny - 2)).all(1)
        i0, i1 = np.flatnonzero(ok)[[0, -1]]; x, y = x[i0:i1 + 1], y[i0:i1 + 1]
        img = np.where(np.isfinite(img), img, np.nanmedian(img))
        B = map_coordinates(img, [y, x], order=3, mode="nearest")
        N = map_coordinates(np.random.default_rng(1).standard_normal(img.shape), [y, x], order=3, mode="nearest")
        sky = median_filter(np.median(B[:, (np.abs(p) >= SKY[0]) & (np.abs(p) <= SKY[1])], axis=1), 101, mode="nearest")
        on = np.abs(p) <= HALF
        F, nclip = clip((B[:, on] - sky[:, None]).sum(1))
        t = np.arange(len(F)) * fs.dt; tr = np.polyval(np.polyfit(t - t.mean(), F, 3), t - t.mean())
        if (tr <= 0).any(): raise ValueError("trend not positive")
        f, P, _ = psd(F / tr - 1, fs.dt, pipeline.SEG_S)
        Po = []
        for sg in (-1, 1):
            m = np.abs(p - sg * OFF) <= HALF
            Po.append(psd(clip(B[:, m].sum(1) - median_filter(B[:, m].sum(1), 101, mode="nearest"))[0] / tr, fs.dt, pipeline.SEG_S)[1])
        _, Pn, _ = psd(N[:, on].sum(1), fs.dt, pipeline.SEG_S)
        phot = 2 * fs.dt * np.mean((tr * gain + on.sum() * (sky * gain + rn ** 2)) / (tr * gain) ** 2)
        out.update(f=f, P=P, Poff2=np.array(Po), Pn=Pn, dt=fs.dt, sigma_px=fs.sigma_px, angle=fs.angle_deg, n=len(F), nclip=nclip,
                   phot=phot, dangle=g.angle_deg - fs.angle_deg, flux=(F / tr - 1).astype(np.float32), wob=fs.y.astype(np.float32), offset=int(i0),
                   trend_range=float(tr.max() / tr.min()), counts=float(np.median(tr) * gain), sky_e=float(np.median(sky) * gain))
    except Exception as e:
        out["error"] = f"{type(e).__name__}: {e}"
    return out


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--workers", type=int, default=8); a.add_argument("--limit", type=int, default=0); a = a.parse_args()
    rows = []
    for q, ms in SETS:
        M = {(r["pass_id"], r["ccd"], r["qid"]): r for m in ms for r in csv.DictReader(open(ROOT / "data/ztf" / m))}
        rows += [M[(r["pass_id"], r["ccd"], r["qid"])] for r in csv.DictReader(open(ROOT / "data/ztf" / q)) if r["usable"] == "True" and not r["error"]]
    if a.limit: rows = rows[::len(rows) // a.limit][:a.limit]
    with ProcessPoolExecutor(a.workers) as ex: R = list(ex.map(quadrant, rows, chunksize=2))
    bad = [r for r in R if r["error"]]; good = [r for r in R if not r["error"]]
    print(f"{len(R)} quadrants, {len(bad)} errors {[r['error'] for r in bad][:4]}; angle vs wobble analysis: max diff {max(abs(r['dangle']) for r in good):.4f} deg; clipped bins median {np.median([r['nclip'] for r in good]):.0f}")
    pickle.dump(good, open(ROOT / "data/ztf" / ("flicker_test.pkl" if a.limit else "flicker_spectra.pkl"), "wb"))
