"""Is the fitted streak position pulled by where the streak sits inside a pixel? (exploratory; docs/noise_floor.md)
Per Starlink-2022 quadrant: the cached position series, high-passed, against the sub-pixel phase of the streak centre along the
columns (x) and rows (y) of the detector. A bias g(phase) along each axis moves the cross-track position by n_x g(x) + n_y g(y).
Fits odd (sin) and even (cos) terms per quadrant; null = the same with the phases taken from a shifted copy of the series."""
import csv, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import uniform_filter1d

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import pipeline, quality as Q, stitch, streak, ztf  # noqa: E402

iers.conf.auto_download = False; iers.conf.auto_max_age = None
SETS = (("v2_quadrants_starlink2022.csv", ["manifest_starlink2022.csv"]), ("v2_quadrants_starlink2022c.csv", ["manifest_starlink2022c.csv", "manifest_starlink2022c_iwr.csv"]))


def design(x: np.ndarray, y: np.ndarray, n: np.ndarray) -> np.ndarray:
    c = []
    for q, k in ((x, n[0]), (y, n[1])):
        for h in (1, 2): c += [k * np.sin(2 * np.pi * h * q), k * np.cos(2 * np.pi * h * q)]
    return np.array(c).T


def job(m: dict) -> dict | None:
    warnings.simplefilter("ignore")
    try:
        d = ROOT / m["dir"]; fs = pickle.load(open(d / f"framespectrum_v2_{m['name']}.pkl", "rb")); h = fits.getheader(d / m["sci"]); jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
        jd, c = stitch.track_icrs(m["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(m["tle1"], m["tle2"])); trk = stitch.quadrant_track(fits.getheader(d / m["msk"]), jd, stitch.shift_track(c, float(m["dlon_deg"]), float(m["dlat_deg"])))
        sel, _ = stitch.select_mask(fits.getdata(d / m["msk"]), trk, 150.0); img = fits.getdata(d / m["sci"]).astype(float); g = streak.refine_geometry(img, streak.geometry_from_mask(sel), gain=float(h.get("GAIN", 6.0)), read_noise_e=float(h.get("READNOI", 8.7)))
        s = fs.meta["s_bins"]; w0, w1 = fs.meta["s_window"]; s = s[(s >= w0) & (s < w1)]; k = (len(s) - fs.n_samples) // 2; s = s[pipeline.TRIM:pipeline.TRIM + fs.n_samples] if len(s) >= pipeline.TRIM + fs.n_samples else s[k:k + fs.n_samples]
        mu = fs.y / ztf.ZTF_PIXSCALE; X = g.centre[0] + s * g.u[0] + mu * g.n[0]; Y = g.centre[1] + s * g.u[1] + mu * g.n[1]; hp = lambda v: v - uniform_filter1d(v, 15, axis=0); r = hp(mu); A = hp(design(X, Y, g.n)); fit = lambda A, r: np.linalg.lstsq(A, r, rcond=None)[0]
        b = fit(A, r); j = len(r) // 2; Xn, Yn = g.centre[0] + s * g.u[0] + np.roll(mu, j) * g.n[0], g.centre[1] + s * g.u[1] + np.roll(mu, j) * g.n[1]; An = hp(design(Xn, Yn, g.n)); bn = fit(An, r)
        a = abs(fs.angle_deg) % 90; return dict(b=b, var=r.var(), gain=1 - (r - A @ b).var() / r.var(), gain_null=1 - (r - An @ bn).var() / r.var(), n=g.n, angle=min(a, 90 - a), sig=fs.sigma_px, ccd=m["ccd"], qid=m["qid"], pass_id=m["pass_id"], amp=float(np.nanmedian(fs.meta["amp"])), N=len(r))
    except Exception as e:
        return dict(error=f"{type(e).__name__}: {e}")


if __name__ == "__main__":
    J = []
    for qf, ms in SETS:
        M = {(r["pass_id"], r["ccd"], r["qid"]): r for m in ms for r in csv.DictReader(open(D / m))}; J += [M[(r["pass_id"], r["ccd"], r["qid"])] for r in csv.DictReader(open(D / qf)) if r["usable"] == "True" and not r["error"]]
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(job, J, chunksize=8))
    G = [r for r in R if "error" not in r]; print(f"{len(J)} quadrants, {len(J) - len(G)} errors {[r['error'] for r in R if 'error' in r][:3]}"); pickle.dump(G, open(D / "pixel_phase.pkl", "wb"))
    B = np.array([r["b"] for r in G]); n = np.array([r["n"] for r in G]); a = np.array([r["angle"] for r in G]); g = np.array([r["gain"] for r in G]); g0 = np.array([r["gain_null"] for r in G]); lab = [f"{ax} {t}{h}" for ax in "xy" for h in (1, 2) for t in ("sin", "cos")]
    w = np.repeat(n ** 2, 4, axis=1)                   # an axis is well measured only if the cross-track direction has a component along it
    m = (B * w).sum(0) / w.sum(0); se = np.array([np.std([(B[i, k] * w[i, k]).sum() / w[i, k].sum() for i in np.random.default_rng(k).integers(0, len(B), (400, len(B)))]) for k in range(8)])
    print("common bias [px]:", "; ".join(f"{l} {x:+.4f}±{e:.4f}" for l, x, e in zip(lab, m, se)))
    for lo, hi in ((0, 5), (5, 10), (10, 20), (20, 30), (30, 46)):
        k = (a >= lo) & (a < hi); print(f"angle {lo}-{hi}: {k.sum()} quadrants, share of the fast jitter explained by pixel phase {np.median(g[k]):.3f} (null {np.median(g0[k]):.3f}); amplitude of the first harmonic {np.median(np.hypot(*(B[k][:, i] * abs(n[k][:, i // 4]) for i in (0, 1)))):.4f} (x), {np.median(np.hypot(*(B[k][:, i] * abs(n[k][:, 1]) for i in (4, 5)))):.4f} px (y)")
