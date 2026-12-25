"""Unfiltered brightness series of every usable Starlink-2022 streak quadrant and of strips beside it
(docs/spec_flicker_star_control.md). Nothing is filtered or clipped here: the streak sum and each strip sum are stored together
with their own sky, so that every treatment of the star control can be applied afterwards (scripts/ztf_flicker_stars.py).
Same rows, geometry and bins as ztf_flicker_extract.py. Writes data/ztf/flicker_series2.pkl. `--limit N` for a sanity run."""
import argparse, csv, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import map_coordinates, median_filter

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from ztf_flicker_extract import HALF, SETS, SKY, TRIM  # noqa: E402
from trailseer import stitch, streak  # noqa: E402

iers.conf.auto_download = False; iers.conf.auto_max_age = None
STRIPS = (-87, -74, -61, -48, -35, -28, -22, 22, 28, 35, 48, 61, 74, 87)     # px from the streak; +-28 = published position
KEEP_OUT = 14                                                                  # a strip's sky flanks stay this far from the streak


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
        s = np.arange(w0, w1)[TRIM:-TRIM]; m = max(STRIPS) + SKY[1] + 1; p = np.arange(-m, m + 1)
        x = g.centre[0] + s[:, None] * g.u[0] + p[None] * g.n[0]; y = g.centre[1] + s[:, None] * g.u[1] + p[None] * g.n[1]
        ny, nx = img.shape; inside = (x >= 1) & (x <= nx - 2) & (y >= 1) & (y <= ny - 2)
        ok = inside[:, np.abs(p) <= SKY[1]].all(1)                              # same rows as the published extraction
        i0, i1 = np.flatnonzero(ok)[[0, -1]]; x, y, inside = x[i0:i1 + 1], y[i0:i1 + 1], inside[i0:i1 + 1]
        img = np.where(np.isfinite(img), img, np.nanmedian(img))
        B = map_coordinates(img, [y, x], order=3, mode="nearest")
        N = map_coordinates(np.random.default_rng(1).standard_normal(img.shape), [y, x], order=3, mode="nearest")

        def aperture(c0: float) -> tuple[np.ndarray, np.ndarray, float]:
            """Sum over the +-HALF px aperture at c0, its sky per pixel (101-bin running median of the flanks), share of bins on the chip."""
            on = np.abs(p - c0) <= HALF; fl = (np.abs(p - c0) >= SKY[0]) & (np.abs(p - c0) <= SKY[1]) & ((np.abs(p) > KEEP_OUT) | (c0 == 0))
            sky = median_filter(np.median(B[:, fl], axis=1), 101, mode="nearest")
            return B[:, on].sum(1), sky, float(inside[:, on | fl].all(1).mean())

        R0, sky0, _ = aperture(0.0); A = [aperture(c0) for c0 in STRIPS]
        out.update(dt=fs.dt, sigma_px=fs.sigma_px, angle=fs.angle_deg, dangle=g.angle_deg - fs.angle_deg, n=len(R0), offset=int(i0), gain=gain, rn=rn, npix=2 * HALF + 1,
                   R0=R0.astype(np.float32), sky0=sky0.astype(np.float32), R=np.array([a[0] for a in A], np.float32), sky=np.array([a[1] for a in A], np.float32),
                   on_chip=np.array([a[2] for a in A]), noise=N[:, np.abs(p) <= HALF].sum(1).astype(np.float32), wob=fs.y.astype(np.float32))
    except Exception as e:
        out["error"] = f"{type(e).__name__}: {e}"
    return out


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--workers", type=int, default=3); a.add_argument("--limit", type=int, default=0); a = a.parse_args()
    rows = []
    for q, ms in SETS:
        M = {(r["pass_id"], r["ccd"], r["qid"]): r for m in ms for r in csv.DictReader(open(ROOT / "data/ztf" / m))}
        rows += [M[(r["pass_id"], r["ccd"], r["qid"])] for r in csv.DictReader(open(ROOT / "data/ztf" / q)) if r["usable"] == "True" and not r["error"]]
    if a.limit: rows = rows[::len(rows) // a.limit][:a.limit]
    with ProcessPoolExecutor(a.workers) as ex: R = list(ex.map(quadrant, rows, chunksize=2))
    bad = [r for r in R if r["error"]]; good = [r for r in R if not r["error"]]
    nv = np.array([(r["on_chip"] > .98).sum() for r in good])
    print(f"{len(R)} quadrants, {len(bad)} errors {[r['error'] for r in bad][:4]}; strips on the chip per quadrant: median {np.median(nv):.0f}, min {nv.min()}, share with all {len(STRIPS)}: {np.mean(nv == len(STRIPS)):.2f}")
    pickle.dump(good, open(ROOT / "data/ztf" / ("flicker_series2_test.pkl" if a.limit else "flicker_series2.pkl"), "wb"))
