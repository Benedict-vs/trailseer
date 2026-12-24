"""Streak brightness and eight star-control strips for the OneWeb quadrants (docs/prereg_oneweb_flicker.md).
Default is BLIND: the streak's own brightness series is dropped before anything is stored; only the strips beside it, the slow
trend, the photon noise and noise realisations are written (data/ztf/oneweb_flicker_blind.pkl). `--unblind` keeps the streak
series (data/ztf/oneweb_flicker.pkl) and must not be run before the pre-registration is committed."""
import argparse, csv, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import map_coordinates, median_filter

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from ztf_flicker_extract import HALF, SKY, TRIM  # noqa: E402
from trailseer import stitch, streak  # noqa: E402

STRIPS = (-61, -48, -35, -22, 22, 35, 48, 61)          # px from the streak, each +-6 px, no overlap with it or each other
MIN_STRIPS = 4


def quadrant(a: tuple[dict, bool]) -> dict:
    row, unblind = a; warnings.simplefilter("ignore")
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
        w0, w1 = fs.meta["s_window"]; s = np.arange(w0, w1)[TRIM:-TRIM]; m = max(STRIPS) + HALF; p = np.arange(-m, m + 1)
        x = g.centre[0] + s[:, None] * g.u[0] + p[None] * g.n[0]; y = g.centre[1] + s[:, None] * g.u[1] + p[None] * g.n[1]
        ny, nx = img.shape; inside = (x >= 1) & (x <= nx - 2) & (y >= 1) & (y <= ny - 2)
        ok = inside[:, np.abs(p) <= SKY[1]].all(1); i0, i1 = np.flatnonzero(ok)[[0, -1]]; x, y, inside = x[i0:i1 + 1], y[i0:i1 + 1], inside[i0:i1 + 1]
        img = np.where(np.isfinite(img), img, np.nanmedian(img))
        B = map_coordinates(img, [y, x], order=3, mode="nearest")
        N = map_coordinates(np.random.default_rng(1).standard_normal(img.shape), [y, x], order=3, mode="nearest")
        sky = median_filter(np.median(B[:, (np.abs(p) >= SKY[0]) & (np.abs(p) <= SKY[1])], axis=1), 101, mode="nearest")
        on = np.abs(p) <= HALF; F = (B[:, on] - sky[:, None]).sum(1)
        t = np.arange(len(F)) * fs.dt; clipped = np.where(np.abs(F - (md := median_filter(F, 31, mode="nearest"))) > 7.4 * np.median(np.abs(F - md)), md, F)
        tr = np.polyval(np.polyfit(t - t.mean(), clipped, 3), t - t.mean())
        if (tr <= 0).any(): raise ValueError("trend not positive")
        S, NS = [], []
        for c0 in STRIPS:
            k = np.abs(p - c0) <= HALF; NS.append(N[:, k].sum(1))
            if inside[:, k].all(1).mean() > 0.98:
                q = B[:, k].sum(1); S.append(q - median_filter(q, 101, mode="nearest"))
        if len(S) < MIN_STRIPS: raise ValueError(f"only {len(S)} strips inside")
        var = (tr * gain + on.sum() * (sky * gain + rn ** 2)) / gain ** 2
        out.update(dt=fs.dt, sigma_px=fs.sigma_px, angle=fs.angle_deg, n=len(F), trend=tr.astype(np.float32), strips=np.array(S, np.float32),
                   noise_on=N[:, on].sum(1).astype(np.float32), noise=np.array(NS, np.float32), var_streak=(tr / gain).astype(np.float32), var=var.astype(np.float32))
        if unblind: out["flux"] = F.astype(np.float32)
    except Exception as e:
        out["error"] = f"{type(e).__name__}: {e}"
    return out


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--unblind", action="store_true"); a.add_argument("--workers", type=int, default=8); a = a.parse_args()
    M = {(r["pass_id"], r["ccd"], r["qid"]): r for r in csv.DictReader(open(ROOT / "data/ztf/manifest_oneweb.csv"))}
    rows = [M[(r["pass_id"], r["ccd"], r["qid"])] for r in csv.DictReader(open(ROOT / "data/ztf/v2_quadrants_oneweb.csv")) if r["usable"] == "True" and not r["error"]]
    with ProcessPoolExecutor(a.workers) as ex: R = list(ex.map(quadrant, [(r, a.unblind) for r in rows], chunksize=2))
    bad = [r for r in R if r["error"]]; good = [r for r in R if not r["error"]]
    print(f"{len(R)} quadrants, {len(bad)} dropped {[(r['pass_id'], r['error']) for r in bad]}; strips per quadrant {np.bincount([len(r['strips']) for r in good])}")
    pickle.dump(good, open(ROOT / "data/ztf" / ("oneweb_flicker.pkl" if a.unblind else "oneweb_flicker_blind.pkl"), "wb"))
