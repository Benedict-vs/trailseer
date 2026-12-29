"""Measure every streak quadrant on disk for satellite astrometry (docs/spec_satellite_positions.md). Exploratory.

Run from the repo root:  python -u scripts/ztf_satpos_measure.py --out data/ztf/satpos_raw.pkl [--workers 12] [--ends | --every N]
Reads the pass tables of the seen 2022 Starlink samples (--samples root:manifest, comma separated); writes one record per
quadrant: centre line on the sky (nine stations), brightness along the whole chord, header times. No fit to orbits here.
"""
import argparse
import csv
import pickle
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import satpos as P  # noqa: E402

BASE = Path("/export/data/bschuber")
SAMPLES = ("trailseer:manifest_windsign.csv,trailseer_check:manifest_starlink2022c.csv,"
           "trailseer_check:manifest_starlink2022c_iwr.csv")
KEYS = ("SHUTOPEN", "SHUTCLSD", "OBSJD", "SEEING", "ASTRRMS1", "ASTRRMS2", "AIRMASS", "AZIMUTH", "ELVATION", "HOURANGD",
        "TELRAD", "TELDECD", "FILTER", "TEMPTURE")
T_GRID = np.arange(-6.0, 36.001, 0.05)


def measure(a: tuple[str, dict]) -> dict:
    root, r = a
    warnings.simplefilter("ignore")
    out = dict(sample=root, pass_id=r["pass_id"], name=r["name"], norad=int(r["norad"]), ccd=int(r["ccd"]), qid=int(r["qid"]),
               dir=r["dir"], tle=(r["tle1"], r["tle2"]), error="")
    try:
        d = BASE / root / r["dir"]
        img = fits.getdata(d / r["sci"]).astype(float); h = fits.getheader(d / r["sci"]); msk = fits.getdata(d / r["msk"])
        out.update({k: h.get(k) for k in KEYS})
        t0 = Time(h["SHUTOPEN"], scale="utc")
        trk = P.track(out["tle"], t0, T_GRID)
        w = WCS(h)
        # mask pixels -> sky -> offset from the predicted track; the densest 20" strip within 400" is this satellite's line
        yy, xx = np.nonzero(msk.astype(np.int64) & 1)
        sk = w.pixel_to_world(xx, yy)
        t, off = P.project(P.unit(sk.ra.deg, sk.dec.deg), trk)
        m = np.abs(off) < 400
        hist, e = np.histogram(off[m], np.arange(-400, 401, 5.0))
        old = float(np.median(old_offset(r, h, w, trk)))      # where the download step found this satellite's line
        near = np.abs(0.5 * (e[1:] + e[:-1]) - old) < 60
        pk = 0.5 * (e[1:] + e[:-1])[near][np.argmax(hist[near])]
        sel = np.zeros_like(msk); k = np.abs(off - pk) < 12
        sel[yy[k], xx[k]] = 1
        gain, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7))
        ln = P.streak_line(img, sel, gain=gain, read_noise_e=rn)
        g = ln["good"]
        s = np.linspace(ln["s"][g].min(), ln["s"][g].max(), 9)
        x, y = P.line_xy(ln, s); sk = w.pixel_to_world(x, y); q = P.unit(sk.ra.deg, sk.dec.deg)
        t, off = P.project(q, trk)
        out.update(mask_offset=pk, old_offset=old, s=s, x=x, y=y, q=q, t=t, off=off, scatter_px=ln["scatter_px"], width_px=ln["width_px"],
                   n_good=int(g.sum()), n_bins=len(g), angle=ln["geom"].angle_deg)
        sl, fl, bg = P.light_curve(img, ln)
        x, y = P.line_xy(ln, sl); sk = w.pixel_to_world(x, y)
        tl, _ = P.project(P.unit(sk.ra.deg, sk.dec.deg), trk)
        out.update(lc_s=sl, lc_t=tl, lc_f=fl, lc_bg=bg, lc_x=x, lc_y=y)
    except Exception as ex:
        out["error"] = f"{type(ex).__name__}: {ex}"
    return out


def old_offset(r: dict, h, w: WCS, trk) -> np.ndarray:
    """Offset ["] from the exact prediction of the line that the download step calibrated for this pass."""
    from trailseer import stitch
    j0, j1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
    jd, c = stitch.track_icrs(r["name"], j0 - 5 / 86400, j1 + 5 / 86400, step_s=0.25, tle=(r["tle1"], r["tle2"]))
    c = stitch.shift_track(c, float(r["dlon_deg"]), float(r["dlat_deg"]))
    q = P.unit(c.ra.deg, c.dec.deg)
    cen = w.pixel_to_world(1535.5, 1539.5); near = np.argsort(-(q @ P.unit(cen.ra.deg, cen.dec.deg)))[:5]
    return P.project(q[near], trk)[1]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", default=SAMPLES); ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=12); ap.add_argument("--every", type=int, default=1)
    ap.add_argument("--ends", action="store_true", help="only quadrants predicted to contain a shutter end")
    a = ap.parse_args()
    rows = []
    for s in a.samples.split(","):
        root, man = s.split(":")
        rows += [(root, r) for r in csv.DictReader(open(BASE / root / "data/ztf" / man))]
    if a.ends:
        rows = [x for x in rows if float(x[1]["t_in_s"]) < 0.5 or float(x[1]["t_out_s"]) > 29.5]
    rows = rows[::a.every]
    t0 = time.time()
    with ProcessPoolExecutor(a.workers) as ex:
        res = []
        for i, r in enumerate(ex.map(measure, rows)):
            res.append(r)
            if (i + 1) % 100 == 0:
                print(f"{i + 1}/{len(rows)}  {time.time() - t0:.0f} s", flush=True)
    pickle.dump(res, open(a.out, "wb"))
    bad = [r for r in res if r["error"]]
    print(f"{len(res)} quadrants, {len(bad)} errors, {time.time() - t0:.0f} s -> {a.out}")
    for r in bad:
        print("  ", r["dir"], r["name"], r["error"])


if __name__ == "__main__":
    main()
