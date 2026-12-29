#!/usr/bin/env python
"""Does the outlier rule of the chain (streak.centroid_series: positions beyond 5 robust sigma of a 31-bin running median are replaced by it) matter for the second wind test? Exploratory, seen nights only.

The rule removes stars, and with them some real fast motion. Compared on the same sections, own-bins fit, planned statistic (ztf_wind_test_2.py):
  on    the rule as it is                     star  only positions that are beyond the limit AND badly fitted (chi^2 above 10 times the median, or no fit)
  bad   all badly fitted positions, no limit    off   nothing is replaced
  --stage fits      own-bins fits kept bin by bin in OUT/fits (the chain keeps only the cleaned series); at most --per-pass quadrants of a pass
  --stage sections  cross-spectra of every version, on the fits and window of an existing own-bins run (ztf_wind_sign_ownbins.py) in ROOT
  --stage compare   m, G and p of every version, sections with a value in all of them

usage: ztf_outlier_rule.py --stage fits|sections --sample new|conf --root ROOT --out OUT [--per-pass 2] [--workers 12]
       ztf_outlier_rule.py --stage compare --out OUT --sample new conf"""
import argparse
import csv
import os
import pickle
import sys
import types
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(HERE / "src"), str(HERE / "scripts")]
import ztf_wind_sign_ownbins as OB  # noqa: E402   first: replaces the streak fit
import ztf_flicker_extract2 as FE2, ztf_wind_cross as WC, ztf_wind_sign_test as W1, ztf_wind_test_2 as T2  # noqa: E402
from trailseer import pipeline as PL, quality, spectra, stitch, ztf  # noqa: E402

warnings.simplefilter("ignore"); KINDS = ("on", "star", "bad", "off"); A = None; NOW = {}


def table(root: Path, sample: str) -> list[dict]: return [r for m in OB.TABLES[sample][0] for r in csv.DictReader(open(root / "data/ztf" / m))]
def fit_file(r: dict) -> Path: return A.out / "fits" / f"{r['pass_id']}_{r['ccd']}_{r['qid']}.npz"


def store(r: dict) -> str:
    from astropy.io import fits
    from astropy.time import Time
    f = fit_file(r)
    if f.exists(): return ""
    try:
        d = A.root / r["dir"]; h = fits.getheader(d / r["sci"]); jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd; jd, c = stitch.track_icrs(r["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(r["tle1"], r["tle2"]))
        trk = stitch.quadrant_track(fits.getheader(d / r["msk"]), jd, stitch.shift_track(c, float(r["dlon_deg"]), float(r["dlat_deg"]))); sel, _ = stitch.select_mask(fits.getdata(d / r["msk"]), trk, 150.0)
        g, b, _ = OB.extract(fits.getdata(d / r["sci"]).astype(float), sel, gain=float(h.get("GAIN", 6.0)), read_noise_e=float(h.get("READNOI", 8.7)))
        np.savez(f, s=b.s, mu=b.mu, amp=b.amp, sig=b.sig_mu, chi2=b.chi2, rate=float(r["rate_px_s"]) * ztf.ZTF_PIXSCALE); return ""
    except Exception as e: return f"{r['pass_id']} ccd {r['ccd']} quadrant {r['qid']}: {type(e).__name__}: {e}"


def clean(z, kind: str) -> tuple[np.ndarray, np.ndarray, float]:
    """Series in the chain's window, cleaned in one of the four ways [arcsec, not detrended], the replaced bins, time per bin."""
    from scipy.ndimage import median_filter
    w = quality.lit_window(z["s"], z["amp"]); m = (z["s"] >= w[0]) & (z["s"] < w[1]); cut = lambda a: a[m][PL.TRIM:-PL.TRIM]; mu = cut(z["mu"]) * ztf.ZTF_PIXSCALE; ch, ok = cut(z["chi2"]), cut(np.isfinite(z["sig"]) & np.isfinite(z["chi2"]))
    med = median_filter(mu, 31, mode="nearest"); r = np.abs(mu - med); far = r > 5 * 1.4826 * np.median(r); bad = ~ok | (ch > 10 * np.nanmedian(ch)); c = {"on": far, "off": np.zeros(len(mu), bool), "star": far & bad, "bad": bad}[kind]
    return np.where(c, med, mu), c, ztf.ZTF_PIXSCALE / float(z["rate"])


def section(r: dict) -> dict | None:
    from astropy.io import fits
    from astropy.time import Time
    p = A.root / r["dir"] / f"framespectrum_v2_{r['name']}.pkl"
    if not (fit_file(r).exists() and p.exists()): return None
    fs = pickle.load(open(p, "rb")); y0 = fs.y; z = np.load(fit_file(r)); jd = Time(fits.getheader(A.root / r["dir"] / r["sci"])["SHUTOPEN"]).jd + .5 * (float(r["t_in_s"]) + float(r["t_out_s"])) / 86400; out = dict(key=(r["pass_id"], r["ccd"], r["qid"]))
    for k in KINDS:
        y, c, dt = clean(z, k); fs.y = spectra.detrend_poly(np.arange(len(y)) * dt, y, PL.DETREND_DEG); NOW["fs"] = fs
        if k == "on": out["check"] = float(np.abs(fs.y - y0).max()) if len(y0) == len(y) else np.inf                # must reproduce the chain's own series
        out[k] = W1.section((r, jd)); out[k]["replaced"] = float(c.mean())
    return out


def compare(samples: list[str]) -> None:
    O = [o for s in samples for o in pickle.load(open(A.out / f"sections_{s}.pkl", "rb"))]; O = [o for o in O if not any(o[k]["error"] for k in KINDS)]; night = np.array([o["key"][0][:8] for o in O]); hour = np.array([float(o["key"][0][8:14]) / 1e6 * 24 for o in O])
    U = [n for n in np.unique(night) if (night == n).sum() >= T2.MIN_PER_NIGHT]; i = np.flatnonzero(np.isin(night, U)); n = len(U); b = (WC.G5 >= T2.F[0]) & (WC.G5 <= T2.F[-1]); print(f"{' and '.join(samples)}: {len(i)} sections on {n} nights")
    prof = {(u, p): T2.profile(min(T2.ERA5.glob(f"era5_{u}_*.npz"), key=lambda f: abs(int(f.stem[-2:]) - h)).stem[5:]) for u in U for p, h in ((0, 3), (1, 12))}; ih = [int(np.argmin(np.abs(WC.HS - h))) for h in T2.HEIGHTS]; g = [O[j]["on"]["g"] for j in i]
    with ProcessPoolExecutor(A.workers) as ex: P = np.array(list(ex.map(T2._pred, [(x, [prof[u, int(h >= 8)] for u in U]) for x, h in zip(g, hour[i])], chunksize=8)))[:, :, ih].mean(2)[:, :, T2.BAND]
    c, iN, rng = T2.axis_column(g)[:, T2.BAND], np.searchsorted(U, night[i]), np.random.default_rng(2); B = rng.integers(0, n, (4000, n)); fit = {}
    for k in KINDS:
        a = lambda q: np.array([O[j][k][q] for j in i]); f = fit[k] = T2.Fit(a("Sim")[:, b][:, T2.BAND], (2 * a("K")[:, None] / (a("Py") * a("Px")))[:, b][:, T2.BAND], P * a("F15")[:, None, None], c, iN, n); m, G = f.G(); q = np.array([f.G(x)[0] / fit["on"].G(x)[0] for x in B])
        s = (f.cy - m * np.diag(f.C)) / f.cc; py = lambda k, lo, hi: np.array([np.nanmean(O[j][k]["Py"][(WC.G5 >= lo) & (WC.G5 <= hi)]) for j in i])
        print(f"   {k:4s}: replaced {100 * np.median(a('replaced')):.2f}% (median); m {m:+.3f} +- {np.std([f.G(x)[0] for x in B]):.3f}, m / m(on) {m / fit['on'].G()[0]:.3f} +- {np.std(q):.3f}; G {G:.0f}, p {f.p(rng, 200000):.0e}; horizontal term negative on {(s < 0).sum()} nights; "
              + "; ".join(f"wobble power {lo}-{hi} Hz / on: median {np.median(py(k, lo, hi) / py('on', lo, hi)):.2f}, 95% {np.percentile(py(k, lo, hi) / py('on', lo, hi), 95):.2f}" for lo, hi in ((15, 45), (50, 70))))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", choices=("fits", "sections", "compare"), required=True); ap.add_argument("--sample", nargs="+", choices=("new", "conf"), required=True); ap.add_argument("--root", type=Path); ap.add_argument("--out", type=Path, required=True); ap.add_argument("--per-pass", type=int, default=2); ap.add_argument("--workers", type=int, default=12); A = ap.parse_args()
    (A.out / "fits").mkdir(parents=True, exist_ok=True)
    if A.stage == "compare": compare(A.sample); sys.exit()
    R = table(A.root, A.sample[0]); FE2.ROOT = WC.ROOT = A.root; FE2.pickle = types.SimpleNamespace(load=lambda fh: NOW["fs"])                 # the section step reads the wobble series from here (set before the workers start)
    with ProcessPoolExecutor(A.workers) as ex:
        if A.stage == "fits":
            res = {tuple(k) for k in pickle.load(open(A.root / f"data/ztf/wind_sign_{A.sample[0]}.pkl", "rb"))["keys"]}; n: dict = {}; J = []
            for r in R:
                if (r["pass_id"], r["ccd"], r["qid"]) in res and n.get(r["pass_id"], 0) < A.per_pass: n[r["pass_id"]] = n.get(r["pass_id"], 0) + 1; J.append(r)
            e = [x for x in ex.map(store, J) if x]; print(f"{len(J)} quadrants, failed: {e or 'none'}")
        else:
            O = [o for o in ex.map(section, R, chunksize=2) if o]; pickle.dump(O, open(A.out / f"sections_{A.sample[0]}.pkl", "wb")); print(f"{len(O)} quadrants; largest difference from the chain's own series with the rule on: {max(o['check'] for o in O):.1e} arcsec")
