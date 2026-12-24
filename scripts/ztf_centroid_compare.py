"""Does the pipeline's position fit follow the brightest part of the image instead of the centre of light?
G-tilt (what the tilt model describes) is the motion of the centre of light. Stated before the first run: if the fit inflates
the wobble by following image-shape changes, the centre of light must show clearly less power (<= 0.6 of the fit's) and a
steeper spectrum; a ratio near 1 rejects that explanation. All 647 quadrants that pass the flicker control cut.
Estimators on the resampled image: centre of light within +-4, 6, 9 px; narrow (+-1.5 px, the bright core only); and the skew
(third moment). Each centre's response to a pure shift is calibrated on the quadrant's own mean profile."""
import csv, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates, median_filter
from scipy.signal import csd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_flicker_check as FC, ztf_flicker_extract as FE  # noqa: E402
from trailseer import quality as Q, spectra, stitch, streak  # noqa: E402

WIN = {"core": 1.5, "com4": 4, "com6": 6, "com9": 9}
BANDS = {"15-45": (15., 45.), "45-90": (45., 90.), "90-150": (90., 150.)}


def com(B: np.ndarray, p: np.ndarray, w: float) -> np.ndarray:
    k = np.clip(w + .5 - np.abs(p), 0, 1)
    return (B * k * p).sum(-1) / (B * k).sum(-1)


def job(row: dict) -> dict:
    warnings.simplefilter("ignore")
    try:
        d = ROOT / row["dir"]; h = fits.getheader(d / row["sci"]); hm = fits.getheader(d / row["msk"]); fs = pickle.load(open(d / f"framespectrum_v2_{row['name']}.pkl", "rb"))
        jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd; kw = dict(gain=float(h.get("GAIN", 6.0)), read_noise_e=float(h.get("READNOI", 8.7)))
        jd, c = stitch.track_icrs(row["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(row["tle1"], row["tle2"]))
        trk = stitch.quadrant_track(hm, jd, stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"]))); sel, _ = stitch.select_mask(fits.getdata(d / row["msk"]), trk, 150.0)
        img = fits.getdata(d / row["sci"]).astype(float); g = streak.refine_geometry(img, streak.geometry_from_mask(sel), **kw)
        w0, w1 = fs.meta["s_window"]; sb = np.asarray(fs.meta["s_bins"]); sb = sb[(sb >= w0) & (sb < w1)]; s = sb[len(sb) - len(fs.y) >> 1:][:len(fs.y)]; p = np.arange(-20., 21.)
        x = g.centre[0] + s[:, None] * g.u[0] + p * g.n[0]; y = g.centre[1] + s[:, None] * g.u[1] + p * g.n[1]
        img = np.where(np.isfinite(img), img, np.nanmedian(img)); B = map_coordinates(img, [y, x], order=3, mode="nearest")
        B -= median_filter(np.median(B[:, np.abs(p) >= 11], axis=1), 101, mode="nearest")[:, None]
        m = np.median(B / B[:, np.abs(p) <= 6].sum(1, keepdims=True), axis=0); spl = CubicSpline(p, m); inner = np.abs(p) <= 15
        out = dict(pass_id=row["pass_id"], q=(row["ccd"], row["qid"])); t = np.arange(len(s)) * fs.dt; lat = Q.lattice_mask(fs.f, fs.dt, fs.angle_deg)
        S = {"fit": fs.y / 1.012}
        for k, w in WIN.items():
            r = (com(spl(p[inner] - .2), p[inner], w) - com(spl(p[inner] + .2), p[inner], w)) / .4; v = com(B, p, w) / r; out["resp_" + k] = r; S[k] = FE.clip(v)[0]
        S = {k: spectra.detrend_poly(t, FE.clip(v)[0], 3) for k, v in S.items()}; n = int(round(.2 / fs.dt)); H = spectra.transfer_along_track(fs.f, fs.dt, fs.sigma_px); fn = .5 / fs.dt
        wb = lat & (fs.f >= .6 * fn) & (fs.f <= .95 * fn)
        for k, v in S.items():
            f, P, _ = FE.psd(v, fs.dt, .2); net = (P - np.median(P[wb])) / H; out["W_" + k] = np.median(P[wb])
            for b, (lo, hi) in BANDS.items():
                q = lat & (f >= lo) & (f <= hi); out[k, b] = np.mean(net[q] * (f[q] / 25) ** 2) if q.sum() >= 3 else np.nan
        q = lat & (f >= 15) & (f <= 45); X = lambda a, b: csd(a, b, 1 / fs.dt, nperseg=n, detrend="linear")[1][1:][q].sum()
        for k in ("core", "com6", "com9"): out["gain_" + k] = np.real(X(S["fit"], S[k]) / X(S["fit"], S["fit"])); out["coh_" + k] = abs(X(S["fit"], S[k])) ** 2 / np.real(X(S["fit"], S["fit"]) * X(S[k], S[k]))
        return out
    except Exception as e:
        return dict(error=f"{type(e).__name__}: {e}")


if __name__ == "__main__":
    good = {(r["pass_id"], r["ccd"], r["qid"]): r["counts"] for r in pickle.load(open(ROOT / "data/ztf/flicker_spectra.pkl", "rb")) if FC.bands(r)["ctrl_abs"] <= FC.CTRL_MAX}
    rows = list({(r["pass_id"], r["ccd"], r["qid"]): r for _, ms in FE.SETS for m in ms for r in csv.DictReader(open(ROOT / "data/ztf" / m)) if (r["pass_id"], r["ccd"], r["qid"]) in good}.values())
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(job, rows, chunksize=2))
    bad = [r["error"] for r in R if "error" in r]; R = [r for r in R if "error" not in r]; pickle.dump(R, open(ROOT / "data/ztf/centroid_compare.pkl", "wb")); print(f"{len(R)} quadrants, {len(bad)} errors {bad[:3]}")
    br = np.array([good[(r["pass_id"], *r["q"])] for r in R]); hi = br >= np.median(br); ni = np.array([r["pass_id"][:8] for r in R]); U = np.unique(ni); rng = np.random.default_rng(1)
    for b in BANDS:
        for k in WIN:
            a = np.array([r[k, b] / r["fit", b] if r["fit", b] > 0 else np.nan for r in R]); bs = [np.nanmedian(np.concatenate([a[ni == n] for n in rng.choice(U, len(U))])) for _ in range(500)]
            print(f"{b:>6s} Hz  {k:5s}: wobble power / fit's power = {np.nanmedian(a):.2f} [{np.percentile(bs, 2.5):.2f}, {np.percentile(bs, 97.5):.2f}]; brighter half {np.nanmedian(a[hi]):.2f}, fainter half {np.nanmedian(a[~hi]):.2f}")
    for k in ("core", "com6", "com9"): print(f"15-45 Hz {k}: moves by {np.nanmedian([r['gain_' + k] for r in R]):.2f} per unit of fitted motion, coherence {np.nanmedian([r['coh_' + k] for r in R]):.2f}; shift response used {np.nanmedian([r['resp_' + k] for r in R]):.2f}; white floor vs fit x{np.nanmedian([r['W_' + k] / r['W_fit'] for r in R]):.1f}")
