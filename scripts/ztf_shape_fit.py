"""Position fit that lets the streak profile lean (exploratory; docs/noise_floor.md).
Any profile close to the template T can be expanded in its derivatives. Only T' has a first moment, so in a fit with T, T', T'',
T''' and a background the coefficient of T' is the centre of light, whatever the lean (T''') and width (T'') do. The frozen fit has no
T''' term; T''' is strongly anti-correlated with T', so a lean leaks into its position with a known factor.
Compared on the same quadrants, for the real streak and a synthetic one with the same wobble: white floor and noise-subtracted
band powers of the position; spectrum of the lean itself. Writes data/ztf/shape_fit.pkl. `--plot` not needed; summary on stdout."""
import argparse, csv, pickle, sys, warnings, zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import gaussian_filter1d, median_filter

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import pipeline, quality as Q, spectra, stitch, streak, ztf  # noqa: E402
from ztf_pixel_phase import SETS  # noqa: E402

FITS = {"frozen (T, T', width)": ("T1", "W"), "with lean (T, T', T'', T''')": ("T1", "T2", "T3"), "no width (T, T')": ("T1",)}
BANDS = {"15-45": (15., 45.), "45-90": (45., 90.), "90-150": (90., 150.)}


def modes(tpl: streak.Template, smooth: float = 0.35) -> dict:
    """Template and its derivatives on its fine grid; light smoothing keeps the third derivative usable."""
    h = tpl.p[1] - tpl.p[0]; T = gaussian_filter1d(tpl.T, smooth / h); d = lambda y: np.gradient(y, h); T1 = d(T); T2 = d(T1); T3 = d(T2); return dict(p=tpl.p, T=T, T1=T1, T2=T2, T3=T3)


def linfit(v, s, p, mu, amp, bkg, M, gain, rn, terms, half=8.0):
    """Weighted linear fit per 1-px bin around the smoothed position mu. Returns {term: coefficient / amplitude per bin}, bins with a fit."""
    x = p - mu[s]; ok = (np.abs(x) <= half); g = lambda k: np.interp(x, M["p"], M[k], left=0, right=0); T = g("T"); base = amp[s] * T + bkg; w = np.where(ok, 1 / (np.maximum(base, .5 * bkg) / gain + (rn / gain) ** 2), 0.0)
    col = {"T": T, "1": np.ones_like(T), "T1": -g("T1"), "W": -x * g("T1"), "T2": g("T2") / 2, "T3": -g("T3") / 6}; names = ["T", "1", *terms]; A = np.stack([col[k] for k in names], 1); n, m = len(mu), len(names); N, y = np.zeros((n, m, m)), np.zeros((n, m)); r = v - base
    for i in range(m):
        y[:, i] = np.bincount(s, w * A[:, i] * r, n)
        for j in range(m): N[:, i, j] = np.bincount(s, w * A[:, i] * A[:, j], n)
    good = np.bincount(s, ok, n) >= m + 3; N[~good] = np.eye(m); q = np.linalg.solve(N, y[..., None])[..., 0]; q[~good] = 0; a = amp + q[:, 0]; a = np.where(a > .2 * amp, a, amp)
    return {k: q[:, i + 2] / a for i, k in enumerate(terms)}


def clip(y: np.ndarray) -> np.ndarray:
    md = median_filter(y, 31, mode="nearest"); e = y - md; return np.where(np.abs(e) > 5 * 1.4826 * np.median(np.abs(e)), md, y)


def analyse(img: np.ndarray, g: streak.StreakGeometry, w0: float, w1: float, dt: float, gain: float, rn: float, rng: np.random.Generator) -> dict:
    """All fits of FITS on a streak image and on a synthetic copy with a constant profile and the same (smoothed) wobble."""
    ft = streak.fit_bins_gaussian(img, g, gain=gain, read_noise_e=rn); tpl = streak.stack_template(img, g, ft.s, ft.mu, ft.bkg, ft.amp); M = modes(tpl); out = dict(P={}, sec={}, sig=float(np.nanmedian(ft.width)), dt=dt)
    sp, pp, fi = streak.band_coords(img.shape, g, 12.0); b = np.floor(sp - w0).astype(int); k = (b >= 0) & (b < int(w1 - w0)); sp, pp, fi, b = sp[k], pp[k], fi[k], b[k]; nb = int(w1 - w0); sb = w0 + np.arange(nb) + .5; o = np.isfinite(ft.mu) & np.isfinite(ft.amp); ser = streak.centroid_series(ft, pixscale=1.0, rate_arcsec_s=1.0, trim=0)
    mu = gaussian_filter1d(np.interp(sb, ser["s"], ser["mu"]), 2.0); amp = gaussian_filter1d(median_filter(np.interp(sb, ft.s[o], ft.amp[o]), 15), 3.0); bkg = float(np.nanmedian(ft.bkg)); out["amp"] = float(np.median(amp))
    mod = amp[b] * np.interp(pp - np.interp(sp, sb, mu), M["p"], M["T"], left=0, right=0) + bkg; fake = (rng.poisson(np.maximum(mod, 0) * gain) + rng.normal(0, rn, len(mod))) / gain
    t = np.arange(nb - 2 * pipeline.TRIM) * dt; est = lambda y: spectra.psd(spectra.detrend_poly(t, clip(y)[pipeline.TRIM:-pipeline.TRIM]), dt, pipeline.SEG_S)[:2]
    for lab, v in (("real", img.ravel()[fi]), ("fake", fake)):
        for nme, terms in FITS.items():
            q = linfit(v, b, pp, mu, amp, bkg, M, gain, rn, terms); out["f"], out["P"][lab, nme] = est((mu + q["T1"]) * ztf.ZTF_PIXSCALE)
            if "T3" in q: out["sec"][lab, "lean"] = est(q["T3"])[1]; out["sec"][lab, "size"] = est(q["T2"])[1]
    return out


def job(m: dict) -> dict:
    warnings.simplefilter("ignore")
    try:
        d = ROOT / m["dir"]; fs = pickle.load(open(d / f"framespectrum_v2_{m['name']}.pkl", "rb")); h = fits.getheader(d / m["sci"]); gain, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7)); jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
        jd, c = stitch.track_icrs(m["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(m["tle1"], m["tle2"])); trk = stitch.quadrant_track(fits.getheader(d / m["msk"]), jd, stitch.shift_track(c, float(m["dlon_deg"]), float(m["dlat_deg"])))
        sel, _ = stitch.select_mask(fits.getdata(d / m["msk"]), trk, 150.0); img = fits.getdata(d / m["sci"]).astype(float); g = streak.refine_geometry(img, streak.geometry_from_mask(sel), gain=gain, read_noise_e=rn)
        out = analyse(img, g, *fs.meta["s_window"], fs.dt, gain, rn, np.random.default_rng(zlib.crc32((m["pass_id"] + m["ccd"] + m["qid"]).encode()))); a = abs(fs.angle_deg) % 90; f = out["f"]
        out.update(angle=min(a, 90 - a), pass_id=m["pass_id"], ccd=m["ccd"], qid=m["qid"], H=spectra.transfer_along_track(f, fs.dt, fs.sigma_px), L=Q.lattice_mask(f, fs.dt, fs.angle_deg), Pcache=np.interp(f, fs.f, fs.P)); return out
    except Exception as e:
        return dict(error=f"{type(e).__name__}: {e}")


def powers(r: dict, P: np.ndarray) -> list[float]:
    f, L, H = r["f"], r["L"], r["H"]; W = np.median(P[L & (f > .3 / r["dt"]) & (f < .475 / r["dt"])]); o = [W]
    for lo, hi in BANDS.values(): k = L & (f >= lo) & (f <= hi); o.append(np.mean((P[k] - W) / H[k] * (f[k] / 25) ** 2) if k.sum() > 2 else np.nan)
    return o


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--limit", type=int, default=160); a = ap.parse_args(); J = []
    for qf, ms in SETS:
        M = {(r["pass_id"], r["ccd"], r["qid"]): r for x in ms for r in csv.DictReader(open(D / x))}; J += [(min(abs(float(r["angle"])) % 90, 90 - abs(float(r["angle"])) % 90), M[(r["pass_id"], r["ccd"], r["qid"])]) for r in csv.DictReader(open(D / qf)) if r["usable"] == "True" and not r["error"]]
    J.sort(key=lambda x: x[0]); J = [x[1] for x in J[::max(1, len(J) // a.limit)]]
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(job, J, chunksize=2))
    G = [r for r in R if "error" not in r]; print(f"{len(R)} quadrants, errors {[r['error'] for r in R if 'error' in r][:3]}"); pickle.dump(G, open(D / "shape_fit.pkl", "wb")); C = np.array([powers(r, r["Pcache"]) for r in G]); br = np.array([r["amp"] for r in G]); an = np.array([r["angle"] for r in G])
    rng = np.random.default_rng(0); se = lambda x: np.std([np.nanmedian(rng.choice(x, len(x))) for _ in range(500)])
    for sl, sel in (("all", br > 0), ("brighter half", br > np.median(br))):
        print(f"== {sl}: {sel.sum()} quadrants. Relative to the cached frozen analysis: white floor | noise-subtracted power 15-45, 45-90, 90-150 Hz")
        for nme in FITS:
            for lab in ("real", "fake"): X = np.array([powers(r, r["P"][lab, nme]) for r in G])[sel] / C[sel]; print(f"   {nme:30s} {lab}: " + " | ".join(f"{np.nanmedian(X[:, i]):.2f}±{se(X[:, i]):.2f}" for i in range(4)))
    f0 = np.array([10, 20, 35, 60, 90, 130, 200, 300, 400, 500, 600])
    for k in ("lean", "size"): print(f"spectrum of the {k} (median over quadrants) at {f0.tolist()} Hz: real", [f"{np.nanmedian([np.interp(x, r['f'], r['sec']['real', k], right=np.nan) for r in G]):.1e}" for x in f0], "synthetic", [f"{np.nanmedian([np.interp(x, r['f'], r['sec']['fake', k], right=np.nan) for r in G]):.1e}" for x in f0])
