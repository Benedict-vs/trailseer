"""Pixel residuals of real streaks against synthetic ones with the same geometry, profile, brightness, wobble and noise model
(exploratory; docs/noise_floor.md). A fast linearised version of the frozen template fit (amplitude, shift, width, background per
along-track bin, starting from the cached position) gives residuals r = (data - fit) / sigma. Measured for both:
  chi^2 against distance from the streak centre; correlation of neighbouring pixels along detector x, y and both diagonals;
  white level of the fitted position for several fit choices. `--limit N` quadrants, spread over the streak angle."""
import argparse, csv, pickle, sys, warnings, zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import pipeline, quality as Q, spectra, stitch, streak, ztf  # noqa: E402
from ztf_pixel_phase import SETS  # noqa: E402

iers.conf.auto_download = False; iers.conf.auto_max_age = None
PB = np.arange(0, 12.1, 1.0); LAGS = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2)]
CHOICES = {"as frozen": (12., 4), "no width": (12., 3), "+-6 px": (6., 4), "+-6 px, no width": (6., 3), "+-4 px, no width": (4., 3)}


def linfit(v, s, p, mu, amp, bkg, tpl, gain, rn, half, npar):
    """One Gauss-Newton step per 1-px bin (vectorised over bins). Returns shift per bin, residual/sigma and its pixel mask."""
    spl = tpl.spline(); d = spl.derivative(); x = p - mu[s]; ok = (np.abs(p) <= half) & (np.abs(x) < tpl.p[-1] - .1); c = np.clip(x, tpl.p[0] + .1, tpl.p[-1] - .1); T, T1 = spl(c), d(c)
    base = amp[s] * T + bkg; w = np.where(ok, 1 / (np.maximum(base, bkg) / gain + (rn / gain) ** 2), 0.0); A = np.stack([T, -amp[s] * T1, np.ones_like(T), -amp[s] * x * T1][:npar], 1); r = v - base; n = len(mu)
    N = np.zeros((n, npar, npar)); y = np.zeros((n, npar))
    for i in range(npar):
        y[:, i] = np.bincount(s, w * A[:, i] * r, n)
        for j in range(npar): N[:, i, j] = np.bincount(s, w * A[:, i] * A[:, j], n)
    good = np.bincount(s, ok, n) >= npar + 3; N[~good] = np.eye(npar); q = np.linalg.solve(N, y[..., None])[..., 0]; q[~good] = 0
    return q[:, 1], (r - (A * q[s]).sum(1)) * np.sqrt(w), ok & good[s]


def job(m: dict) -> dict:
    warnings.simplefilter("ignore")
    try:
        d = ROOT / m["dir"]; fs = pickle.load(open(d / f"framespectrum_v2_{m['name']}.pkl", "rb")); h = fits.getheader(d / m["sci"]); gain, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7)); jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
        jd, c = stitch.track_icrs(m["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(m["tle1"], m["tle2"])); trk = stitch.quadrant_track(fits.getheader(d / m["msk"]), jd, stitch.shift_track(c, float(m["dlon_deg"]), float(m["dlat_deg"])))
        sel, _ = stitch.select_mask(fits.getdata(d / m["msk"]), trk, 150.0); img = fits.getdata(d / m["sci"]).astype(float); ny, nx = img.shape; g = streak.refine_geometry(img, streak.geometry_from_mask(sel), gain=gain, read_noise_e=rn)
        ft = streak.fit_bins_gaussian(img, g, gain=gain, read_noise_e=rn); tpl = streak.stack_template(img, g, ft.s, ft.mu, ft.bkg, ft.amp); w0, w1 = fs.meta["s_window"]
        sp, pp, fi = streak.band_coords(img.shape, g, 12.0); b = np.floor(sp - w0).astype(int); k = (b >= 0) & (b < int(w1 - w0)); sp, pp, fi, b = sp[k], pp[k], fi[k], b[k]; nb = int(w1 - w0); sb = w0 + np.arange(nb) + .5
        o = np.isfinite(ft.mu) & np.isfinite(ft.amp); ser = streak.centroid_series(ft, pixscale=1.0, rate_arcsec_s=1.0, trim=0); from scipy.ndimage import gaussian_filter1d, median_filter
        mu = gaussian_filter1d(np.interp(sb, ser["s"], ser["mu"]), 2.0); amp = gaussian_filter1d(median_filter(np.interp(sb, ft.s[o], ft.amp[o]), 15), 3.0); bkg = float(np.nanmedian(ft.bkg))
        rng = np.random.default_rng(zlib.crc32((m["pass_id"] + m["ccd"] + m["qid"]).encode())); mod = amp[b] * np.interp(pp - np.interp(sp, sb, mu), tpl.p, tpl.T, left=0, right=0) + bkg; fake = (rng.poisson(np.maximum(mod, 0) * gain) + rng.normal(0, rn, len(mod))) / gain
        lat = Q.lattice_mask(fs.f, fs.dt, fs.angle_deg); a = abs(fs.angle_deg) % 90; out = dict(angle=min(a, 90 - a), true_angle=fs.angle_deg, sig=fs.sigma_px, amp=float(np.median(amp)), dt=fs.dt, pass_id=m["pass_id"], ccd=m["ccd"], qid=m["qid"], name=m["name"], sky=bkg, gain=gain)
        for lab, v in (("real", img.ravel()[fi]), ("fake", fake)):
            for c_, (hw, npar) in CHOICES.items():
                dm, r, ok = linfit(v, b, pp, mu, amp, bkg, tpl, gain, rn, hw, npar); y = mu + dm; md = median_filter(y, 31, mode="nearest"); e = y - md; y = np.where(np.abs(e) > 5 * 1.4826 * np.median(np.abs(e)), md, y)[pipeline.TRIM:-pipeline.TRIM] * ztf.ZTF_PIXSCALE; t = np.arange(len(y)) * fs.dt
                f, P, _ = spectra.psd(spectra.detrend_poly(t, y), fs.dt, pipeline.SEG_S); L = Q.lattice_mask(f, fs.dt, fs.angle_deg); out[f"W_{lab}_{c_}"] = float(np.median(P[L & (f > .3 / fs.dt) & (f < .475 / fs.dt)]))
                if c_ == "as frozen":
                    x = np.abs(pp - mu[b]); r = np.clip(r, -8, 8); out[f"chi_{lab}"] = np.array([np.median(r[ok & (x >= PB[i]) & (x < PB[i + 1])] ** 2) / .4549 for i in range(len(PB) - 1)]); im = np.full(ny * nx, np.nan); core = ok & (x < 2.5); im[fi[core]] = r[core]; im = im.reshape(ny, nx); C = []
                    for i, j in LAGS:
                        A, B = im[max(0, -j):ny - max(0, j), max(0, -i):nx - max(0, i)], im[max(0, j):ny - max(0, -j), max(0, i):nx - max(0, -i)]; z = np.isfinite(A) & np.isfinite(B); C.append(np.mean(np.clip(A[z], -4, 4) * np.clip(B[z], -4, 4)) / np.mean(np.clip(r[core], -4, 4) ** 2) if z.sum() > 50 else np.nan)
                    out[f"cor_{lab}"] = np.array(C)
        return out
    except Exception as e:
        return dict(error=f"{type(e).__name__}: {e}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--limit", type=int, default=160); a = ap.parse_args(); J = []
    for qf, ms in SETS:
        M = {(r["pass_id"], r["ccd"], r["qid"]): r for x in ms for r in csv.DictReader(open(D / x))}; U = [r for r in csv.DictReader(open(D / qf)) if r["usable"] == "True" and not r["error"]]; J += [(min(abs(float(r["angle"])) % 90, 90 - abs(float(r["angle"])) % 90), M[(r["pass_id"], r["ccd"], r["qid"])]) for r in U]
    J.sort(key=lambda x: x[0]); J = [x[1] for x in J[::max(1, len(J) // a.limit)]]
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(job, J, chunksize=2))
    G = [r for r in R if "error" not in r]; print(f"{len(R)} quadrants, errors {[r['error'] for r in R if 'error' in r][:3]}"); pickle.dump(G, open(D / "streak_residuals.pkl", "wb")); an = np.array([r["angle"] for r in G])
    for lo, hi in ((0, 10), (10, 25), (25, 46)):
        S = [r for r, x in zip(G, an) if lo <= x < hi]; med = lambda k: np.nanmedian([r[k] for r in S], axis=0); print(f"--- angle {lo}-{hi} deg, {len(S)} quadrants")
        for c_ in CHOICES: print(f"   white level [1e-6 arcsec^2/Hz], {c_:18s}: real {1e6 * med(f'W_real_{c_}'):.2f}, synthetic {1e6 * med(f'W_fake_{c_}'):.2f}, median ratio {np.median([r[f'W_real_{c_}'] / r[f'W_fake_{c_}'] for r in S]):.2f}")
        print("   chi^2 by distance 0-1, 1-2, ... px: real", med("chi_real").round(2)[:9], " synthetic", med("chi_fake").round(2)[:9]); print("   neighbour correlation", LAGS, ": real", med("cor_real").round(3), " synthetic", med("cor_fake").round(3))
