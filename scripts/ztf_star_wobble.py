"""How much of the measured wobble comes from stars behind the streak? A synthetic streak with a known wobble (swept-tilt spectrum
of the pass, level matched to the real streak at 15-45 Hz) is added to the REAL image beside the real streak, so that it meets
real stars, and to a star-free copy (same sky level and noise). Both go through the frozen template fit, with the masks and
window of the real streak and the known template (one iteration, to save time). Compared per band with the
wobble that was put in (same blur, detrend and Welch estimator). Input: the Starlink 2022 quadrants of the wobble-flicker
comparison. Output data/ztf/star_wobble.csv; summary on stdout."""
import argparse, csv, sys, warnings, zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_amplitude_test as AT, ztf_consistency_scan as CS, ztf_shape_gate as SG  # noqa: E402
from ztf_v2_injection import gp_series  # noqa: E402
from trailseer import pipeline, quality as Q, spectra, streak, ztf  # noqa: E402

BANDS = {"5-15": (5., 15.), "15-45": (15., 45.), "45-90": (45., 90.), "90-150": (90., 150.)}
OFFS = (45., -45., 80., -80.)                      # px beside the real streak; the first that stays inside the image is used
SH = CS.Shape2(25.0)


def band_power(f: np.ndarray, S: np.ndarray, ok: np.ndarray) -> dict:
    return {b: float(np.mean(S[ok & (f >= lo) & (f <= hi)])) if (ok & (f >= lo) & (f <= hi)).sum() >= 2 else np.nan for b, (lo, hi) in BANDS.items()}


def job(a: tuple) -> dict:
    row, p, angle_deg = a; warnings.simplefilter("ignore"); out = dict(pass_id=p["pass_id"], error="")
    try:
        d = ROOT / row["dir"]; img = fits.getdata(d / row["sci"]).astype(float); h = fits.getheader(d / row["sci"]); gain, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7)); fs = p["fs"]
        msk0 = fits.getdata(d / row["msk"]); from trailseer import stitch
        from astropy.time import Time
        jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd; jd, c = stitch.track_icrs(row["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(row["tle1"], row["tle2"]))
        sel, _ = stitch.select_mask(msk0, stitch.quadrant_track(fits.getheader(d / row["msk"]), jd, stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"]))), 150.0)
        g = streak.refine_geometry(img, streak.geometry_from_mask(sel), gain=gain, read_noise_e=rn); ft = streak.fit_bins_gaussian(img, g, gain=gain, read_noise_e=rn); tpl = streak.stack_template(img, g, ft.s, ft.mu, ft.bkg, ft.amp); w0, w1 = fs.meta["s_window"]; amp = float(np.nanmedian(ft.amp[(ft.s >= w0) & (ft.s <= w1)])); sky = float(np.nanmedian(ft.bkg))
        ny, nx = img.shape; img = np.where(np.isfinite(img), img, sky); ends = lambda o: np.array([g.centre + s * g.u + o * g.n for s in (w0, w1)]); inside = lambda o: ((ends(o) > 14) & (ends(o) < np.array([nx, ny]) - 14)).all(); o = next(x for x in OFFS if inside(x))
        gi = streak.StreakGeometry(g.centre + o * g.n, g.u, g.n); V, th = CS.layer_motion(p, np.array([1e4])); lev = 10 ** AT.amplitude(fs, p["W"], (15., 45.), 2.0); f0 = np.arange(15., 45.1, 5.); k = lev / np.mean(SH(f0, V[0], th[0]) * (f0 / 25) ** 2)
        rng = np.random.default_rng(zlib.crc32(p["pass_id"].encode())); sg = np.arange(w0 - 50, w1 + 50, .25); w = gaussian_filter1d(gp_series(len(sg), .25 * fs.dt, lambda f: k * SH(f, V[0], th[0]), rng), fs.sigma_px / .25)
        Y, X = np.mgrid[0:ny, 0:nx]; pp = (X - gi.centre[0]) * gi.n[0] + (Y - gi.centre[1]) * gi.n[1]; s = (X - gi.centre[0]) * gi.u[0] + (Y - gi.centre[1]) * gi.u[1]; lit = (s >= w0) & (s <= w1)
        model = np.where(lit, np.interp(pp - np.interp(s, sg, w / ztf.ZTF_PIXSCALE), tpl.p, tpl.T * amp, left=0.0, right=0.0), 0.0); shot = rng.poisson(np.maximum(model, 0) * gain) / gain
        clean = (rng.poisson(max(sky, 0) * gain, img.shape) + rng.normal(0, rn, img.shape)) / gain; lat = Q.lattice_mask(fs.f, fs.dt, fs.angle_deg); ok = fs.keep & lat
        good = spectra.artefact_mask(fs.f, fs.P_ctrl_t) & spectra.artefact_mask(fs.f, fs.P_ctrl_g) & lat
        for lab, base in (("star", img), ("clean", clean)):
            b = streak.fit_bins_template(base + shot, gi, tpl, gain=gain, read_noise_e=rn, s_range=(w0, w1)); ts = streak.centroid_series(b, pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=ztf.ZTF_PIXSCALE / fs.dt, trim=pipeline.TRIM)
            est = lambda y: spectra.psd(spectra.detrend_poly(ts["t"], y, pipeline.DETREND_DEG), fs.dt, pipeline.SEG_S)[:2]; f, Pm = est(ts["mu"]); _, Pt = est(np.interp(ts["s"], sg, w)); W = Q.white_level(f, Pm, fs.dt, good); out[f"W_{lab}"] = W
            q, z = band_power(f, Pm - W, ok), band_power(f, Pt, ok); out.update({f"{lab}_{b}": q[b] for b in BANDS}, **{f"in_{lab}_{b}": z[b] for b in BANDS})
        q = band_power(fs.f, fs.P - p["W"], ok); out["W_real"] = p["W"]; out.update({f"real_{b}": q[b] for b in BANDS}, offset=o, night=p["night"])
    except Exception as e: out["error"] = f"{type(e).__name__}: {e}"
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--limit", type=int, default=0); a = ap.parse_args(); use = {r["pass_id"] for r in csv.DictReader(open(ROOT / "data/ztf/flicker_passes.csv"))}
    P = [p for p in CS.add_geometry(CS.load_passes()) if p["pass_id"] in use]; M = {}
    for m in sorted((ROOT / "data/ztf").glob("manifest_starlink2022*.csv")):
        for r in csv.DictReader(open(m)): M.setdefault(r["pass_id"], []).append(r)
    J = []
    for p in P:                                    # find the quadrant whose cached spectrum is the one used for the wobble
        for r in M[p["pass_id"]]:
            f = ROOT / r["dir"] / f"framespectrum_v2_{r['name']}.pkl"
            if f.exists():
                import pickle
                x = pickle.load(open(f, "rb"))
                if x.n_samples == p["fs"].n_samples and np.array_equal(x.y, p["fs"].y): J.append((r, p, x.angle_deg)); break
    if a.limit: J = J[::max(1, len(J) // a.limit)][:a.limit]
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(job, J))
    G = [r for r in R if not r["error"]]; print(f"{len(R)} passes, {len(R) - len(G)} errors {[r['error'] for r in R if r['error']][:4]}")
    if not a.limit or a.limit > 40:
        with open(ROOT / "data/ztf/star_wobble.csv", "w", newline="") as fh: w = csv.DictWriter(fh, sorted({k for r in G for k in r})); w.writeheader(); w.writerows(G)
    rng = np.random.default_rng(0); med = lambda x: (np.nanmedian(x), np.nanstd([np.nanmedian(rng.choice(x, len(x))) for _ in range(500)]))
    for b in BANDS:
        A = lambda k: np.array([r[f"{k}_{b}"] for r in G]); s, c, e = med(A("star") / A("in_star")), med(A("clean") / A("in_clean")), med(A("real") / A("in_star"))
        print(f"{b:7s} recovered / put in: with real stars {s[0]:.2f} ± {s[1]:.2f} (mean of band powers {np.nansum(A('star')) / np.nansum(A('in_star')):.2f}), star-free {c[0]:.2f} ± {c[1]:.2f} | real streak / swept-tilt spectrum matched at 15-45 Hz {e[0]:.2f} ± {e[1]:.2f}")
