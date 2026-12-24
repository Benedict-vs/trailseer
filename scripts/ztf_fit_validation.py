"""Validation of the linearised position fit against known answers (docs/spec_fit_validation.md; criteria fixed before any run).
Test A: synthetic streak with known wobble, white jitter and changing shape, added beside the real streak in real images.
Test B: wave-optics speckle streaks on the pixel grid. Frozen and linear fits run on the same images.
  python scripts/ztf_fit_validation.py [--na 32] [--nb 12] [--workers 5]"""
import argparse, csv, pickle, sys, warnings, zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter, gaussian_filter1d, median_filter
from scipy.signal import csd, welch

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import pipeline, quality as Q, stitch, streak, ztf  # noqa: E402

iers.conf.auto_download = False; iers.conf.auto_max_age = None
BANDS = {"5-15": (5., 15.), "15-45": (15., 45.), "45-90": (45., 90.), "90-150": (90., 150.), "150-300": (150., 300.), "300-0.9Nyq": (300., None)}
F_SH = np.array([1., 10, 20, 35, 60, 90, 130, 200, 300, 400, 500, 5000])            # Hz; real minus synthetic, data/ztf/shape_fit.log
LEAN = np.array([5.1e-3, 5.1e-4, 2.3e-4, 1.3e-4, 8.3e-5, 5.6e-5, 3.7e-5, 2.4e-5, 1.6e-5, 1.5e-5, 1.3e-5, 1.3e-5])
SIZE = np.array([3.4e-3, 3.4e-4, 1.4e-4, 6.4e-5, 3.6e-5, 2.1e-5, 1.2e-5, 6.4e-6, 4.0e-6, 3.6e-6, 3.1e-6, 3.1e-6])
JIT = 0.03                     # px rms of the per-step white jitter
LIT = True                     # also run the frozen algorithm restricted to the lit window
AMPS = (1, 2, 4)


# ------------------------------------------------------------------ the linear fit
def modes(tpl: streak.Template, smooth: float = 0.35) -> dict:
    h = tpl.p[1] - tpl.p[0]; T = gaussian_filter1d(tpl.T, smooth / h); d = lambda y: np.gradient(y, h); T1 = d(T); T2 = d(T1); return dict(p=tpl.p, T=T, T1=T1, T2=T2, T3=d(T2))


def start_values(fg: streak.BinFits) -> tuple[np.ndarray, np.ndarray, float]:
    """Smooth start position and amplitude per bin, and the background, from the Gaussian fits."""
    ok = np.isfinite(fg.mu) & np.isfinite(fg.amp); mu = np.interp(fg.s, fg.s[ok], fg.mu[ok]); md = median_filter(mu, 31, mode="nearest"); e = mu - md
    mu = np.where(np.abs(e) > 5 * 1.4826 * np.median(np.abs(e)), md, mu); amp = np.interp(fg.s, fg.s[ok], fg.amp[ok])
    return gaussian_filter1d(mu, 2.0), gaussian_filter1d(median_filter(amp, 15, mode="nearest"), 3.0), float(np.nanmedian(fg.bkg))


def fit_bins_linear(img: np.ndarray, geom: streak.StreakGeometry, tpl: streak.Template, fg: streak.BinFits, *, gain: float, read_noise_e: float,
                    half_width: float = 8.0, steps: int = 2) -> streak.BinFits:
    """Weighted linear template fit per 1-px bin on the bins of `fg` (amplitude, position, background, width).
    Step 1 starts from smoothed Gaussian-fit values; each further step from the previous step's own per-bin result.
    Weights come from the smooth model, not from the measured pixel values. Bins with too few pixels are NaN."""
    M = modes(tpl); s, p, fi = streak.band_coords(img.shape, geom, half_width + 4.0); v = img.ravel()[fi].astype(float); n = len(fg.s)
    b = np.floor(s - (fg.s[0] - 0.5)).astype(int); k = (b >= 0) & (b < n); p, v, b = p[k], v[k], b[k]; mu, amp, bkg = start_values(fg); bk = np.full(n, bkg)
    g = lambda key, x: np.interp(x, M["p"], M[key], left=0.0, right=0.0); good = np.zeros(n, bool); wd = np.ones(n); chi = np.full(n, np.nan); npx = np.zeros(n)
    for _ in range(steps):
        x = p - mu[b]; ok = np.abs(x) <= half_width; T, T1 = g("T", x), g("T1", x); base = amp[b] * T + bk[b]
        w = np.where(ok, 1.0 / (np.maximum(base, 0.5 * bkg) / gain + (read_noise_e / gain) ** 2), 0.0); A = np.stack([T, -amp[b] * T1, np.ones_like(T), -amp[b] * x * T1], 1); r = v - base
        N = np.zeros((n, 4, 4)); y = np.zeros((n, 4))
        for i in range(4):
            y[:, i] = np.bincount(b, w * A[:, i] * r, n)
            for j in range(4): N[:, i, j] = np.bincount(b, w * A[:, i] * A[:, j], n)
        npx = np.bincount(b, ok, n); good = (npx >= 10) & (amp > 0); N[~good] = np.eye(4); q = np.linalg.solve(N, y[..., None])[..., 0]; q[~good] = 0
        chi = np.bincount(b, w * (r - (A * q[b]).sum(1)) ** 2, n) / np.maximum(npx - 4, 1); good &= np.abs(q[:, 1]) < 3.0
        mu = mu + np.where(good, q[:, 1], 0.0); amp = np.where(good & (amp + q[:, 0] > 0.2 * amp), amp + q[:, 0], amp); bk = bk + np.where(good, q[:, 2], 0.0); wd = wd * (1 + np.where(good, q[:, 3], 0.0))
    nan = lambda a: np.where(good, a, np.nan)
    return streak.BinFits(fg.s.copy(), nan(mu), np.full(n, np.nan), nan(amp), nan(wd), nan(bk), nan(chi), npx.astype(float))


def shape_modes(tpl: streak.Template) -> tuple[np.ndarray, np.ndarray, np.ndarray, tuple]:
    """Lean (third derivative) and width (second derivative) modes of the profile for the injection: tapered to |x| < 6 px and
    made exactly neutral in total light and centre of light (small admixtures of T and T'), so the truth is the shift alone.
    Returns x, lean, width, and the first moments the raw modes had (diagnostic: template wing noise)."""
    M = modes(tpl); x = M["p"]; a = np.abs(x); tap = np.where(a < 4, 1.0, np.where(a < 6, 0.5 * (1 + np.cos(np.pi * (a - 4) / 2)), 0.0)); I = lambda y: np.trapezoid(y, x)
    B = np.array([M["T"] * tap, -M["T1"] * tap]); G = np.array([[I(B[0]), I(B[1])], [I(B[0] * x), I(B[1] * x)]]); out, raw = [], []
    for L in (-M["T3"] / 6 * tap, M["T2"] / 2 * tap): raw.append(I(L * x) / I(tpl.T)); out.append(L - np.linalg.solve(G, [I(L), I(L * x)]) @ B)
    return x, out[0], out[1], tuple(raw)


# ------------------------------------------------------------------ measures
def cut(b: streak.BinFits, w: tuple[float, float]) -> streak.BinFits:
    m = (b.s >= w[0]) & (b.s < w[1]); return streak.BinFits(*(getattr(b, k)[m] for k in streak.BinFits.__dataclass_fields__))


def bin_truth(s_pix: np.ndarray, d_pix: np.ndarray, w_pix: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Truth per 1-px bin (integer edges in the fit's along-track coordinate): the shift at the bin's own pixels, weighted with
    the fit's sensitivity. At small angles all pixels of a bin sit at one along-track position, up to 0.5 px from the bin centre."""
    k = np.floor(s_pix).astype(int); k0 = k.min(); n = k.max() - k0 + 1; sw = np.bincount(k - k0, w_pix, n)
    return k0 + np.arange(n) + 0.5, np.bincount(k - k0, w_pix * d_pix, n) / np.maximum(sw, 1e-30)


def measures(b: streak.BinFits, win: tuple[float, float], dt: float, truth_c: np.ndarray, truth_v: np.ndarray) -> dict:
    """Gain and incoherent power per band of the fitted position against the truth (both [px]; truth on the fit's bin centres)."""
    c = cut(b, win); miss = float(np.mean(~np.isfinite(c.mu))); ts = streak.centroid_series(c, pixscale=1.0, rate_arcsec_s=1.0 / dt, trim=pipeline.TRIM)
    tr = np.interp(ts["s"], truth_c, truth_v); t = ts["t"]; det = lambda y: y - np.polyval(np.polyfit(t - t.mean(), y, pipeline.DETREND_DEG), t - t.mean()); y, x = det(ts["mu"]), det(tr)
    n = int(round(pipeline.SEG_S / dt)); kw = dict(fs=1 / dt, nperseg=n, detrend="linear"); f, Pxx = welch(x, **kw); _, Pyy = welch(y, **kw); _, Pxy = csd(x, y, **kw); out = dict(miss=miss, clipped=ts["n_clipped"] / len(y))
    for k, (lo, hi) in BANDS.items():
        m = (f > lo - .3 * f[1]) & (f < (hi or 0.9 * 0.5 / dt) + .3 * f[1]); out[k] = (float(Pxy[m].real.sum() / Pxx[m].sum()), float(np.mean(Pyy[m] - np.abs(Pxy[m]) ** 2 / Pxx[m]) * ztf.ZTF_PIXSCALE ** 2)) if m.sum() >= 3 else (np.nan, np.nan)
    return out


def frozen(img, msk, gain, rn):
    g, ft, tpl = streak.extract(img, msk, method="template", gain=gain, read_noise_e=rn); return g, ft, Q.lit_window(ft.s, ft.amp)


def frozen_lit(img, g, win, gain, rn):
    """The frozen algorithm on the lit window only: the template is not stacked from bins without streak light."""
    r = (win[0] - 60, win[1] + 60); cur = streak.fit_bins_gaussian(img, g, gain=gain, read_noise_e=rn, s_range=r)
    for _ in range(2): tpl = streak.stack_template(img, g, cur.s, cur.mu, cur.bkg, cur.amp); cur = streak.fit_bins_template(img, g, tpl, gain=gain, read_noise_e=rn, s_range=r, mu_guess=cur.mu)
    return cur


def linear(img, g, win, gain, rn):
    fg = streak.fit_bins_gaussian(img, g, gain=gain, read_noise_e=rn, s_range=(win[0] - 60, win[1] + 60)); tpl = streak.stack_template(img, g, fg.s, fg.mu, fg.bkg, fg.amp)
    return {st: fit_bins_linear(img, g, tpl, fg, gain=gain, read_noise_e=rn, steps=st) for st in (1, 2)}


# ------------------------------------------------------------------ test A
def gp(n: int, d: float, psd, rng) -> np.ndarray:
    """Gaussian series with one-sided PSD psd(f) [unit^2 per cycle/px], sampled every d px (white check: scripts log)."""
    f = np.fft.rfftfreq(n, d); S = np.zeros_like(f); S[1:] = psd(f[1:]); X = np.sqrt(S * n / (2 * d)) * (rng.normal(size=len(f)) + 1j * rng.normal(size=len(f))) / np.sqrt(2); X[0] = 0; return np.fft.irfft(X, n)


def job_a(a: tuple) -> dict:
    m, p = a; warnings.simplefilter("ignore")
    try:
        import ztf_consistency_scan as CS, ztf_amplitude_test as AT
        d = ROOT / m["dir"]; fs = pickle.load(open(d / f"framespectrum_v2_{m['name']}.pkl", "rb")); h = fits.getheader(d / m["sci"]); gain, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7)); jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
        jd, c = stitch.track_icrs(m["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(m["tle1"], m["tle2"])); trk = stitch.quadrant_track(fits.getheader(d / m["msk"]), jd, stitch.shift_track(c, float(m["dlon_deg"]), float(m["dlat_deg"])))
        sel, _ = stitch.select_mask(fits.getdata(d / m["msk"]), trk, 150.0); img = fits.getdata(d / m["sci"]).astype(float); ny, nx = img.shape; g = streak.refine_geometry(img, streak.geometry_from_mask(sel), gain=gain, read_noise_e=rn); w0, w1 = fs.meta["s_window"]
        fg = streak.fit_bins_gaussian(img, g, gain=gain, read_noise_e=rn, s_range=(w0, w1)); tpl = streak.stack_template(img, g, fg.s, fg.mu, fg.bkg, fg.amp); M = modes(tpl); amp = float(np.nanmedian(fg.amp)); bkg0 = float(np.nanmedian(fg.bkg)); img = np.where(np.isfinite(img), img, bkg0)
        best = None                                       # longest part of the lit window whose +-16 px band lies inside the image, over the offsets
        for o in (45., -45., 80., -80.):
            sg = np.arange(w0, w1); e = np.array([g.centre[None] + sg[:, None] * g.u[None] + (o + k) * g.n[None] for k in (-16, 16)]); ins = ((e > 1) & (e < np.array([nx, ny]) - 2)).all((0, 2))
            dd = np.diff(np.r_[0, ins.astype(int), 0]); st, en = np.flatnonzero(dd == 1), np.flatnonzero(dd == -1)
            if len(st) and (best is None or (en - st).max() > best[2] - best[1]): k = int(np.argmax(en - st)); best = (o, sg[st[k]], sg[en[k] - 1])
        o, a0, a1 = best
        if a1 - a0 < 1500: raise ValueError(f"only {a1 - a0:.0f} bins of room")
        gi = streak.StreakGeometry(g.centre + o * g.n, g.u, g.n); rng = np.random.default_rng(zlib.crc32((m["pass_id"] + m["ccd"] + m["qid"]).encode())); h4 = 0.25; sgr = np.arange(a0 - 60, a1 + 60, h4); nn = len(sgr)
        SH = CS.Shape2(25.0); V, th = CS.layer_motion(p, np.array([1e4])); lev = 10 ** AT.amplitude(fs, p["W"], (15., 45.), 2.0); f0 = np.arange(15., 45.1, 5.); k = lev / np.mean(SH(f0, V[0], th[0]) * (f0 / 25) ** 2); hz = lambda q: q / fs.dt      # cycles/px -> Hz
        sw = gaussian_filter1d(gp(nn, h4, lambda q: k * SH(hz(q), V[0], th[0]) / fs.dt, rng), fs.sigma_px / h4) / ztf.ZTF_PIXSCALE                          # px
        sh = lambda tab: gp(nn, h4, lambda q: np.exp(np.interp(np.log(hz(q)), np.log(F_SH), np.log(tab))) / fs.dt, rng); a3, a2 = sh(LEAN), sh(SIZE); ph = rng.random(); jit = rng.normal(0, JIT, int(nn * h4) + 3)[np.floor((sgr - sgr[0]) + ph).astype(int)]
        x, L3, L2, raw = shape_modes(tpl)
        Y, X = np.mgrid[0:ny, 0:nx]; pp = (X - gi.centre[0]) * gi.n[0] + (Y - gi.centre[1]) * gi.n[1]; near = np.abs(pp) < 14; ss = ((X - gi.centre[0]) * gi.u[0] + (Y - gi.centre[1]) * gi.u[1])[near]; pp = pp[near]; lit = (ss >= a0) & (ss <= a1); ip = lambda y: np.interp(ss, sgr, y)
        msk = np.zeros(img.shape, np.int32); msk[near] = (np.abs(pp) < 2.5) & lit; out = dict(pass_id=m["pass_id"], ccd=m["ccd"], qid=m["qid"], dt=fs.dt, sig=fs.sigma_px, amp=amp, nbin=float(a1 - a0), res={}); a_ = abs(fs.angle_deg) % 90; out["angle"] = min(a_, 90 - a_)
        for A in AMPS:
            dsp = A * sw + jit; xx = pp - ip(dsp); md = amp * (np.interp(xx, tpl.p, tpl.T, left=0, right=0) + ip(a3) * np.interp(xx, x, L3, left=0, right=0) + ip(a2) * np.interp(xx, x, L2, left=0, right=0)); md = np.where(lit, md, 0.0)
            inj = img.copy(); inj[near] += np.random.default_rng([A, 7]).poisson(np.maximum(md, 0) * gain) / gain
            wt = np.where(lit, np.interp(xx, x, M["T1"], left=0, right=0) ** 2 / (amp * np.interp(xx, tpl.p, tpl.T, left=0, right=0) + bkg0), 0.0)
            if A == 1:
                gg, ft, win = frozen(inj, msk, gain, rn); sft = float((gg.centre - gi.centre) @ gi.u); tc, tv = bin_truth(ss - sft, ip(dsp), wt); out["res"]["frozen", 1] = measures(ft, win, fs.dt, tc, tv)
                out["win"] = win; out["align"] = (sft, float(gg.u @ gi.u), float(gg.n @ gi.n)); out["line"] = int(np.isfinite(ft.s).sum()); out["raw_moments"] = raw
                if LIT: out["res"]["frozen_lit", 1] = measures(frozen_lit(inj, gg, win, gain, rn), win, fs.dt, tc, tv)
            tc, tv = bin_truth(ss - sft, ip(dsp), wt)
            for st, b in linear(inj, gg, win, gain, rn).items(): out["res"][f"linear{st}", A] = measures(b, win, fs.dt, tc, tv)
        return out
    except Exception as e:
        return dict(error=f"{m['pass_id']}: {type(e).__name__}: {e}")


# ------------------------------------------------------------------ test B
def job_b(seed: int) -> list[dict]:
    warnings.simplefilter("ignore"); import sim_streak_ground as SG, sim_streak_pixels as SP, sim_streak_waveoptics as W
    try:
        rng = np.random.default_rng(seed); E = W.field(W.strip(rng)); S = SP.fine_streak(E, SG.ground(np.random.default_rng(1000 + seed)), seed % 2, 200, 6000); S = gaussian_filter(S, SP.EXTRA / SP.FINE); S *= SP.AMP / np.median(S.max(1)[200:-200])
        dt = SP.PX / W.BIN * W.DX / SG.V; pf = (np.arange(S.shape[1]) - (S.shape[1] / 2 - .5)) * SP.FINE / SP.PX; fl = S.sum(1)
        kb = max(int(round(SP.PX / SP.FINE)), 1); bx = lambda y: np.convolve(y, np.ones(kb) / kb, "same"); col = bx(S @ pf) / np.maximum(bx(fl), 1e-9 * fl.max());     # centre of light, averaged over one pixel length
        sf = (np.arange(S.shape[0]) - (S.shape[0] / 2 - .5)) * SP.FINE / SP.PX; out = []
        for ang in SP.ANGLES:
            img, g, w0, w1 = SP.pixelate(S, ang, rng); fg = streak.fit_bins_gaussian(img, g, gain=SP.GAIN, read_noise_e=SP.RN, s_range=(w0, w1)); cur, win = fg, (w0 + 5, w1 - 5)
            for _ in range(2): tpl = streak.stack_template(img, g, cur.s, cur.mu, cur.bkg, cur.amp); cur = streak.fit_bins_template(img, g, tpl, gain=SP.GAIN, read_noise_e=SP.RN, s_range=(w0, w1), mu_guess=cur.mu)
            tp1 = streak.stack_template(img, g, fg.s, fg.mu, fg.bkg, fg.amp); M = modes(tp1); sp_, pp_, _ = streak.band_coords(img.shape, g, 5.0); dp = np.interp(sp_, sf, col); xx = pp_ - dp
            tc, tv = bin_truth(sp_, dp, np.interp(xx, M["p"], M["T1"]) ** 2 / (np.interp(xx, M["p"], M["T"]) * float(np.nanmedian(fg.amp)) + SP.SKY))
            r = dict(angle=ang, seed=seed, dt=dt, res={("frozen", 1): measures(cur, win, dt, tc, tv)})
            for st in (1, 2): r["res"][f"linear{st}", 1] = measures(fit_bins_linear(img, g, tp1, fg, gain=SP.GAIN, read_noise_e=SP.RN, steps=st), win, dt, tc, tv)
            out.append(r)
        return out
    except Exception as e:
        return [dict(error=f"seed {seed}: {type(e).__name__}: {e}")]


# ------------------------------------------------------------------ report
def med(R, fit, A, band, i):
    x = np.array([r["res"][fit, A][band][i] for r in R if (fit, A) in r["res"]]); x = x[np.isfinite(x)]; rng = np.random.default_rng(1)
    return (np.median(x), np.std([np.median(rng.choice(x, len(x))) for _ in range(400)])) if len(x) else (np.nan, np.nan)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--na", type=int, default=32); ap.add_argument("--nb", type=int, default=12); ap.add_argument("--workers", type=int, default=5); a = ap.parse_args()
    w = gp(40000, 0.25, lambda q: np.ones_like(q), np.random.default_rng(0)); print(f"generator check: white series of PSD 1 has variance x 2 d = {w.var() * 2 * 0.25:.3f}", flush=True)
    import ztf_consistency_scan as CS
    P = {p["pass_id"]: p for p in CS.add_geometry(CS.load_passes())}; J = []
    for mf in sorted(D.glob("manifest_starlink2022*.csv")):
        for r in csv.DictReader(open(mf)):
            f = ROOT / r["dir"] / f"framespectrum_v2_{r['name']}.pkl"
            if r["pass_id"] in P and f.exists():
                x = pickle.load(open(f, "rb"))
                if x.n_samples == P[r["pass_id"]]["fs"].n_samples and np.array_equal(x.y, P[r["pass_id"]]["fs"].y): aa = abs(x.angle_deg) % 90; J.append((min(aa, 90 - aa), r, P[r["pass_id"]]))
    J.sort(key=lambda x: x[0]); J = [(r, p) for _, r, p in J[::max(1, len(J) // a.na)]][:a.na + 8]
    with ProcessPoolExecutor(a.workers) as ex:
        RA = list(ex.map(job_a, J)) if a.na else []; RB = [r for x in ex.map(job_b, range(a.nb)) for r in x] if a.nb else []
    bad = [r["error"] for r in RA + RB if "error" in r]; RA = [r for r in RA if "error" not in r]; RB = [r for r in RB if "error" not in r]; pickle.dump((RA, RB), open(D / "fit_validation.pkl", "wb"))
    print(f"Test A: {len(RA)} sections; Test B: {len(RB)} streaks; errors: {bad[:6]}")
    fmt = lambda t: f"{t[0]:.3f}±{t[1]:.3f}"
    if RA:
        print("TEST A  gain (recovered against truth), median over sections ± bootstrap SD")
        print(f"   lit window {np.median([r['nbin'] for r in RA]):.0f} of {np.median([r['line'] for r in RA]):.0f} bins on the line (median); first moments of the raw shape modes before neutralising: lean {np.median([abs(r['raw_moments'][0]) for r in RA]):.3f}, width {np.median([abs(r['raw_moments'][1]) for r in RA]):.3f} px")
        for b in BANDS: print(f"   {b:11s} frozen, lit window {fmt(med(RA, 'frozen_lit', 1, b, 0))} (literal extract {fmt(med(RA, 'frozen', 1, b, 0))}) | linear 1 step x1 {fmt(med(RA, 'linear1', 1, b, 0))} x2 {fmt(med(RA, 'linear1', 2, b, 0))} x4 {fmt(med(RA, 'linear1', 4, b, 0))} | linear 2 steps x1 {fmt(med(RA, 'linear2', 1, b, 0))} x2 {fmt(med(RA, 'linear2', 2, b, 0))} x4 {fmt(med(RA, 'linear2', 4, b, 0))}")
        print("TEST A  incoherent power relative to the frozen fit (median of per-section ratios), x1")
        for b in BANDS:
            for ft in ("linear1", "linear2"):
                x = np.array([r["res"][ft, 1][b][1] / r["res"]["frozen_lit", 1][b][1] for r in RA]); x = x[np.isfinite(x)]; print(f"   {b:11s} {ft}: {np.median(x):.3f}±{np.std([np.median(np.random.default_rng(i).choice(x, len(x))) for i in range(300)]):.3f}", end="")
            print(f"   | frozen (lit window) incoherent power {med(RA, 'frozen_lit', 1, b, 1)[0]:.2e}, literal extract {med(RA, 'frozen', 1, b, 1)[0]:.2e} arcsec^2/Hz")
        print("   missing bins: " + ", ".join(f"{ft} {100 * np.mean([r['res'][ft, 1]['miss'] for r in RA]):.2f}%" for ft in ("frozen_lit", "linear1", "linear2")) + "; replaced as outliers: " + ", ".join(f"{ft} {100 * np.mean([r['res'][ft, 1]['clipped'] for r in RA]):.2f}%" for ft in ("frozen_lit", "linear1", "linear2")))
        for lab, key, cuts in (("angle", "angle", (0, 10, 25, 46)), ("brightness", "amp", (0, np.median([r["amp"] for r in RA]), 1e9)), ("blur", "sig", (0, np.median([r["sig"] for r in RA]), 9))):
            for lo, hi in zip(cuts[:-1], cuts[1:]):
                S = [r for r in RA if lo <= r[key] < hi]
                if S: print(f"   split {lab} {lo:.3g}-{hi:.3g} ({len(S)}): gain 15-45 / 45-90 / 90-150 / 300+: frozen (lit) " + " ".join(f"{med(S, 'frozen_lit', 1, b, 0)[0]:.3f}" for b in ("15-45", "45-90", "90-150", "300-0.9Nyq")) + " | linear2 " + " ".join(f"{med(S, 'linear2', 1, b, 0)[0]:.3f}" for b in ("15-45", "45-90", "90-150", "300-0.9Nyq")))
    if RB:
        print("TEST B  gain against the centre of light of the noise-free streak")
        for ang in sorted({r["angle"] for r in RB}):
            S = [r for r in RB if r["angle"] == ang]
            for b in list(BANDS)[:5]: print(f"   angle {ang:4.0f} {b:8s} frozen {fmt(med(S, 'frozen', 1, b, 0))} | linear1 {fmt(med(S, 'linear1', 1, b, 0))} | linear2 {fmt(med(S, 'linear2', 1, b, 0))} | incoherent power linear2 / frozen {np.median([r['res']['linear2', 1][b][1] / r['res']['frozen', 1][b][1] for r in S]):.2f}")
