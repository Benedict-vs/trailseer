"""Two checks of the simulated streak at the sample's own geometry (exploratory; prompted by the ideas agent's report of
2026-12-25, data/reviews/ideas_2026-12-25/). Wave optics of sim_streak_ground.py / sim_streak_pixels.py with distance, sweep
speed and turbulence strengths as arguments (the earlier runs used a layer at 10 km distance; the Starlink sample has a median
airmass of 1.93, so 19 km to a layer 10 km above the telescope).

col  Centre of light against the tilt theory. The same phase screens are run three times (high layer only, ground layer only,
     both), so the part that is not the sum of the two layers' separate effects is a time series of its own:
         r(t) = y_both - y_high - y_ground
     Expected for uneven pupil illumination by the high layer weighting the ground layer's local slopes (second order):
     P_r positive, nearly white, larger for slow sweeps and long distances. The ground-only run measures what the ground layer
     does alone beyond its tilt (changing image shape inside the +-6" window); r also contains that once more, because the
     speckle pattern of the 'both' run is a different realisation.
fit  The frozen position fit against windowed centres of light on the SAME simulated pixel image, measured exactly as
     ztf_centroid_compare.py does on real streaks (windows +-4, 6, 9 px), and against the noise-free centre of light of the
     fine streak (+-6 px).

usage: sim_streak_checks.py col|fit <tag> <z km> <V m/s> <r0 high m> <r0 ground m> <N> [workers] [amp DN]
Output data/ztf/sim_checks_<mode>_<tag>.pkl; summary on stdout."""
import pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter, map_coordinates, median_filter
from scipy.signal import csd, welch

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import sim_streak_ground as SG, sim_streak_pixels as SP, sim_streak_waveoptics as W  # noqa: E402
import ztf_flicker_extract as FE  # noqa: E402
from ztf_centroid_compare import WIN, com  # noqa: E402
from trailseer import forward_model as FM, quality as Q, spectra, streak  # noqa: E402

BANDS = ((5, 15), (15, 45), (45, 75), (45, 90), (90, 150), (150, 250))
ANGLES = (15.0, 45.0)


def setup(z: float, v: float, r0h: float, r0g: float) -> None:
    """The simulation modules keep their geometry in module globals; set them in every worker."""
    W.Z = z; W.BIN = W.DX / z * W.AS; W.R0 = r0h; SG.V = v; SG.R0G = r0g


def col(a: tuple) -> dict:
    seed, z, v, r0h, r0g = a; setup(z, v, r0h, r0g); warnings.simplefilter("ignore")
    E = W.field(W.strip(np.random.default_rng(seed))); G = SG.ground(np.random.default_rng(1000 + seed)); n = 6000; g = slice(100, n - 100)
    fs = v / W.DX; ns = int(round(fs / 5.0)); kw = dict(fs=fs, nperseg=ns, detrend="linear")          # 5 Hz bins at every speed
    y, L = {}, {}
    for case, (e, gg) in (("high", (E, None)), ("ground", (None, G)), ("both", (E, G))):
        l, c = SG.streak(e, gg, seed % 2, 200, n); y[case], L[case] = c[g], l[g] - 1
    x = y["high"] + y["ground"]; r = y["both"] - x; f = welch(x, **kw)[0][1:]; P = lambda q: welch(q, **kw)[1][1:]
    return dict(seed=seed, f=f, Py={k: P(q) for k, q in y.items()}, PL={k: P(q) for k, q in L.items()}, Px=P(x), Pr=P(r), Srx=csd(r, x, **kw)[1][1:])


def fit(a: tuple) -> list[dict]:
    seed, z, v, r0h, r0g, amp = a; setup(z, v, r0h, r0g); warnings.simplefilter("ignore"); rng = np.random.default_rng(seed)
    S = SP.fine_streak(W.field(W.strip(rng)), SG.ground(np.random.default_rng(1000 + seed)), seed % 2, 200, 6000).astype(float)
    S = gaussian_filter(S, SP.EXTRA / SP.FINE); S *= amp / np.median(S.max(1)[200:-200]); dt = SP.PX / W.BIN * W.DX / v; out = []
    # noise-free centre of light of the fine streak within +-6 px, in 1 px bins (flux weighted)
    m = (np.arange(S.shape[1]) - (S.shape[1] - 1) / 2) * SP.FINE / SP.PX; k = np.abs(m) <= 6; F0 = S[:, k].sum(1); y0 = (S[:, k] * m[k]).sum(1) / F0
    nb = int(S.shape[0] * SP.FINE / SP.PX); e = (np.arange(nb + 1) * SP.PX / SP.FINE).astype(int); bn = lambda q: np.add.reduceat(q, e[:-1])[:nb] / np.diff(e)
    yb = (bn(F0 * y0) / bn(F0))[40:nb - 40]; tb = np.arange(len(yb)) * dt
    for ang in ANGLES:
        img, geo, w0, w1 = SP.pixelate(S, ang, rng); kw = dict(gain=SP.GAIN, read_noise_e=SP.RN)
        cur = streak.fit_bins_gaussian(img, geo, s_range=(w0, w1), **kw); sig = float(np.nanmedian(cur.width))
        for _ in range(2): tpl = streak.stack_template(img, geo, cur.s, cur.mu, cur.bkg, cur.amp); cur = streak.fit_bins_template(img, geo, tpl, s_range=(w0, w1), mu_guess=cur.mu, **kw)
        ts = streak.centroid_series(cur, pixscale=SP.PX, rate_arcsec_s=SP.PX / dt, trim=40); s = np.asarray(ts["s"]); t = np.arange(len(s)) * dt; p = np.arange(-20., 21.)
        x = geo.centre[0] + s[:, None] * geo.u[0] + p * geo.n[0]; y = geo.centre[1] + s[:, None] * geo.u[1] + p * geo.n[1]
        B = map_coordinates(img, [y, x], order=3, mode="nearest"); B -= median_filter(np.median(B[:, np.abs(p) >= 11], axis=1), 101, mode="nearest")[:, None]
        prof = np.median(B / B[:, np.abs(p) <= 6].sum(1, keepdims=True), axis=0); spl = CubicSpline(p, prof); inner = np.abs(p) <= 15
        ser = {"fit": np.asarray(ts["mu"]) / SP.PX}; resp = {}
        for kk, w in WIN.items():
            resp[kk] = (com(spl(p[inner] - .2), p[inner], w) - com(spl(p[inner] + .2), p[inner], w)) / .4; ser[kk] = com(B, p, w) / resp[kk]
        ser = {kk: spectra.detrend_poly(t, FE.clip(q)[0], 3) for kk, q in ser.items()}
        f, _, _ = FE.psd(ser["fit"], dt, .2); fn = .5 / dt; lat = Q.lattice_mask(f, dt, ang); wb = lat & (f >= .6 * fn) & (f <= .95 * fn); H = spectra.transfer_along_track(f, dt, sig)
        r = dict(seed=seed, angle=ang, f=f, lat=lat, sig=sig, dt=dt, resp=resp, P={}, Wh={})
        for kk, q in ser.items(): Pq = FE.psd(q, dt, .2)[1]; r["Wh"][kk] = float(np.median(Pq[wb])); r["P"][kk] = (Pq - r["Wh"][kk]) / H
        r["P"]["fine6"] = np.interp(f, *FE.psd(spectra.detrend_poly(tb, yb, 3), dt, .2)[:2]) / H; out.append(r)
    return out


def band(f: np.ndarray, P: np.ndarray, lo: float, hi: float, mask: np.ndarray | None = None) -> float:
    m = (f >= lo - .1) & (f <= hi + .1) & (True if mask is None else mask)
    return float(np.mean((P * (f / 25) ** 2)[m])) if m.sum() >= 2 else np.nan


def boot(x: np.ndarray, fn=np.mean, n: int = 400) -> float:
    rng = np.random.default_rng(3); return float(np.std([fn(x[rng.integers(0, len(x), len(x))]) for _ in range(n)]))


def summary_col(R: list[dict], par: dict) -> None:
    f = R[0]["f"]; kw = dict(lam=W.LAM, L0=W.L0, ns=80001, eps=W.EPS); T = lambda r0, v, th: FM.tilt_psd(f, r0, v, th, W.D, **kw) * W.AS ** 2
    Th = T(par["r0h"], par["v"], 0.0); Tg = {0: T(par["r0g"], SG.WG, 0.0), 1: T(par["r0g"], SG.WG, np.pi / 2)}; e = lambda q: q.std(ddof=1) / np.sqrt(len(q))
    print(f"{par['tag']}: z {par['z'] / 1e3:.0f} km, V {par['v']:.0f} m/s, r0 {par['r0h']}/{par['r0g']} m, {len(R)} paired realisations (high, ground, both on the same screens)")
    print("   band [Hz] | high / theory | (ground - its tilt theory) / theory(high) | both / theory(high + ground) | r / theory(high) | r / both     | r [arcsec^2/Hz] | coherence r-tilts | flicker both / high")
    for lo, hi in BANDS:
        b = lambda P: np.array([band(f, P(r), lo, hi) for r in R]); th = band(f, Th, lo, hi); tg = np.array([band(f, Tg[r["seed"] % 2], lo, hi) for r in R]); m = (f >= lo - .1) & (f <= hi + .1)
        hi_, gr, bo, pr = b(lambda r: r["Py"]["high"]), b(lambda r: r["Py"]["ground"]), b(lambda r: r["Py"]["both"]), b(lambda r: r["Pr"]); fl = b(lambda r: r["PL"]["both"]) / b(lambda r: r["PL"]["high"])
        coh = np.abs(np.mean([r["Srx"][m] for r in R], 0)) ** 2 / (np.mean([r["Pr"][m] for r in R], 0) * np.mean([r["Px"][m] for r in R], 0)); raw = np.array([r["Pr"][m].mean() for r in R])
        print(f"   {lo:3d}-{hi:3d}   | {hi_.mean() / th:.2f} ± {e(hi_) / th:.2f}   | {(gr - tg).mean() / th:+.3f} ± {e(gr - tg) / th:.3f}                            | {(bo / (th + tg)).mean():.2f} ± {e(bo / (th + tg)):.2f}"
              f"                  | {pr.mean() / th:+.3f} ± {e(pr) / th:.3f}   | {pr.mean() / bo.mean():.3f}        | {raw.mean():.2e}        | {coh.mean():.2f}              | {fl.mean():.2f} ± {e(fl):.2f}")


def summary_fit(R: list[dict], par: dict) -> None:
    print(f"{par['tag']}: z {par['z'] / 1e3:.0f} km, V {par['v']:.0f} m/s, r0 {par['r0h']}/{par['r0g']} m, brightness {par['amp']:.0f} DN; {len({r['seed'] for r in R})} streaks x {len(ANGLES)} angles; "
          f"sigma {np.median([r['sig'] for r in R]):.2f} px, {R[0]['dt'] * 1e3:.2f} ms per px; responses {({k: round(float(np.median([r['resp'][k] for r in R])), 3) for k in WIN})}")
    print("   fit's power / other measure's power on the same image: median over streaks ± bootstrap SD   (real data, 647 quadrants: 15-45 Hz 1.09 / 1.02 / 0.85 for +-4 / 6 / 9 px)")
    for lo, hi in ((15, 45), (45, 75), (45, 90), (90, 150)):
        row = []
        for k in ("com4", "com6", "com9", "fine6"):
            q = np.array([band(r["f"], r["P"]["fit"], lo, hi, r["lat"]) / band(r["f"], r["P"][k], lo, hi, r["lat"]) for r in R]); q = q[np.isfinite(q) & (q > 0)]
            row.append(f"{k} {np.median(q):.2f} ± {boot(q, np.median):.2f}")
        print(f"   {lo:3d}-{hi:3d} Hz: " + " | ".join(row))
    # end to end: what the pipeline reports (noise floor subtracted, blur corrected) against the tilt formula for the two layers
    kw = dict(lam=W.LAM, L0=W.L0, ns=80001, eps=W.EPS); e = lambda q: q.std(ddof=1) / np.sqrt(len(q)); sd = sorted({r["seed"] for r in R}); row = []
    for lo, hi in ((15, 45), (45, 75), (45, 90), (90, 150)):
        v = []
        for sdd in sd:
            rs = [r for r in R if r["seed"] == sdd]; f = rs[0]["f"]; th = (FM.tilt_psd(f, par["r0h"], par["v"], 0.0, W.D, **kw) + FM.tilt_psd(f, par["r0g"], SG.WG, (sdd % 2) * np.pi / 2, W.D, **kw)) * W.AS ** 2
            v.append(np.mean([band(r["f"], r["P"]["fit"] * SP.PX ** 2, lo, hi, r["lat"]) for r in rs]) / band(f, th, lo, hi))
        v = np.array(v); row.append(f"{lo}-{hi} Hz {v.mean():.2f} ± {e(v):.2f}")
    print("   pipeline / tilt formula (high + ground layer): " + " | ".join(row))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "show":                                   # re-print the summary of a finished run: show col|fit <tag>
        d = pickle.load(open(ROOT / f"data/ztf/sim_checks_{a[2]}_{a[3]}.pkl", "rb")); setup(d["par"]["z"], d["par"]["v"], d["par"]["r0h"], d["par"]["r0g"]); (summary_col if a[2] == "col" else summary_fit)(d["R"], d["par"]); sys.exit()
    mode, tag, z, v, r0h, r0g, N = a[1], a[2], float(a[3]) * 1e3, float(a[4]), float(a[5]), float(a[6]), int(a[7]); nw = int(a[8]) if len(a) > 8 else 6; amp = float(a[9]) if len(a) > 9 else SP.AMP
    par = dict(tag=tag, z=z, v=v, r0h=r0h, r0g=r0g, amp=amp); setup(z, v, r0h, r0g); out = ROOT / f"data/ztf/sim_checks_{mode}_{tag}.pkl"
    with ProcessPoolExecutor(nw) as ex:
        if mode == "col": R = list(ex.map(col, [(s, z, v, r0h, r0g) for s in range(N)]))
        else: R = [r for x in ex.map(fit, [(s, z, v, r0h, r0g, amp) for s in range(N)]) for r in x]
    pickle.dump(dict(R=R, par=par), open(out, "wb")); (summary_col if mode == "col" else summary_fit)(R, par)
