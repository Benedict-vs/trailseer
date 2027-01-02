#!/usr/bin/env python
"""Does the satellite's speed set the strength of the streak wobble? Test with slow satellites (docs/prereg_slow_satellites.md).

  measure   fits the planned images; prints only how many streaks each cut removes, never a wobble strength
  test      statistics and verdicts; once
The inputs come from scripts/slow_satellites/{sample,inputs}.py; scripts/slow_satellites/testpower.py runs the same statistics on invented data.
usage: ztf_slow_test.py measure|test --images DIR --out DIR [--workers 14] [--list CSV]"""
from __future__ import annotations

import argparse, csv, pickle, sys, warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]; DOC = ROOT / "docs/slow_satellites"; PRIV = ROOT / "data/slow_inputs"
from trailseer import quality as Q, spectra, streak, streakfit, ztf  # noqa: E402

BAND = (15., 25.); SEG = .4; FREF = 25.                                  # Hz, s, Hz
SEARCH_PX, MAX_TURN, DET_MIN = 150., 1., 12.                             # px, deg, standard deviations
DARK, DARK_MAX, MISS_MAX = .2, .1, .1                                    # a bin below 20% of the median light is dark; at most 10% dark, 10% without a fit
DUR_MIN = {"S": 3., "C": 1.5}; BINS_MIN = 3; NOISE_MAX = .5              # s; frequencies; noise / Starlink reference
WIN_D, NREF = 1.5 / 24, 3                                                # Starlink passes within 1.5 h, at least 3
FLOOR = .05; SCAT = .25; TURNS = 16; UNUSABLE = 1 << 25                                                  # smallest power ratio; scatter per streak [dex] in the fits
MODELS = [(h, L0) for L0 in (8., 25.) for h in ("single 6 km", "single 10 km", "single 14 km", "HV-5/7 free")]; WINDH = (6e3, 8e3, 1e4)
MIN_NIGHTS, MIN_SLOW, MIN_CTRL = 12, 20, 10
G0 = ("X", "gx", "gy", "ex", "ey", "nx", "ny")                            # airmass; ground-frame rate [rad/s] and the east and north unit vectors along / across the streak


# ------------------------------------------------------------------------------------------------ measurement
def first_pass(img, geom, half):
    """Gaussian fit of all 1-px bins at once on a resampled band: start values for the own-bins fit."""
    from scipy.ndimage import map_coordinates
    ny, nx = img.shape; s = np.arange(-int(half) - 1, int(half) + 1) + .5; q = geom.centre + s[:, None] * geom.u
    i = np.flatnonzero((q[:, 0] > 14) & (q[:, 0] < nx - 14) & (q[:, 1] > 14) & (q[:, 1] < ny - 14)); s, q = s[i[0]:i[-1] + 1], q[i[0]:i[-1] + 1]; p = np.arange(-12, 12.1, .5)
    V = map_coordinates(img, [q[:, 1][:, None] + p * geom.n[1], q[:, 0][:, None] + p * geom.n[0]], order=1); B = np.median(V, 1); pr = np.median(V - B[:, None], 0); c0 = p[np.argmax(pr)]; n = len(s); sg, mu, A = np.full(n, 1.1), np.full(n, c0), np.full(n, pr.max()); w = (np.abs(p - c0) < 8).astype(float)
    for _ in range(25):
        z = (p - mu[:, None]) / sg[:, None]; e = np.exp(-.5 * z ** 2); J = np.stack([e, A[:, None] * e * z / sg[:, None], np.ones_like(e), A[:, None] * e * z ** 2 / sg[:, None]], -1); r = V - A[:, None] * e - B[:, None]
        N = np.einsum("kpi,p,kpj->kij", J, w, J); N += np.einsum("kii->ki", N)[:, None] * np.eye(4) * .05 + 1e-9 * np.eye(4); d = np.linalg.solve(N, np.einsum("kpi,p,kp->ki", J, w, r)[..., None])[..., 0]
        A = A + d[:, 0]; mu = np.clip(mu + np.clip(d[:, 1], -.5, .5), c0 - 3, c0 + 3); B = B + d[:, 2]; sg = np.clip(sg + np.clip(d[:, 3], -.3, .3), .5, 3.)
    return streak.BinFits(s, mu, np.full(n, .05), A, sg, B, np.ones(n), np.full(n, 24))


def band_power(y, dt, angle, sig):
    """Mean of (P - W) / H (f / 25 Hz)^2 over the usable frequencies of the band [arcsec^2/Hz], its statistical error, the noise in the same unit, the number of frequencies."""
    from scipy.signal import welch
    y = spectra.detrend_poly(np.arange(len(y)) * dt, np.asarray(y, float)); n = min(int(round(SEG / dt)), len(y)); f, P = welch(y, fs=1 / dt, nperseg=n, detrend="linear"); f, P = f[1:], P[1:]; L = Q.lattice_mask(f, dt, angle); fn = .5 / dt
    W = float(np.median(P[L & (f >= .6 * fn) & (f <= .95 * fn)])); H = spectra.transfer_along_track(f, dt, sig); m = L & (f >= BAND[0]) & (f < BAND[1]); c = (f[m] / FREF) ** 2 / H[m]; k = max(len(y) * dt / SEG * 1.9 - 1, 1)
    return (float(np.mean((P[m] - W) * c)), float(np.sqrt(np.sum((P[m] * c) ** 2) * 1.5 / k) / m.sum()), float(np.mean(W * c)), int(m.sum())) if m.any() else (np.nan, np.nan, np.nan, 0)


def fit_streak(img, a, b, rate, gain, rn):
    """Streak near the predicted line a -> b [px]: search, straight line, lit part, own-bins fit. Returns a dict with the series or with the reason of rejection."""
    from scipy.ndimage import map_coordinates
    L = np.hypot(*(b - a)); u = (b - a) / L; n = np.array([-u[1], u[0]]); s = np.arange(0, L, 3.); p = np.arange(-SEARCH_PX, SEARCH_PX + .5, .5); best = (0., 0., 0.)
    for da in np.radians((-.6, -.4, -.2, 0, .2, .4, .6)):
        ua = np.cos(da) * u + np.sin(da) * n; na = np.array([-ua[1], ua[0]]); q = (a + b) / 2 + (s - L / 2)[:, None] * ua
        V = map_coordinates(img, [q[:, 1][:, None] + p * na[1], q[:, 0][:, None] + p * na[0]], order=1, cval=np.nan); V = V[np.isfinite(V).mean(1) > .5]
        if len(V) < 50: continue
        sm = np.convolve(np.nan_to_num(np.nanmedian(V - np.nanmedian(V, 1)[:, None], 0)), np.ones(5) / 5, "same"); md = np.median(sm); i = int(np.argmax(sm)); z = (sm[i] - md) / max(1.4826 * np.median(np.abs(sm - md)), 1e-9)
        if z > best[0]: best = (float(z), float(da), float(p[i]))
    o = dict(det=best[0], off=best[2])
    if best[0] < DET_MIN: return dict(o, cut="not seen")
    ua = np.cos(best[1]) * u + np.sin(best[1]) * n; ce = (a + b) / 2 + best[2] * np.array([-ua[1], ua[0]]); half = L / 2
    for _ in range(3):                                                    # straight line from medians of 50-px blocks; then the longest lit run
        geom = streak.StreakGeometry(ce, *streak._orient(ua)); f0 = first_pass(img, geom, half); w = Q.lit_window(f0.s, f0.amp)
        if w is None or w[1] - w[0] < 150: return dict(o, cut="too short or dark")
        k = (f0.s >= w[0]) & (f0.s <= w[1]); sl, b0 = streakfit.streak_line(f0.s[k], f0.mu[k]); th = np.arctan(sl); ce = ce + b0 * geom.n; ua = np.cos(th) * geom.u + np.sin(th) * geom.n
    geom = streak.StreakGeometry(ce, *streak._orient(ua)); f0 = first_pass(img, geom, half); w = Q.lit_window(f0.s, f0.amp); angle = geom.angle_deg; o["turn"] = float((angle - np.degrees(np.arctan2(u[1], u[0])) + 90) % 180 - 90)
    if abs(o["turn"]) > MAX_TURN: return dict(o, cut="wrong angle")
    k = (f0.s >= w[0]) & (f0.s <= w[1]); f0 = streak.BinFits(*(getattr(f0, c)[k] for c in streak.BinFits.__dataclass_fields__)); f, prof, _ = streakfit.fit_bins(img, geom, mode="hard", gain=gain, read_noise_e=rn, start=f0, s_range=(f0.s[0] - .5, f0.s[-1] + .75)); ok = np.isfinite(f.mu)
    if ok.sum() < 150: return dict(o, cut="too short or dark")
    dt = ztf.ZTF_PIXSCALE / rate; amp = np.where(ok, f.amp, 0.) * prof(np.arange(-5, 5.01, .1)).max(); light = np.convolve(amp, np.ones(5) / 5, "same"); cs = streak.centroid_series(streak.BinFits(f.s, np.interp(f.s, f.s[ok], f.mu[ok]), f.sig_mu, amp, f.width, f.bkg, f.chi2, f.npix), pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=rate, trim=10)
    sky = np.sqrt(np.nanmedian(f.bkg) / gain + (rn / gain) ** 2); o.update(y=cs["mu"], dt=dt, angle=angle, sig=float(np.median(f0.width)), dur=len(cs["mu"]) * dt, miss=float(1 - ok.mean()), dark=float((light < DARK * np.median(light)).mean()), snr=float(np.median(amp[ok]) / sky), clipped=cs["n_clipped"] / len(cs["mu"]), cut="")
    o["A"], o["e"], o["noise"], o["bins"] = band_power(o["y"], dt, angle, o["sig"]); return o


def extend(a, b, px=200.):
    """The predicted ends can be wrong by a second of motion: search 200 px beyond both."""
    u = (b - a) / np.hypot(*(b - a)); return a - px * u, b + px * u


def image_files(r, d): return sorted(Path(d).glob(f"{r['filefracday']}_*c{int(r['ccd']):02d}*q{r['qid']}*/*sciimg.fits"))


def measure_one(a):
    r, d = a; warnings.simplefilter("ignore")
    try:
        from astropy.io import fits; from astropy.wcs import WCS
        f = image_files(r, d)
        if len(f) != 1: return dict(r, cut="", error=f"{len(f)} image files")
        h = fits.getheader(f[0]); img = fits.getdata(f[0]).astype(float); x, y = WCS(h).all_world2pix([float(r["ra0"]), float(r["ra1"])], [float(r["dec0"]), float(r["dec1"])], 0)
        return dict(r, error="", infobits=h.get("INFOBITS"), **fit_streak(img, *extend(np.array([x[0], y[0]]), np.array([x[1], y[1]])), float(r["rate"]), float(h.get("GAIN", 6.)), float(h.get("READNOI", 8.7))))
    except Exception as e: return dict(r, cut="", error=f"{type(e).__name__}: {e}")


# ------------------------------------------------------------------------------------------------ prediction and statistics
class Air:
    """Power of frozen air at 15-25 Hz (scaled like band_power) for streak geometries and wind profiles."""

    def __init__(self):
        import ztf_consistency_scan as CS
        self.CS = CS; self.P = CS.profiles(); self.sh = {L0: CS.Shape2(L0) for L0 in (8., 25.)}; self.f = np.arange(BAND[0], BAND[1], 2.5)

    def power(self, g, wind, model):
        """g: dict of arrays (names G0), wind: (z, u, v) profile; model: (profile name or tuple of heights, L0)."""
        name, L0 = model; h, c = self.P[name] if isinstance(name, str) else (np.array(name), np.ones(len(name))); z, wu, wv = wind; sh = self.sh[L0]; out = 0.
        for hi, ci in zip(h, c):
            e, n = np.interp(ztf.ZTF_ALT + hi, z, wu), np.interp(ztf.ZTF_ALT + hi, z, wv); a = g["gx"] * hi * g["X"] - e * g["ex"] - n * g["nx"]; b = g["gy"] * hi * g["X"] - e * g["ey"] - n * g["ny"]; V = np.maximum(np.hypot(a, b), .5); c2 = (a / V) ** 2
            lk = np.log(self.f[None] / V[:, None]); t = np.interp(lk, sh.lk, sh.T, left=sh.T[0], right=0.); l = np.interp(lk, sh.lk, sh.L, left=sh.L[0], right=0.); out = out + ci * g["X"] * np.mean((c2[:, None] * t + (1 - c2[:, None]) * l) / V[:, None] * (self.f / FREF) ** 2, 1)
        return out


class Setup:
    """Everything the statistics need apart from the measured slow streaks: reference level per pass and predictions for every night's wind."""

    def __init__(self, rows, ref, winds, levels_only=False):
        self.rows = rows; self.night = np.array([r["night"] for r in rows]); jd = np.array([float(r["jd"]) for r in rows]); self.N = sorted(winds); g = lambda R: {k: np.array([float(r[k]) for r in R]) for k in G0}; gs, gr = g(rows), g(ref)
        rn, rj, rp = np.array([r["night"] for r in ref]), np.array([float(r["jd"]) for r in ref]), np.array([r["pass_id"] for r in ref]); rl = np.log10(np.clip([float(r["A"]) for r in ref], 1e-9, None)) - np.log10(gr["X"])
        by = []; self.ref = np.full(len(rows), np.nan); self.lrate = np.full(len(rows), np.nan); self.X = gs["X"]; self.rate = np.array([float(r["rate"]) for r in rows]); rr = np.array([float(r["rate"]) for r in ref])
        for i, r in enumerate(rows):
            k = np.flatnonzero((rn == r["night"]) & (np.abs(rj - jd[i]) < WIN_D)); U = np.unique(rp[k]); by.append([k[rp[k] == p] for p in U])
            if len(U) >= NREF: self.ref[i] = np.median([np.median(rl[q]) for q in by[-1]]); self.lrate[i] = np.log10(self.rate[i]) - np.median([np.median(np.log10(rr[q])) for q in by[-1]])
        if levels_only: return
        air = Air(); rel = lambda lp, lr: np.array([lp[i] - np.log10(self.X[i]) - np.median([np.median(lr[q] - np.log10(gr["X"][q])) for q in by[i]]) if len(by[i]) >= NREF else np.nan for i in range(len(rows))])
        ev = (jd + .5) % 1 * 24 < 8; rev = (rj + .5) % 1 * 24 < 8; half = lambda gg, late, n, m: np.where(late, np.log10(air.power(gg, winds[n][0], m)), np.log10(air.power(gg, winds[n][1], m)))
        self.swept = np.full((len(rows), len(MODELS)), np.nan)
        for n in self.N:
            k = np.flatnonzero(self.night == n); q = np.flatnonzero(rn == n)
            if not len(k): continue
            for j, m in enumerate(MODELS):
                lp, lr = np.full(len(rows), np.nan), np.full(len(ref), np.nan); lp[k] = half({a: v[k] for a, v in gs.items()}, ev[k], n, m); lr[q] = half({a: v[q] for a, v in gr.items()}, rev[q], n, m); self.swept[k, j] = rel(lp, lr)[k]
        # table for the exchange of winds: column = night whose winds are used; layers at 6, 8, 10 km, mean over both outer scales in the logarithm
        tab = lambda w: rel(sum(half(gs, ev, w, (WINDH, L0)) for L0 in (8., 25.)) / 2, sum(half(gr, rev, w, (WINDH, L0)) for L0 in (8., 25.)) / 2); self.table = np.stack([tab(n) for n in self.N], 1); self.col = np.array([self.N.index(n) for n in self.night])
        # the same with the night's own wind speed but its direction turned by k x 22.5 degrees; column 0 is the true direction
        self.turned = np.full((len(rows), TURNS), np.nan)
        for n in self.N:
            k, q = self.night == n, rn == n
            if not k.any(): continue
            for a in range(TURNS):
                c, s = np.cos(2 * np.pi * a / TURNS), np.sin(2 * np.pi * a / TURNS); winds["turned"] = tuple((z, c * u - s * v, s * u + c * v) for z, u, v in winds[n]); self.turned[k, a] = tab_night(tab, gs, gr, k, q, half, rel, ev, rev)
        winds.pop("turned", None)
        # what would be added to a detector pattern by shaking along the wind (10 km and surface; a streak shows only the motion across itself) and by a shared part present only when the 10 km wind has an easterly component; each Starlink pass with its own geometry
        def along(gg, nn, late, h):
            w = [winds[a][0 if b else 1] for a, b in zip(nn, late)]; u, v = (np.array([np.interp(ztf.ZTF_ALT + h, x[0], x[c]) for x in w]) for c in (1, 2)); return (u * gg["ey"] + v * gg["ny"]) ** 2
        self.shake = np.empty((len(rows), 3)); easterly = lambda nn, late: np.array([float(np.interp(ztf.ZTF_ALT + 1e4, *winds[a][0 if b else 1][:2]) < 0) for a, b in zip(nn, late)])
        for a, h in enumerate((1e4, 30., None)):
            s, q = (along(gs, self.night, ev, h), along(gr, rn, rev, h)) if h else (easterly(self.night, ev), easterly(rn, rev)); mix = lambda x, v, X: np.log10(.75 * v / rr.mean() + .25 * x / q.mean()) + np.log10(X); self.shake[:, a] = rel(mix(s, self.rate, gs["X"]), mix(q, rr, gr["X"])) - self.lrate


def tab_night(tab, gs, gr, k, q, half, rel, ev, rev):
    """Prediction with the winds stored under "turned", worked out only for one night's streaks (k) and Starlink passes (q)."""
    lp, lr = np.full(len(k), np.nan), np.full(len(q), np.nan); f = lambda g, m, late: sum(half({a: v[m] for a, v in g.items()}, late[m], "turned", (WINDH, L0)) for L0 in (8., 25.)) / 2; lp[k] = f(gs, k, ev); lr[q] = f(gr, q, rev); return rel(lp, lr)[k]


def t_sf(t, df):
    from scipy.stats import t as T
    return float(T.sf(t, df))


def night_means(v, n):
    U = sorted(set(n)); return np.array([v[n == u].mean() for u in U]), U


def statistics(S: Setup, y, e, slow, rng, nperm=100000, nboot=1000, full=True):
    """y: log10 of power ratio (power / airmass over the Starlink reference), floored; e: statistical error [dex]; slow: group flag; all finite."""
    rb, r3, r4, r5 = rng.spawn(4); n = S.night; o = {}; m, U = night_means(y[slow], n[slow]); o.update(n_slow=int(slow.sum()), n_ctrl=int((~slow).sum()), nights=len(U), mean=float(m.mean()), se=float(m.std(ddof=1) / np.sqrt(len(m)))); o["p1"] = t_sf(-o["mean"] / o["se"], len(m) - 1)
    c, Uc = night_means(y[~slow], n[~slow]); o["ctrl"], o["ctrl_se"] = (float(c.mean()), float(c.std(ddof=1) / np.sqrt(len(c)))) if len(c) > 1 else (np.nan, np.nan); d = o["mean"] - o["ctrl"]; o["p1c"] = t_sf(-d / np.hypot(o["se"], o["ctrl_se"]), min(len(m), len(c)) - 1) if len(c) > 1 else np.nan
    # claim 2: share of the Starlink power that does not follow the satellite
    k = np.flatnonzero(slow); w = 1 / (e[k] ** 2 + SCAT ** 2); F = np.linspace(-.5, 1.5, 201); o["share"] = []
    R = np.log10(np.clip((1 - F)[:, None, None] * 10 ** S.swept[k][None] + F[:, None, None], FLOOR, None)); C2 = w[None, :, None] * (y[k][None, :, None] - R) ** 2; un, ui = np.unique(n[k], return_inverse=True)
    byn = np.stack([C2[:, ui == a].sum(1) for a in range(len(un))], 1); o["share"] = F[byn.sum(1).argmin(0)]; B = np.array([F[np.tensordot(np.bincount(rb.integers(0, len(un), len(un)), minlength=len(un)), byn, (0, 1)).argmin(0)] for _ in range(nboot)]); o["lo"], o["hi"] = np.percentile(B, [2.5, 97.5], axis=0); o["chi2"] = C2.sum(1).min(0); o["chi2_swept"] = C2[np.argmin(np.abs(F))].sum(0); o["chi2_none"] = C2[np.argmin(np.abs(F - 1))].sum(0)
    # claim 3: own winds against exchanged winds, any power law in the speed removed
    Z = np.column_stack([np.ones(len(k)), S.lrate[k]]); sw = np.sqrt(w); q, _ = np.linalg.qr(Z * sw[:, None]); pro = lambda v: v - q @ (q.T @ v); yt = pro(y[k] * sw); T = S.table[k] * sw[:, None]; T = T - q @ (q.T @ T); col = S.col[k]; cols = np.unique(col); nc = len(cols); ri = np.searchsorted(cols, col); T = T[:, cols]
    num = np.stack([np.bincount(ri, yt * T[:, a], nc) for a in range(nc)], 1); full_ = S.table[k][:, cols] * sw[:, None]; turn_ = S.turned[k] * sw[:, None]
    def gain(P, full_=full_):                                                          # P: (number, nc) night whose winds each night gets
        out = np.empty(len(P)); sl = np.empty(len(P))
        for a in range(0, len(P), 2000):
            M = full_[np.arange(len(k))[None], P[a:a + 2000][:, ri]]; M = M - (M @ q) @ q.T; xy, xx = M @ yt, (M ** 2).sum(1); out[a:a + 2000] = np.sign(xy) * xy ** 2 / xx; sl[a:a + 2000] = xy / xx
        return out, sl
    g, s_ = gain(np.arange(nc)[None]); o["G3"], o["m3"] = float(g[0]), float(s_[0]); o["p3"] = float((1 + (gain(np.array([r3.permutation(nc) for _ in range(nperm)]))[0] >= g[0]).sum()) / (1 + nperm))
    o["p4"] = float((1 + (gain(r4.integers(0, TURNS, (nperm, nc)), turn_)[0] >= g[0]).sum()) / (1 + nperm))       # claim 4: true wind direction against random ones, one turn per night
    # claim 5: only the SIGN of the wind (head wind against tail wind). D = half the difference between true and reversed wind; everything that does not depend on the sign is removed. All streaks, with an offset and a power law in the speed for each group
    a, b = S.turned[:, 0], S.turned[:, TURNS // 2]; D, E = (a - b) / 2, (a + b) / 2; w5 = 1 / np.sqrt(e ** 2 + SCAT ** 2); c5, n5 = np.unique(S.col, return_inverse=True); q5, _ = np.linalg.qr(np.column_stack([np.ones(len(y)), ~slow, S.lrate, ~slow * S.lrate, E, S.shake]) * w5[:, None]); y5 = y * w5; y5 = y5 - q5 @ (q5.T @ y5)
    def rev(f): M = f[:, n5] * (D * w5); M = M - (M @ q5) @ q5.T; xy, xx = M @ y5, (M ** 2).sum(1); return np.sign(xy) * xy ** 2 / xx, xy / xx
    g5, s5 = rev(np.ones((1, len(c5)))); o["G5"], o["m5"] = float(g5[0]), float(s5[0]); o["p5"] = float((1 + sum(int((rev(r5.integers(0, 2, (b_, len(c5))) * 2. - 1)[0] >= g5[0]).sum()) for b_ in [min(2000, nperm - c_) for c_ in range(0, nperm, 2000)])) / (1 + nperm)); return o


def verdicts(o):
    v = {}
    if o["nights"] < MIN_NIGHTS or o["n_slow"] < MIN_SLOW or o["n_ctrl"] < MIN_CTRL: return dict(claim1="void", claim2="void", claim3="void", claim4="void", claim5="void")
    v["claim1"] = "not confirmed" if o["p1"] > .05 else "undecided" if o["p1"] > .001 else "confirmed" if o["p1c"] <= .05 else "lower than Starlink, but not shown to be lower than the control group"
    v["claim2"] = "most of the power follows the satellite" if np.max(o["hi"]) < .5 else "most of the power does not follow the satellite" if np.min(o["lo"]) > .5 else "undecided"
    v["claim3"] = "confirmed" if o["m3"] > 0 and o["p3"] <= .01 else "not shown" if o["m3"] <= 0 or o["p3"] > .05 else "undecided"
    v["claim4"] = "confirmed" if o["m3"] > 0 and o["p4"] <= .01 else "not shown" if o["m3"] <= 0 or o["p4"] > .05 else "undecided"
    v["claim5"] = "confirmed" if o["m5"] > 0 and o["p5"] <= .01 else "not shown" if o["m5"] <= 0 or o["p5"] > .05 else "undecided"; return v


def load_inputs(lst=None):
    if lst is None:                                                       # full tables stay private (they hold quantities worked out from Space-Track orbits); their checksums are public
        import hashlib
        for l in open(DOC / "inputs.sha256"): h, f = l.split(); assert hashlib.sha256((PRIV / f).read_bytes()).hexdigest() == h, f"{f} is not the registered file"
    lst = Path(lst or PRIV / "passes.csv"); L = list(csv.DictReader(open(lst))); ref = list(csv.DictReader(open(lst.parent / "starlink_reference.csv"))); W = defaultdict(lambda: [[], []])
    for r in csv.DictReader(open(lst.parent / "winds.csv")): W[r["night"]][0 if r["half"] == "evening" else 1].append((float(r["z_m"]), float(r["u"]), float(r["v"])))
    return L, ref, {n: tuple(tuple(np.array(x).T) for x in (v[0] or v[1], v[1] or v[0])) for n, v in W.items()}


def select(M, S):
    """Cuts that do not use the wobble strength. Returns kept indices and the number removed by each cut."""
    from collections import Counter
    why = []
    for i, r in enumerate(M):
        c = ("error: " + r["error"]) if r["error"] else r["cut"] or ("image flagged as unusable" if int(r["infobits"] or 0) & UNUSABLE else "no Starlink reference" if not np.isfinite(S.ref[i]) else "fit gave no number" if not np.all(np.isfinite([r["A"], r["e"], r["noise"]])) else "too short or dark" if r["dur"] < DUR_MIN[r["group"]] else "flashing or gaps" if r["dark"] > DARK_MAX or r["miss"] > MISS_MAX else "pixel-grid lines" if r["bins"] < BINS_MIN else
                                                             "too noisy" if not r["noise"] / S.X[i] <= NOISE_MAX * 10 ** S.ref[i] else ""); why.append(c)
    return np.flatnonzero([w == "" for w in why]), {g: Counter(w or "kept" for w, r in zip(why, M) if r["group"] == g) for g in "SC"}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("measure", "test")); ap.add_argument("--images", type=Path, default=ROOT / "data/ztf"); ap.add_argument("--out", type=Path, default=ROOT / "data/ztf"); ap.add_argument("--workers", type=int, default=14); ap.add_argument("--list"); ap.add_argument("--lost", help="text file: filefracday_norad of passes whose image the archive does not deliver (rule in the registration)"); a = ap.parse_args(); warnings.simplefilter("ignore"); L, ref, W = load_inputs(a.list); pk = a.out / "slow_measured.pkl"
    if a.mode == "measure":
        pid = lambda r: f"{r['filefracday']}_{r['norad']}"; lost = set(open(a.lost).read().split()) if a.lost else set(); M = pickle.load(open(pk, "rb")) if pk.exists() else [None] * len(L)
        assert len(M) == len(L) and all(m is None or pid(m) == pid(r) and m["qid"] == r["qid"] and m["ccd"] == r["ccd"] for m, r in zip(M, L)), "the saved measurements belong to another list"
        todo = [i for i, r in enumerate(L) if M[i] is None or M[i]["error"]]          # a repeat measures only what had failed
        assert lost <= {pid(r) for r in L}, "unknown pass in the list of lost images"
        for r, m in zip(L, M): assert pid(r) not in lost or not (image_files(r, a.images) or (m and not m["error"] and m["cut"] != "image not available")), f"{pid(r)} declared lost, but its image is there or was measured"
        print("to measure:", len(todo), "- declared lost:", sorted(lost))
        with ProcessPoolExecutor(a.workers) as ex: new = list(ex.map(measure_one, [(L[i], str(a.images)) for i in todo if pid(L[i]) not in lost], chunksize=1))
        new = iter(new)
        for i in todo: M[i] = dict(L[i], cut="image not available", error="") if pid(L[i]) in lost else next(new)
        pickle.dump(M, open(pk, "wb")); S = Setup(L, ref, W, True); _, c = select(M, S); print("planned", {g: sum(r["group"] == g for r in L) for g in "SC"}); [print(f"group {g}:", dict(v)) for g, v in c.items()]; err = sum(bool(m["error"]) for m in M); print("technical errors:", err, "- repair them before the test" if err else ""); [print("  ", m["filefracday"], m["name"], m["error"]) for m in M if m["error"]]; return
    res = a.out / "slow_result.pkl"; assert not res.exists(), f"{res} exists: the test runs once"; M = pickle.load(open(pk, "rb")); assert not any(m["error"] for m in M), "technical errors in the measurement"
    assert len(M) == len(L) and all(m[c] == r[c] for m, r in zip(M, L) for c in ("group", "filefracday", "norad", "ccd", "qid", "rate")), "the saved measurements belong to another list"
    S = Setup(L, ref, W, True); k, c = select(M, S); [print(f"group {g}:", dict(v)) for g, v in c.items()]; S2 = Setup([L[i] for i in k], ref, W); A = np.array([M[i]["A"] for i in k]) / S2.X / 10 ** S2.ref; e = .434 * np.array([M[i]["e"] for i in k]) / S2.X / 10 ** S2.ref / np.maximum(A, .1); y = np.log10(np.maximum(A, FLOOR)); slow = np.array([M[i]["group"] == "S" for i in k])
    assert np.isfinite(y).all() and np.isfinite(e).all(), "a value is not finite"
    o = statistics(S2, y, e, slow, np.random.default_rng(20270102)); v = verdicts(o); pickle.dump(dict(stat=o, verdict=v, y=y, e=e, keep=k), open(res, "wb")); report(o, v)
    for i, j in enumerate(k): print(f"  {M[j]['group']} {L[j]['night']} {L[j]['name'][:22]:22s} rate {S2.rate[i]:5.0f} airmass {S2.X[i]:.2f} offset {M[j]['off']:+.0f} px turn {M[j]['turn']:+.2f} deg: {y[i]:+.2f} +- {e[i]:.2f}; swept " + " ".join(f"{x:+.2f}" for x in S2.swept[i]))


def report(o, v):
    print(f"CLAIM 1 {v['claim1'].upper()}: slow satellites {o['mean']:+.3f} +- {o['se']:.3f} dex ({o['n_slow']} streaks, {o['nights']} nights), p {o['p1']:.2g}; fast control {o['ctrl']:+.3f} +- {o['ctrl_se']:.3f} ({o['n_ctrl']}), difference p {o['p1c']:.2g}")
    print(f"CLAIM 2 {v['claim2'].upper()}: share that does not follow the satellite"); [print(f"   {m[0]:13s} L0 {m[1]:2.0f}: {o['share'][j]:+.2f} [{o['lo'][j]:+.2f}, {o['hi'][j]:+.2f}]; chi2 best {o['chi2'][j]:.0f}, share 0 {o['chi2_swept'][j]:.0f}, share 1 {o['chi2_none'][j]:.0f}") for j, m in enumerate(MODELS)]
    print(f"CLAIM 3 {v['claim3'].upper()}: own winds m {o['m3']:+.2f}, gain {o['G3']:+.1f}, p {o['p3']:.2g}\nCLAIM 4 {v['claim4'].upper()}: true wind direction against random directions, p {o['p4']:.2g}\nCLAIM 5 {v['claim5'].upper()}: head wind against tail wind, m {o['m5']:+.2f}, gain {o['G5']:+.1f}, p {o['p5']:.2g}")
    print("AIR SWEPT BY THE SATELLITE:", "void" if v["claim1"] == "void" else "shown (claims 1, 3, 4 and 5 confirmed)" if all(v[f"claim{c}"] == "confirmed" for c in (1, 3, 4, 5)) else "not shown")


if __name__ == "__main__": main()
