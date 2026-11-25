"""Step-by-step figures for one stitched pass, and the comparison that shows the problem.

Run from the repo root:  python -u scripts/ztf_stitched_walkthrough.py
Needs the outputs of ztf_fetch_stitched.py and ztf_stitched_test.py (cached spectra); IRSA metadata is queried
once for the focal-plane plot. Orbits come from the local TLE cache only (no Space-Track access).
Example: STARLINK-1713 (LOW shell, 382 km, 7 quadrants) and STARLINK-1298 (HIGH shell, 552 km, 6 quadrants),
both on 2020-09-30, 27 min apart.
Writes figures/ztf_stitched_walkthrough/01_focal_plane.png ... 06_the_problem.png.
"""
import csv
import pickle
import sys
import warnings
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import pipeline, spectra, stitch, streak, ztf  # noqa: E402

OUT = ROOT / "figures/ztf_stitched_walkthrough"
EX, CMP = "20200930529861_STARLINK-1713", "20200930528264_STARLINK-1298"
GRID = np.linspace(0.8, 3.4, 131)
SHAPE = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)


def load_pass(pid: str) -> list[dict]:
    rows = [r for r in csv.DictReader(open(ROOT / "data/ztf/stitched_quadrants.csv")) if r["pass_id"] == pid and not r["error"]]
    for r in rows:
        r["fs"] = pickle.load(open(ROOT / r["dir"] / f"framespectrum_{r['name']}.pkl", "rb"))
        r["t_in_s"] = float(r["t_in_s"])
    return sorted(rows, key=lambda r: r["t_in_s"])


def track(rows: list[dict]):
    r0 = rows[0]
    h = fits.getheader(ROOT / r0["dir"] / r0["sci"])
    jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
    jd, c = stitch.track_icrs(r0["name"], jd0 - 10 / 86400, jd1 + 10 / 86400)
    return jd0, jd1, jd, c, stitch.shift_track(c, float(r0["dlon_deg"]), float(r0["dlat_deg"]))


def stitched_psd(rows: list[dict]) -> tuple[np.ndarray, np.ndarray, int]:
    """K-weighted mean of the quadrant Welch PSDs on the first quadrant's frequency grid (rates agree to <1%)."""
    f = rows[0]["fs"].f
    P = np.array([np.interp(f, r["fs"].f, r["fs"].P) for r in rows])
    K = np.array([r["fs"].K for r in rows])
    return f, (P * K[:, None]).sum(0) / K.sum(), int(K.sum())


def fig_focal_plane(rows, jd0, jd1, jd, c_raw, c_cal) -> None:
    ff, field = rows[0]["sci"].split("_")[1], int(rows[0]["field"])
    recs = stitch.exposure_quadrants(ff, field)
    ra0 = np.mean([float(r["ra"]) for r in recs]); de0 = np.mean([float(r["dec"]) for r in recs])
    fr = SkyCoord(ra0 * u.deg, de0 * u.deg).skyoffset_frame()
    proj = lambda cc: (lambda o: np.c_[o.lon.deg, o.lat.deg])(cc.transform_to(fr))
    used = {(int(r["ccd"]), int(r["qid"])) for r in rows}
    crossed = {(int(x.rec["ccdid"]), int(x.rec["qid"])) for x in stitch.crossings(recs, jd, c_cal)}
    fig, ax = plt.subplots(figsize=(9, 8.5))
    for r in recs:
        k = (int(r["ccdid"]), int(r["qid"]))
        P = proj(SkyCoord([float(r[f"ra{i}"]) for i in range(1, 5)] * u.deg, [float(r[f"dec{i}"]) for i in range(1, 5)] * u.deg))
        P = np.vstack([P, P[:1]])
        if k in used:
            ax.fill(P[:, 0], P[:, 1], color="C2", alpha=0.25)
        elif k in crossed:
            ax.fill(P[:, 0], P[:, 1], color="0.6", alpha=0.25, hatch="///")
        ax.plot(P[:, 0], P[:, 1], color="0.55", lw=0.5)
        ax.text(*P[:4].mean(0), f"c{k[0]}\nq{k[1]}", ha="center", va="center", fontsize=5.5, color="0.4")
    t = (jd - jd0) * 86400
    T_raw, T_cal = proj(c_raw), proj(c_cal)
    open_ = (t >= 0) & (t <= (jd1 - jd0) * 86400)
    ax.plot(*T_raw[open_].T, "--", color="C1", lw=1, label="SGP4 prediction (raw TLE)")
    ax.plot(*T_cal[open_].T, "-", color="C3", lw=1.6, label="calibrated on the seed quadrant")
    for ts in range(0, 31, 1):
        i = int(np.argmin(np.abs(t - ts)))
        ax.plot(*T_cal[i], "o", color="C3", ms=2.5)
        if ts % 2 == 0:
            ax.annotate(f"{ts} s", T_cal[i], textcoords="offset points", xytext=(5, -9), fontsize=7, color="C3")
    ax.fill([], [], color="C2", alpha=0.25, label=f"used quadrants ({len(used)})")
    ax.fill([], [], color="0.6", alpha=0.25, hatch="///", label="crossed, rejected (short track / no streak)")
    allc = np.vstack([proj(SkyCoord([float(r[f"ra{i}"]) for i in range(1, 5)] * u.deg,
                                    [float(r[f"dec{i}"]) for i in range(1, 5)] * u.deg)) for r in recs])
    ax.set_xlim(allc[:, 0].min() - 1.5, allc[:, 0].max() + 1.5); ax.set_ylim(allc[:, 1].min() - 1.5, allc[:, 1].max() + 1.5)
    ax.set_aspect("equal"); ax.invert_xaxis()
    ax.set_xlabel("ΔRA·cos δ from field centre [deg] (east left)"); ax.set_ylabel("ΔDec [deg]")
    off = float(rows[0]["seed_offset_px"])
    ax.set_title(f"{rows[0]['name']}, exposure {ff}: the pass across the ZTF focal plane\n"
                 f"TLE cross-track error {off:+.0f} px ({off * ztf.ZTF_PIXSCALE / 60:.1f}′) removed on the seed quadrant; "
                 f"time labels = seconds after shutter open", fontsize=9)
    ax.legend(fontsize=8, loc="lower left"); ax.grid(alpha=0.2)
    fig.tight_layout(); fig.savefig(OUT / "01_focal_plane.png", dpi=150); plt.close(fig)


def fig_quadrants(rows, jd, c_cal) -> None:
    n = len(rows)
    fig, ax = plt.subplots(2, n, figsize=(2.6 * n, 6.2), gridspec_kw=dict(height_ratios=[1.35, 1]))
    for i, r in enumerate(rows):
        img = fits.getdata(ROOT / r["dir"] / r["sci"]).astype(float)
        h = fits.getheader(ROOT / r["dir"] / r["msk"])
        trk = stitch.quadrant_track(h, jd, c_cal)
        sky = np.median(img); sig = 1.4826 * np.median(np.abs(img - sky))
        disp = np.arcsinh((img - sky) / (3 * sig))
        a = ax[0, i]
        a.imshow(disp[::4, ::4], origin="lower", cmap="gray", vmin=-1, vmax=4, extent=(0, img.shape[1], 0, img.shape[0]))
        a.plot(trk.x, trk.y, color="C3", lw=0.6, alpha=0.7)
        a.set_title(f"c{r['ccd']} q{r['qid']}\nt = {r['t_in_s']:.1f} s, V = {10 ** float(r['logV']):.0f} m/s", fontsize=8)
        a.set_xticks([]); a.set_yticks([])
        # zoom: 60 x 60 px around the streak midpoint, rotated so the streak runs horizontally
        sel, _ = stitch.select_mask(fits.getdata(ROOT / r["dir"] / r["msk"]), trk, 150.0)
        g, _, _ = streak.extract(img, sel, method="template")      # the refined geometry the pipeline itself uses
        ss, pp = np.meshgrid(np.arange(-40, 40.5, 0.5), np.arange(-10, 10.25, 0.25))
        X = g.centre[0] + ss * g.u[0] + pp * g.n[0]; Y = g.centre[1] + ss * g.u[1] + pp * g.n[1]
        from scipy.ndimage import map_coordinates
        z = map_coordinates(img - sky, [Y, X], order=1)
        b = ax[1, i]
        # scale on the streak core, so a star on the track (c11q3, c3q1 here) does not black it out
        vmax = np.percentile(z[np.abs(pp) < 1.5], 90)
        b.imshow(z, origin="lower", cmap="magma", aspect="auto", extent=(-40, 40, -10, 10), vmin=0, vmax=vmax)
        b.set_xlabel("along track [px]", fontsize=7); b.tick_params(labelsize=6)
        if i == 0:
            b.set_ylabel("cross track [px]", fontsize=7)
    ax[0, 0].set_ylabel("full quadrant (3072 × 3080 px)\nred: calibrated prediction", fontsize=7)
    fig.suptitle(f"{rows[0]['name']}: the streak in each used quadrant (top) and an 80-px stretch along it, "
                 f"straightened (bottom; 1 px = 1.01″ ≈ {1e3 / float(rows[0]['rate_px_s']):.2f} ms)", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT / "02_quadrants.png", dpi=150); plt.close(fig)


def fig_wobble(rows) -> None:
    fig, ax = plt.subplots(2, 1, figsize=(14, 6.5), gridspec_kw=dict(height_ratios=[1.3, 1]))
    for i, r in enumerate(rows):
        fs = r["fs"]
        t = r["t_in_s"] + fs.t
        ax[0].plot(t, fs.y, lw=0.4, color=f"C{i % 10}")
        ax[0].text(t.mean(), 1.05, f"c{r['ccd']}q{r['qid']}", ha="center", fontsize=7, color=f"C{i % 10}")
    ax[0].set_ylim(-1.2, 1.2)
    ax[0].set_xlabel("time after shutter open [s] (gaps: chip gaps and rejected quadrants)")
    ax[0].set_ylabel("cross-track centroid [″]\n(detrended, cubic per quadrant)")
    tot = sum(len(r["fs"].y) * r["fs"].dt for r in rows)
    ax[0].set_title(f"Stitched wobble: {len(rows)} quadrants, {tot:.1f} s of turbulence in total "
                    f"(one quadrant: {len(rows[0]['fs'].y) * rows[0]['fs'].dt:.2f} s)", fontsize=9)
    r = rows[len(rows) // 2]; fs = r["fs"]
    m = fs.t < 0.25
    ax[1].plot(fs.t[m] * 1e3, fs.y[m], "-", lw=0.8, color="k")
    ax[1].set_xlabel(f"time within c{r['ccd']}q{r['qid']} [ms]  (sample = 1 px = {fs.dt * 1e3:.2f} ms)")
    ax[1].set_ylabel("centroid [″]")
    ax[1].set_title("Zoom: first 0.25 s of one quadrant", fontsize=9)
    for a in ax:
        a.grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(OUT / "03_wobble.png", dpi=150); plt.close(fig)


def fig_spectra(rows) -> None:
    f, P, K = stitched_psd(rows)
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.4))
    a = ax[0]
    for r in rows:
        a.plot(r["fs"].f, r["fs"].P, color="0.65", lw=0.6)
    r0 = rows[0]["fs"]
    a.plot(r0.f, r0.P, color="C0", lw=1, label=f"one quadrant (c{rows[0]['ccd']}q{rows[0]['qid']}, K = {r0.K} segments)")
    a.plot(f, P, color="k", lw=1.8, label=f"stitched mean ({len(rows)} quadrants, K = {K})")
    Pc = np.mean([np.interp(f, r["fs"].f, r["fs"].P_ctrl_t) for r in rows], axis=0)
    a.plot(f, Pc, color="C3", lw=1, label="noise floor: same extraction on a straight synthetic streak")
    a.axvspan(*pipeline.FIT_BAND, color="C2", alpha=0.06, label=f"fit band {pipeline.FIT_BAND[0]:.0f}–{pipeline.FIT_BAND[1]:.0f} Hz")
    a.axvline(1 / (2 * r0.dt), color="0.4", ls=":", lw=1)
    a.text(1 / (2 * r0.dt), 0.97, "Nyquist ", fontsize=7, color="0.4", ha="right", va="top", transform=a.get_xaxis_transform())
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2)
    a.set_xlabel("frequency [Hz]"); a.set_ylabel("PSD of cross-track centroid [arcsec²/Hz]"); a.legend(fontsize=7.5)
    a.set_title("Same frequency range, less scatter: stitching averages independent stretches", fontsize=9)
    a = ax[1]
    for r in rows:
        ratio = np.interp(f, r["fs"].f, r["fs"].P) / P
        a.plot(f, ratio, color="0.6", lw=0.6)
    a.plot(r0.f, np.interp(r0.f, f, np.interp(f, r0.f, r0.P) / P), color="C0", lw=1)
    # Welch with K segments: relative scatter ~ 1/sqrt(K) per bin
    a.axhspan(1 - 1 / np.sqrt(r0.K), 1 + 1 / np.sqrt(r0.K), color="C0", alpha=0.1, label=f"±1/√K, one quadrant (K = {r0.K})")
    a.axhspan(1 - 1 / np.sqrt(K), 1 + 1 / np.sqrt(K), color="k", alpha=0.15, label=f"±1/√K, stitched (K = {K})")
    a.set_xscale("log"); a.set_yscale("log"); a.set_ylim(0.2, 5); a.grid(True, which="both", alpha=0.2)
    a.set_xlabel("frequency [Hz]"); a.set_ylabel("quadrant PSD / stitched PSD"); a.legend(fontsize=7.5)
    a.set_title("Range is set per quadrant: ~1 s series, 0.2 s Welch segments → 5 Hz floor;\n"
                "chip gaps break the series, so stitching buys variance (K ×7), not lower frequencies", fontsize=8.5)
    fig.suptitle(f"{rows[0]['name']}: single-quadrant vs stitched wobble spectrum", fontsize=10)
    fig.tight_layout(); fig.savefig(OUT / "04_spectra.png", dpi=150); plt.close(fig)


def fig_fit(rows) -> None:
    f, P, K = stitched_psd(rows)
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.4))
    a = ax[0]
    tot = np.zeros_like(GRID)
    lvs = []
    for r in rows:
        nll, _ = pipeline.one_layer_profile(r["fs"], SHAPE, GRID)
        tot += nll
        lvs.append(GRID[np.argmin(nll)])
        a.plot(10 ** GRID, nll - nll.min(), color="0.6", lw=0.8)
    a.plot(10 ** GRID, tot - tot.min(), color="k", lw=1.8, label="sum over quadrants")
    v_pass = 10 ** np.mean(lvs)
    a.axvline(v_pass, color="C3", lw=1.2, label=f"V_pass (mean of quadrant log V) = {v_pass:.0f} m/s")
    a.set_xscale("log"); a.set_ylim(0, 40); a.set_xlim(30, 1500); a.grid(True, which="both", alpha=0.2)
    a.set_xlabel("1-layer frozen-flow speed V [m/s]"); a.set_ylabel("Δ NLL (Whittle profile)")
    sd = np.std(lvs, ddof=1)
    a.set_title(f"Each quadrant's fit is sharp (ΔNLL = 0.5 → ±0.02 dex), yet they scatter by {sd:.2f} dex:\n"
                "the 1-layer model does not describe the real spectrum exactly", fontsize=8.5)
    a.plot([], [], color="0.6", label="single quadrants"); a.legend(fontsize=7.5)
    a = ax[1]
    r = rows[int(np.argmin(np.abs(np.array(lvs) - np.log10(v_pass))))]
    fs = r["fs"]
    nll, best = pipeline.one_layer_profile(fs, SHAPE, GRID)
    H = spectra.transfer_along_track(fs.f, fs.dt, fs.sigma_px)
    M_layer = 10 ** best[0] * SHAPE(fs.f, 10 ** best[1]) * H
    a.plot(fs.f, fs.P, color="0.5", lw=0.8, label=f"data c{r['ccd']}q{r['qid']}")
    a.plot(fs.f[~fs.keep], fs.P[~fs.keep], "x", color="C3", ms=3, label="masked (pixel-lattice artefacts / outside band)")
    a.plot(fs.f, M_layer + 10 ** best[2], "k", lw=1.6, label=f"1 layer + floor, V = {10 ** best[1]:.0f} m/s")
    a.plot(fs.f, M_layer, "k--", lw=0.9, label="layer term")
    a.axhline(10 ** best[2], color="C3", ls=":", lw=1, label="white floor")
    f_c = 10 ** best[1] / (np.pi * ztf.ZTF_APERTURE)
    a.axvline(f_c, color="C0", lw=1); a.text(f_c, fs.P[fs.keep].max(), f" V/(πD) = {f_c:.0f} Hz", fontsize=7.5, color="C0", va="top")
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(4, 1500); a.grid(True, which="both", alpha=0.2)
    a.set_xlabel("frequency [Hz]"); a.set_ylabel("PSD [arcsec²/Hz]"); a.legend(fontsize=7.5)
    a.set_title("What V encodes: the knee where aperture averaging cuts the tilt spectrum, f ~ V/(πD)", fontsize=8.5)
    fig.suptitle(f"{rows[0]['name']}: fitting the frozen-flow layer model", fontsize=10)
    fig.tight_layout(); fig.savefig(OUT / "05_fit.png", dpi=150); plt.close(fig)


def fig_problem(ex, cmp) -> None:
    def norm(f, P):
        return P / np.trapezoid(P[(f >= 5) & (f < 50)], f[(f >= 5) & (f < 50)])
    fL, PL, _ = stitched_psd(ex); fH, PH, _ = stitched_psd(cmp)
    cL = np.mean([np.interp(fL, r["fs"].f, r["fs"].P_ctrl_t) for r in ex], 0)
    cH = np.mean([np.interp(fH, r["fs"].f, r["fs"].P_ctrl_t) for r in cmp], 0)
    F = np.geomspace(5, 150, 45)     # above ~150 Hz the wobble is at the centroid-noise floor (04_spectra)
    SL = norm(F, np.interp(F, fL, PL - cL)); SH = norm(F, np.interp(F, fH, PH - cH))
    xL = np.mean([float(r["x10"]) for r in ex]); xH = np.mean([float(r["x10"]) for r in cmp])
    k = xL / xH
    wL = np.mean([float(r["rate_px_s"]) for r in ex]); wH = np.mean([float(r["rate_px_s"]) for r in cmp])
    SHk = norm(F, np.interp(F / k, F, SH) / k)
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.4))
    a = ax[0]
    a.plot(F, SH, color="C0", lw=1.6, label=f"HIGH: {cmp[0]['name']} (552 km), sweep {xH:.0f} m/s at 10 km")
    a.plot(F, SL, color="C3", lw=1.6, label=f"LOW: {ex[0]['name']} (382 km), sweep {xL:.0f} m/s at 10 km")
    a.plot(F, SHk, "--", color="C0", lw=1.2, label=f"atmosphere prediction for LOW: HIGH stretched ×{k:.2f}")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2)
    a.set_xlabel("frequency [Hz]"); a.set_ylabel("floor-subtracted PSD, normalised to 5–50 Hz [1/Hz]"); a.legend(fontsize=7.5)
    a.set_title(f"One night, 27 min apart. Swept layer: red on dashed; fixed in Hz: red on solid blue.\n"
                f"A single pair is noisy (pixel rates {wL:.0f} vs {wH:.0f} px/s); see the population, middle", fontsize=8.5)
    # population: median LOW/HIGH ratio vs frequency, with bootstrap band and predictions
    rows = [r for r in csv.DictReader(open(ROOT / "data/ztf/stitched_quadrants.csv")) if not r["error"]]
    by = defaultdict(list)
    for r in rows:
        by[r["pass_id"]].append(r)
    S, low, x = [], [], []
    for pid, v in by.items():
        sp = []
        for r in v:
            fs = pickle.load(open(ROOT / r["dir"] / f"framespectrum_{r['name']}.pkl", "rb"))
            sp.append(norm(F, np.interp(F, fs.f[fs.keep], (fs.P - fs.P_ctrl_t)[fs.keep])))
        S.append(np.median(sp, 0)); low.append(float(v[0]["sat_alt_km"]) < 450); x.append(np.mean([float(r["x10"]) for r in v]))
    S, low, x = np.array(S), np.array(low), np.array(x)
    kk = np.median(x[low]) / np.median(x[~low])
    rng = np.random.default_rng(0)
    iL, iH = np.flatnonzero(low), np.flatnonzero(~low)
    ratio = np.median(S[iL], 0) / np.median(S[iH], 0)
    bs = np.array([np.median(S[rng.choice(iL, len(iL))], 0) / np.median(S[rng.choice(iH, len(iH))], 0) for _ in range(2000)])
    a = ax[1]
    a.fill_between(F, *np.percentile(bs, [16, 84], axis=0), color="k", alpha=0.15, label="bootstrap 68% band")
    a.plot(F, ratio, "k", lw=1.6, label=f"data: median LOW ({low.sum()}) / median HIGH ({(~low).sum()})")
    H_ = np.ones_like(F)
    for frac, ls in [(0.0, "-"), (0.5, "--"), (0.8, ":")]:
        V0 = 160.0
        mod = lambda V: frac * SHAPE(F, 25.0) / SHAPE(np.array([20.0]), 25.0)[0] + \
            (1 - frac) * SHAPE(F, V) / SHAPE(np.array([20.0]), V0)[0]
        pr = norm(F, mod(V0 * kk) * H_) / norm(F, mod(V0) * H_)
        a.plot(F, pr, ls, color="C3", lw=1.2, label=f"atmosphere, {int(frac * 100)}% of 20 Hz power in a 25 m/s ground layer")
    a.axhline(1, color="C0", lw=1.2, label="source fixed in Hz (vibration / wind-blown low layer)")
    a.set_xscale("log"); a.set_yscale("log"); a.set_ylim(0.4, 4); a.grid(True, which="both", alpha=0.2)
    a.set_xlabel("frequency [Hz]"); a.set_ylabel("LOW / HIGH normalised PSD"); a.legend(fontsize=7, loc="upper left")
    a.set_title(f"All 41 passes, 5–150 Hz (above: noise floor). LOW sweeps ×{kk:.2f} faster;\n"
                "a swept layer predicts ×2–2.5 at 60–100 Hz; the data rise only to ×1.1–1.5", fontsize=8.5)
    a = ax[2]
    passes = list(csv.DictReader(open(ROOT / "data/ztf/stitched_passes.csv")))
    xp = np.array([float(p["x10"]) for p in passes]); yp = np.array([10 ** float(p["logV"]) for p in passes])
    lowp = np.array([float(p["sat_alt_km"]) < 450 for p in passes])
    n_q = np.array([int(p["n_quad"]) for p in passes])
    a.scatter(xp[~lowp], yp[~lowp], s=12 + 10 * n_q[~lowp], color="C0", label="HIGH shell", zorder=3)
    a.scatter(xp[lowp], yp[lowp], s=12 + 10 * n_q[lowp], color="C3", label="LOW shell", zorder=3)
    for p, xv, yv in zip(passes, xp, yp):
        if p["name"] in ("STARLINK-1398", "STARLINK-2267"):
            a.annotate(f"{p['name'][9:]} (n={p['n_quad']}, sd {float(p['logV_sd']):.2f})", (xv, yv), fontsize=7,
                       textcoords="offset points", xytext=(-90, -4))
    xx = np.geomspace(125, 240, 10); y0 = np.median(yp[~lowp]); x0 = np.median(xp[~lowp])
    a.plot(xx, y0 * xx / x0, "k--", lw=1, label="atmosphere, single swept layer: V ∝ sweep")
    a.plot(xx, np.full_like(xx, y0), "C0", lw=1, label="fixed in Hz: V = const")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2)
    a.xaxis.set_minor_formatter(matplotlib.ticker.FormatStrFormatter("%.0f"))
    a.set_xlabel("pseudo-wind kernel |v_fp(10 km)| [m/s]"); a.set_ylabel("V_pass [m/s]  (marker size ∝ quadrants)")
    a.legend(fontsize=7.5)
    a.set_title("Fitted V per pass: slope 0.04 ± 0.30 (frozen), 0.4–0.5 without 2 outliers;\n"
                "injections of any layer mix predict ≥ 1", fontsize=8.5)
    fig.suptitle("The problem: the wobble spectrum does not shift with the satellite's sweep speed as a high layer would", fontsize=10)
    fig.tight_layout(); fig.savefig(OUT / "06_the_problem.png", dpi=150); plt.close(fig)


def main() -> None:
    warnings.simplefilter("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    ex, cmp = load_pass(EX), load_pass(CMP)
    jd0, jd1, jd, c_raw, c_cal = track(ex)
    fig_focal_plane(ex, jd0, jd1, jd, c_raw, c_cal); print("01 focal plane")
    fig_quadrants(ex, jd, c_cal); print("02 quadrants")
    fig_wobble(ex); print("03 wobble")
    fig_spectra(ex); print("04 spectra")
    fig_fit(ex); print("05 fit")
    fig_problem(ex, cmp); print("06 problem")


if __name__ == "__main__":
    main()
