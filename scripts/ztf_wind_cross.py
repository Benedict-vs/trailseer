"""Wind-signed cross-spectrum between wobble and brightness of the Starlink 2022 streaks (exploratory; the observable was
proposed by the ideas agent on 2026-12-25 and is recomputed here with independent code and an independent derivation,
trailseer.scintillation.streak_cross_psd, checked by wave optics in sim_streak_crosswind.py).

A frozen layer that drifts ACROSS the streak makes wobble W and brightness F correlated in quadrature. With x along the streak
in the direction of motion and y the positive direction of the wobble, Im <W* F> at f > 0 has the sign of the cross-track
component of v_rel = beam - wind. Star light, photon noise and telescope shake carry no such sign (shake does at 81-82 Hz, with a
sign set by the streak's direction, which serves as a check of the conventions below).

Chain of conventions, each checked in the output:
 * series are stored along s (image x increasing); the satellite's direction of motion comes from the orbit, rotated to the
   image with astropy (alt-az -> ICRS) and the image's own WCS. Check: predicted direction against the streak, |cos| ~ 1.
 * wobble > 0 is towards n = rot90(u) in the image. Check: sign and size of the 81-82 Hz quadrature term.
 * ERA5 u, v: wind TOWARDS east, north.

Prediction: layers at fixed heights with ERA5 winds; strength from the section's own net brightness power at 15-45 Hz (primary
star control of ztf_flicker_stars.py), so there is no free amplitude and no fitted profile.  m = measured / predicted.
Null: the same geometry with the wind profile of another night.
Input data/ztf/flicker_series2.pkl, flicker_stars.pkl. Output data/ztf/wind_cross.pkl, log on stdout."""
import argparse, csv, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.signal import csd, welch

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_consistency_scan as CS, ztf_flicker_extract as FE, ztf_flicker_stars as FS  # noqa: E402
from trailseer import quality as Q, spectra, ztf  # noqa: E402
from trailseer.scintillation import streak_cross_psd  # noqa: E402

warnings.simplefilter("ignore")
G5 = np.arange(5., 151., 5.); HS = np.array([2e3, 4e3, 6e3, 8e3, 1e4, 1.2e4, 1.4e4, 1.6e4]); L0 = 8.0; AS = 206265.0; F0 = 81.5
BANDS = {"10-20": (10, 20), "25-45": (25, 45), "50-70": (50, 70), "95-150": (95, 150), "10-70": (10, 70)}
SEED, NB, NPERM = 20261226, 1000, 200
PRIM = "4 PRIMARY: up to ten strips"


def sky_frame(p: dict, hdr) -> dict:
    """Unit vectors in image pixels: sky east and north (from the WCS), and 'right'/'up' of the alt-az frame at the target."""
    from astropy import units as u
    from astropy.coordinates import AltAz, EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.wcs import WCS
    if hdr is None: E, N = np.array([1., 0.]), np.array([0., 1.])        # no image: work in sky axes (east, north); only scalar products matter
    else:
        w = WCS(hdr); c0 = w.pixel_to_world(1536., 1540.); d = 20 * u.arcsec; px = lambda c: np.array([float(v) for v in w.world_to_pixel(c)]); o = px(c0)
        E, N = px(c0.spherical_offsets_by(d, 0 * u.arcsec)) - o, px(c0.spherical_offsets_by(0 * u.arcsec, d)) - o; E, N = E / np.hypot(*E), N / np.hypot(*N)
    aa = AltAz(obstime=Time(p["jd"], format="jd"), location=EarthLocation(lat=ztf.ZTF_LAT * u.deg, lon=ztf.ZTF_LON * u.deg, height=ztf.ZTF_ALT * u.m))
    a0 = SkyCoord(az=p["az"] * u.deg, alt=p["el"] * u.deg, frame=aa).icrs; a1 = SkyCoord(az=p["az"] * u.deg, alt=(p["el"] + .02) * u.deg, frame=aa).icrs
    dE, dN = a0.spherical_offsets_to(a1); up = np.array([dE.deg, dN.deg]); up /= np.hypot(*up); right = np.array([-up[1], up[0]])            # (east, north) components; north up -> right = west
    return dict(E=E, N=N, up=up[0] * E + up[1] * N, right=right[0] * E + right[1] * N, parity=float(E[0] * N[1] - E[1] * N[0]))


def to_pix(v: np.ndarray, fr: dict) -> np.ndarray:
    """Horizontal velocity (east, north) [m/s] at a layer -> its part transverse to the line of sight, as a vector in image axes.
    CS.layer_motion's projection gives (right, away from the observer x sin el); moving away lowers the elevation, so up = -that."""
    a, se = fr["az"], fr["se"]; c1 = v[..., 0] * np.cos(a) - v[..., 1] * np.sin(a); c2 = (v[..., 0] * np.sin(a) + v[..., 1] * np.cos(a)) * se
    return c1[..., None] * fr["right"] - c2[..., None] * fr["up"]


def predict(g: dict, prof: dict) -> dict:
    """Per unit C_n^2 dh along the line of sight at each height of HS: wobble PSD [arcsec^2/Hz], brightness PSD [1/Hz], Im <W* F> [arcsec/Hz] on G5."""
    z = ztf.ZTF_ALT + HS; w = np.stack([np.interp(z, prof["z_m"], prof["u"]), np.interp(z, prof["z_m"], prof["v"])], -1)
    s = to_pix(g["vfp"][None] * (HS / 1e4)[:, None] - w, g); V = np.maximum(np.hypot(s[:, 0], s[:, 1]), 0.3); vx, vy = s @ g["xhat"], s @ g["yhat"]
    out = dict(PW=[], PF=[], QI=[], V=V, sin=vy / V, beam=g["beam10"] * HS / 1e4)
    for i, h in enumerate(HS):
        a = lambda *q: [np.array([v]) for v in q]; PW, PF, QI = streak_cross_psd(G5, *a(V[i], out["beam"][i], vx[i] / V[i], vy[i] / V[i], h * g["X"], 1.0), ztf.ZTF_APERTURE, ztf.ZTF_EPS, L0)
        out["PW"].append(PW * AS ** 2); out["PF"].append(PF); out["QI"].append(QI * AS)
    return {k: np.array(v) for k, v in out.items()}


def job(a: tuple) -> dict:
    r, row, p = a; warnings.simplefilter("ignore"); key = (r["pass_id"], r["ccd"], r["qid"]); out = dict(key=key, error="")
    try:
        from astropy.io import fits
        n, dt = r["n"], r["dt"]; x, _, _ = FS.streak_series(r["R0"].astype(float) - r["npix"] * r["sky0"].astype(float), dt); y = np.asarray(r["wob"], float)[r["offset"]:r["offset"] + n]
        if len(y) != n: raise ValueError("wobble and brightness series not aligned")
        t = np.arange(n) * dt; y = y - np.polyval(np.polyfit(t - t.mean(), y, 3), t - t.mean())
        fr = sky_frame(p, fits.getheader(ROOT / row["dir"] / row["sci"])); fr.update(az=np.radians(p["az"]), se=np.sin(np.radians(p["el"])))
        ang = np.radians(r["angle"]); u = np.array([np.cos(ang), np.sin(ang)]); nrm = np.array([-u[1], u[0]]); b = to_pix(np.asarray(p["vfp"], float), fr); bh = b / np.hypot(*b); cosb = float(bh @ u); sig = 1.0 if cosb > 0 else -1.0
        g = dict(fr, vfp=np.asarray(p["vfp"], float), xhat=sig * u, yhat=nrm, beam10=float(np.hypot(*b)), X=p["X"])
        ns = int(round(.2 / dt)); kw = dict(fs=1 / dt, nperseg=ns, detrend="linear"); f, S = csd(y, x, **kw); f, S = f[1:], S[1:]; Py, Px = welch(y, **kw)[1][1:], welch(x, **kw)[1][1:]
        lat = Q.lattice_mask(f, dt, r["angle"]); i = np.round(G5 / (f[1] - f[0])).astype(int) - 1; H = spectra.transfer_along_track(f, dt, r["sigma_px"]); get = lambda v: np.where(lat[i], (v / H)[i], np.nan)
        out.update(Sim=sig * get(S.imag), Sre=get(S.real),                       # time order: a reversed series has the opposite quadrature part
                   Py=get(Py), Px=get(Px), K=2 * n // ns - 1, sig=sig, cosb=cosb, angle=r["angle"], dt=dt, g=g, parity=fr["parity"],
                   rate_pred=float(np.hypot(*b) / 1e4 / p["X"] * AS), rate=ztf.ZTF_PIXSCALE / dt)
        if n * dt >= 1.5:                                                    # 1 Hz bins for the 81-82 Hz line; stored order (no time reversal)
            n1 = int(round(1.0 / dt)); f1, S1 = csd(y, x, fs=1 / dt, nperseg=n1, noverlap=n1 // 2, detrend="linear"); k = (f1 >= 80.5) & (f1 <= 82.5); out["line"] = float(S1[k].imag.mean())
            side = ((f1 >= 65.5) & (f1 <= 76.5)) | ((f1 >= 87.5) & (f1 <= 98.5)); out["line_net"] = out["line"] - float(S1[side].imag.mean())      # quadrature of the neighbouring bins removed
    except Exception as e:
        out["error"] = f"{type(e).__name__}: {e}"
    return out


def pred_all(a: tuple) -> np.ndarray:
    """For one section: predicted Im cross-spectrum per unit of its 15-45 Hz brightness power, for every night's wind profile and height: [night, height, G5]."""
    g, profs = a; warnings.simplefilter("ignore"); b = (G5 >= 15) & (G5 <= 45); out = []
    for prof in profs: pr = predict(g, prof); out.append(pr["QI"] / pr["PF"][:, b].mean(1)[:, None])
    return np.array(out, np.float32)


def stat(q: np.ndarray, w: np.ndarray, qp: np.ndarray) -> tuple[float, float, float]:
    """m = measured / predicted, its formal error, and the signed chi^2 gain; arrays [section, frequency], NaN-safe."""
    ok = np.isfinite(q) & np.isfinite(w) & np.isfinite(qp); n1 = np.sum((w * q * qp)[ok]); d1 = np.sum((w * qp * qp)[ok])
    return (n1 / d1, d1 ** -.5, np.sign(n1) * n1 ** 2 / d1) if d1 > 0 else (np.nan, np.nan, 0.0)


def main() -> None:
    a = argparse.ArgumentParser(); a.add_argument("--workers", type=int, default=3); a = a.parse_args(); rng = np.random.default_rng(SEED)
    R = pickle.load(open(D / "flicker_series2.pkl", "rb")); ST = pickle.load(open(D / "flicker_stars.pkl", "rb")); P = {p["pass_id"]: p for p in CS.add_geometry(CS.load_passes())}
    M = {(r["pass_id"], r["ccd"], r["qid"]): r for _, ms in FE.SETS for m in ms for r in csv.DictReader(open(D / m))}
    fl = {t["key"]: t[PRIM] for t in ST["T"] if t[PRIM] is not None and np.isfinite(t[PRIM]["star"]) and t[PRIM]["star"] <= ST["cut"] and t[PRIM]["15-45"] > 0}
    J = [(r, M[k], P[r["pass_id"]]) for r in R if (k := (r["pass_id"], r["ccd"], r["qid"])) in fl and r["pass_id"] in P]
    with ProcessPoolExecutor(a.workers) as ex: T = list(ex.map(job, J, chunksize=8))
    bad = [t["error"] for t in T if t["error"]]; T = [t for t in T if not t["error"] and t["K"] >= 3]; print(f"{len(J)} sections with positive net brightness power inside the star cut; {len(T)} analysed, errors: {sorted(set(bad))[:3]} ({len(bad)})")
    # ---------------- convention checks
    cb = np.array([abs(t["cosb"]) for t in T]); rr = np.array([t["rate_pred"] / t["rate"] for t in T]); sg = np.array([t["sig"] for t in T])
    print(f"check 1, direction of motion from the orbit against the streak in the image: |cos| median {np.median(cb):.4f}, 1st percentile {np.percentile(cb, 1):.4f}; predicted / measured angular rate median {np.median(rr):.3f} (10-90%: {np.percentile(rr, 10):.3f}-{np.percentile(rr, 90):.3f}); "
          f"image parity (E x N) {np.median([t['parity'] for t in T]):+.2f}; moving towards +x: {100 * np.mean(sg > 0):.0f}%")
    L = [t for t in T if "line" in t]; ang = np.radians([t["angle"] for t in L]); om = np.array([t["rate"] for t in L]); xl = -(2 * np.pi * F0 / om) * np.sin(2 * ang) / 2; yl = np.array([t["line"] for t in L])
    k = np.abs(xl) > .05 * np.abs(xl).max(); sl = np.sum(xl[k] * yl[k]) / np.sum(xl[k] ** 2); bs = [np.sum(xl[i] * yl[i]) / np.sum(xl[i] ** 2) for i in (rng.choice(np.flatnonzero(k), k.sum()) for _ in range(400))]
    print(f"check 2, quadrature term of the 81-82 Hz line, Im <W* F> = -(2 pi f / omega) (sin 2a / 2) (V_ns - V_ew): fitted V_ns - V_ew = {sl:.2e} ± {np.std(bs):.1e} arcsec^2/Hz from {k.sum()} sections "
          f"(from the powers, ztf_line81.py: 1.5e-05); sign agreement with the prediction in {100 * np.mean(np.sign(yl[k]) == np.sign(xl[k])):.0f}% of sections")
    # ---------------- measured arrays and predictions for every night's winds
    q = np.array([t["Sim"] for t in T]); re = np.array([t["Sre"] for t in T]); w = np.array([2 * t["K"] / (t["Py"] * t["Px"]) for t in T]); Fq = np.array([fl[t["key"]]["15-45"] for t in T])
    ni = np.array([P[t["key"][0]]["night"] for t in T]); U = np.unique(ni); iN = np.searchsorted(U, ni); profs = [next(P[t["key"][0]]["prof"] for t in T if P[t["key"][0]]["night"] == n) for n in U]
    hours = {n: sorted({round(P[t["key"][0]]["jd"] * 24) for t in T if P[t["key"][0]]["night"] == n}) for n in U}; print(f"{len(U)} nights; ERA5 hours per night (the first one is used for the night-swap null): median {np.median([len(v) for v in hours.values()]):.0f}")
    with ProcessPoolExecutor(a.workers) as ex: own = [predict(t["g"], P[t["key"][0]]["prof"]) for t in T]; ALT = np.array(list(ex.map(pred_all, [(t["g"], profs) for t in T], chunksize=4)))      # [section, night, height, G5]
    b15 = (G5 >= 15) & (G5 <= 45); QP = np.array([o["QI"] / o["PF"][:, b15].mean(1)[:, None] for o in own]) * Fq[:, None, None]              # [section, height, G5], true winds of the pass's own hour
    hv = CS.hv57(HS, False); hv = hv / hv.sum(); models = {f"single {h / 1e3:.0f} km": np.eye(len(HS))[i] for i, h in enumerate(HS)} | {"HV-5/7 on these heights": None}

    def model_pred(QIu: np.ndarray, PFu: np.ndarray, wts: np.ndarray | None, X: np.ndarray) -> np.ndarray:
        """Mix of heights: weights x airmass-independent C_n^2 dh; returns Im per unit 15-45 Hz brightness power [section, G5]."""
        c = hv if wts is None else wts; return np.einsum("h,shf->sf", c, QIu) / np.einsum("h,sh->s", c, PFu[:, :, b15].mean(2))[:, None]
    QIu = np.array([o["QI"] for o in own]); PFu = np.array([o["PF"] for o in own]); Xs = np.array([t["g"]["X"] for t in T]); fb = {b: (G5 >= lo) & (G5 <= hi) & ~((G5 >= 75) & (G5 <= 90)) for b, (lo, hi) in BANDS.items()}
    print("\nm = measured / predicted Im <W* F>; strength from each section's own brightness power; no fitted profile; errors from a night bootstrap")
    res = {}; ix = {n: np.flatnonzero(ni == n) for n in U}; draws = [rng.integers(0, len(U), len(U)) for _ in range(NB)]
    for name, wts in models.items():
        qp = model_pred(QIu, PFu, wts, Xs) * Fq[:, None]; row = []
        for b, m_ in fb.items():
            m, e, gch = stat(q[:, m_], w[:, m_], qp[:, m_]); bsm = [stat(q[i][:, m_], w[i][:, m_], qp[i][:, m_])[0] for i in (np.concatenate([ix[U[j]] for j in d]) for d in draws[:300])]; row.append(f"{b}: {m:+.2f} ± {np.std(bsm):.2f}"); res[name, b] = (m, float(np.std(bsm)), gch)
        print(f"   {name:24s} " + " | ".join(row) + f" | chi^2 gain 10-70 Hz {res[name, '10-70'][2]:+.0f}")
    # ---------------- null: winds of other nights
    m_ = fb["10-70"]; print(f"\nNull: the same sections and geometry with the wind profile of another night ({NPERM} permutations of the {len(U)} nights, none left in place); statistic: signed chi^2 gain at 10-70 Hz")
    for name in ("single 4 km", "single 6 km", "single 10 km"):
        c = models[name]
        def gain(assign: np.ndarray) -> tuple[float, float]:
            qp = np.einsum("h,shf->sf", c, ALT[np.arange(len(T)), assign]) * Fq[:, None]; s = stat(q[:, m_], w[:, m_], qp[:, m_]); return s[0], s[2]      # ALT: per unit brightness power of each single height
        true = gain(iN); perm = []
        for _ in range(NPERM):
            while True:
                pm = rng.permutation(len(U))
                if not np.any(pm == np.arange(len(U))): break
            perm.append(gain(pm[iN]))
        perm = np.array(perm); print(f"   {name:14s}: true winds (first hour of the night) m {true[0]:+.2f}, gain {true[1]:+.0f} | swapped: m {perm[:, 0].mean():+.2f} ± {perm[:, 0].std():.2f}, gain {perm[:, 1].mean():+.0f} ± {perm[:, 1].std():.0f}, highest {perm[:, 1].max():+.0f} "
                           f"-> {int((perm[:, 1] >= true[1]).sum())} of {NPERM} reach the true value")
        res[name, "null"] = (true, perm)
    # ---------------- night by night
    print("\nNight by night (10-70 Hz, true winds): m for a single layer at 4 km and at 10 km; sections; ERA5 wind (east, north) at 4 and 10 km above the site [m/s]")
    nm = {}
    for n in U:
        i = ix[n]; rowm = []
        for name in ("single 4 km", "single 10 km"):
            qp = model_pred(QIu[i], PFu[i], models[name], Xs[i]) * Fq[i, None]; m, e, _ = stat(q[i][:, m_], w[i][:, m_], qp[:, m_]); rowm.append((m, e))
        pr = profs[list(U).index(n)]; wv = [(np.interp(ztf.ZTF_ALT + h, pr["z_m"], pr["u"]), np.interp(ztf.ZTF_ALT + h, pr["z_m"], pr["v"])) for h in (4e3, 1e4)]; nm[n] = rowm
        print(f"   {n}: {rowm[0][0]:+.2f} ± {rowm[0][1]:.2f} | {rowm[1][0]:+.2f} ± {rowm[1][1]:.2f} | n {len(i):3d} | ({wv[0][0]:+.0f}, {wv[0][1]:+.0f}) ({wv[1][0]:+.0f}, {wv[1][1]:+.0f})")
    from scipy import stats as st
    for j, name in enumerate(("single 4 km", "single 10 km")):
        mm = np.array([nm[n][j][0] for n in U]); ee = np.array([nm[n][j][1] for n in U]); ok = np.isfinite(mm) & np.isfinite(ee); mm, ee = mm[ok], ee[ok]; ww = 1 / ee ** 2; mu = np.sum(ww * mm) / ww.sum()
        tau2 = max(0., (np.sum(ww * (mm - mu) ** 2) - (len(mm) - 1)) / (ww.sum() - (ww ** 2).sum() / ww.sum())); wr = 1 / (ee ** 2 + tau2); mur = np.sum(wr * mm) / wr.sum()
        print(f"   {name}: {int((mm > 0).sum())} of {len(mm)} nights positive (sign test p {st.binomtest(int((mm > 0).sum()), len(mm), .5).pvalue:.4f}); mean with night scatter {mur:+.2f} ± {wr.sum() ** -.5:.2f} (scatter between nights {tau2 ** .5:.2f})")
    # ---------------- controls: the in-phase part (not predicted for frozen air), and the formal errors
    m10 = fb["10-70"]; coh = lambda v: np.nansum((w * v)[:, m10], axis=1) / np.sqrt(np.nansum(w[:, m10], axis=1)); zi, zr = coh(q), coh(re)
    nr = np.array([np.nanmean(zr[ix[n]]) for n in U]); print(f"\nControls: in-phase part Re <W* F> at 10-70 Hz, section z-scores: mean {np.nanmean(zr):+.2f}, SD {np.nanstd(zr):.2f} (1 if the formal errors were right); nights with a positive mean {int((nr > 0).sum())} of {len(U)}"
          f"; quadrature part without any prediction: mean {np.nanmean(zi):+.2f}, SD {np.nanstd(zi):.2f}")
    # ---------------- power of the planned test: the same procedure on random subsets of eight of these nights
    c4 = models["single 4 km"]; A4 = np.einsum("h,snhf->snf", c4, ALT)[:, :, m10] * Fq[:, None, None]; q4, w4 = q[:, m10], w[:, m10]; pw = []
    def g4(rows: np.ndarray, assign: np.ndarray) -> float: return stat(q4[rows], w4[rows], A4[rows, assign])[2]
    for _ in range(300):
        sub = rng.choice(len(U), 8, replace=False); rows = np.flatnonzero(np.isin(iN, sub)); true = g4(rows, iN[rows]); cnt = 0
        for _ in range(200):
            while True:
                pm = rng.permutation(8)
                if not np.any(pm == np.arange(8)): break
            mp = dict(zip(sub, sub[pm])); cnt += g4(rows, np.array([mp[i] for i in iN[rows]])) >= true
        pw.append((len(rows), (cnt + 1) / 201, true))
    pw = np.array(pw); print(f"\nPower of the planned night-swap test on eight nights drawn from these 26 (300 draws, 200 swaps each): sections median {np.median(pw[:, 0]):.0f} (10-90%: {np.percentile(pw[:, 0], 10):.0f}-{np.percentile(pw[:, 0], 90):.0f}); "
                           f"p <= 0.01 in {100 * np.mean(pw[:, 1] <= .01):.0f}% of draws, p <= 0.05 in {100 * np.mean(pw[:, 1] <= .05):.0f}%; with at least 150 sections: p <= 0.01 in {100 * np.mean(pw[pw[:, 0] >= 150, 1] <= .01):.0f}% ({int((pw[:, 0] >= 150).sum())} draws)")
    pickle.dump(dict(T=[{k: v for k, v in t.items() if k != "g"} for t in T], res=res, nights=nm, U=U), open(D / "wind_cross.pkl", "wb"))


if __name__ == "__main__":
    main()
