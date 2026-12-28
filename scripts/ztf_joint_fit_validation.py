"""Validation of a streak fit that models every pixel (docs/spec_joint_fit.md; criteria fixed before any candidate was run).
Seen quadrants and simulated streaks only.

  prepare   the slow part, once: Test A injections (known wobble at x0 = control, x1, x2, x4, each pixel displaced by the wobble
            averaged over its own footprint along the streak), Test B wave-optics streaks, both truths, and the frozen fit on
            every image                                                      -> OUT/case_A_<n>.pkl, OUT/case_B_<seed>.pkl
  evaluate  one fit (frozen | smooth21 | hard | lin | area) on every stored image -> OUT/result_<fit>.pkl
  report    criteria K1-K7 and K9 and the comparison between fits, from the result files

The generators, shape modes and the choice of sections are those of scripts/ztf_fit_validation.py (2026-12-24), imported from
there. That script's own main block, which overwrites the record of 12-24, is never run.

usage: ztf_joint_fit_validation.py prepare --out DIR [--na 18] [--nb 9] [--workers 9]
       ztf_joint_fit_validation.py evaluate --out DIR --fit NAME [--workers 9]
       ztf_joint_fit_validation.py report --out DIR [--fits frozen smooth21 hard lin area]"""
from __future__ import annotations

import argparse
import csv
import pickle
import sys
import time
import warnings
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from scipy.signal import csd, savgol_filter, welch

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
warnings.simplefilter("ignore")
import ztf_fit_validation as FV  # noqa: E402
from trailseer import pipeline, quality as Q, stitch, streak, ztf  # noqa: E402

NEW_NIGHTS = {"20220424", "20220509", "20220610", "20220617", "20220921", "20221006", "20221009", "20221222"}
AMPS = (0, 1, 2, 4)             # 0 = control: straight streak, no wobble, no jitter, no shape change
FIELDS = tuple(streak.BinFits.__dataclass_fields__)
SCI = ("5-15", "15-45", "45-90", "90-150")      # the bands of the criteria


def pack(b: streak.BinFits) -> dict:
    return {k: getattr(b, k) for k in FIELDS}


def unpack(d: dict) -> streak.BinFits:
    return streak.BinFits(*(d[k] for k in FIELDS))


def footprint(u: np.ndarray, h: float) -> np.ndarray:
    """Along-track footprint of a unit square pixel, sampled every h px and normalised: the convolution of two boxes of
    width |u_x| and |u_y| (a trapezoid)."""
    a, b = sorted((abs(float(u[0])), abs(float(u[1])))); hi, lo = (a + b) / 2, (b - a) / 2
    x = np.arange(-np.ceil(hi / h), np.ceil(hi / h) + 1) * h
    k = np.where(np.abs(x) <= lo, 1.0, np.clip((hi - np.abs(x)) / max(a, 1e-12), 0.0, 1.0))
    return k / k.sum()


def box(h: float) -> np.ndarray:
    """1-px box on a grid of step h (trapezoid rule), normalised."""
    n = int(round(1 / h)); k = np.ones(n + 1); k[[0, -1]] = 0.5
    return k / k.sum()


# ------------------------------------------------------------------------------------------------------------ prepare
def prepare_a(a: tuple) -> str:
    """One seen section: the injection of ztf_fit_validation.job_a (same random draws), with each pixel displaced by the
    wobble averaged over its footprint along the streak. Stores what every later fit needs, and the frozen fits."""
    n, m, p, out = a; t0 = time.time()
    try:
        import ztf_amplitude_test as AT, ztf_consistency_scan as CS
        d = ROOT / m["dir"]; fs = pickle.load(open(d / f"framespectrum_v2_{m['name']}.pkl", "rb")); h = fits.getheader(d / m["sci"])
        gain, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7)); jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
        jd, c = stitch.track_icrs(m["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(m["tle1"], m["tle2"]))
        trk = stitch.quadrant_track(fits.getheader(d / m["msk"]), jd, stitch.shift_track(c, float(m["dlon_deg"]), float(m["dlat_deg"])))
        sel, _ = stitch.select_mask(fits.getdata(d / m["msk"]), trk, 150.0); img = fits.getdata(d / m["sci"]).astype(float); ny, nx = img.shape
        g = streak.refine_geometry(img, streak.geometry_from_mask(sel), gain=gain, read_noise_e=rn); w0, w1 = fs.meta["s_window"]
        fg = streak.fit_bins_gaussian(img, g, gain=gain, read_noise_e=rn, s_range=(w0, w1)); tpl = streak.stack_template(img, g, fg.s, fg.mu, fg.bkg, fg.amp)
        M = FV.modes(tpl); amp = float(np.nanmedian(fg.amp)); bkg0 = float(np.nanmedian(fg.bkg)); img = np.where(np.isfinite(img), img, bkg0)
        best = None                                       # longest part of the lit window whose +-16 px band lies inside the image
        for o in (45., -45., 80., -80.):
            sg = np.arange(w0, w1); e = np.array([g.centre[None] + sg[:, None] * g.u[None] + (o + k) * g.n[None] for k in (-16, 16)])
            ins = ((e > 1) & (e < np.array([nx, ny]) - 2)).all((0, 2)); dd = np.diff(np.r_[0, ins.astype(int), 0]); st, en = np.flatnonzero(dd == 1), np.flatnonzero(dd == -1)
            if len(st) and (best is None or (en - st).max() > best[2] - best[1]): k = int(np.argmax(en - st)); best = (o, sg[st[k]], sg[en[k] - 1])
        o, a0, a1 = best
        if a1 - a0 < 1500: raise ValueError(f"only {a1 - a0:.0f} bins of room")
        gi = streak.StreakGeometry(g.centre + o * g.n, g.u, g.n); rng = np.random.default_rng(zlib.crc32((m["pass_id"] + m["ccd"] + m["qid"]).encode()))
        h4 = 0.25; sgr = np.arange(a0 - 60, a1 + 60, h4); nn = len(sgr)
        SH = CS.Shape2(25.0); V, th = CS.layer_motion(p, np.array([1e4])); lev = 10 ** AT.amplitude(fs, p["W"], (15., 45.), 2.0); f0 = np.arange(15., 45.1, 5.)
        k = lev / np.mean(SH(f0, V[0], th[0]) * (f0 / 25) ** 2); hz = lambda q: q / fs.dt
        sw = gaussian_filter1d(FV.gp(nn, h4, lambda q: k * SH(hz(q), V[0], th[0]) / fs.dt, rng), fs.sigma_px / h4) / ztf.ZTF_PIXSCALE          # px
        sh = lambda tab: FV.gp(nn, h4, lambda q: np.exp(np.interp(np.log(hz(q)), np.log(FV.F_SH), np.log(tab))) / fs.dt, rng)
        a3, a2 = sh(FV.LEAN), sh(FV.SIZE); ph = rng.random(); jit = rng.normal(0, FV.JIT, int(nn * h4) + 3)[np.floor((sgr - sgr[0]) + ph).astype(int)]
        x, L3, L2, _ = FV.shape_modes(tpl)
        Y, X = np.mgrid[0:ny, 0:nx]; pp = (X - gi.centre[0]) * gi.n[0] + (Y - gi.centre[1]) * gi.n[1]; near = np.abs(pp) < 14
        ss = ((X - gi.centre[0]) * gi.u[0] + (Y - gi.centre[1]) * gi.u[1])[near]; pp = pp[near]; lit = (ss >= a0) & (ss <= a1); ip = lambda y: np.interp(ss, sgr, y)
        idx = np.flatnonzero(near.ravel()); msk = np.zeros(img.shape, np.int32); msk[near] = (np.abs(pp) < 2.5) & lit
        hf = 0.05; sf = np.arange(sgr[0], sgr[-1], hf); kf, kb = footprint(gi.u, hf), box(hf)
        case = dict(kind="A", n=n, row=m, pass_id=m["pass_id"], ccd=m["ccd"], qid=m["qid"], dt=fs.dt, sig=fs.sigma_px, amp=amp, bkg0=bkg0, gain=gain, rn=rn,
                    nbin=float(a1 - a0), offset=o, idx=idx.astype(np.int64), ss=ss, wt={}, d_pix={}, sf=sf, d_bin={}, delta={}, frozen={}, shape=img.shape)
        a_ = abs(fs.angle_deg) % 90; case["angle"] = min(a_, 90 - a_); case["angle_deg"] = fs.angle_deg
        images = {}
        for A in AMPS:
            fine = np.interp(sf, sgr, A * sw + jit) if A else np.zeros(len(sf))
            d_pix = np.interp(ss, sf, np.convolve(fine, kf, "same")); xx = pp - d_pix; T = np.interp(xx, tpl.p, tpl.T, left=0, right=0)
            md = amp * (T + (ip(a3) * np.interp(xx, x, L3, left=0, right=0) + ip(a2) * np.interp(xx, x, L2, left=0, right=0) if A else 0.0)); md = np.where(lit, md, 0.0)
            delta = (np.random.default_rng([A, 7]).poisson(np.maximum(md, 0) * gain) / gain).astype(np.float32)
            inj = img.copy(); inj.ravel()[idx] += delta; images[A] = inj
            case["delta"][A] = delta; case["d_pix"][A] = d_pix; case["d_bin"][A] = np.convolve(fine, kb, "same")
            case["wt"][A] = np.where(lit, np.interp(xx, x, M["T1"], left=0, right=0) ** 2 / (amp * T + bkg0), 0.0)
        gg = streak.refine_geometry(images[1], streak.geometry_from_mask(msk), gain=gain, read_noise_e=rn)       # as streak.extract finds the line
        fgw = streak.fit_bins_gaussian(images[1], gg, gain=gain, read_noise_e=rn); win = Q.lit_window(fgw.s, fgw.amp)
        case.update(gi=(gi.centre, gi.u, gi.n), gg=(gg.centre, gg.u, gg.n), win=win, sft=float((gg.centre - gi.centre) @ gi.u), align=(float(gg.u @ gi.u), float(gg.n @ gi.n)))
        for A in AMPS: case["frozen"][A] = pack(FV.frozen_lit(images[A], gg, win, gain, rn))
        case["seconds"] = time.time() - t0; pickle.dump(case, open(out / f"case_A_{n:02d}.pkl", "wb"))
        return f"A {n:02d} {m['pass_id']} c{m['ccd']}q{m['qid']}: angle {case['angle']:.1f}, {a1 - a0:.0f} bins, {case['seconds']:.0f} s"
    except Exception as e:
        return f"A {n:02d} {m['pass_id']}: ERROR {type(e).__name__}: {e}"


def prepare_b(a: tuple) -> str:
    """One wave-optics streak at the three angles (ztf_fit_validation.job_b), with both truths and the frozen fit."""
    seed, out = a; t0 = time.time()
    try:
        import sim_streak_ground as SG, sim_streak_pixels as SP, sim_streak_waveoptics as W
        rng = np.random.default_rng(seed); E = W.field(W.strip(rng)); S = SP.fine_streak(E, SG.ground(np.random.default_rng(1000 + seed)), seed % 2, 200, 6000)
        S = gaussian_filter(S, SP.EXTRA / SP.FINE); S *= SP.AMP / np.median(S.max(1)[200:-200]); dt = SP.PX / W.BIN * W.DX / SG.V
        pf = (np.arange(S.shape[1]) - (S.shape[1] / 2 - .5)) * SP.FINE / SP.PX; fl = S.sum(1); kb = max(int(round(SP.PX / SP.FINE)), 1)
        bx = lambda y: np.convolve(y, np.ones(kb) / kb, "same"); col = bx(S @ pf) / np.maximum(bx(fl), 1e-9 * fl.max())      # centre of light over one pixel length
        sf = (np.arange(S.shape[0]) - (S.shape[0] / 2 - .5)) * SP.FINE / SP.PX; cases = []
        for ang in SP.ANGLES:
            img, g, w0, w1 = SP.pixelate(S, ang, rng); img = img.astype(np.float32).astype(float)
            fg = streak.fit_bins_gaussian(img, g, gain=SP.GAIN, read_noise_e=SP.RN, s_range=(w0, w1)); cur = fg
            for _ in range(2):
                tpl = streak.stack_template(img, g, cur.s, cur.mu, cur.bkg, cur.amp)
                cur = streak.fit_bins_template(img, g, tpl, gain=SP.GAIN, read_noise_e=SP.RN, s_range=(w0, w1), mu_guess=cur.mu)
            tp1 = streak.stack_template(img, g, fg.s, fg.mu, fg.bkg, fg.amp); M = FV.modes(tp1); sp_, pp_, _ = streak.band_coords(img.shape, g, 5.0); dp = np.interp(sp_, sf, col); xx = pp_ - dp
            wt = np.interp(xx, M["p"], M["T1"]) ** 2 / (np.interp(xx, M["p"], M["T"]) * float(np.nanmedian(fg.amp)) + SP.SKY)
            cases.append(dict(kind="B", seed=seed, angle=ang, angle_deg=ang, dt=dt, img=img.astype(np.float32), gg=(g.centre, g.u, g.n), s_range=(w0, w1), win=(w0 + 5, w1 - 5),
                              gain=SP.GAIN, rn=SP.RN, sf=sf, col=col, ss=sp_, d_pix=dp, wt=wt, frozen={1: pack(cur)}))
        pickle.dump(cases, open(out / f"case_B_{seed:02d}.pkl", "wb"))
        return f"B seed {seed}: {len(cases)} angles, {time.time() - t0:.0f} s"
    except Exception as e:
        return f"B seed {seed}: ERROR {type(e).__name__}: {e}"


def sections(na: int) -> list:
    """The harness's own choice: seen Starlink 2022 sections evenly spread over the streak angle."""
    import ztf_consistency_scan as CS
    P = {p["pass_id"]: p for p in CS.add_geometry(CS.load_passes())}; J = []
    for mf in sorted(D.glob("manifest_starlink2022*.csv")):
        for r in csv.DictReader(open(mf)):
            f = ROOT / r["dir"] / f"framespectrum_v2_{r['name']}.pkl"
            if r["pass_id"] in P and f.exists():
                x = pickle.load(open(f, "rb"))
                if x.n_samples == P[r["pass_id"]]["fs"].n_samples and np.array_equal(x.y, P[r["pass_id"]]["fs"].y): aa = abs(x.angle_deg) % 90; J.append((min(aa, 90 - aa), r, P[r["pass_id"]]))
    J.sort(key=lambda x: x[0]); J = [(r, p) for _, r, p in J[::max(1, len(J) // na)]][:na + 8]
    assert not any(r["pass_id"][:8] in NEW_NIGHTS for r, _ in J), "a new night in the job list"
    return J


# ----------------------------------------------------------------------------------------------------------- evaluate
def measures(b: streak.BinFits, win: tuple, dt: float, truth_c: np.ndarray, truth_v: np.ndarray) -> dict:
    """Against a truth given at positions truth_c [px, fit coordinates]: per band the gain, the incoherent power [arcsec^2/Hz]
    and the time offset [bins; positive = the fit lags the truth]. Same series treatment as the pipeline."""
    c = FV.cut(b, win); miss = float(np.mean(~np.isfinite(c.mu))); ts = streak.centroid_series(c, pixscale=1.0, rate_arcsec_s=1.0 / dt, trim=pipeline.TRIM)
    tr = np.interp(ts["s"], truth_c, truth_v); t = ts["t"]; det = lambda y: y - np.polyval(np.polyfit(t - t.mean(), y, pipeline.DETREND_DEG), t - t.mean()); y, x = det(ts["mu"]), det(tr)
    n = int(round(pipeline.SEG_S / dt)); kw = dict(fs=1 / dt, nperseg=n, detrend="linear"); f, Pxx = welch(x, **kw); _, Pyy = welch(y, **kw); _, Pxy = csd(x, y, **kw)
    out = dict(miss=miss, clipped=ts["n_clipped"] / len(y), n=len(y))
    for k, (lo, hi) in FV.BANDS.items():
        m = (f > lo - .3 * f[1]) & (f < (hi or 0.9 * 0.5 / dt) + .3 * f[1])
        if m.sum() < 3: out[k] = (np.nan,) * 3; continue
        sxy = Pxy[m].sum(); fc = float((f[m] * np.abs(Pxy[m])).sum() / np.abs(Pxy[m]).sum())
        out[k] = (float(sxy.real / Pxx[m].sum()), float(np.mean(Pyy[m] - np.abs(Pxy[m]) ** 2 / Pxx[m]) * ztf.ZTF_PIXSCALE ** 2), float(-np.angle(sxy) / (2 * np.pi * fc * dt)))
    return out


def grid_lines(b: streak.BinFits, win: tuple, dt: float, angle_deg: float) -> dict:
    """Control streak: power at the predicted pixel-grid frequencies relative to the neighbouring bins, and the floor per band."""
    c = FV.cut(b, win); ts = streak.centroid_series(c, pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=ztf.ZTF_PIXSCALE / dt, trim=pipeline.TRIM)
    t = ts["t"]; y = ts["mu"] - np.polyval(np.polyfit(t - t.mean(), ts["mu"], pipeline.DETREND_DEG), t - t.mean())
    f, P = welch(y, fs=1 / dt, nperseg=int(round(pipeline.SEG_S / dt)), detrend="linear"); r = []
    for fl in Q.lattice_frequencies(dt, angle_deg):
        i = int(np.argmin(np.abs(f - fl)))
        if fl < 5 or i < 9 or i > len(f) - 10 or fl > 0.9 * 0.5 / dt: continue
        r.append(P[i - 1:i + 2].max() / np.median(np.r_[P[i - 8:i - 2], P[i + 3:i + 9]]))
    floor = {k: float(np.mean(P[(f > lo) & (f < (hi or 0.9 * 0.5 / dt))])) for k, (lo, hi) in FV.BANDS.items()}
    return dict(lines=np.array(r), floor=floor, rms=float(y.std()))


def run_fit(name: str, img: np.ndarray, g: streak.StreakGeometry, s_range: tuple, gain: float, rn: float) -> tuple[streak.BinFits, dict]:
    """One candidate on one image, on the bins of the frozen reference."""
    if name == "smooth21":                                 # F1: the frozen two rounds with the stacked profile smoothed
        cur = streak.fit_bins_gaussian(img, g, gain=gain, read_noise_e=rn, s_range=s_range)
        for _ in range(2):
            tpl = streak.stack_template(img, g, cur.s, cur.mu, cur.bkg, cur.amp); T = savgol_filter(tpl.T, 21, 3, mode="interp")
            cur = streak.fit_bins_template(img, g, streak.Template(tpl.p, T / T.max()), gain=gain, read_noise_e=rn, s_range=s_range, mu_guess=cur.mu)
        return cur, {}
    from trailseer import streakfit
    b, _, info = streakfit.fit_bins(img, g, mode=name, gain=gain, read_noise_e=rn, s_range=s_range)
    return b, info


def truths(case: dict, A: int, b: streak.BinFits, name: str) -> dict:
    """Bin truth (centre of light over each 1-px stretch of track) and harness truth (at the pixels' own positions, with the
    fit's sensitivity weights and, for the new fits, their pixel-to-bin weights)."""
    if case["kind"] == "A":
        sft = case["sft"]; s_pix, d_pix, wt = case["ss"] - sft, case["d_pix"][A], case["wt"][A]; bin_c, bin_v = case["sf"] - sft, case["d_bin"][A]
    else:
        s_pix, d_pix, wt = case["ss"], case["d_pix"], case["wt"]; bin_c, bin_v = case["sf"], case["col"]
    if name in ("hard", "lin", "area"):
        from trailseer import streakfit
        u = np.asarray(case["gg"][1]); edges = np.r_[b.s - 0.5, b.s[-1] + 0.5]; F = streakfit.bin_weights(s_pix, edges, u, name)
        den = F.T @ wt; har_c, har_v = b.s, (F.T @ (wt * d_pix)) / np.maximum(den, 1e-30); ok = den > 0; har_c, har_v = har_c[ok], har_v[ok]
    else:
        har_c, har_v = FV.bin_truth(s_pix, d_pix, wt)
    return dict(bin=(bin_c, bin_v), harness=(har_c, har_v))


def evaluate_case(a: tuple) -> list:
    path, name = a; cases = pickle.load(open(path, "rb")); cases = cases if isinstance(cases, list) else [cases]; out = []
    for case in cases:
        try:
            g = streak.StreakGeometry(*map(np.asarray, case["gg"])); win, dt, gain, rn = case["win"], case["dt"], case["gain"], case["rn"]
            if case["kind"] == "A":
                m = case["row"]; base = fits.getdata(ROOT / m["dir"] / m["sci"]).astype(float); base = np.where(np.isfinite(base), base, case["bkg0"]); amps = AMPS; s_range = (win[0] - 60, win[1] + 60)
            else:
                amps = (1,); s_range = case["s_range"]
            res = dict(kind=case["kind"], angle=case["angle"], id=(case.get("pass_id", case.get("seed")), case.get("ccd"), case.get("qid")), fit=name, r={}, sec={}, info={})
            for A in amps:
                if name == "frozen":
                    b, info, sec = unpack(case["frozen"][A]), {}, 0.0
                else:
                    if case["kind"] == "A":
                        img = base.copy(); img.ravel()[case["idx"]] += case["delta"][A]
                    else:
                        img = case["img"].astype(float)
                    t0 = time.time(); b, info = run_fit(name, img, g, s_range, gain, rn); sec = time.time() - t0
                res["sec"][A] = sec; res["info"][A] = {k: v for k, v in info.items() if np.isscalar(v)}
                if A == 0:
                    res["r"][A] = grid_lines(b, win, dt, case["angle_deg"])
                else:
                    T = truths(case, A, b, name); res["r"][A] = {k: measures(b, win, dt, *v) for k, v in T.items()}
            out.append(res)
        except Exception as e:
            out.append(dict(error=f"{Path(path).name}: {type(e).__name__}: {e}"))
    return out


# ------------------------------------------------------------------------------------------------------------- report
def boot(x) -> tuple[float, float]:
    x = np.asarray(x, float); x = x[np.isfinite(x)]; rng = np.random.default_rng(1)
    return (float(np.median(x)), float(np.std([np.median(rng.choice(x, len(x))) for _ in range(400)]))) if len(x) else (np.nan, np.nan)


def report(out: Path, names: list[str]) -> None:
    R = {n: [r for r in pickle.load(open(out / f"result_{n}.pkl", "rb")) if "error" not in r] for n in names if (out / f"result_{n}.pkl").exists()}
    names = list(R); fm = lambda t, d=3: f"{t[0]:.{d}f}±{t[1]:.{d}f}"; key = lambda r: (r["kind"], r["id"], r["angle"])
    ref = {key(r): r for r in R["frozen"]}
    def table(title, rows, val, d=3):
        print(title)
        for b in FV.BANDS: print(f"   {b:11s} " + " | ".join(f"{n} {fm(boot([val(r, b) for r in rows(n)]), d)}" for n in names))
    for kind, label in (("A", "TEST A (seen images, injected streak)"), ("B", "TEST B (wave-optics streaks)")):
        rows = lambda n, kind=kind: [r for r in R[n] if r["kind"] == kind]
        print(f"\n===== {label}: " + ", ".join(f"{n} {len(rows(n))}" for n in names))
        for tr in ("bin", "harness"):
            table(f"gain x1 against the {tr} truth", rows, lambda r, b: r["r"][1][tr][b][0])
        if kind == "A":
            for A in (2, 4): table(f"gain x{A} minus gain x1, bin truth (K3: within 0.03)", rows, lambda r, b, A=A: r["r"][A]["bin"][b][0] - r["r"][1]["bin"][b][0])
        table("time offset against the bin truth [bins; + = fit lags] (K7: within 0.05)", rows, lambda r, b: r["r"][1]["bin"][b][2])
        table("noise at equal response relative to the frozen fit on the same image (K4)", rows,
              lambda r, b: (r["r"][1]["bin"][b][1] / r["r"][1]["bin"][b][0] ** 2) / (ref[key(r)]["r"][1]["bin"][b][1] / ref[key(r)]["r"][1]["bin"][b][0] ** 2))
        table("incoherent power relative to the frozen fit, harness truth (as on 12-24)", rows, lambda r, b: r["r"][1]["harness"][b][1] / ref[key(r)]["r"][1]["harness"][b][1])
        print("missing bins [%]: " + ", ".join(f"{n} {100 * np.mean([r['r'][1]['bin']['miss'] for r in rows(n)]):.3f}" for n in names)
              + " | replaced as outliers [%]: " + ", ".join(f"{n} {100 * np.mean([r['r'][1]['bin']['clipped'] for r in rows(n)]):.2f}" for n in names)
              + " | seconds per fit: " + ", ".join(f"{n} {np.median([r['sec'][1] for r in rows(n)]):.1f}" for n in names))
        if kind == "A":
            print("K9 control streak: mean power at the pixel-grid lines over the neighbouring bins: " + " | ".join(f"{n} {fm(boot([np.mean(r['r'][0]['lines']) for r in rows(n) if len(r['r'][0]['lines'])]), 2)}" for n in names))
            print("   the same relative to the frozen fit on the same image: " + " | ".join(f"{n} {fm(boot([np.mean(r['r'][0]['lines']) / np.mean(ref[key(r)]['r'][0]['lines']) for r in rows(n) if len(r['r'][0]['lines'])]), 2)}" for n in names))
            table("control streak: floor relative to the frozen fit", rows, lambda r, b: r["r"][0]["floor"][b] / ref[key(r)]["r"][0]["floor"][b])
        for lo, hi in ((0, 10), (10, 25), (25, 46)):
            rs = lambda n, lo=lo, hi=hi: [r for r in rows(n) if lo <= r["angle"] < hi]
            if not rs(names[0]): continue
            print(f"   streaks {lo}-{hi} deg from a pixel axis ({len(rs(names[0]))}): gain 15-45 / 90-150 / 150-300 / 300+ and time offset 15-45 / 90-150, bin truth")
            for n in names:
                print(f"      {n:9s} " + " ".join(f"{boot([r['r'][1]['bin'][b][0] for r in rs(n)])[0]:.3f}" for b in ("15-45", "90-150", "150-300", "300-0.9Nyq"))
                      + " | " + " ".join(f"{boot([r['r'][1]['bin'][b][2] for r in rs(n)])[0]:+.3f}" for b in ("15-45", "90-150")))


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("prepare", "evaluate", "report")); ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--na", type=int, default=18); ap.add_argument("--nb", type=int, default=9); ap.add_argument("--workers", type=int, default=9)
    ap.add_argument("--fit", default="frozen"); ap.add_argument("--fits", nargs="+", default=["frozen", "smooth21", "hard", "lin", "area"]); a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True); t0 = time.time()
    if a.mode == "prepare":
        J = sections(a.na) if a.na else []
        print(f"{len(J)} sections for Test A, {a.nb} seeds for Test B, {a.workers} workers", flush=True)
        with ProcessPoolExecutor(a.workers) as ex:
            fut = [ex.submit(prepare_a, (i, r, p, a.out)) for i, (r, p) in enumerate(J)] + [ex.submit(prepare_b, (s, a.out)) for s in range(a.nb)]
            for f in fut: print(f.result(), flush=True)
        print(f"prepared in {time.time() - t0:.0f} s")
    elif a.mode == "evaluate":
        files = sorted(a.out.glob("case_*.pkl"))
        with ProcessPoolExecutor(a.workers) as ex: R = [r for x in ex.map(evaluate_case, [(f, a.fit) for f in files]) for r in x]
        bad = [r["error"] for r in R if "error" in r]; pickle.dump(R, open(a.out / f"result_{a.fit}.pkl", "wb"))
        print(f"{a.fit}: {len(R) - len(bad)} streaks evaluated in {time.time() - t0:.0f} s; errors: {bad[:5]}")
    else:
        report(a.out, a.fits)


if __name__ == "__main__":
    main()
