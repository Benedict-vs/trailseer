"""Validation of the repaired own-bins fit (`streakfit`, mode "hard") on fresh seen sections (docs/spec_own_bins_validation.md; the
criteria were committed before this was run on them). Injection, wave-optics streaks and truths are those of
scripts/ztf_joint_fit_validation.py.

  draw       list the sections: confirmation sample, held-out nights, usable, minus the sections already used -> OUT/sections.csv
  prepare    injections and wave-optics streaks                                      -> OUT/case_A_<n>.pkl, OUT/case_B_<seed>.pkl
  evaluate   --fit frozen | smooth21 | hard on the injected images                   -> OUT/result_<fit>.pkl
  noisefree  --fit hard: same displacements, flat background, fixed profile, no noise -> OUT/result_noisefree.pkl
  lastdigit  --fit hard: image changed by 1e-9 DN                                    -> OUT/result_lastdigit.pkl
  machine    --npz FILE: the own-bins fit on the walk-through quadrant (everything computed here) and on the x1 images of the
             cases in OUT; run on two machines, then
  compare    --npz FILE FILE: V6b
  report     criteria V1-V8

usage: ztf_own_bins_validation.py MODE --out DIR [--fit NAME] [--used FILE] [--na 60] [--nb 32] [--workers 24]"""
from __future__ import annotations

import argparse
import csv
import pickle
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.signal import csd, welch

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
warnings.simplefilter("ignore")
import ztf_fit_validation as FV  # noqa: E402
import ztf_joint_fit_validation as JV  # noqa: E402
from trailseer import pipeline, streak, ztf  # noqa: E402

HELD_OUT = {"20220413", "20220422", "20220524", "20220722", "20220919", "20221007", "20221114", "20221219"}      # no development of round 1; 3 of the 19 sections of 2026-12-28 lie on them
FIRST_SEED = 120                       # wave-optics streaks: seeds 0-8 were used on 2026-12-28, 100-119 in the first round
PROFILE_SMOOTH = 0.25                  # px: Gaussian smoothing of the injected profile (second round)
AMPS = {"frozen": (0, 1), "smooth21": (0, 1), "hard": (0, 1, 2, 4)}
SCI = JV.SCI                           # 5-15, 15-45, 45-90, 90-150 Hz


# ------------------------------------------------------------------------------------------------------- draw, prepare
def rows(nights: set) -> list:
    """Usable confirmation quadrants of these nights with a measurable 15-45 Hz level, by angle to the pixel axes."""
    import ztf_amplitude_test as AT
    M = {(r["pass_id"], r["ccd"], r["qid"]): r for f in sorted(D.glob("manifest_starlink2022c*.csv")) for r in csv.DictReader(open(f))}; out = []
    for q in csv.DictReader(open(D / "v2_quadrants_starlink2022c.csv")):
        if q["usable"] != "True" or q["error"] or q["pass_id"][:8] not in nights: continue
        m = M[(q["pass_id"], q["ccd"], q["qid"])]; fs = pickle.load(open(ROOT / m["dir"] / f"framespectrum_v2_{q['name']}.pkl", "rb"))
        if not np.isfinite(AT.amplitude(fs, float(q["white"]), (15., 45.), 2.0)): continue
        a = float(q["angle"]) % 90; out.append((min(a, 90 - a), m, dict(pass_id=q["pass_id"], W=float(q["white"]), jd=float(q["jd_mid"]), tle=(m["tle1"], m["tle2"]))))
    return sorted(out, key=lambda x: (x[0], x[1]["dir"]))


def draw(out: Path, used: Path, na: int) -> None:
    U = {l.strip().split("/")[-1] for l in open(used) if l.strip()}; R = rows(HELD_OUT); F = [r for r in R if Path(r[1]["dir"]).name not in U]
    S = [F[i] for i in np.unique(np.linspace(0, len(F) - 1, min(na, len(F))).round().astype(int))]
    with open(out / "sections.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["n", "angle", "dir", "pass_id"]); w.writerows([(i, f"{a:.2f}", m["dir"], m["pass_id"]) for i, (a, m, _) in enumerate(S)])
    print(f"{len(R)} eligible quadrants on the held-out nights, {len(R) - len(F)} already used, {len(S)} drawn")


def prepare(out: Path, nb: int, workers: int) -> None:
    import ztf_consistency_scan as CS
    want = [r["dir"] for r in csv.DictReader(open(out / "sections.csv"))]; R = {m["dir"]: (m, p) for _, m, p in rows(HELD_OUT)}
    J = [R[d] for d in want]; P = CS.add_geometry([p for _, p in J]); assert len(P) == len(J), "a night has no wind profile"
    with ProcessPoolExecutor(workers, initializer=_no_frozen) as ex:
        fa = [ex.submit(JV.prepare_a, (i, m, p, out)) for i, (m, p) in enumerate(J)]
        for f in fa: print(f.result(), flush=True)
    with ProcessPoolExecutor(workers) as ex:
        for s in ex.map(JV.prepare_b, [(FIRST_SEED + k, out) for k in range(nb)]): print(s, flush=True)


def _no_frozen() -> None:
    """The slow frozen fit of Test A runs in `evaluate`, one image per job; here the first pass stands in its place.
    The injected profile is smoothed: the stacked profile is rough from point to point (medians in 0.05-px steps), no real
    streak is, and at angles where the pixel phase drifts slowly the roughness makes pixel-grid lines of its own."""
    from scipy.ndimage import gaussian_filter1d
    stack = streak.stack_template
    def smooth(*a, **k):
        t = stack(*a, **k); T = gaussian_filter1d(t.T, PROFILE_SMOOTH / (t.p[1] - t.p[0])); return streak.Template(t.p, T / T.max())
    streak.stack_template = smooth
    FV.frozen_lit = lambda img, g, win, gain, rn: streak.fit_bins_gaussian(img, g, gain=gain, read_noise_e=rn, s_range=(win[0] - 60, win[1] + 60))


# ----------------------------------------------------------------------------------------------------------- measures
def measures(b: streak.BinFits, win: tuple, dt: float, truth: tuple, clip: bool = True) -> dict:
    """Per band: gain, incoherent power [arcsec^2/Hz], phase of the cross-spectrum [rad, + = the fit leads]. Same series treatment
    as the pipeline; `clip=False` switches its outlier rule off."""
    c = FV.cut(b, win); ts = streak.centroid_series(c, pixscale=1.0, rate_arcsec_s=1.0 / dt, trim=pipeline.TRIM, **({} if clip else dict(clip_sigma=1e9)))
    t = ts["t"]; det = lambda y: y - np.polyval(np.polyfit(t - t.mean(), y, pipeline.DETREND_DEG), t - t.mean())
    y, x = det(ts["mu"]), det(np.interp(ts["s"], *truth)); kw = dict(fs=1 / dt, nperseg=int(round(pipeline.SEG_S / dt)), detrend="linear")
    f, Pxx = welch(x, **kw); _, Pyy = welch(y, **kw); _, Pxy = csd(x, y, **kw); full = c.npix >= 10                                    # a bin with fewer pixels left lies under a star or outside the image
    out = dict(miss=float(np.mean(~np.isfinite(c.mu))), lost=float(np.mean(~np.isfinite(c.mu) & full)), clipped=ts["n_clipped"] / len(y))
    for k, (lo, hi) in FV.BANDS.items():
        m = (f > lo - .3 * f[1]) & (f < (hi or 0.9 * 0.5 / dt) + .3 * f[1])
        if m.sum() < 3: out[k] = (np.nan,) * 3; continue
        s = Pxy[m].sum(); out[k] = (float(s.real / Pxx[m].sum()), float(np.mean(Pyy[m] - np.abs(Pxy[m]) ** 2 / Pxx[m]) * ztf.ZTF_PIXSCALE ** 2), float(np.angle(s)))
    return out


def geometry(c: dict, key: str = "gg") -> streak.StreakGeometry:
    return streak.StreakGeometry(*map(np.asarray, c[key]))


def image(c: dict, A: int) -> np.ndarray:
    m = c["row"]; img = fits.getdata(ROOT / m["dir"] / m["sci"]).astype(float); img = np.where(np.isfinite(img), img, c["bkg0"]); img.ravel()[c["idx"]] += c["delta"][A]
    return img


def one_fit(name: str, img: np.ndarray, c: dict) -> streak.BinFits:
    g, w = geometry(c), c["win"]
    if name == "frozen": return FV.frozen_lit(img, g, w, c["gain"], c["rn"])
    return JV.run_fit(name, img, g, (w[0] - 60, w[1] + 60), c["gain"], c["rn"])[0]


def job(a: tuple) -> list:
    """All measures of one fit on one image (Test A: one amplitude; Test B: one seed, three angles)."""
    path, name, A = a; t0 = time.time(); cs = pickle.load(open(path, "rb")); out = []
    try:
        if isinstance(cs, dict):
            b = one_fit(name, image(cs, A), cs); r = dict(kind="A", id=Path(path).stem, angle=cs["angle"], A=A, fit=name)
            if A: T = JV.truths(cs, A, b, name); r.update(bin=measures(b, cs["win"], cs["dt"], T["bin"]), harness=measures(b, cs["win"], cs["dt"], T["harness"]), noclip=measures(b, cs["win"], cs["dt"], T["harness"], clip=False))
            else: r.update(control=JV.grid_lines(b, cs["win"], cs["dt"], cs["angle_deg"]), miss=float(np.mean(~np.isfinite(FV.cut(b, cs["win"]).mu))))
            out.append(r)
        else:
            for c in cs:
                b = JV.unpack(c["frozen"][1]) if name == "frozen" else JV.run_fit(name, c["img"].astype(float), geometry(c), c["s_range"], c["gain"], c["rn"])[0]
                T = JV.truths(c, 1, b, name); out.append(dict(kind="B", id=c["seed"], angle=c["angle"], A=1, fit=name, bin=measures(b, c["win"], c["dt"], T["bin"]), harness=measures(b, c["win"], c["dt"], T["harness"])))
        for r in out: r["seconds"] = (time.time() - t0) / len(out)
        return out
    except Exception as e:
        return [dict(error=f"{Path(path).name} {name} x{A}: {type(e).__name__}: {e}")]


def job_noisefree(a: tuple) -> dict:
    """The injected displacement of the section on a flat background, with a fixed smooth profile and no noise at all."""
    path, A = a; c = pickle.load(open(path, "rb")); gi = geometry(c, "gi"); y, x = np.divmod(c["idx"], c["shape"][1])
    p = (x - gi.centre[0]) * gi.n[0] + (y - gi.centre[1]) * gi.n[1] - c["d_pix"][A]; s = c["sig"]; T = 0.85 * np.exp(-.5 * (p / s) ** 2) + 0.15 * (1 + (p / (1.6 * s)) ** 2) ** -2.5
    on = c["delta"][A] > 0; e0, e1 = c["ss"][on].min(), c["ss"][on].max(); img = np.full(c["shape"], c["bkg0"]); img.ravel()[c["idx"]] += np.where((c["ss"] >= e0) & (c["ss"] <= e1), c["amp"] * T, 0.0)
    b = one_fit("hard", img, c); tr = JV.truths(c, A, b, "hard")["harness"]
    return dict(id=Path(path).stem, A=A, angle=c["angle"], clip=measures(b, c["win"], c["dt"], tr), noclip=measures(b, c["win"], c["dt"], tr, clip=False))


def job_lastdigit(path: str) -> dict:
    c = pickle.load(open(path, "rb")); img = image(c, 1); a = one_fit("hard", img, c); b = one_fit("hard", img + 1e-9 * np.random.default_rng(1).normal(size=img.shape), c)
    return dict(id=Path(path).stem, **agreement(a.mu, b.mu, a.chi2))


def agreement(a: np.ndarray, b: np.ndarray, chi2: np.ndarray) -> dict:
    """V6: do two runs give one answer? The largest change is given apart for bins with a star under the streak (chi2 above 10
    times the median), whose centre is the star's as much as the streak's."""
    d = np.abs(a - b); ok = np.isfinite(d); star = chi2 > 10 * np.nanmedian(chi2); top = lambda m: float(d[m].max()) if m.any() else 0.0
    return dict(same=bool(np.array_equal(np.isfinite(a), np.isfinite(b))), share=float(np.mean(d[ok] < 1e-6)), largest=top(ok & ~star), largest_star=top(ok & star))


def job_machine(path: str) -> tuple:
    if path != "walk-through":
        c = pickle.load(open(path, "rb")); return Path(path).stem, one_fit("hard", image(c, 1), c)
    import ztf_machine_check as MC
    from trailseer import streakfit
    img, sel, _, gain, rn = MC.load(MC.PASS); g = streak.refine_geometry(img, streak.geometry_from_mask(sel), gain=gain, read_noise_e=rn)
    return path, streakfit.fit_bins(img, g, mode="hard", gain=gain, read_noise_e=rn)[0]


def compare(files: list) -> None:
    a, b = (np.load(f) for f in files); print("machines:", a["machine"], "|", b["machine"]); good = True; assert sorted(a.files) == sorted(b.files)
    for k in sorted(k for k in a.files if k != "machine" and not k.endswith("_chi2")):
        r = agreement(a[k], b[k], a[k + "_chi2"]); good &= r["same"] and r["share"] >= .995 and r["largest"] < 1e-3
        print(f"   {k:13s} {np.isfinite(a[k]).sum()} bins, same bins fitted {r['same']}, within 1e-6 px {r['share']:.5f}, largest {r['largest']:.1e} px, under stars {r['largest_star']:.1e} px")
    print("V6b:", "MET" if good else "MISSED")


# ------------------------------------------------------------------------------------------------------------- report
def report(out: Path) -> None:
    bt = JV.boot; L = lambda n: pickle.load(open(out / f"result_{n}.pkl", "rb")); R = {n: L(n) for n in ("frozen", "smooth21", "hard")}; ok = lambda v: "MET" if v else "MISSED"
    print("errors:", [r["error"] for n in R for r in R[n] if "error" in r]); ix = {n: {(r["kind"], r["id"], r["angle"], r["A"]): r for r in R[n] if "error" not in r} for n in R}
    keys = lambda kind, A=1, ang=None: [k for k in ix["hard"] if k[0] == kind and k[3] == A and all(k in ix[n] or n != "frozen" and A > 1 for n in ix) and (ang is None or k[2] == ang)]
    A1, angs = keys("A"), sorted({k[2] for k in ix["hard"] if k[0] == "B"}); groups = [("A", A1)] + [(f"B {a:.0f} deg", keys("B", 1, a)) for a in angs]
    quiet = lambda q: q[0] <= 1 + max(2 * q[1], 0.02)      # V4: not above by more than 2 SD and more than 2%
    nq = lambda n, k, b: ix[n][k]["bin"][b][1] / ix[n][k]["bin"][b][0] ** 2; res = {}
    print("sections/streaks:", {g: len(k) for g, k in groups}); ms = np.array([[ix["hard"][("A", i, a, A)]["bin"]["lost"] for A in (1, 2)] for _, i, a, _ in A1]).max(1); ma = np.array([ix["hard"][k]["bin"]["miss"] for k in A1])
    mb = np.array([ix["hard"][k]["bin"]["miss"] for g, ks in groups[1:] for k in ks]); res["V1"] = ms.mean() < .005 and ms.max() < .02 and mb.mean() < .005
    print(f"V1 missing bins [%]: Test A mean {100 * ms.mean():.3f}, largest {100 * ms.max():.2f}, sections above 0.5%: {(ms > .005).sum()}; with bins that have fewer than 10 usable pixels: mean {100 * ma.mean():.3f}, largest {100 * ma.max():.2f}; Test B mean {100 * mb.mean():.3f}; frozen A {100 * np.mean([ix['frozen'][k]['bin']['miss'] for k in A1]):.3f}, smooth21 A {100 * np.mean([ix['smooth21'][k]['bin']['miss'] for k in A1]):.3f}")
    N = L("noisefree"); v2 = v7 = True; print("V2/V7a noise-free, pixels' own positions: gain without the outlier rule | with it | phase without it [rad]")
    for A in (1, 2, 4):
        for b in list(FV.BANDS)[:5]:
            g, gc, ph = (bt([r[w][b][i] for r in N if r["A"] == A]) for w, i in (("noclip", 0), ("clip", 0), ("noclip", 2))); v2 &= .99 <= g[0] <= 1.01; v7 &= b not in SCI or abs(ph[0]) < .005
            if A == 1 and b in SCI: v2 &= .99 <= gc[0] <= 1.01
            print(f"   x{A} {b:8s} {g[0]:.4f}±{g[1]:.4f} | {gc[0]:.4f}±{gc[1]:.4f} | {ph[0]:+.4f}±{ph[1]:.4f}")
    for b in SCI:
        d = np.array([r["clip"][b][0] - r["noclip"][b][0] for r in N if r["A"] == 1]); print(f"   outlier rule at x1, {b}: costs more than 0.01 of gain in {(d < -.01).sum()} of {len(d)} sections, worst {d.min():+.3f}")
    res["V2"] = v2; v3 = v4 = v4b = f1 = True; print("V3 gain (bin truth) of hard minus frozen on the same image; gains; V4 noise at equal response, hard/frozen and hard/smooth21")
    for g, ks in groups:
        for b in SCI:
            d = bt([ix["hard"][k]["bin"][b][0] - ix["frozen"][k]["bin"][b][0] for k in ks]); q = bt([nq("hard", k, b) / nq("frozen", k, b) for k in ks]); q2 = bt([nq("hard", k, b) / nq("smooth21", k, b) for k in ks])
            G = {n: bt([ix[n][k]["bin"][b][0] for k in ks]) for n in ix}; v3 &= abs(d[0]) <= .03 and d[1] <= .015; v4 &= quiet(q); v4b &= quiet(q2)
            ds = bt([ix["smooth21"][k]["bin"][b][0] - ix["frozen"][k]["bin"][b][0] for k in ks]); qs = bt([nq("smooth21", k, b) / nq("frozen", k, b) for k in ks]); f1 &= abs(ds[0]) <= .03 and ds[1] <= .015 and quiet(qs)
            print(f"   {g:9s} {b:7s} smooth21-frozen {ds[0]:+.4f}±{ds[1]:.4f} noise {qs[0]:.3f}±{qs[1]:.3f} || hard-frozen {d[0]:+.4f}±{d[1]:.4f} | " + ", ".join(f"{n} {G[n][0]:.3f}±{G[n][1]:.3f}" for n in G) + f" | {q[0]:.3f}±{q[1]:.3f}  {q2[0]:.3f}±{q2[1]:.3f}")
    res["V3"], res["V4"], res["V4b (against smooth21)"] = v3, v4, v4b; v5 = True; print("V5 gain x2 and x4 minus x1 (bin truth), and x4 without the outlier rule (pixels' own positions)")
    for b in SCI:
        d = {A: bt([ix["hard"][(k[0], k[1], k[2], A)]["bin"][b][0] - ix["hard"][k]["bin"][b][0] for k in A1]) for A in (2, 4)}; v5 &= abs(d[2][0]) <= .03; nc = bt([ix["hard"][(k[0], k[1], k[2], 4)]["noclip"][b][0] for k in A1])
        print(f"   {b:7s} x2 {d[2][0]:+.4f}±{d[2][1]:.4f}  x4 {d[4][0]:+.4f}±{d[4][1]:.4f}  | x4 without the rule {nc[0]:.4f}±{nc[1]:.4f}")
    res["V5"] = v5; K = L("lastdigit"); res["V6a"] = all(k["same"] and k["share"] >= .995 and k["largest"] < 1e-3 for k in K)
    print(f"V6a last digit, {len(K)} sections: smallest share within 1e-6 px {min(k['share'] for k in K):.5f}, largest change {max(k['largest'] for k in K):.1e} px (under stars {max(k['largest_star'] for k in K):.1e} px), same bins fitted in {sum(k['same'] for k in K)}")
    print("V7b phase on real images [rad]")
    for n in ix: print(f"   {n:9s} " + " | ".join(f"{b} {p[0]:+.4f}±{p[1]:.4f}" for b in SCI for p in [bt([ix[n][k]['bin'][b][2] for k in A1])]))
    for b in SCI: p = bt([ix["hard"][k]["bin"][b][2] for k in A1]); v7 &= abs(p[0]) <= 3 * p[1]
    res["V7"] = v7; C0 = [k for k in keys("A", 0) if len(ix["hard"][k]["control"]["lines"])]; q = bt([np.mean(ix["hard"][k]["control"]["lines"]) / np.mean(ix["frozen"][k]["control"]["lines"]) for k in C0]); res["V8"] = q[0] <= 1 + 2 * q[1]
    print(f"V8 pixel-grid lines of the control streak, hard/frozen: {q[0]:.3f}±{q[1]:.3f} ({len(C0)} sections)"); print("seconds per fit:", {n: round(float(np.median([r["seconds"] for r in R[n] if "error" not in r and r["kind"] == "A"])), 1) for n in R})
    print("\n" + "\n".join(f"{k}: {ok(v)}" for k, v in res.items()) + f"\nfallback smooth21 within V3 and V4 itself: {ok(f1)}" + "\n(V6b, laptop against server, is run separately)")


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("draw", "prepare", "evaluate", "noisefree", "lastdigit", "machine", "compare", "report")); ap.add_argument("--out", type=Path, default=Path(".")); ap.add_argument("--npz", nargs="+"); ap.add_argument("--fit", default="hard")
    ap.add_argument("--used", type=Path); ap.add_argument("--na", type=int, default=60); ap.add_argument("--nb", type=int, default=32); ap.add_argument("--workers", type=int, default=24); a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True); t0 = time.time()
    FA, FB = sorted(map(str, a.out.glob("case_A_*.pkl"))), sorted(map(str, a.out.glob("case_B_*.pkl"))); save = lambda n, x: pickle.dump(x, open(a.out / f"result_{n}.pkl", "wb"))
    if a.mode == "draw": draw(a.out, a.used, a.na)
    elif a.mode == "prepare": prepare(a.out, a.nb, a.workers)
    elif a.mode == "report": report(a.out)
    elif a.mode == "compare": compare(a.npz)
    else:
        with ProcessPoolExecutor(a.workers) as ex:
            if a.mode == "evaluate": R = [r for x in ex.map(job, [(f, a.fit, A) for A in AMPS[a.fit][::-1] for f in FA] + [(f, a.fit, 1) for f in FB]) for r in x]; save(a.fit, R); print(a.fit, len(R), "results, errors:", [r["error"] for r in R if "error" in r])
            elif a.mode == "noisefree": save("noisefree", list(ex.map(job_noisefree, [(f, A) for f in FA for A in (1, 2, 4)])))
            elif a.mode == "machine":
                import platform
                np.savez(a.npz[0], machine=f"{platform.machine()} {platform.system()}", **{k + x: getattr(b, v) for k, b in ex.map(job_machine, ["walk-through"] + FA) for x, v in (("", "mu"), ("_chi2", "chi2"))})
            else: save("lastdigit", list(ex.map(job_lastdigit, FA[::5])))
    print(f"{a.mode} {a.fit if a.mode == 'evaluate' else ''}: {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
