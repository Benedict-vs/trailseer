#!/usr/bin/env python
"""How similar is the streak wobble within an exposure, within a night and between nights, and what goes with it (exploratory; plan in
docs/spec_wobble_nights.md). Input: table of ztf_wobble_nights_table.py.

usage: ztf_wobble_nights.py TABLE.pkl {strength|time|shape|waveform|drivers|axis|axis_more|nightaxis|shutter|follows|scaling|all} [--boot 200]     ('all' runs the parts side by side)

Model for log10 A of quadrant k of pass j on night i: night_i + X b + pass_j + quadrant_k + sampling error (known, simulated); the three scatters by
restricted maximum likelihood, b by generalised least squares; errors from a bootstrap of nights."""
import argparse, os, pickle, subprocess, sys

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
from scipy import stats
from scipy.optimize import minimize

LAB = {"first": "first 2022 sample", "conf": "confirmation sample", "new": "nights of the wind test"}
AXIS = {"new": -5.9, "first": -3.1, "conf": -2.9}                     # V_up - V_right from the brightness link, 1e-5 arcsec^2/Hz at 20 Hz, airmass 2 (docs/wind_sign_result/second_signal.md)
FMID = np.arange(15., 46., 5.); FAX = float(np.mean((FMID / 20) ** -2.8 * (FMID / 25) ** 2))


class Mixed:
    """Nested random effects night / pass / quadrant with known sampling variance; night='fixed' removes the nights completely."""

    def __init__(self, y, X, night, pas, e2, fixed=False):
        self.B = []; self.fixed = fixed; self.p = X.shape[1] + (0 if fixed else 1)
        for n in np.unique(night):
            k = np.flatnonzero(night == n); _, j = np.unique(pas[k], return_inverse=True); x = X[k] if fixed else np.column_stack([np.ones(len(k)), X[k]])
            self.B.append((y[k], x, (j[:, None] == j[None]).astype(float), e2[k]))

    def terms(self, th, idx=None):
        """X'V^-1X, X'V^-1y, y'V^-1y, log det for each night at log variances th = (night, pass, quadrant)."""
        vn, vp, vq = np.exp(th); out = []
        for y, x, S, e2 in self.B:
            V = S * vp + np.diag(vq + e2) + (0. if self.fixed else vn); L = np.linalg.cholesky(V); z = np.linalg.solve(L, np.column_stack([x, y] + ([np.ones(len(y))] if self.fixed else []))); ld = 2 * np.log(np.diag(L)).sum()
            if self.fixed: u = z[:, -1]; uu = u @ u; z = z[:, :-1] - np.outer(u, u @ z[:, :-1]) / uu; ld += np.log(uu)                  # night mean projected out (REML)
            q = z.T @ z; out.append((q[:-1, :-1], q[:-1, -1], q[-1, -1], ld))
        return out

    def solve(self, T, w=None):
        w = np.ones(len(T)) if w is None else w; A = sum(a * t[0] for a, t in zip(w, T)); b = sum(a * t[1] for a, t in zip(w, T)); c = np.linalg.solve(A, b) if len(b) else b
        return c, A, sum(a * (t[2] + t[3]) for a, t in zip(w, T)) - b @ c + (np.linalg.slogdet(A)[1] if len(b) else 0)

    def fit(self, w=None, th0=(-5., -5., -5.)):
        use = [1, 2] if self.fixed else [0, 1, 2]; full = lambda t: np.array([-20. if i not in use else np.clip(t[use.index(i)], -14, 2) for i in range(3)])
        r = minimize(lambda t: self.solve(self.terms(full(t)), w)[2], [th0[i] for i in use], method="Nelder-Mead", options=dict(xatol=.02, fatol=.01, maxiter=250)); th = full(r.x); T = self.terms(th); c, A, _ = self.solve(T, w)
        return th, c, np.sqrt(np.diag(np.linalg.inv(A))) if len(c) else c, T


def boot_coef(M: Mixed, T: list, n: int, rng) -> np.ndarray:
    """Night bootstrap of the coefficients at fixed scatters."""
    out = []
    while len(out) < n:
        try: out.append(M.solve(T, np.bincount(rng.integers(0, len(T), len(T)), minlength=len(T)).astype(float))[0])
        except np.linalg.LinAlgError: pass                                                              # a draw without any night of one sample
    return np.array(out)


def load(path: str):
    T = pickle.load(open(path, "rb")); g = lambda k: np.array([t.get(k, np.nan) for t in T]); d = {k: g(k) for k in ("tag", "pid", "night", "A_lo", "A_mid", "A_hi", "e_lo", "e_mid", "e_hi", "bias_lo", "bias_mid", "bias_hi", "cov_midhi", "el", "az", "jd", "rate", "sig_px", "n_up", "n_ri", "nE", "nN", "t_open", "jet", "dt", "W")}
    for k in ("SEEING", "WINDSPD", "WINDDIR", "TEMPTURE", "ELVATION", "HOURANGD", "AZIMUTH", "DOME_AZ"): d[k] = np.array([np.nan if (v := t["hdr"].get(k)) is None else float(v) for t in T])
    for z in (30, 1000, 4000, 10000): d[f"w{z}"] = np.array([np.hypot(*t[f"w{z}"]) if f"w{z}" in t else np.nan for t in T])
    for b in ("lo", "mid", "hi"): d["A_" + b] = d["A_" + b] - d["bias_" + b]                                # mean bias of a logarithm and of the detrending, from the simulated series
    d["lX"] = -np.log10(np.sin(np.radians(d["el"]))); d["lr"] = np.log10(d["rate"]) - 3; d["c"] = d["n_up"] ** 2 - d["n_ri"] ** 2; d["cEN"] = d["nN"] ** 2 - d["nE"] ** 2
    d["SEEING"][~(d["SEEING"] > 0)] = np.nan; d["ls"] = np.log10(d["SEEING"]); d["lsz"] = d["ls"] + .6 * np.log10(np.sin(np.radians(d["ELVATION"]))); d["WINDSPD"][d["WINDSPD"] < 0] = np.nan; return T, d


sub = lambda d, k: {a: v[k] for a, v in d.items()}
fac = lambda s: f"{s:.3f} dex (x{10 ** s:.2f})"


def groups(d):
    yield "all", np.ones(len(d["tag"]), bool)
    for t in LAB: yield t, d["tag"] == t


def strength(T, d, nb, rng, y="A_mid", e2=None, lab="strength, 15-45 Hz"):
    e2 = d["e_mid"] ** 2 if e2 is None else e2; ok = np.isfinite(d[y]) & np.isfinite(e2); print(f"\n== {lab}: scatter in dex (and as a factor), sampling error removed; error = SD of the night bootstrap")
    for g, k in groups(d):
        k = k & ok; s = sub(d, k)
        for nm, X in (("as measured", np.zeros((k.sum(), 0))), ("airmass and rate removed", np.column_stack([s["lX"], s["lr"]]))):
            M = Mixed(s[y], X, s["night"], s["pid"], e2[k]); th, c, ce, _ = M.fit(); B = []
            for _ in range(nb): w = np.bincount(rng.integers(0, len(M.B), len(M.B)), minlength=len(M.B)).astype(float); B.append(np.exp(M.fit(w, th)[0] / 2))
            sd, es = np.exp(th / 2), np.std(B, 0) if B else np.zeros(3); one = len(np.unique(s["pid"])) == k.sum()
            print(f"  {g:5s} {nm:25s} n {k.sum():4d}/{len(np.unique(s['pid'])):3d} passes/{len(M.B):2d} nights: sampling {np.sqrt(np.median(e2[k])):.3f} | " + ("(one quadrant per pass) passes of one night " + f"{np.hypot(sd[1], sd[2]):.3f}" if one else f"quadrants of one pass {fac(sd[2])} +- {es[2]:.3f} | passes of one night {fac(sd[1])} +- {es[1]:.3f}") + f" | nights {fac(sd[0])} +- {es[0]:.3f}" + (f" | airmass^{c[1]:+.2f}+-{ce[1]:.2f} rate^{c[2]:+.2f}+-{ce[2]:.2f}" if len(c) == 3 else ""), flush=True)


def time_(T, d, nb, rng):
    ok = np.isfinite(d["A_mid"]) & np.isfinite(d["e_mid"]); s = sub(d, ok); X = np.column_stack([s["lX"], s["lr"]]); th, c, _, _ = Mixed(s["A_mid"], X, s["night"], s["pid"], s["e_mid"] ** 2, True).fit(); r = s["A_mid"] - X @ c
    print(f"\n== rms difference of log A (15-45 Hz) between two quadrants against the time between them; airmass^{c[0]:+.2f} and rate^{c[1]:+.2f} removed, sampling error subtracted")
    ed = np.array([0, 2, 10, 40, 300, 900, 2700, 7200, 14400, 50000]) / 86400; i, j = np.triu_indices(len(r), 1); same = s["night"][i] == s["night"][j]; D = (r[i] - r[j]) ** 2 - s["e_mid"][i] ** 2 - s["e_mid"][j] ** 2; dt = np.abs(s["jd"][i] - s["jd"][j]); sp = s["pid"][i] == s["pid"][j]
    U, ni = np.unique(s["night"], return_inverse=True)

    def show(nm, m):
        a = np.bincount(ni[i[m]], D[m], len(U)); b = np.bincount(ni[i[m]], minlength=len(U)).astype(float); v = a.sum() / b.sum(); bs = []
        for _ in range(400): w = np.bincount(rng.integers(0, len(U), len(U)), minlength=len(U)); bs.append((w @ a) / max(w @ b, 1))
        q = np.sqrt(np.clip(np.percentile(bs, [16, 84]), 0, None)); print(f"   {nm:38s} {m.sum():7d} pairs, {int((b > 0).sum()):2d} nights: {np.sqrt(max(v, 0)):.3f} dex [{q[0]:.3f}, {q[1]:.3f}]  (x{10 ** np.sqrt(max(v, 0)):.2f})")
    for a, b in zip(ed[:3], ed[1:4]): show(f"same pass, {a * 86400:.0f}-{b * 86400:.0f} s", sp & (dt >= a) & (dt < b))
    for a, b in zip(ed[3:], ed[4:]): show(f"other pass, same night, {a * 1440:.0f}-{b * 1440:.0f} min", same & ~sp & (dt >= a) & (dt < b))
    show("other pass, same night, below 40 s", same & ~sp & (dt < ed[3]))
    for t, nm in ((1.5, "next night"), (1e4, "any two different nights")): m = ~same & (dt < t); a = D[m]; print(f"   {nm:38s} {m.sum():7d} pairs: {np.sqrt(max(a.mean(), 0)):.3f} dex  (x{10 ** np.sqrt(max(a.mean(), 0)):.2f})")


def shape(T, d, nb, rng):
    d["R_hi"] = d["A_hi"] - d["A_mid"]; d["R_lo"] = d["A_lo"] - d["A_mid"]; strength(T, d, nb, rng, "R_hi", d["e_mid"] ** 2 + d["e_hi"] ** 2 - 2 * d["cov_midhi"], "shape, 45-75 Hz over 15-45 Hz"); strength(T, d, nb, rng, "R_lo", d["e_mid"] ** 2 + d["e_lo"] ** 2, "shape, 10-15 Hz over 15-45 Hz (sampling errors taken as independent)")


def waveform(T, d, nb, rng):
    from scipy.signal import butter, sosfiltfilt
    fs = 1000.; sos = butter(3, [5, 45], "bandpass", fs=fs, output="sos"); S = []
    for t in T:
        if len(t["y"]) * t["dt"] < .8 or not np.isfinite(t["A_mid"]): continue
        y = t["y"][::1 if t["sg"] > 0 else -1]; tt = np.arange(len(y)) * t["dt"]; g = np.arange(0, tt[-1], 1 / fs); z = sosfiltfilt(sos, np.interp(g, tt, y))[50:-50]; S.append((t["pid"], t["t_open"] - tt[-1] / 2 + .05, z, np.array([t["nE"], t["nN"]])))
    t0 = np.array([s[1] for s in S]); t1 = t0 + np.array([len(s[2]) for s in S]) / fs; N = np.array([s[3] for s in S]); ex = np.array([s[0][:14] for s in S]); i, j = np.triu_indices(len(S), 1); ov = np.minimum(t1[i], t1[j]) - np.maximum(t0[i], t0[j]); al = (N[i] * N[j]).sum(1); k = np.flatnonzero((ov > .7) & (np.abs(al) > .8) & (ex[i] != ex[j])); print(f"\n== waveform: {len(k)} pairs of different exposures overlap for at least 0.7 s in time since the shutter opened and measure within 37 degrees of the same axis")
    k = rng.choice(k, min(len(k), 6000), replace=False); out = []
    for q in k:
        a, b = S[i[q]], S[j[q]]; lo = max(a[1], b[1]); m = int((min(a[1] + len(a[2]) / fs, b[1] + len(b[2]) / fs) - lo) * fs) - 2; x = a[2][int((lo - a[1]) * fs):][:m]; z = b[2][int((lo - b[1]) * fs):][:m] * np.sign(al[q]); L = min(300, m // 3); f = lambda u, v: np.fft.irfft(np.fft.rfft(u, 2 * m).conj() * np.fft.rfft(v, 2 * m), 2 * m) / np.sqrt((u @ u) * (v @ v))
        r = []
        for v in (z, z[::-1]): c = f(x, v); r += [c[0], max(c[:L].max(), c[-L:].max())]
        out.append(r)
    o = np.array(out); print(f"   correlation at equal time: mean {o[:, 0].mean():+.4f} +- {o[:, 0].std() / len(o) ** .5:.4f} (reversed partner {o[:, 2].mean():+.4f}); highest within +-0.3 s: mean {o[:, 1].mean():.4f} against {o[:, 3].mean():.4f} for the reversed partner, difference {np.mean(o[:, 1] - o[:, 3]):+.4f} +- {np.std(o[:, 1] - o[:, 3]) / len(o) ** .5:.4f}")
    same = [(a, b) for a in range(len(S)) for b in range(a + 1, min(a + 6, len(S))) if S[a][0] == S[b][0]]; print(f"   (errors treat pairs as independent; {len(same)} quadrant pairs of one pass exist, but they follow one another in time)")


def reg(d, k, cols, names, nb, rng, lab, y="A_mid"):
    k = k & np.isfinite(d[y]) & np.isfinite(d["e_mid"]) & np.all([np.isfinite(c) for c in cols], 0); s = sub(d, k); M = Mixed(s[y], np.column_stack([c[k] for c in cols]), s["night"], s["pid"], s["e_mid"] ** 2, True); th, c, ce, Tm = M.fit(); B = boot_coef(M, Tm, 1000, rng).std(0); print(f"   {lab:32s} n {k.sum():4d}, {len(M.B):2d} nights: " + ", ".join(f"{n} {a:+.2f}+-{b:.2f}" for n, a, b in zip(names, c, B)) + f" | scatter left: passes {np.exp(th[1] / 2):.3f}, quadrants {np.exp(th[2] / 2):.3f}"); return c, B, M, Tm


def night_values(d, coef, y="A_mid"):
    """Night means of log A with airmass and rate removed (within-night coefficients), and night medians of the covariates."""
    r = d[y] - np.column_stack([d["lX"] - .15, d["lr"]]) @ coef; out = []
    for n in np.unique(d["night"]):
        k = np.flatnonzero((d["night"] == n) & np.isfinite(r)); P = np.unique(d["pid"][k])
        if len(P) < 5: continue
        v = np.array([np.mean(r[k][d["pid"][k] == p]) for p in P]); out.append(dict(night=n, tag=d["tag"][k[0]], n=len(P), A=v.mean(), e=v.std(ddof=1) / len(v) ** .5) | {q: np.nanmedian(d[q][k]) if np.isfinite(d[q][k]).any() else np.nan for q in ("lsz", "WINDSPD", "w30", "w4000", "w10000", "jet", "TEMPTURE", "lX")})
    return out


def drivers(T, d, nb, rng):
    print("\n== what goes with the strength, within nights (night means removed; slopes of log10 A; night bootstrap)"); g0 = [d["lX"], d["lr"]]; n0 = ["airmass", "rate"]; lw = lambda q: np.log10(np.maximum(d[q], .5))
    for g, k in groups(d): c, *_ = reg(d, k, g0, n0, nb, rng, g); coef = c if g == "all" else coef
    for g, k in groups(d): reg(d, k, g0 + [d["ls"]], n0 + ["SEEING"], nb, rng, g + " + SEEING")
    for nm, x in (("log header wind", lw("WINDSPD")), ("log ERA5 30 m", lw("w30")), ("log ERA5 4 km", lw("w4000")), ("log ERA5 10 km", lw("w10000")), ("time since opening /10 s", d["t_open"] / 10), ("first 2 s after opening", (d["t_open"] < 2).astype(float)), ("hour angle /1 h", d["HOURANGD"])): reg(d, np.ones(len(d["tag"]), bool), g0 + [x], n0 + [nm], nb, rng, "all + " + nm)
    N = night_values(d, coef); a = lambda q, L=N: np.array([x[q] for x in L]); print(f"\n== nights with at least 5 passes: {len(N)}; log A at 25 Hz with airmass^{coef[0]:.2f} and rate^{coef[1]:.2f} removed")
    for x in sorted(N, key=lambda x: x["A"]): print(f"   {x['night']} {x['tag']:5s} {x['n']:3d} passes: {x['A']:+.3f}+-{x['e']:.3f} | SEEING at zenith {10 ** x['lsz']:.2f} px | header wind {x['WINDSPD']:4.1f} | ERA5 30 m {x['w30']:4.1f}, 4 km {x['w4000']:4.1f}, 10 km {x['w10000']:4.1f}, jet {x['jet']:4.1f} m/s | T {x['TEMPTURE']:+5.1f}")
    print("   night means against night medians: slope (with its regression error), rank correlation")
    for nm, f in (("log SEEING", lambda L: a("lsz", L)), ("log header wind", lambda L: np.log10(np.maximum(a("WINDSPD", L), .5))), ("log ERA5 30 m", lambda L: np.log10(a("w30", L))), ("log ERA5 4 km", lambda L: np.log10(a("w4000", L))), ("log ERA5 10 km", lambda L: np.log10(a("w10000", L))), ("temperature /10 C", lambda L: a("TEMPTURE", L) / 10)):
        for g in ("all", *LAB):
            L = [x for x in N if g in ("all", x["tag"])]; xx = f(L); m = np.isfinite(xx); r = stats.linregress(xx[m], a("A", L)[m]); rho = stats.spearmanr(xx[m], a("A", L)[m]); print(f"      {nm:18s} {g:5s} {m.sum():2d} nights: slope {r.slope:+.2f}+-{r.stderr:.2f}, rank corr {rho[0]:+.2f} (p {rho[1]:.4f}), scatter {np.std(a('A', L)[m], ddof=1):.3f} -> {np.std(a('A', L)[m] - r.intercept - r.slope * xx[m], ddof=2):.3f}")


def axis(T, d, nb, rng):
    print(f"\n== horizontal against vertical from the strength alone: c = n_up^2 - n_right^2, +1 for a wobble along the vertical; more motion along the horizontal gives a negative coefficient"); g0 = [d["lX"], d["lr"]]; n0 = ["airmass", "rate"]; al = np.ones(len(d["tag"]), bool)
    print("   spread of c: " + "; ".join(f"{g} 10/50/90% " + "/".join(f"{v:+.2f}" for v in np.percentile(d["c"][k], [10, 50, 90])) for g, k in groups(d)))
    k = np.isfinite(d["A_mid"]); print(f"   correlation of c within nights with: " + ", ".join(f"{nm} {np.corrcoef(*[np.array(v)[k] - np.array([np.mean(v[k & (d['night'] == n)]) for n in d['night'][k]]) for v in (d['c'], x)])[0, 1]:+.2f}" for nm, x in (("airmass", d["lX"]), ("rate", d["lr"]), ("c east-west", d["cEN"]))))
    for g, k in groups(d): reg(d, k, g0 + [d["c"]], n0 + ["c"], nb, rng, g)
    for g, k in groups(d): reg(d, k, g0 + [d["cEN"]], n0 + ["c north-south"], nb, rng, g + " (control axes)")
    reg(d, al, g0 + [d["c"], d["cEN"]], n0 + ["c", "c north-south"], nb, rng, "all, both"); lw = d["lX"] > np.log10(1.6); reg(d, lw, g0 + [d["c"]], n0 + ["c"], nb, rng, "all, below 39 deg elevation"); reg(d, ~lw, g0 + [d["c"]], n0 + ["c"], nb, rng, "all, above 39 deg elevation")
    Z = np.zeros(len(al)); ok = np.isfinite(d["A_mid"]); X = np.column_stack(g0); th, c, _, _ = Mixed(d["A_mid"][ok], X[ok], d["night"][ok], d["pid"][ok], d["e_mid"][ok] ** 2, True).fit(); fitv = X @ c
    for n in np.unique(d["night"]): k = d["night"] == n; m = np.nanmean((d["A_mid"] - fitv)[k]); A = 10 ** (fitv[k] + m); D = AXIS[d["tag"][k][0]] * 1e-5 * (10 ** d["lX"][k] - 1) * FAX; Z[k] = np.log10(np.clip(1 + d["c"][k] / 2 * D / A, .2, 5))
    print("   expected change of log A from the brightness link, 5/95%: " + "; ".join(f"{g} {np.percentile(Z[k], 5):+.3f}/{np.percentile(Z[k], 95):+.3f}" for g, k in groups(d)) + ". Coefficient 1 = the expected size, 0 = no difference")
    for g, k in groups(d): reg(d, k, g0 + [Z], n0 + ["expected"], nb, rng, g)
    reg(d, al, g0 + [Z, d["ls"]], n0 + ["expected", "SEEING"], nb, rng, "all, with SEEING")


def axis_more(T, d, nb, rng):
    """Added after the first run (not in the plan): does the outcome of the direct test hang on how airmass and rate enter?"""
    print("\n== direct test, other descriptions (added after the plan): coefficient of the expected change, 1 = the size from the brightness link, 0 = no difference"); al = np.ones(len(d["tag"]), bool); x, r = d["lX"], d["lr"]; low = x > np.log10(1.6)
    for b, lo, hi in (("mid", 15, 45), ("lo", 10, 15), ("hi", 45, 75)):
        y = "A_" + b; d0 = dict(d); d0["e_mid"] = d["e_" + b]; ok = np.isfinite(d[y]) & np.isfinite(d0["e_mid"]); X = np.column_stack([x, r]); _, c, _, _ = Mixed(d[y][ok], X[ok], d["night"][ok], d["pid"][ok], d0["e_mid"][ok] ** 2, True).fit(); fv = X @ c; F = np.arange(lo, hi + 1, 5.); fa = np.mean((F / 20) ** -2.8 * (F / 25) ** 2); Z, S = np.zeros(len(al)), np.zeros(len(al))
        for n in np.unique(d["night"]):
            k = d["night"] == n; A = 10 ** (fv[k] + np.nanmean((d[y] - fv)[k])); Z[k] = np.log10(np.clip(1 + d["c"][k] / 2 * AXIS[d["tag"][k][0]] * 1e-5 * (10 ** x[k] - 1) * fa / A, .2, 5)); S[k] = np.log10(1 - d["c"][k] / 2 * (.36 if d["tag"][k][0] == "new" else .27) * np.cos(np.radians(d["el"][k])) ** 2 * fa / np.mean(F ** 0 * (20 / 25) ** 2))
        lab = f"{lo}-{hi} Hz"; reg(d0, al, [x, r, Z], ["airmass", "rate", "expected"], nb, rng, lab, y)
        reg(d0, al, [x, r, S], ["airmass", "rate", "expected (share)"], nb, rng, lab + ", share of the power", y)
        reg(d0, al, [x, r, x ** 2, Z], ["airmass", "rate", "airmass^2", "expected"], nb, rng, lab + ", curved airmass", y)
        reg(d0, al, [x, r, x ** 2, r ** 2, x * r, Z], ["airmass", "rate", "a^2", "r^2", "a*r", "expected"], nb, rng, lab + ", all curved", y)
        reg(d0, al, [x, r, d["cEN"], Z], ["airmass", "rate", "c north-south", "expected"], nb, rng, lab + ", north-south too", y)
        reg(d0, low, [x, r, Z], ["airmass", "rate", "expected"], nb, rng, lab + ", below 39 deg", y); reg(d0, ~low, [x, r, Z], ["airmass", "rate", "expected"], nb, rng, lab + ", above 39 deg", y)
    print("   rate exponent held fixed (15-45 Hz):")
    e = Z * 0
    ok = np.isfinite(d["A_mid"])
    X = np.column_stack([x, r]); _, c, _, _ = Mixed(d["A_mid"][ok], X[ok], d["night"][ok], d["pid"][ok], d["e_mid"][ok] ** 2, True).fit(); fv = X @ c
    for n in np.unique(d["night"]): k = d["night"] == n; A = 10 ** (fv[k] + np.nanmean((d["A_mid"] - fv)[k])); e[k] = np.log10(np.clip(1 + d["c"][k] / 2 * AXIS[d["tag"][k][0]] * 1e-5 * (10 ** x[k] - 1) * FAX / A, .2, 5))
    for v in (0., .3, .6, 1., 1.4): d1 = dict(d); d1["A_mid"] = d["A_mid"] - v * r; reg(d1, al, [x, e], ["airmass", "expected"], nb, rng, f"rate^{v:.1f}")


def nightaxis(T, d, nb, rng):
    """5(b): size of the axis term night by night (from the brightness link) against six night quantities."""
    import ztf_image_motion_axis as IA
    from pathlib import Path
    R = Path("/export/data/bschuber"); FILES = dict(new=R / "trailseer/data/ztf/wind_sign_new.pkl", first=R / "trailseer/data/work/laptop_windsign/wind_sign_expl.pkl", conf=R / "trailseer_check/data/ztf/wind_sign_conf.pkl"); ok = np.isfinite(d["A_mid"]); X = np.column_stack([d["lX"], d["lr"]])
    _, coef, _, _ = Mixed(d["A_mid"][ok], X[ok], d["night"][ok], d["pid"][ok], d["e_mid"][ok] ** 2, True).fit(); NV = {x["night"]: x for x in night_values(d, coef)}; rows = []; f = IA.F
    for tag, p in FILES.items():
        r = pickle.load(open(p, "rb")); g = r["g"]; arr = lambda n: np.array([v[n] for v in g], float); q, w, qp = (np.asarray(r[n], float) for n in ("q", "w", "qp")); fin = np.isfinite(q * w * qp); q, w, qp = (np.where(fin, v, 0) for v in (q, w, qp))
        a, b, up, ri, se = arr("xhat"), arr("yhat"), arr("up"), arr("right"), arr("se"); dot = lambda u, v: (u * v).sum(1); om = arr("beam10") / (1e4 * arr("X")) * IA.AS; col = (-(dot(a, up) * dot(b, up) - dot(a, ri) * dot(b, ri)) / 2 * (1 / se - 1) / om)[:, None] * 2 * np.pi * f * (f / 20) ** -2.8 * 1e-5
        (m, _), _ = IA.fit(q, w, [qp, col], np.arange(len(q))); ni = np.asarray(r["nights"]); pid = np.array([k[0] for k in r["keys"]])
        for n in np.unique(ni):
            k = np.flatnonzero(ni == n)
            if len(k) < 8: continue
            P = np.unique(pid[k]); gr = [k[pid[k] == u] for u in P]; h = lambda kk: IA.fit(q - m * qp, w, [col], kk)[0][0]; e = np.std([h(np.concatenate([gr[i] for i in rng.integers(0, len(gr), len(gr))])) for _ in range(300)]) if len(P) > 3 else np.nan; rows.append((n, tag, len(k), len(P), h(k), e))
    print(f"\n== size of the axis term night by night, V_up - V_right [1e-5 arcsec^2/Hz, 20 Hz, airmass 2] (own wind subtracted with the sample's m)"); L = []
    for n, tag, ns, npp, v, e in sorted(rows, key=lambda t: t[4]):
        x = NV.get(n); print(f"   {n} {tag:5s} {ns:3d} sections {npp:2d} passes: {v:+6.2f} +- {e:4.2f}" + (f" | log A {x['A']:+.3f}, share of the wobble at 20 Hz, airmass 2: {-v * 1e-5 * (1.25 ** -2) / 10 ** (x['A'] + coef[0] * (.301 - .15)):+.2f} | SEEING {10 ** x['lsz']:.2f} | header wind {x['WINDSPD']:.1f}, ERA5 30 m {x['w30']:.1f}, 10 km {x['w10000']:.1f} m/s, T {x['TEMPTURE']:+.1f}" if x else " | fewer than 5 passes in the table"))
        if x and np.isfinite(e): L.append((v, e, x, tag))
    v, e = np.array([t[0] for t in L]), np.array([t[1] for t in L]); tg = np.array([t[3] for t in L]); print(f"   {len(L)} nights with all values; rank correlation of the size (-(V_up - V_right)) with, and weighted fit against, each quantity; permutation p; 'within samples' = sample means removed")
    def wfit(x, y, s2):
        W = 1 / s2; X = np.column_stack([np.ones(len(x)), x]); A = X.T @ (W[:, None] * X); c = np.linalg.solve(A, X.T @ (W * y)); return c, np.sqrt(np.linalg.inv(A)[1, 1]), (W * (y - X @ c) ** 2).sum()
    for nm, h in (("wobble power (log A)", lambda x: x["A"]), ("SEEING at zenith (log)", lambda x: x["lsz"]), ("header wind", lambda x: x["WINDSPD"]), ("ERA5 wind 30 m", lambda x: x["w30"]), ("ERA5 wind 10 km", lambda x: x["w10000"]), ("temperature", lambda x: x["TEMPTURE"])):
        z = np.array([h(t[2]) for t in L]); y = -v; rho = stats.spearmanr(z, y)[0]; pm = np.mean([abs(stats.spearmanr(rng.permutation(z), y)[0]) >= abs(rho) - 1e-9 for _ in range(4000)]); dm = lambda a: a - np.array([a[tg == t].mean() for t in tg]); s2 = e ** 2 + 2.5 ** 2; zz = (z - z.mean()) / z.std(); c, ce, _ = wfit(zz, y, s2); r2 = stats.spearmanr(dm(z), dm(y))
        print(f"      {nm:24s} rank corr {rho:+.2f} (p {pm:.3f}); within samples {r2[0]:+.2f} (p {r2[1]:.3f}); slope per SD of the quantity {c[1]:+.2f} +- {ce:.2f}")


def link_data():
    """Sections of the wind-sign result files: residual cross-spectrum (own wind subtracted with the sample's m), weights, column of the axis term, night, pass, key."""
    import ztf_image_motion_axis as IA
    from pathlib import Path
    R = Path("/export/data/bschuber"); FILES = dict(new=R / "trailseer/data/ztf/wind_sign_new.pkl", first=R / "trailseer/data/work/laptop_windsign/wind_sign_expl.pkl", conf=R / "trailseer_check/data/ztf/wind_sign_conf.pkl"); f = IA.F; out = {}
    for tag, p in FILES.items():
        r = pickle.load(open(p, "rb")); g = r["g"]; arr = lambda n: np.array([v[n] for v in g], float); q, w, qp = (np.asarray(r[n], float) for n in ("q", "w", "qp")); fin = np.isfinite(q * w * qp); q, w, qp = (np.where(fin, v, 0) for v in (q, w, qp))
        a, b, up, ri, se = arr("xhat"), arr("yhat"), arr("up"), arr("right"), arr("se"); dot = lambda u, v: (u * v).sum(1); om = arr("beam10") / (1e4 * arr("X")) * IA.AS; geo = -(dot(a, up) * dot(b, up) - dot(a, ri) * dot(b, ri)) / 2 / om
        col = (geo * (1 / se - 1))[:, None] * 2 * np.pi * f * (f / 20) ** -2.8 * 1e-5; (m, _), _ = IA.fit(q, w, [qp, col], np.arange(len(q)))
        out[tag] = dict(q=q - m * qp, w=w, col=col, geo=geo, se=se, f=f, night=np.asarray(r["nights"]), pid=np.array([k[0] for k in r["keys"]]), key=[tuple(map(str, k)) for k in r["keys"]])
    return out


def shutter(T, d, nb, rng):
    """Added after the plan: does the strength, or the axis term, depend on the time since the shutter opened? True opening = header time - 0.29 s (docs/prereg_gnss_clock.md)."""
    import ztf_image_motion_axis as IA
    t = d["t_open"] + .29; ed = [0, 2, 4, 8, 15, 22, 40]; al = np.ones(len(t), bool); print("\n== time since the true opening of the shutter (middle of the section): strength relative to 8-15 s, within nights, airmass and rate fitted")
    for b in ("lo", "mid", "hi"): d0 = dict(d); d0["e_mid"] = d["e_" + b]; use = [i for i in range(6) if i != 3]; reg(d0, al, [d["lX"], d["lr"]] + [((t >= ed[i]) & (t < ed[i + 1])).astype(float) for i in use], ["airmass", "rate"] + [f"{ed[i]}-{ed[i + 1]} s" for i in use], nb, rng, dict(lo="10-15 Hz", mid="15-45 Hz", hi="45-75 Hz")[b], "A_" + b)
    print("   axis term V_up - V_right [1e-5 arcsec^2/Hz, 20 Hz, airmass 2] by time since opening (bootstrap of passes)"); tm = {tuple(map(str, x["key"])): v for x, v in zip(T, t)}; L = link_data(); ed = [0, 3, 8, 15, 22, 40]
    for g in ("first", "conf", "new"):
        l = L[g]; tt = np.array([tm.get(k, np.nan) for k in l["key"]]); o = []
        for a, b in list(zip(ed, ed[1:])) + [(0, 8), (8, 40)]:
            k = np.flatnonzero((tt >= a) & (tt < b)); P = np.unique(l["pid"][k]); G = [k[l["pid"][k] == u] for u in P]; h = lambda kk: IA.fit(l["q"], l["w"], [l["col"]], kk)[0][0]; o.append(f"{a}-{b} s: {h(k):+.1f}+-{np.std([h(np.concatenate([G[i] for i in rng.integers(0, len(G), len(G))])) for _ in range(300)]):.1f} ({len(k)})")
        print(f"      {g:5s} without a time {int(np.isnan(tt).sum())}; " + ", ".join(o))


def follows(T, d, nb, rng):
    """Added after the plan: is the axis term a constant size or a constant share of the wobble power? Night by night and for all sections; and what the direct test says about the rate exponent."""
    import ztf_image_motion_axis as IA
    ok = np.isfinite(d["A_mid"]); X = np.column_stack([d["lX"], d["lr"]]); _, c, _, _ = Mixed(d["A_mid"][ok], X[ok], d["night"][ok], d["pid"][ok], d["e_mid"][ok] ** 2, True).fit(); fv = X @ c; mean = {n: np.nanmean((d["A_mid"] - fv)[d["night"] == n]) for n in np.unique(d["night"])}; F = {tuple(map(str, x["key"])): i for i, x in enumerate(T)}; L = link_data()
    print("\n== axis term with other scalings: gain in chi^2 of one number per sample (own wind subtracted)")
    for g, l in L.items():
        k = np.array([i for i, y in enumerate(l["key"]) if y in F]); i = np.array([F[l["key"][j]] for j in k]); f = l["f"]; base = (l["geo"][k][:, None]) * 2 * np.pi * f * 1e-5; n = d["night"][i]; Pn = np.array([10 ** (mean[u] + 4.25) for u in n]); Pg = 10 ** (fv[i] + np.array([mean[u] for u in n]) + 4.25); Ps = np.where(np.isfinite(d["A_mid"][i]), 10 ** (d["A_mid"][i] + 4.25), Pg); X1 = 1 / l["se"][k] - 1; cs = 1 - l["se"][k] ** 2; o = []
        for nm, v, a in (("(airmass-1), same size on all nights", X1, -2.8), ("(airmass-1) x night's wobble power", X1 * Pn, -2.8), ("cos^2 el x predicted wobble power (night, airmass, rate)", cs * Pg, -2.), ("cos^2 el x own wobble power", cs * Ps, -2.), ("no elevation dependence, same size", np.ones(len(k)), -2.8), ("predicted wobble power, no elevation dependence", Pg, -2.)): o.append(f"{nm}: {IA.fit(l['q'][k], l['w'][k], [base * v[:, None] * (f / 20) ** a], np.arange(len(k)))[1]:.0f}")
        print(f"   {g:5s} {len(k)} sections; " + "; ".join(o))
    print("== direct test and the rate exponent (15-45 Hz): the expected change put in with size 1 or 0"); Z = np.zeros(len(ok))
    for n in np.unique(d["night"]): k = d["night"] == n; A = 10 ** (fv[k] + mean[n]); Z[k] = np.log10(np.clip(1 + d["c"][k] / 2 * AXIS[d["tag"][k][0]] * 1e-5 * (10 ** d["lX"][k] - 1) * FAX / A, .2, 5))
    for g, k in groups(d):
        o = []
        for v in (0, 1): d1 = dict(d); d1["A_mid"] = d["A_mid"] - v * Z; kk = k & ok; s = sub(d1, kk); M = Mixed(s["A_mid"], X[kk], s["night"], s["pid"], s["e_mid"] ** 2, True); th, cc, _, Tm = M.fit(); B = boot_coef(M, Tm, 1000, rng).std(0); o.append((f"size {v}: airmass {cc[0]:+.2f}+-{B[0]:.2f}, rate {cc[1]:+.2f}+-{B[1]:.2f}", M.solve(Tm)[2]))
        print(f"   {g:5s} {o[0][0]} | {o[1][0]} | -2 ln L, size 1 minus size 0: {o[1][1] - o[0][1]:+.1f}")
    print("== the same with a size that follows the night's wobble power (the better description above): D = a (airmass - 1) x power of the night, a from the brightness link"); Zp = np.zeros(len(ok))
    for g, l in L.items():
        Pn = np.array([10 ** (mean[u] + 4.25) if u in mean else np.nan for u in l["night"]]); k = np.flatnonzero(np.isfinite(Pn)); av, G1 = IA.fit(l["q"][k], l["w"][k], [l["col"][k] * Pn[k][:, None]], np.arange(len(k))); print(f"   {g}: a = {av[0]:+.1f} (1e-5 arcsec^2/Hz at 20 Hz, airmass 2, for a night with 10^-4.25 at 25 Hz); that is {-av[0] * 1e-5 / (10 ** (-4.25 + c[0] * .301 + c[1] * .2) * 1.5625):.2f} of the wobble power at 20 Hz, airmass 2, 1585 arcsec/s")
        for n in np.unique(d["night"][d["tag"] == g]): k = d["night"] == n; Zp[k] = np.log10(np.clip(1 + d["c"][k] / 2 * av[0] * 1e-5 * (10 ** d["lX"][k] - 1) * FAX * 10 ** (mean[n] + 4.25) / 10 ** (fv[k] + mean[n]), .2, 5))
    for g, k in groups(d): reg(d, k, [d["lX"], d["lr"], Zp], ["airmass", "rate", "expected"], nb, rng, g)
    for g, k in groups(d):
        o = []
        for v in (0, 1): d1 = dict(d); d1["A_mid"] = d["A_mid"] - v * Zp; kk = k & ok; s = sub(d1, kk); M = Mixed(s["A_mid"], X[kk], s["night"], s["pid"], s["e_mid"] ** 2, True); th, cc, _, Tm = M.fit(); B = boot_coef(M, Tm, 1000, rng).std(0); o.append((f"size {v}: airmass {cc[0]:+.2f}+-{B[0]:.2f}, rate {cc[1]:+.2f}+-{B[1]:.2f}", M.solve(Tm)[2]))
        print(f"   {g:5s} {o[0][0]} | {o[1][0]} | -2 ln L, size 1 minus size 0: {o[1][1] - o[0][1]:+.1f}")
    print("== one coefficient for all samples, airmass and rate exponents free in each sample (asked for by the reviewer)"); G3 = [np.where(d["tag"] == t, v, 0.) for t in LAB for v in (d["lX"], d["lr"])]; n3 = [f"{v} {t}" for t in LAB for v in ("airmass", "rate")]
    for nm, z in (("one size per sample", Z), ("size follows the night's power", Zp)):
        cc, _, M, Tm = reg(d, np.ones(len(ok), bool), G3 + [z], n3 + ["expected"], nb, rng, nm); print(f"      model error of the last coefficient {np.sqrt(np.linalg.inv(M.solve(Tm)[1])[-1, -1]):.2f}")
    print("== control axes north-south/east-west: is it the pixel grid? Streaks within 15 degrees of a pixel axis left out"); a = np.array([abs(((x["angle"] + 45) % 90) - 45) for x in T]); ang = np.array([x["angle"] for x in T]); al = np.ones(len(ok), bool)
    for b in ("lo", "mid", "hi"):
        d0 = dict(d); d0["e_mid"] = d["e_" + b]; g0 = [d["lX"], d["lr"]]; x, r = g0
        for lab, k in (("all", al), ("off the pixel axes", a > 15), ("all, curved", al)): reg(d0, k, g0 + ([x ** 2, r ** 2, x * r] if "curved" in lab else []) + [d["cEN"]], ["airmass", "rate"] + (["a^2", "r^2", "a*r"] if "curved" in lab else []) + ["c north-south"], nb, rng, f"{b}, {lab}", "A_" + b)
    print("== night 20221124 left out"); d2 = sub(d, d["night"] != "20221124"); N = night_values(d2, c); x, y = np.array([v["lsz"] for v in N]), np.array([v["A"] for v in N]); r = stats.linregress(x, y); print(f"   {len(N)} nights: slope on log SEEING {r.slope:+.2f}+-{r.stderr:.2f}, rank corr {stats.spearmanr(x, y)[0]:+.2f} (p {stats.spearmanr(x, y)[1]:.4f}), scatter {np.std(y, ddof=1):.3f} -> {np.std(y - r.intercept - r.slope * x, ddof=2):.3f}")
    kk = np.isfinite(d2["A_mid"]); s = sub(d2, kk); th = Mixed(s["A_mid"], np.column_stack([s["lX"], s["lr"]]), s["night"], s["pid"], s["e_mid"] ** 2).fit()[0]; print(f"   scatter of nights {np.exp(th[0] / 2):.3f}, passes {np.exp(th[1] / 2):.3f}, quadrants {np.exp(th[2] / 2):.3f}")


def scaling(T, d, nb, rng):
    """Added after the plan: which night quantity does the axis term follow? The column is multiplied by one factor per night; null: the same factors dealt to the nights of a sample at random."""
    import ztf_image_motion_axis as IA
    from scipy.signal import welch
    ok = np.isfinite(d["A_mid"]); X = np.column_stack([d["lX"], d["lr"]]); _, c, _, _ = Mixed(d["A_mid"][ok], X[ok], d["night"][ok], d["pid"][ok], d["e_mid"][ok] ** 2, True).fit(); fv = X @ c; L = link_data(); med = lambda q, n: np.nanmedian(d[q][d["night"] == n])
    Q = {"wobble power": lambda n: 10 ** (np.nanmean((d["A_mid"] - fv)[d["night"] == n]) + 4.25), "SEEING^(5/3)": lambda n: 10 ** (5 / 3 * (med("lsz", n) - .17)), "header wind": lambda n: med("WINDSPD", n) / 2.5, "header wind squared": lambda n: (med("WINDSPD", n) / 2.5) ** 2, "ERA5 wind 30 m": lambda n: med("w30", n) / 4, "ERA5 wind 10 km": lambda n: med("w10000", n) / 25}
    print("\n== axis term (airmass - 1, f^-2.8) times one factor per night: gain in chi^2 minus that of the same size on every night; share of random deals of the factors that do as well")
    # per night sums: the gain needs only x.w.q and x.w.x of each night
    S = {g: [(n, *(lambda k: ((l["w"][k] * l["q"][k] * l["col"][k]).sum(), (l["w"][k] * l["col"][k] ** 2).sum()))(l["night"] == n)) for n in np.unique(l["night"])] for g, l in L.items()}; gain = lambda b, a, f: (f @ b) ** 2 / (f ** 2 @ a)
    for nm, h in Q.items():
        tot, null, o = 0, np.zeros(5000), []
        for g, l in S.items():
            f = np.array([h(n) for n, _, _ in l]); b, a = np.array([x[1] for x in l]), np.array([x[2] for x in l]); m = np.isfinite(f); f, b, a = f[m], b[m], a[m]; g0 = gain(b, a, np.ones(len(f))); v = gain(b, a, f) - g0; z = np.array([gain(b, a, rng.permutation(f)) - g0 for _ in range(5000)]); tot += v; null += z; o.append(f"{g} {v:+.0f} (p {np.mean(z >= v):.3f})")
        print(f"   {nm:22s} all {tot:+.0f} (p {np.mean(null >= tot):.4f}); " + ", ".join(o) + f" | random deals: mean {null.mean():+.0f}, 95% {np.percentile(null, 95):+.0f}")
    best = sum(sum(b ** 2 / a for _, b, a in l) - gain(np.array([x[1] for x in l]), np.array([x[2] for x in l]), np.ones(len(l))) for l in S.values()); print(f"   for comparison, a free size on every night: {best:+.0f} for {sum(len(l) for l in S.values()) - 3} more numbers; night 20221124 has {sum((l['night'] == '20221124').sum() for l in L.values())} sections")
    h = Q["wobble power"]

    def total(skip=(), perm=False):
        o = 0
        for l in S.values(): r = [v for v in l if v[0] not in skip]; f = np.array([h(v[0]) for v in r]); f = rng.permutation(f) if perm else f; b, a = np.array([v[1] for v in r]), np.array([v[2] for v in r]); o += gain(b, a, f) - gain(b, a, np.ones(len(f)))
        return o
    lo = {n: total((n,)) for l in S.values() for n, _, _ in l}; u, v = min(lo, key=lo.get), max(lo, key=lo.get); two = ("20221219", "20221124"); g2 = total(two); print(f"   wobble power, one night left out: lowest {lo[u]:+.0f} (without {u}), highest {lo[v]:+.0f} (without {v}); without {' and '.join(two)} {g2:+.0f} (p {np.mean([total(two, True) >= g2 for _ in range(300)]):.3f})")
    print("== just after the shutter opened: spectra with 0.8 s segments, median over sections of the power relative to sections 8-28 s after opening (night means of the 15-45 Hz strength, airmass and rate divided out)")
    t = d["t_open"] + .29; e = np.array([2.5, 5, 7.5, 10, 12.5, 15, 25, 45, 75]); mean = {n: np.nanmean((d["A_mid"] - fv)[d["night"] == n]) for n in np.unique(d["night"])}; R = np.full((len(T), len(e) - 1), np.nan)
    for i, x in enumerate(T):
        if len(x["y"]) * x["dt"] < 1.0: continue
        m = int(.8 / x["dt"]); f, P = welch(x["y"], fs=1 / x["dt"], nperseg=m, detrend="linear", window="hann"); P = (P - d["W"][i]) * (f / 25) ** 2 / 10 ** (fv[i] + mean[x["night"]]); R[i] = [P[(f >= a) & (f < b)].mean() for a, b in zip(e, e[1:])]
    ref = np.nanmedian(R[(t > 8) & (t < 28)], 0)
    for a, b in ((0, 1.5), (1.5, 3), (3, 5), (5, 8)): k = np.flatnonzero((t >= a) & (t < b) & np.isfinite(R[:, 0])); bs = np.std([np.nanmedian(R[rng.choice(k, len(k))], 0) for _ in range(300)], 0) / ref; print(f"   {a}-{b} s ({len(k)} sections): " + ", ".join(f"{u:g}-{v:g} Hz {q:.2f}+-{w:.2f}" for u, v, q, w in zip(e, e[1:], np.nanmedian(R[k], 0) / ref, bs)))


PARTS = dict(strength=strength, time=time_, shape=shape, waveform=waveform, drivers=drivers, axis=axis, axis_more=axis_more, nightaxis=nightaxis, shutter=shutter, follows=follows, scaling=scaling)
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("table"); ap.add_argument("part", choices=[*PARTS, "all"]); ap.add_argument("--boot", type=int, default=40); a = ap.parse_args()
    if a.part == "all":
        P = [subprocess.Popen([sys.executable, __file__, a.table, p, "--boot", str(a.boot)], stdout=subprocess.PIPE, text=True) for p in PARTS]
        for p in P: print(p.communicate()[0], end="")
        sys.exit(max(p.returncode for p in P))
    T, d = load(a.table); PARTS[a.part](T, d, a.boot, np.random.default_rng(20261229))
