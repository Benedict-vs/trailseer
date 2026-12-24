"""Post hoc attempts to break the OneWeb flicker result (docs/prereg_oneweb_flicker.md, RESULT). Exploratory.
1. Swap test: real Starlink flicker of the same night, blurred and scaled to OneWeb, on the real OneWeb star strips and noise.
2. Errors in the white floor, the star level and the blur. 3. Airmass-matched Starlink reference. 4. The OneWeb passes on nights left
out of the primary test, against the Starlink shape of all nights."""
import pickle, sys, warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_flicker_check as FC, ztf_oneweb_flicker as Z, ztf_oneweb_flicker_result as RS  # noqa: E402
from trailseer import spectra  # noqa: E402

warnings.simplefilter("ignore")


def swap(a: tuple) -> np.ndarray:
    r, s, t, tmpl, seed = a; rng = np.random.default_rng(seed); ts = np.arange(s["n"]) * s["dt"]; n = min(r["n"], int(ts[-1] / r["dt"]))
    x = s["flux"].astype(float); fk = np.fft.rfftfreq(len(x), s["dt"]); g = np.sqrt(spectra.transfer_along_track(np.maximum(fk, 1e-3), r["dt"], r["sigma_px"]) / np.maximum(spectra.transfer_along_track(np.maximum(fk, 1e-3), s["dt"], s["sigma_px"]), 1e-3))
    x = np.fft.irfft(np.fft.rfft(x) * np.minimum(g, 1), len(x)); x = np.interp(np.arange(n) * r["dt"], ts, x) * 10 ** (0.5 * (t["lev"] - s["lev"]))
    i = rng.integers(r["n"] - n + 1); c = slice(i, i + n); j = rng.integers(len(r["strips"]))
    q = dict(r, n=n, trend=r["trend"][c], noise_on=r["noise_on"][c]); F = q["trend"] * (1 + x) + r["strips"][j][c] + r["noise"][rng.integers(len(r["noise"]))][c] * np.sqrt(r["var_streak"][c] / 13)
    m = Z.measure(F, q, np.delete(r["strips"], j, 0)[:, c], tmpl); return (np.nan if m["star"] > Z.STAR_MAX else 1.) * Z.profile(m, t["E"], t["Rm"])


if __name__ == "__main__":
    rng = np.random.default_rng(7); T, S = Z.setup(); R = [r for r in pickle.load(open(D / "oneweb_flicker.pkl", "rb"))]; R1 = [r for r in R if r["pass_id"] in T]; tmpl = Z.star_template(R1)
    pid = np.array([r["pass_id"] for r in R1]); q = [Z.measure(r["flux"], r, r["strips"], tmpl) for r in R1]; keep = np.array([x["star"] <= Z.STAR_MAX for x in q]); sp = {p["pass_id"]: p for p in S}
    by = defaultdict(list)
    for s in pickle.load(open(D / "flicker_spectra.pkl", "rb")):
        b = FC.bands(s)
        if s["pass_id"] in sp and b["ctrl_abs"] <= FC.CTRL_MAX: by[sp[s["pass_id"]]["night"]].append(dict(n=s["n"], dt=s["dt"], sigma_px=s["sigma_px"], flux=s["flux"], pass_id=s["pass_id"], lev=float(np.log10(np.nanmean(sp[s["pass_id"]]["net"][RS.B])))))
    with ProcessPoolExecutor(8) as ex:
        fit = lambda qq, sel, t: Z.estimate(Z.by_pass(np.array(list(ex.map(RS.prof_job, [(qq[i], t[pid[i]]["E"], t[pid[i]]["Rm"]) for i in np.flatnonzero(sel)], chunksize=2))), pid[sel])[1])
        print(f"primary again: m = {fit(q, keep, T):+.2f}")
        est = []
        for k in range(60):
            J = []; ch = {}
            for i, r in enumerate(R1):                                      # one Starlink pass stands in for each OneWeb pass
                L = by[r["pass_id"][:8]]; ch.setdefault(r["pass_id"], rng.choice([s["pass_id"] for s in L])); c = [s for s in L if s["pass_id"] == ch[r["pass_id"]]]; J.append((r, c[rng.integers(len(c))], T[r["pass_id"]], tmpl, 1000 * k + i))
            X = np.array(list(ex.map(swap, J, chunksize=2))); g = np.isfinite(X[:, 0, 0]); est.append(Z.estimate(Z.by_pass(X[g], pid[g])[1]))
        print(f"1. swap test, real Starlink flicker in the OneWeb setting: m = {np.mean(est):+.2f}, SD {np.std(est):.2f}, highest of 60: {max(est):+.2f} (observed OneWeb +1.60)")
        fl = lambda x, w, s: dict(x, add=x["add"] + (w - 1) * x["W"] + (s - 1) * x["star"] * tmpl)
        for w in (.94, .97, 1.03, 1.06): print(f"2. white floor x {w}: m = {fit([fl(x, w, 1) for x in q], keep, T):+.2f}")
        for s in (0., .5, 1.5): print(f"2. star level x {s}: m = {fit([fl(x, 1, s) for x in q], keep, T):+.2f}")
        for z in (.9, 1.1): print(f"2. blur width x {z}: m = {fit([dict(x, H=np.exp(z ** 2 * np.log(x['H']))) for x in q], keep, T):+.2f}")
        T2 = {}; g = lambda m: np.interp(Z.GRID, Z.FINE, m)
        for k, t in T.items():                                              # reference = the 5 Starlink passes nearest in airmass, any night
            o = sorted(S, key=lambda p: abs(np.log(p["X"] / t["p"]["X"])))[:40]; Q = np.array([g(t["p"]["model"][i]) - np.mean([g(p["model"][i]) for p in o], 0) for i in range(len(Z.PROFILES))]).mean(0); T2[k] = dict(E=Z.shape(o), Rm=Q - Q[RS.B].mean(), dX=np.median([p["X"] for p in o]) / t["p"]["X"])
        print(f"3. reference = 40 Starlink passes nearest in airmass (any night; median airmass ratio {np.median([t['dX'] for t in T2.values()]):.2f}): m = {fit(q, keep, T2):+.2f}; lever {np.median([t['Rm'][-1] - t['Rm'][0] for t in T2.values()]):+.2f} dex")
        P0 = [p for p in Z.oneweb_passes() if p["pass_id"] not in T]; E = Z.shape(S); T3 = {}
        for p in P0: M = Z.model(p); Q = np.array([g(M[i]) - np.mean([g(s["model"][i]) for s in S], 0) for i in range(len(Z.PROFILES))]).mean(0); T3[p["pass_id"]] = dict(E=E, Rm=Q - Q[RS.B].mean())
        R3 = [r for r in R if r["pass_id"] in T3]; pid = np.array([r["pass_id"] for r in R3]); q3 = [Z.measure(r["flux"], r, r["strips"], tmpl) for r in R3]; k3 = np.array([x["star"] <= Z.STAR_MAX for x in q3])
        X = Z.by_pass(np.array(list(ex.map(RS.prof_job, [(q3[i], T3[pid[i]]["E"], T3[pid[i]]["Rm"]) for i in np.flatnonzero(k3)]))), pid[k3])[1]; ps, _ = Z.boot(X, np.array(["0"] * len(X)), rng)
        print(f"4. nights left out of the primary test: {k3.sum()} quadrants, {len(X)} passes: m = {Z.estimate(X):+.2f}, bootstrap SD {ps.std():.2f}")
