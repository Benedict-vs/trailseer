"""Star control for the Starlink flicker: treatments one at a time, validation on real backgrounds, exponents
(docs/spec_flicker_star_control.md; criteria V1-V4 fixed there before this was run).
Input data/ztf/flicker_series2.pkl (ztf_flicker_extract2.py) and, for the published numbers, data/ztf/flicker_spectra.pkl.
Output: log on stdout, data/ztf/flicker_stars.pkl, data/ztf/flicker_passes_sym.csv (primary treatment, new cut).
usage: ztf_flicker_stars.py [--workers 3] [--real 20] [--no-validation]"""
import argparse, csv, pickle, sys, warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_amplitude_test as AT, ztf_consistency_scan as CS, ztf_flicker_check as FC, ztf_flicker_extract as FE  # noqa: E402
from ztf_flicker_extract2 import STRIPS  # noqa: E402
from trailseer import quality as Q, spectra  # noqa: E402

warnings.simplefilter("ignore")
BANDS = {"5-15": (5., 15.), "15-45": (15., 45.), "45-75": (45., 75.)}
PRIMARY = (-87, -74, -61, -48, -35, 35, 48, 61, 74, 87); PUB = (-28, 28); MIN_STRIPS = 4
IX = {c: i for i, c in enumerate(STRIPS)}
SEED, NB = 20261225, 1000
LAWS = {"N0": None, "L1": (-0.3, 2.7), "L2": (0.3, 2.7)}; SIG_NIGHT, SIG_PASS = 0.2, 0.25
# treatment = (strip positions, filter on the strip, strip's own outlier threshold?, combination)
STEPS = {"0 published (re-extracted)": (PUB, "median101", True, "min"), "1 filter like the streak": (PUB, "cubic", True, "min"),
         "2 + streak's threshold": (PUB, "cubic", False, "min"), "3 + mean of two": (PUB, "cubic", False, "mean"),
         "4 PRIMARY: up to ten strips": (PRIMARY, "cubic", False, "mean")}
VARIANTS = {"4a no trend removed": (PRIMARY, "none", False, "mean"), "4b 101-bin running median": (PRIMARY, "median101", True, "mean"),
            "4c inner strips (35, 48)": ((-48, -35, 35, 48), "cubic", False, "mean"), "4d outer strips (61-87)": ((-87, -74, -61, 61, 74, 87), "cubic", False, "mean")}


def clip_at(y: np.ndarray, thr: float | None = None) -> tuple[np.ndarray, float]:
    """FE.clip with an optional fixed threshold [counts]: outliers about a 31-bin running median are replaced by it."""
    med = median_filter(y, 31, mode="nearest"); r = y - med
    if thr is None: thr = 5 * 1.4826 * np.median(np.abs(r))
    return np.where(np.abs(r) > thr, med, y), float(thr)


def streak_series(F: np.ndarray, dt: float) -> tuple[np.ndarray, np.ndarray, float]:
    """Published steps: outliers, cubic trend, F / trend - 1. Returns the series, the trend and the outlier threshold."""
    Fc, thr = clip_at(F); t = np.arange(len(F)) * dt; tc = t - t.mean(); tr = np.polyval(np.polyfit(tc, Fc, 3), tc)
    if (tr <= 0).any(): raise ValueError("trend not positive")
    return Fc / tr - 1, tr, thr


def strip_series(r: dict, k: int, tr: np.ndarray, thr: float, filt: str, own: bool) -> np.ndarray:
    R = r["R"][k].astype(float)
    g = R - median_filter(R, 101, mode="nearest") if filt == "median101" else R - r["npix"] * r["sky"][k].astype(float)
    g, _ = clip_at(g, None if own else thr)
    if filt == "cubic": t = np.arange(len(g)) * r["dt"]; tc = t - t.mean(); g = g - np.polyval(np.polyfit(tc, g, 3), tc)
    return g / tr


def frame(r: dict) -> dict:
    """Frequency grid, masks, white-noise shape and blur of one quadrant (independent of the treatment)."""
    f, Pn, _ = FE.psd(r["noise"].astype(float), r["dt"], .2); fn = .5 / r["dt"]; lat = Q.lattice_mask(f, r["dt"], r["angle"]); w = lat & (f >= Q.WHITE_BAND[0] * fn) & (f <= Q.WHITE_BAND[1] * fn)
    sh = median_filter(Pn / np.median(Pn[w]), 21, mode="nearest"); sh /= np.median(sh[w])
    return dict(f=f, lat=lat, w=w, sh=sh, H=spectra.transfer_along_track(f, r["dt"], r["sigma_px"]))


def net_bands(fr: dict, P: np.ndarray, star: np.ndarray) -> dict:
    """Band values as in ztf_flicker_check.bands: linear mean of net / H per band, the star term's level, white level."""
    f, lat = fr["f"], fr["lat"]; W = np.median(P[fr["w"]]); net = P - W * fr["sh"] - star; o = {"W": W}
    for b, (lo, hi) in BANDS.items():
        m = lat & (f >= lo - .01) & (f <= hi + .01); o[b] = float(np.mean(net[m] / fr["H"][m])) if m.sum() >= 2 else np.nan
    m = lat & (f >= 5) & (f <= 45); o["star"] = float(np.median(star[m])); o["net545"] = float(np.median(net[m])); return o


def combine(C: list[np.ndarray], how: str) -> np.ndarray:
    return np.min(C, axis=0) if how == "min" else np.mean(C, axis=0)


def quadrant(r: dict) -> dict:
    """All treatments for one quadrant."""
    warnings.simplefilter("ignore"); key = (r["pass_id"], r["ccd"], r["qid"]); out = dict(key=key, error="")
    try:
        fr = frame(r); x, tr, thr = streak_series(r["R0"].astype(float) - r["npix"] * r["sky0"].astype(float), r["dt"]); P = FE.psd(x, r["dt"], .2)[1]; ok = r["on_chip"] > .98; cache = {}

        def strip(c0: int, filt: str, own: bool) -> np.ndarray:
            if (c0, filt, own) not in cache: q = FE.psd(strip_series(r, IX[c0], tr, thr, filt, own), r["dt"], .2)[1]; cache[c0, filt, own] = q - np.median(q[fr["w"]]) * fr["sh"]
            return cache[c0, filt, own]
        for name, (pos, filt, own, how) in {**STEPS, **VARIANTS}.items():
            use = [c for c in pos if ok[IX[c]] or pos == PUB]            # the published analysis did not ask whether its two strips lay on the chip
            if len(use) < min(MIN_STRIPS, len(pos)): out[name] = None; continue
            star = combine([strip(c, filt, own) for c in use], how); out[name] = dict(net_bands(fr, P, star), nstrip=len(use))
            if name.startswith("4 PRIMARY"): sp = np.full(80, np.nan, np.float32); q = ((P - np.median(P[fr["w"]]) * fr["sh"] - star) / fr["H"])[:80]; sp[:len(q)] = q; out["spec"] = sp; out["lat80"] = np.r_[fr["lat"][:80], np.zeros(80 - len(q), bool)]
        out.update(counts=float(np.median(tr) * r["gain"]), nvalid=int(ok[[IX[c] for c in PRIMARY]].sum()))
    except Exception as e:
        out["error"] = f"{type(e).__name__}: {e}"
    return out


def gp(n: int, dt: float, S, rng) -> np.ndarray:
    """Gaussian series with one-sided PSD S(f). White noise of unit variance has the one-sided PSD 2 dt."""
    f = np.fft.rfftfreq(n, dt); return np.fft.irfft(np.fft.rfft(rng.standard_normal(n)) * np.sqrt(S(f) / (2 * dt)), n)


def pseudo(a: tuple) -> dict:
    """One quadrant, one realisation: a synthetic streak on one strip, the other primary strips as control. Levels for the three laws."""
    r, j, iq, shape, lev = a; warnings.simplefilter("ignore"); key = (r["pass_id"], r["ccd"], r["qid"]); out = dict(key=key)
    vk = [c for c in PRIMARY if r["on_chip"][IX[c]] > .98]
    if len(vk) < MIN_STRIPS + 1: return out
    try: fr = frame(r); _, tr, _ = streak_series(r["R0"].astype(float) - r["npix"] * r["sky0"].astype(float), r["dt"])
    except ValueError: return out
    host = vk[(iq + j) % len(vk)]; n = r["n"]
    rng = np.random.default_rng([SEED, j, iq]); G = r["R"][IX[host]].astype(float) - r["npix"] * r["sky"][IX[host]].astype(float); e = rng.normal(0, np.sqrt(np.maximum(tr, 1.) / r["gain"]))
    a0 = gp(n, r["dt"], lambda f: np.interp(f, shape[0], shape[1]) * spectra.transfer_along_track(np.maximum(f, 1e-3), r["dt"], r["sigma_px"]), rng)      # unit level at 15-45 Hz after the blur correction
    for law, L in lev.items():
        try:
            x, trp, thr = streak_series(tr * (1 + np.sqrt(L) * a0) + G + e, r["dt"]); P = FE.psd(x, r["dt"], .2)[1]
            C = []
            for c in vk:
                if c != host: q = FE.psd(strip_series(r, IX[c], trp, thr, "cubic", False), r["dt"], .2)[1]; C.append(q - np.median(q[fr["w"]]) * fr["sh"])
            out[law] = net_bands(fr, P, np.mean(C, axis=0))
        except Exception:
            out[law] = None
    return out


def to_log(v: float) -> float:
    return np.log10(v) if v > 0 else (np.nan if not np.isfinite(v) else -np.inf)


def pass_values(vals: dict, P: dict) -> tuple[list[dict], dict]:
    """vals: quadrant key -> band dict (linear). Pass value per band = mean of the logs of its quadrants with positive net power."""
    by = defaultdict(list)
    for k, v in vals.items():
        if v is not None and k[0] in P: by[k[0]].append(v)
    L = []; nq = {b: [0, 0] for b in BANDS}
    for pid, q in by.items():
        d = {}
        for b in BANDS:
            lv = np.array([to_log(x[b]) for x in q]); nq[b][0] += int(np.isneginf(lv).sum()); nq[b][1] += int((~np.isnan(lv)).sum()); fin = np.isfinite(lv); d[b] = float(np.mean(lv[fin])) if fin.any() else np.nan
        L.append(dict(p=P[pid], star=float(np.median([x["star"] for x in q])), lin={b: float(np.nanmean([x[b] for x in q])) for b in BANDS}, **d))
    return L, {b: nq[b][0] / max(nq[b][1], 1) for b in BANDS}


def design(L: list[dict]):
    return np.array([l["p"]["night"] for l in L]), np.array([l["p"]["cls"] for l in L]), np.array([[l["p"]["lrate"], l["p"]["lam"], l["p"]["lwind"]] for l in L])


def exponents(y: np.ndarray, L: list[dict], draws: list | None = None) -> tuple[np.ndarray, np.ndarray | None]:
    ni, cls, X = design(L); c = CS.fe_coefs(y, X, ni, cls)[:3]
    if draws is None: return c, None
    U = np.unique(ni); ix = {n: np.flatnonzero(ni == n) for n in U}; bs = []
    for d in draws:
        i = np.concatenate([ix[n] for n in U[d]]); nn = np.concatenate([np.full(len(ix[n]), k) for k, n in enumerate(U[d])]); bs.append(CS.fe_coefs(y[i], X[i], nn, cls[i])[:3])
    return c, np.array(bs)


def report(name: str, vals: dict, P: dict, wob: dict, rng) -> dict:
    L, negq = pass_values(vals, P); ni = np.array([l["p"]["night"] for l in L]); U = np.unique(ni); draws = [rng.integers(0, len(U), len(U)) for _ in range(NB)]; res = {}
    print(f"{name}: {len(L)} passes, {len(U)} nights; non-positive net power: quadrants " + ", ".join(f"{b} {100 * negq[b]:.0f}%" for b in BANDS) + "; passes " + ", ".join(f"{b} {100 * np.mean([not np.isfinite(l[b]) for l in L]):.0f}%" for b in BANDS)
          + f"; star term / net at 5-45 Hz (median over quadrants) {np.median([v['star'] / v['net545'] for v in vals.values() if v is not None and v['net545'] > 0]):.3f}")
    for b in BANDS:
        y = np.array([l[b] for l in L]); c, bs = exponents(y, L, draws); sd = bs.std(0); res["F", b] = (c, bs); s = f"   flicker {b:5s}: rate {c[0]:+.2f} ± {sd[0]:.2f}, airmass {c[1]:+.2f} ± {sd[1]:.2f}, wind {c[2]:+.2f} ± {sd[2]:.2f}, rate - airmass {c[0] - c[1]:+.2f} ± {(bs[:, 0] - bs[:, 1]).std():.2f} (n {np.isfinite(y).sum()})"
        if b != "5-15":
            yr = y - np.array([wob[l["p"]["pass_id"]][b] for l in L]); c, bs = exponents(yr, L, draws); sd = bs.std(0); res["R", b] = (c, bs)
            s += f" | ratio: rate {c[0]:+.2f} ± {sd[0]:.2f}, airmass {c[1]:+.2f} ± {sd[1]:.2f}, rate - airmass {c[0] - c[1]:+.2f} ± {(bs[:, 0] - bs[:, 1]).std():.2f} (n {np.isfinite(yr).sum()})"
        print(s)
    res["L"] = L; res["draws"] = draws; return res


def main() -> None:
    a = argparse.ArgumentParser(); a.add_argument("--workers", type=int, default=3); a.add_argument("--real", type=int, default=20); a.add_argument("--no-validation", action="store_true"); a.add_argument("--only-primary", action="store_true"); a = a.parse_args()
    rng = np.random.default_rng(SEED); R = pickle.load(open(D / "flicker_series2.pkl", "rb")); PUBF = pickle.load(open(D / "flicker_spectra.pkl", "rb"))
    P = {p["pass_id"]: p for p in CS.add_geometry(CS.load_passes())}; wob = {pid: {b: AT.amplitude(p["fs"], p["W"], BANDS[b], 2.0) for b in BANDS} for pid, p in P.items()}
    # generator check (a white input must come back at its level)
    chk = np.mean([FE.psd(gp(3000, 7e-4, lambda f: np.full(len(f), 3e-6), rng), 7e-4, .2)[1].mean() for _ in range(200)]); print(f"generator check: white 3.00e-06 /Hz in, {chk:.2e} out (median-Welch)")
    with ProcessPoolExecutor(a.workers) as ex: T = list(ex.map(quadrant, R, chunksize=8))
    bad = [t["error"] for t in T if t["error"]]; T = [t for t in T if not t["error"]]; print(f"{len(R)} quadrants extracted, {len(T)} analysed, {len(bad)} errors {bad[:3]}")
    # ---- the published file, and its selection (control <= CTRL_MAX): the 'same passes' for the steps
    pubv = {}; sel = set()
    for r in PUBF:
        f = r["f"]; fn = .5 / r["dt"]; lat = Q.lattice_mask(f, r["dt"], r["angle"]); w = lat & (f >= Q.WHITE_BAND[0] * fn) & (f <= Q.WHITE_BAND[1] * fn)
        sh = median_filter(r["Pn"] / np.median(r["Pn"][w]), 21, mode="nearest"); sh /= np.median(sh[w]); fr = dict(f=f, lat=lat, w=w, sh=sh, H=spectra.transfer_along_track(f, r["dt"], r["sigma_px"]))
        k = (r["pass_id"], r["ccd"], r["qid"]); pubv[k] = net_bands(fr, r["P"], np.min([q - np.median(q[w]) * sh for q in r["Poff2"]], axis=0))
        if pubv[k]["star"] <= FC.CTRL_MAX: sel.add(k)
    print(f"published selection: {len(sel)} of {len(PUBF)} quadrants (control <= {FC.CTRL_MAX:.1e} /Hz)\n\n=== One change at a time, on the published selection")
    res = {"published file": report("published file", {k: v for k, v in pubv.items() if k in sel}, P, wob, rng)}
    for name in ({} if a.only_primary else {**STEPS, **VARIANTS}):
        res[name] = report(name, {t["key"]: t[name] for t in T if t["key"] in sel}, P, wob, rng)
    # ---- primary treatment with its own cut: the 70% of quadrants with the lowest star term
    prim = "4 PRIMARY: up to ten strips"; pv = {t["key"]: t[prim] for t in T if t[prim] is not None and np.isfinite(t[prim]["star"])}; cut = float(np.quantile([v["star"] for v in pv.values()], len(sel) / len(PUBF)))
    print(f"\n=== Primary treatment, own cut: star term <= {cut:.2e} /Hz (the same fraction as the published cut, {100 * len(sel) / len(PUBF):.0f}%); {len(pv)} quadrants with at least {MIN_STRIPS} strips")
    keep = {k: v for k, v in pv.items() if v["star"] <= cut}; res["primary"] = rp = report("primary, own cut", keep, P, wob, rng); L = rp["L"]
    # V3 and V4
    v3 = float(np.mean([not np.isfinite(l["15-45"]) for l in L])); st = np.array([l["star"] for l in L]); lo = st <= np.median(st); ni, cls, X = design(L); U = np.unique(ni); ix = {n: np.flatnonzero(ni == n) for n in U}
    y = np.array([l["15-45"] for l in L]); full = CS.fe_coefs(y, X, ni, cls)[:2]; half = CS.fe_coefs(y[lo], X[lo], ni[lo], cls[lo])[:2]; dd = []
    for d in rp["draws"]:
        i = np.concatenate([ix[n] for n in U[d]]); nn = np.concatenate([np.full(len(ix[n]), k) for k, n in enumerate(U[d])]); l2 = lo[i]
        try: dd.append(CS.fe_coefs(y[i][l2], X[i][l2], nn[l2], cls[i][l2])[:2] - CS.fe_coefs(y[i], X[i], nn, cls[i])[:2])
        except Exception: pass
    dsd = np.std(dd, 0); z = (half - full) / dsd
    print(f"V3 selection: {100 * v3:.1f}% of passes without positive net power at 15-45 Hz (limit 10%) -> {'PASS' if v3 <= .10 else 'FAIL'}")
    print(f"V4 star-poor half ({lo.sum()} passes) against all, 15-45 Hz: rate {half[0]:+.2f} vs {full[0]:+.2f} (difference {half[0] - full[0]:+.2f} ± {dsd[0]:.2f}), airmass {half[1]:+.2f} vs {full[1]:+.2f} ({half[1] - full[1]:+.2f} ± {dsd[1]:.2f}) -> {'PASS' if np.all(np.abs(z) <= 2) else 'FAIL'}")
    with open(D / "flicker_passes_sym.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["pass_id", "night", "cls", "lrate", "lam", "lwind", *BANDS, "star"])
        for l in L: w.writerow([l["p"]["pass_id"], l["p"]["night"], l["p"]["cls"], l["p"]["lrate"], l["p"]["lam"], l["p"]["lwind"], *[l[b] for b in BANDS], l["star"]])
    out = dict(cut=cut, sel=sel, T=T, res={k: {kk: vv for kk, vv in v.items() if kk not in ("L", "draws")} for k, v in res.items()}, primary_L=[{k: v for k, v in l.items() if k != "p"} | {"pass_id": l["p"]["pass_id"]} for l in L])
    if not a.no_validation:
        # ---- validation on real backgrounds
        S = np.array([np.where(t["lat80"], t["spec"], np.nan) for t in T if t["key"] in keep and t.get("spec") is not None]); S = S[np.nanmean(S[:, 2:9], axis=1) > 0]; S = S / np.nanmean(S[:, 2:9], axis=1)[:, None]; st80 = np.nanmedian(S, axis=0); g = 5. * (np.arange(80) + 1)
        st80 = np.maximum(median_filter(np.where(np.isfinite(st80), st80, 0), 3, mode="nearest"), 1e-3); st80 /= st80[2:9].mean(); shape = (np.r_[0., g, 2000.], np.r_[st80[0], st80, st80[-1] * (g[-1] / 2000.) ** 2])
        med = {b: float(np.nanmedian([l["lin"][b] for l in L])) for b in BANDS}; c0 = np.log10(med["15-45"]); print(f"\n=== Validation on real backgrounds: {a.real} realisations; real median net power {', '.join(f'{b} {med[b]:.2e}' for b in BANDS)} /Hz; synthetic spectrum shape at 10/30/60/100 Hz {st80[1]:.2f}/{st80[5]:.2f}/{st80[11]:.2f}/{st80[19]:.2f}")
        pids = sorted({r["pass_id"] for r in R if r["pass_id"] in P}); nights = sorted({P[p]["night"] for p in pids}); mr, ma = np.mean([P[p]["lrate"] for p in pids]), np.mean([P[p]["lam"] for p in pids]); V = defaultdict(list)
        Rk = [(iq, r) for iq, r in enumerate(R) if r["pass_id"] in P]
        with ProcessPoolExecutor(a.workers) as ex:
            for j in range(a.real):
                rj = np.random.default_rng([SEED, 7, j]); no = dict(zip(nights, rj.normal(0, SIG_NIGHT, len(nights)))); po = dict(zip(pids, rj.normal(0, SIG_PASS, len(pids))))
                lev = {p: {law: (0.0 if ab is None else 10 ** (c0 + ab[0] * (P[p]["lrate"] - mr) + ab[1] * (P[p]["lam"] - ma) + no[P[p]["night"]] + po[p])) for law, ab in LAWS.items()} for p in pids}
                Z = list(ex.map(pseudo, [(r, j, iq, shape, lev[r["pass_id"]]) for iq, r in Rk], chunksize=16))
                for law, ab in LAWS.items():
                    vals = {z["key"]: z[law] for z in Z if z.get(law) is not None and z[law]["star"] <= cut}; Lp, negq = pass_values(vals, P)
                    row = dict(n=len(Lp), neg=float(np.mean([not np.isfinite(l["15-45"]) for l in Lp])), lin={b: float(np.nanmedian([l["lin"][b] for l in Lp])) for b in BANDS})
                    if ab is not None:
                        for b in BANDS: row[b] = exponents(np.array([l[b] for l in Lp]), Lp)[0]
                    V[law].append(row)
                print(f"   realisation {j + 1}/{a.real} done", flush=True)
        n0 = {b: np.array([v["lin"][b] for v in V["N0"]]) / med[b] for b in BANDS}; v1 = all(abs(n0[b].mean()) <= .05 for b in BANDS)
        print("V1 null (no flicker injected): median net power / real median net, mean over realisations ± SD: " + ", ".join(f"{b} {n0[b].mean():+.3f} ± {n0[b].std():.3f}" for b in BANDS) + f" (limit ±0.05) -> {'PASS' if v1 else 'FAIL'}")
        v2 = True; rec = {}
        for law in ("L1", "L2"):
            ab = LAWS[law]; s = f"V2 {law} (input rate {ab[0]:+.1f}, airmass {ab[1]:+.1f}; {np.mean([v['n'] for v in V[law]]):.0f} passes, {100 * np.mean([v['neg'] for v in V[law]]):.1f}% without positive net): "
            for b in BANDS:
                c = np.array([v[b] for v in V[law]]); m, sd = c.mean(0), c.std(0); tol = .15 if b == "15-45" else .25; okb = abs(m[0] - ab[0]) <= tol and abs(m[1] - ab[1]) <= tol; v2 &= okb; rec[law, b] = m
                s += f"{b}: rate {m[0]:+.2f} ± {sd[0]:.2f}, airmass {m[1]:+.2f} ± {sd[1]:.2f}, wind {m[2]:+.2f} [{'ok' if okb else 'OUT'}]; "
            print(s)
        sep = rec["L2", "15-45"][0] - rec["L1", "15-45"][0]; v2 &= abs(sep - .6) <= .15; print(f"   separation of the two laws in the rate exponent at 15-45 Hz: {sep:+.2f} (0.60 ± 0.15) -> V2 {'PASS' if v2 else 'FAIL'}")
        out["validation"] = dict(V=dict(V), v1=v1, v2=v2)
        print(f"\nADOPTION: V1 {'pass' if v1 else 'FAIL'}, V2 {'pass' if v2 else 'FAIL'}, V3 {'pass' if v3 <= .10 else 'FAIL'}, V4 {'pass' if np.all(np.abs(z) <= 2) else 'FAIL'}")
    pickle.dump(out, open(D / "flicker_stars.pkl", "wb"))


if __name__ == "__main__":
    main()
