#!/usr/bin/env python
"""Second wind test: one fixed chain from a fetched sample to the verdict (docs/prereg_wind_test_2.md).

  1. sections: v2 quadrant analysis, brightness series, star control, cuts and cross-spectrum as in the first test (functions of
     ztf_wind_sign_test.py), with the own-bins streak fit in place of the frozen one (ztf_wind_sign_ownbins.py). Written to data/ztf/wind2_sections_<tag>.pkl. No wind enters.
     Left out: streaks outside the range the new fit is validated for (function in_range).
  2. test: q (imaginary part of <W* F> in time order, 15-70 Hz) = m p + a_n c, with p the mean of the predictions for frozen layers at 6, 8 and
     10 km (two ERA5 profiles per night: evening and morning candidates, split at 08 UT), c the horizontal term (ztf_image_motion_axis.py) with a free
     size a_n on every night n. G = signed chi^2 gain of p after c is projected out night by night.
     Null: random permutations of the nights' winds (each night's two profiles stay together), own night allowed.
     Second claim: sign of a_n, one-sided sign test over nights.

The test is run in two steps, so that technical faults are seen before the verdict: --stage sections, then --stage test, once.
The test (tag wind2) stops if the candidate list is not the committed one, if a file is missing or cut off, if more than 1% of the quadrants have a technical error,
if a candidate is not finished (fetched, dropped, skipped or lost), if a wind profile is missing, if the quadrant table does not
hold every row of the pass table, or if a result exists already. --complete-nights-only leaves out the nights with unfinished candidates (download ended early).

Second analysis without weight: the same two steps with WIND2_FIT=frozen in the environment, in a folder of its own on the same images, after the verdict is on record.

usage: ztf_wind_test_2.py TAG --stage hours|sections|test [--workers 8] [--complete-nights-only]
       rehearsal: ztf_wind_test_2.py new|conf --stage test --rehearse FIRST_RESULT.pkl [--power POWER.pkl]   (sections of the first test's result file)"""
import argparse
import csv
import os
import pickle
import re
import sys
import warnings
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta
from math import comb
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
FIT = os.environ.get("WIND2_FIT", "own bins")
if FIT == "own bins": import ztf_wind_sign_ownbins  # noqa: E402,F401   streak fit with own bins (streakfit.py): replaces the frozen fit at import, also in worker processes
elif FIT != "frozen": sys.exit(f"WIND2_FIT must be 'frozen' or not set, not '{FIT}'")
import fetch_supervised as FS, ztf_fetch_crossings_capped as FC, ztf_v2_rerun as V, ztf_wind_cross as WC, ztf_wind_sign_test as W1  # noqa: E402

warnings.simplefilter("ignore")
SAMPLES = {"wind2": dict(man=["manifest_wind2.csv"], cand="crossings_starlink_wind2.csv"),                                      # the test
           "new": dict(man=["manifest_windsign.csv"], cand="crossings_starlink_wind.csv"),                                      # rehearsals on seen nights
           "conf": dict(man=["manifest_starlink2022c.csv", "manifest_starlink2022c_iwr.csv"], cand="crossings_starlink_confirm16.csv")}
ERA5 = ROOT / "data/cache/era5_public"
HEIGHTS = (6e3, 8e3, 1e4); F = np.arange(10., 71., 5.); BAND = F >= 15; OPENING = 0.29                 # true opening of the shutter: header time minus 0.29 s
MIN_PER_NIGHT, MIN_NIGHTS, MIN_SECTIONS, MIN_COS = 6, 12, 250, 0.99
P_CONFIRM, P_REJECT, P2_CONFIRM, P2_REJECT = 0.001, 0.05, 0.01, 0.05
NPERM, NB, SEED = 1_000_000, 2000, 20261230
SLOPES = (1.97, 0.73)                                                                                  # seen nights: 15-45 Hz wobble power ~ airmass^, rate^ (report without weight only)


# ---------------------------------------------------------------- winds
def hour_of(jd: float) -> str:
    """Nearest full UT hour as YYYYMMDD_HH. Whole hours are counted first and formatted afterwards (the first test cut 09:59:59.99 to 09)."""
    return (datetime(2000, 1, 1, 12) + timedelta(hours=int(round((jd - 2451545.0) * 24)))).strftime("%Y%m%d_%H")


def part_of(jd: float) -> int: return int(((jd + 0.5) % 1.0) * 24 >= 8.0)                              # 0 evening, 1 morning (UT)


def night_hours(cand: Path) -> dict[str, list[str]]:
    """Night -> [evening hour, morning hour], from the median time of the candidates of each part; a night with one part uses it twice."""
    t: dict = {}
    for r in csv.DictReader(open(cand)): jd = float(r["obsjd"]); t.setdefault(r["filefracday"][:8], ([], []))[part_of(jd)].append(jd)
    return {n: [hour_of(float(np.median(v[i] or v[1 - i]))) for i in (0, 1)] for n, v in t.items()}


def profile(key: str) -> dict:
    d = np.load(ERA5 / f"era5_{key}.npz"); return {k: d[k] for k in d.files}


# ---------------------------------------------------------------- step 1
MIN_PEAK, MIN_LIT_SHARE, MAX_ERRORS = 24.0, 0.9, 0.01                                                                    # range of docs/spec_own_bins_validation.md; seen sections: at least 26.9 and 0.99


def light(r: dict) -> tuple[float, float]:
    """Median fitted peak in the analysed stretch, in units of the sky's expected pixel noise, and the share of its bins with more than 5% of the median light."""
    from astropy.io import fits
    d = ROOT / r["dir"]; m = pickle.load(open(d / f"framespectrum_v2_{r['name']}.pkl", "rb")).meta; h = fits.getheader(d / r["sci"]); g, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7))
    a = np.nan_to_num(m["amp"]); a = a if m["s_window"] is None else a[(m["s_bins"] >= m["s_window"][0]) & (m["s_bins"] < m["s_window"][1])]; med = float(np.median(a))
    return med / np.sqrt(max(float(np.median(fits.getdata(d / r["sci"]))), 0.0) / g + (rn / g) ** 2), float(np.mean(a > 0.05 * med)) if med > 0 else 0.0


def in_range(l: tuple[float, float]) -> bool: return l[0] >= MIN_PEAK and l[1] >= MIN_LIT_SHARE            # very faint, flashing or mostly dark streaks: False


def unfinished(tag: str) -> set[str]:
    """Nights with candidates that are neither in the pass table nor finished in the fetch log (dropped, skipped and lost candidates have their line there)."""
    done = FS.completed(D / f"fetch_{tag}.log", D / f"manifest_{tag}.csv"); return {r["filefracday"][:8] for r in csv.DictReader(open(D / SAMPLES[tag]["cand"])) if f"{r['filefracday']}_{r['name']}" not in done}


def check_files(tag: str, rows: list[dict]) -> None:
    """Stops unless the candidate list is the committed one, every pass the log calls usable is in the pass table, and all its images are here at full size."""
    if (D / SAMPLES[tag]["cand"]).read_bytes() != (ROOT / "docs/prereg_wind_test_2_candidates.csv").read_bytes(): sys.exit("the candidate list in data/ztf is not the committed one")
    pid, ok = None, set()
    for line in (D / f"fetch_{tag}.log").read_text(errors="replace").splitlines():
        if m := re.match(r"(\d{14}_.+?): ", line): pid = m.group(1)                                    # FS.HEADER does not know names with a space, "STARLINK-1130 (DARKSAT)"
        elif ": OK " in line and pid: ok.add(pid)
    if miss := ok - {r["pass_id"] for r in rows} - {r["pass_id"] for r in FC.table(D / f"lost_{tag}.csv")}: sys.exit(f"{len(miss)} passes with usable quadrants in the log are not in the pass table: {sorted(miss)[:5]}")
    for c in ("sci", "msk"):
        size = {f: f.stat().st_size if f.exists() else 0 for r in rows for f in [ROOT / r["dir"] / r[c]]}; full = Counter(size.values()).most_common(1)[0][0]
        if bad := [f"{f.name} ({n})" for f, n in size.items() if not n or abs(n - full) > 0.01 * full]: sys.exit(f"{len(bad)} files missing or not of full size ({full} bytes): {bad[:5]}")


def sections(tag: str, workers: int, partial: bool) -> None:
    S = SAMPLES[tag]; out_file = D / f"wind2_sections_{tag}.pkl"; rows = [r for m in S["man"] for r in csv.DictReader(open(D / m))]; qcsv = D / f"v2_quadrants_{tag}.csv"; H = night_hours(D / S["cand"])
    if out_file.exists(): sys.exit(f"{out_file.name} exists: nothing is overwritten")
    for h in sorted({h for v in H.values() for h in v}): profile(h)                                      # stops here if a wind profile is missing
    if tag == "wind2" and (bad := unfinished(tag)):
        if not partial: sys.exit(f"download not complete, nights {sorted(bad)}: finish it, or use --complete-nights-only if it ended for outside reasons")
        print(f"download ended early: nights left out because of unfinished candidates: {sorted(bad)}"); rows = [r for r in rows if r["pass_id"][:8] not in bad]
    if tag == "wind2": check_files(tag, rows)
    if not qcsv.exists():
        with ProcessPoolExecutor(workers) as ex: V.write(list(ex.map(V.quadrant, rows, chunksize=2)), qcsv)
    Q = {(q["pass_id"], q["ccd"], q["qid"]): q for q in csv.DictReader(open(qcsv))}; M = {(r["pass_id"], r["ccd"], r["qid"]): r for r in rows}
    if gone := [k for k in M if k not in Q]: sys.exit(f"{len(gone)} rows of the pass table are missing in {qcsv.name}, first {gone[0]}: the quadrant table is older than the pass table")
    if bad := [(k, Q[k]["error"]) for k in M if Q[k]["error"]]:
        print(f"quadrants with a technical error: {len(bad)}", *bad[:20], sep="\n   ")
        if len(bad) > MAX_ERRORS * len(M): sys.exit(f"more than {MAX_ERRORS:.0%}: find the cause, delete {qcsv.name} and the framespectrum_v2 files of these quadrants, run this step again")
    use = [(M[k], float(Q[k]["jd_mid"])) for k in M if Q[k]["usable"] == "True" and not Q[k]["error"]]
    with ProcessPoolExecutor(workers) as ex: L = list(ex.map(light, [r for r, _ in use], chunksize=8))
    n_use = len(use); use = [u for u, l in zip(use, L) if in_range(l)]
    print(f"usable quadrants {n_use}; left out as outside the fit's validated range (peak below {MIN_PEAK:.0f} times the noise, or more than {1 - MIN_LIT_SHARE:.0%} dark bins): {n_use - len(use)}")
    with ProcessPoolExecutor(workers) as ex: T = list(ex.map(W1.section, use, chunksize=2))
    b = (WC.G5 >= F[0]) & (WC.G5 <= F[-1]); b15 = (WC.G5 >= 15) & (WC.G5 <= 45); out = []
    for t, (r, jd) in zip(T, use):
        if t["error"]: continue
        out.append(dict(key=t["key"], jd=jd, t0=min(float(r["t_in_s"]), float(r["t_out_s"])) + OPENING, q=t["Sim"][b], w=(2 * t["K"] / (t["Py"] * t["Px"]))[b], re=t["Sre"][b], F15=t["F15"], g=t["g"],
                        cosb=t["cosb"], rate=t["rate"], angle=t["angle"], line_net=t["line_net"], logP=float(np.log10(np.nanmean(t["Py"][b15])))))
    pickle.dump(dict(tag=tag, T=out, n_rows=len(rows), n_use=n_use, n_out_of_range=n_use - len(use), lost=dict(Counter((t["stage"], t["error"].split(":")[0]) for t in T if t["error"]))), open(out_file, "wb"))
    print(f"sections written: {len(out)} of {n_use} usable quadrants, {len(rows)} in the pass table")


def from_first(tag: str, path: str, power: str) -> dict:
    """Rehearsal: the sections of a result file of the first test (every usable quadrant of a pass, as the second test fetches them)."""
    r = pickle.load(open(path, "rb")); M = {(x["pass_id"], x["ccd"], x["qid"]): x for m in SAMPLES[tag]["man"] for x in csv.DictReader(open(D / m))}; T = []
    lp = pickle.load(open(power, "rb")) if power else {}
    for i, k in enumerate(r["keys"]):
        m = M[tuple(k)]; T.append(dict(key=tuple(k), jd=float(m["jd"]), t0=min(float(m["t_in_s"]), float(m["t_out_s"])) + OPENING, q=r["q"][i], w=r["w"][i], re=r["re"][i], F15=r["Fq"][i], g=r["g"][i], cosb=np.nan, rate=np.nan, angle=np.nan, line_net=np.nan, logP=lp.get(tuple(map(str, k)), np.nan)))
    return dict(tag=tag, T=T, n_rows=len(M), n_use=len(T), lost={}, checks=r["checks"])


# ---------------------------------------------------------------- step 2
def axis_column(g: list) -> np.ndarray:
    """c of ztf_image_motion_axis.py: quadrature link of image motion with V_up - V_right = 1e-5 arcsec^2/Hz at 20 Hz and airmass 2, f^-2.8. [section, F]"""
    arr = lambda n: np.array([x[n] for x in g], float); x, y, up, ri, se = (arr(n) for n in ("xhat", "yhat", "up", "right", "se")); dot = lambda a, b: (a * b).sum(1)
    om = arr("beam10") / (1e4 * arr("X")) * 206265.0
    return (-(dot(x, up) * dot(y, up) - dot(x, ri) * dot(y, ri)) / 2 * (1 / se - 1) / om)[:, None] * 2 * np.pi * F * (F / 20) ** -2.8 * 1e-5


def _pred(a: tuple) -> np.ndarray: return np.nan_to_num(WC.pred_all(a)[:, :, (WC.G5 >= F[0]) & (WC.G5 <= F[-1])])          # [night, height, F] per unit 15-45 Hz brightness power


class Fit:
    """Sums per night i against the wind of night j: N = y.v, D = v.v, C = v.c, and y.c, c.c, after weighting."""
    def __init__(s, q, w, P, c, iN, n):
        ok = np.isfinite(q * w); sw = np.sqrt(np.where(ok, w, 0)); y = np.where(ok, q, 0) * sw; v = P * sw[:, None]; c = c * sw; s.n = n; s.N, s.D, s.C = (np.zeros((n, n)) for _ in range(3)); s.cy, s.cc = np.zeros(n), np.zeros(n)
        for i in range(n):
            k = iN == i; s.N[i] = np.einsum("sjf,sf->j", v[k], y[k]); s.D[i] = np.einsum("sjf,sjf->j", v[k], v[k]); s.C[i] = np.einsum("sjf,sf->j", v[k], c[k]); s.cy[i] = (c[k] * y[k]).sum(); s.cc[i] = (c[k] ** 2).sum()
        icc = np.where(s.cc > 0, 1 / np.where(s.cc > 0, s.cc, 1), 0)[:, None]; s.Np, s.Dp = s.N - s.C * s.cy[:, None] * icc, s.D - s.C ** 2 * icc; s.I = np.arange(n)

    def G(s, k=None, axis=True):
        """m and signed gain on nights k (own winds)."""
        k = s.I if k is None else k; a, b = (s.Np, s.Dp) if axis else (s.N, s.D); x, d = a[k, k].sum(), b[k, k].sum(); return x / d, np.sign(x) * x * x / d

    def p(s, rng, n, groups=None):
        """Share of permutations (within groups) that reach the gain of the true winds, the true arrangement counted once more. Ties up to rounding count."""
        g0 = s.G()[1]; hit = 0
        for b in range(0, n, 50000):
            m = min(50000, n - b); P = np.tile(s.I, (m, 1))
            for g in (groups or [s.I]): P[:, g] = rng.permuted(P[:, g], axis=1)
            x, d = s.Np[s.I, P].sum(1), s.Dp[s.I, P].sum(1); hit += int((np.sign(x) * x * x / d >= g0 - 1e-9 * abs(g0)).sum())
        return (1 + hit) / (1 + n)

    def common(s, u):
        """m and G with one common size of the horizontal term times u[night] instead of a free size per night."""
        I = s.I; cc, cy, vc = (s.cc * u * u).sum(), (s.cy * u).sum(), (s.C[I, I] * u).sum(); x, d = s.N[I, I].sum() - vc * cy / cc, s.D[I, I].sum() - vc * vc / cc; return x / d, np.sign(x) * x * x / d


def line_check(T: list, rng) -> tuple[float, float, int]:
    """81-82 Hz quadrature term, as in the first test: value, error, sections used."""
    L = [t for t in T if np.isfinite(t["line_net"])]
    if len(L) < 20: return np.nan, np.nan, len(L)
    ang = np.radians([t["angle"] for t in L]); x = -(2 * np.pi * WC.F0 / np.array([t["rate"] for t in L])) * np.sin(2 * ang) / 2; y = np.array([t["line_net"] for t in L]); k = np.flatnonzero(np.abs(x) > .05 * np.abs(x).max())
    if len(k) < 20: return np.nan, np.nan, len(k)
    v = lambda i: float((x[i] * y[i]).sum() / (x[i] ** 2).sum()); return v(k), float(np.std([v(rng.choice(k, len(k))) for _ in range(400)])), len(k)


def tail(n: int, k: int) -> float: return sum(comb(n, j) for j in range(k, n + 1)) / 2 ** n


def test(R: dict, workers: int, rehearsal: bool) -> dict:
    rng, rng_line, rng_boot, rng_half = (np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(4)); T = R["T"]; tag = R["tag"]
    print(f"SECOND WIND TEST, sample '{tag}'" + ("  (REHEARSAL on seen nights, not the test)" if rehearsal else "") + ("  SECOND ANALYSIS with the frozen fit, WITHOUT WEIGHT" if FIT == "frozen" else "")); print(f"pass table {R['n_rows']} quadrants, usable {R['n_use']}, outside the fit's range {R.get('n_out_of_range', 'not checked')}, sections {len(T)}; dropped: " + (", ".join(f"{b} [{a}] {n}" for (a, b), n in sorted(R["lost"].items(), key=lambda x: -x[1])) or "not listed"))
    n0 = len(T); T = [t for t in T if np.isfinite(t["q"] * t["w"])[BAND].any() and np.isfinite(t["F15"])]
    if len(T) < n0: print(f"sections without a finite value, left out: {n0 - len(T)}")
    allN = Counter(t["key"][0][:8] for t in T); U = sorted(n for n, k in allN.items() if k >= MIN_PER_NIGHT); print("sections per night: " + ", ".join(f"{n} {k}" + ("" if k >= MIN_PER_NIGHT else " (left out)") for n, k in sorted(allN.items())))
    T = [t for t in T if t["key"][0][:8] in U]; iN = np.array([U.index(t["key"][0][:8]) for t in T]); n = len(U); arr = lambda k: np.array([t[k] for t in T], float)
    # ---- checks that void the test
    v0 = n >= MIN_NIGHTS and len(T) >= MIN_SECTIONS; print(f"check 0, counts: {n} nights with at least {MIN_PER_NIGHT} sections (at least {MIN_NIGHTS}), {len(T)} sections (at least {MIN_SECTIONS}) -> {'ok' if v0 else 'VOID'}")
    if "checks" in R: v1 = bool(R["checks"]["cos"]); v2 = bool(R["checks"]["line_ok"]); print("checks 1 and 2: taken from the first test's result file (rehearsal)")
    else:
        cb = np.abs(arr("cosb")); cm = float(np.nanmedian(cb)) if np.isfinite(cb).any() else 0.; v1 = cm >= MIN_COS; l, e, nl = line_check(T, rng_line); v2 = not (np.isfinite(l) and l <= -2 * e)
        print(f"check 1, direction of motion: |cos| median {cm:.4f} (at least {MIN_COS}; {int((~np.isfinite(cb)).sum())} sections without a value) -> {'ok' if v1 else 'VOID'}\ncheck 2, 81-82 Hz quadrature term: {l:.2e} +- {e:.1e} ({nl} sections; void at -2 SD or below; not testable and counted as ok with fewer than 20) -> {'ok' if v2 else 'VOID'}")
    if n < 3: print("VERDICT: VOID (fewer than three nights)"); return {}
    # ---- predictions
    H = night_hours(D / SAMPLES[tag]["cand"]); print("ERA5 hours (evening, morning): " + ", ".join(f"{u} {H[u][0][-2:]} {H[u][1][-2:]}" for u in U)); prof = [[profile(H[u][i]) for u in U] for i in (0, 1)]
    with ProcessPoolExecutor(workers) as ex: A = np.array(list(ex.map(_pred, [(t["g"], prof[part_of(t["jd"])]) for t in T], chunksize=4))) * arr("F15")[:, None, None, None]      # [section, night, height, F]
    q, w, c = arr("q"), arr("w"), axis_column([t["g"] for t in T]); ih = [int(np.argmin(np.abs(WC.HS - h))) for h in HEIGHTS]; P = A[:, :, ih].mean(2); t0, logP = arr("t0"), arr("logP")
    fit = lambda P, b=BAND, k=None: Fit(q[k if k is not None else slice(None)][:, b], w[k if k is not None else slice(None)][:, b], P[k if k is not None else slice(None)][:, :, b], c[k if k is not None else slice(None)][:, b], iN[k if k is not None else slice(None)], n)
    f = fit(P); m, G = f.G(); p = f.p(rng, NPERM); B = rng_boot.integers(0, n, (NB, n)); sd = float(np.std([f.G(b)[0] for b in B])); mn = f.Np[f.I, f.I] / f.Dp[f.I, f.I]
    ok = v0 and v1 and v2; verdict = "VOID" if not ok else "CONFIRMED" if m > 0 and p <= P_CONFIRM else "NOT CONFIRMED" if m <= 0 or p > P_REJECT else "UNDECIDED"
    a = (f.cy - m * f.C[f.I, f.I]) / f.cc; neg = int((a < 0).sum()); p2 = tail(n, neg); second = "VOID" if not ok else "CONFIRMED" if p2 <= P2_CONFIRM else "NOT CONFIRMED" if p2 > P2_REJECT else "UNDECIDED"
    print(f"\nPRIMARY: m = {m:+.3f} +- {sd:.3f} (night bootstrap), G = {G:+.1f}, p = {p:.2e} ({NPERM} permutations)\nVERDICT, primary claim ({'rehearsal' if rehearsal else 'registered test'}): {verdict}   [confirmed: m > 0 and p <= {P_CONFIRM}; not confirmed: m <= 0 or p > {P_REJECT}]")
    print(f"SECOND CLAIM: more motion along the horizontal on {neg} of {n} nights, one-sided p = {p2:.4f}\nVERDICT, second claim: {second}   [confirmed: p <= {P2_CONFIRM}; not confirmed: p > {P2_REJECT}]")
    # ---- reported without weight
    print("\nWithout weight:\n   m night by night: " + ", ".join(f"{u} {x:+.2f}" for u, x in zip(U, mn)) + "\n   V_up - V_right night by night (1e-5 arcsec^2/Hz, 20 Hz, airmass 2): " + ", ".join(f"{u} {x:+.1f}" for u, x in zip(U, a)))
    S = {h: fit(A[:, :, i]) for i, h in enumerate(WC.HS)}; print("   single layers, m / G: " + ", ".join(f"{h / 1e3:.0f} km {x.G()[0]:+.2f} / {x.G()[1]:.0f}" for h, x in S.items())); r = np.mean([S[1e4].G(b)[1] > S[4e3].G(b)[1] for b in B])
    print(f"   G at 10 km above G at 4 km in {100 * r:.1f}% of night bootstraps ({'at least' if r >= .95 else 'below'} 95%)\n   without the horizontal term: m {f.G(axis=False)[0]:+.3f}, G {f.G(axis=False)[1]:.0f}")
    lo = [f.G(np.delete(f.I, i)) for i in f.I]; j = int(np.argmin([x[1] for x in lo])); print(f"   one night left out: m {min(x[0] for x in lo):+.3f} to {max(x[0] for x in lo):+.3f}, G {lo[j][1]:.0f} (without {U[j]}) to {max(x[1] for x in lo):.0f}")
    hy = [np.array([i for i, u in enumerate(U) if (4 <= int(u[4:6]) <= 9) == s], int) for s in (True, False)]; print(f"   permutations within half-years ({len(hy[0])} nights April-September, {len(hy[1])} October-March): p = {f.p(rng_half, 100000, [g for g in hy if len(g)]):.2e}")
    x = fit(P, F >= 10); print(f"   band from 10 Hz: m {x.G()[0]:+.3f}, G {x.G()[1]:.0f}, p {x.p(rng_half, 100000):.1e}"); k = t0 >= 5; x = fit(P, k=k); print(f"   without the {int((~k).sum())} sections that begin less than 5 s after the true opening: m {x.G()[0]:+.3f}, G {x.G()[1]:.0f}, p {x.p(rng_half, 100000):.1e}")
    r = logP - np.array([SLOPES[0] * np.log10(t["g"]["X"]) + SLOPES[1] * np.log10(t["g"]["beam10"] / t["g"]["X"]) for t in T]); u = np.array([np.nanmean(r[iN == i]) if np.isfinite(r[iN == i]).any() else np.nan for i in f.I])
    print("   one common size of the horizontal term times the night's wobble power: " + (f"m {f.common(10 ** (u - u.mean()))[0]:+.3f}, G {f.common(10 ** (u - u.mean()))[1]:.0f}" if np.isfinite(u).all() else "no wobble power in this file") + f"; one common size: m {f.common(np.ones(n))[0]:+.3f}, G {f.common(np.ones(n))[1]:.0f}")
    return dict(tag=tag, nights=U, m=m, sd=sd, G=G, p=p, verdict=verdict, second=second, neg=neg, p2=p2, mn=mn, axis=a, N=f.Np, D=f.Dp)


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("tag", choices=list(SAMPLES)); ap.add_argument("--stage", choices=("hours", "sections", "test"), required=True); ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--complete-nights-only", action="store_true"); ap.add_argument("--rehearse", default=""); ap.add_argument("--power", default=""); a = ap.parse_args()
    if a.stage == "hours": print(" ".join(sorted({h for v in night_hours(D / SAMPLES[a.tag]["cand"]).values() for h in v}))); return
    result = D / f"wind2_result_{a.tag}{'_rehearsal' if a.rehearse else ''}.pkl"
    if result.exists() and a.stage == "test" and a.tag == "wind2": sys.exit(f"{result.name} exists: the test is run once")
    if a.stage == "sections" and not a.rehearse: sections(a.tag, a.workers, a.complete_nights_only)
    if a.stage == "test":
        out = test(from_first(a.tag, a.rehearse, a.power) if a.rehearse else pickle.load(open(D / f"wind2_sections_{a.tag}.pkl", "rb")), a.workers, a.tag != "wind2")
        if out: pickle.dump(out, open(result, "wb"))


if __name__ == "__main__":
    main()
