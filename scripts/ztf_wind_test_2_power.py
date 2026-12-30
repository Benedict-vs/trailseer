#!/usr/bin/env python
"""Power of the second wind test for its own nights, winds and candidate numbers (docs/prereg_wind_test_2.md).

Every planned night borrows a seen night at random: geometry, weights and residuals of its sections (measured minus MSEEN times the own-wind prediction, so
the horizontal term and the scatter between nights stay in), and gets s x MSEEN x the prediction of its own planned winds (evening and morning profile).
Number of passes: each candidate gives a pass with at least one analysed section with probability YIELD[quadrants] (first test: 129 of 402 candidates with all
quadrants, 112 with one), at most as many as 25 fetched passes give. Passes are drawn without repetition from a seen night that has enough of them.
Then the test's own statistic, 15-70 Hz, 2000 permutations.

usage: ztf_wind_test_2_power.py --tag wind2 --sections new=FILE conf=FILE first=FILE [--quadrants 1|9] [--trials 300] [--workers 12]
       FILE: result files of ztf_wind_sign_test.py (q, w, Fq, g, keys, nights); profiles from data/cache/era5_public, those of the seen nights as well"""
import argparse
import csv
import pickle
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import ztf_wind_test_2 as T2
from ztf_wind_test_2 import WC

MSEEN, YIELD, FETCHED, CAP = 0.37, {1: 0.28, 9: 0.32}, 0.43, 25
SIG = (("as seen", 1.0, 0.), ("half", .5, 0.), ("quarter", .25, 0.), ("none", 0., 0.), ("as seen, 60% scatter between nights", 1., .6), ("half, 60% scatter", .5, .6), ("full size, random sign per night", 1., -1.),
       ("SEASONAL, size as seen but the mean wind of the half-year instead of the night's own", 1., None))


def pred(a: tuple) -> np.ndarray:
    g, prof = a; ih = [int(np.argmin(np.abs(WC.HS - h))) for h in T2.HEIGHTS]; return T2._pred((g, prof))[:, ih].mean(1)[:, T2.BAND].astype(np.float32)


def trials(a: tuple) -> tuple[dict, list, list]:
    seed, n_tr, nc, quad = a; rng = np.random.default_rng(seed); n = len(nc); hit = {s[0]: [] for s in SIG}; ns = []; second = []
    for _ in range(n_tr):
        pick, iN = [], []
        for i in range(n):
            k = min(rng.binomial(nc[i], YIELD[quad]), rng.binomial(CAP, YIELD[quad] / FETCHED)); src = [b for b in SRC if len(PASS[b]) >= k] or [max(SRC, key=lambda b: len(PASS[b]))]; b = src[rng.integers(len(src))]
            s = np.concatenate([rng.permutation(PASS[b][j])[:quad] for j in rng.permutation(len(PASS[b]))[:k]]) if k else np.zeros(0, int)
            if len(s) >= T2.MIN_PER_NIGHT: pick.append(s); iN.append(np.full(len(s), i))
        s, i0 = np.concatenate(pick), np.concatenate(iN); U, iN = np.unique(i0, return_inverse=True); ns.append(len(s)); own = V[s, i0]
        e = rng.standard_normal(n); z = rng.choice([-1, 1], n)
        for lab, size, sc in SIG:
            f = np.full(len(s), size) if sc is None else size * (z if sc < 0 else 1 + sc * e)[i0]; F = T2.Fit(RES[s] + MSEEN * f[:, None] * (own if sc is not None else VHALF[HALF[i0], s]), W[s], V[s][:, U], C[s], iN, len(U)); m = F.G()[0]; hit[lab].append(F.p(rng, 2000) if m > 0 else 1.)
            if lab == "as seen": second.append(int(((F.cy - m * F.C[F.I, F.I]) < 0).sum()) >= next(k for k in range(len(U) + 1) if T2.tail(len(U), k) <= T2.P2_CONFIRM))
    return hit, ns, second


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--tag", default="wind2"); ap.add_argument("--sections", nargs="+", required=True); ap.add_argument("--quadrants", type=int, default=9, choices=(1, 9)); ap.add_argument("--trials", type=int, default=300); ap.add_argument("--workers", type=int, default=12); ap.add_argument("--none-only", action="store_true", help="only the case without a signal (false alarms, many trials)"); a = ap.parse_args()
    if a.none_only: SIG = tuple(s for s in SIG if s[0] == "none")
    cand = T2.D / T2.SAMPLES[a.tag]["cand"]; H = T2.night_hours(cand); N = list(H); nc = Counter(r["filefracday"][:8] for r in csv.DictReader(open(cand))); planned = [[T2.profile(H[n][i]) for n in N] for i in (0, 1)]
    q, w, Fq, g, pid, own, part = [], [], [], [], [], [], []
    for x in a.sections:
        lab, f = x.split("="); r = pickle.load(open(f, "rb")); jd = [float(k[0][8:14]) / 1e6 * 24 for k in r["keys"]]
        for i, k in enumerate(r["keys"]):                                      # own profile: the public one nearest in time to the section
            n = k[0][:8]; have = sorted(T2.ERA5.glob(f"era5_{n}_*.npz"), key=lambda p: abs(int(p.stem[-2:]) - jd[i])); own.append(have[0].stem[5:]); part.append(int(jd[i] >= 8)); pid.append(k[0])
        q.append(r["q"]); w.append(r["w"]); Fq.append(r["Fq"]); g += r["g"]
    q, w, Fq = np.concatenate(q)[:, T2.BAND], np.concatenate(w)[:, T2.BAND], np.concatenate(Fq); prof = {k: T2.profile(k) for k in set(own)}
    with ProcessPoolExecutor(a.workers) as ex:
        V = np.array(list(ex.map(pred, [(x, planned[p]) for x, p in zip(g, part)], chunksize=16))) * Fq[:, None, None]; P0 = np.array(list(ex.map(pred, [(x, [prof[k]]) for x, k in zip(g, own)], chunksize=16)))[:, 0] * Fq[:, None]
    HALF = np.array([int(4 <= int(n[4:6]) <= 9) for n in N]); VHALF = np.array([V[:, HALF == h].mean(1) if (HALF == h).any() else V.mean(1) for h in (0, 1)])
    RES, W, C = q - MSEEN * P0, w, T2.axis_column(g)[:, T2.BAND]; pid = np.array(pid); PASS = {}
    for p in np.unique(pid): PASS.setdefault(p[:8], []).append(np.flatnonzero(pid == p))
    SRC = [n for n, v in PASS.items() if len(v) >= 6 and (a.quadrants == 1 or np.mean([len(x) for x in v]) > 1.5)]; ncan = [nc[n] for n in N]
    print(f"{len(N)} nights, {sum(ncan)} candidates; {'all' if a.quadrants > 1 else 'one'} quadrant(s) per pass; seen nights to borrow from: {len(SRC)}")
    with ProcessPoolExecutor(a.workers) as ex: R = list(ex.map(trials, [(100 + i, -(-a.trials // a.workers), ncan, a.quadrants) for i in range(a.workers)]))
    ns = np.concatenate([r[1] for r in R]); print(f"sections per test: median {np.median(ns):.0f}; trials {len(ns)}")
    for lab, *_ in SIG: v = np.concatenate([r[0][lab] for r in R]); print(f"   {lab}: p <= 0.001 in {100 * np.mean(v <= .001):.{1 if a.none_only else 0}f}%, p <= 0.01 in {100 * np.mean(v <= .01):.0f}%, p <= 0.05 in {100 * np.mean(v <= .05):.0f}%")
    if not a.none_only: print(f"   second claim confirmed (horizontal term as seen): {100 * np.mean(np.concatenate([r[2] for r in R])):.0f}%")
