#!/usr/bin/env python
"""Table 'What the seen nights show' of docs/prereg_wind_test_2.md: the statistic of the second wind test on the 28 seen nights (exploratory; the statistic was chosen on them).
Profile of a section: the public ERA5 profile of its night nearest in time; under another night's wind: that night's evening or morning profile (the only one, if there is one).

usage: ztf_wind_test_2_seen.py --sections new=FILE conf=FILE first=FILE [--workers 12]          FILE: result files of ztf_wind_sign_test.py"""
import argparse
import pickle
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import ztf_wind_test_2 as T2
from ztf_wind_test_2 import WC

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--sections", nargs="+", required=True); ap.add_argument("--workers", type=int, default=12); a = ap.parse_args(); q, w, Fq, g, night, hour, lab = [], [], [], [], [], [], []
    for x in a.sections:
        l, f = x.split("="); r = pickle.load(open(f, "rb")); q.append(r["q"]); w.append(r["w"]); Fq.append(r["Fq"]); g += r["g"]; night += [k[0][:8] for k in r["keys"]]; hour += [float(k[0][8:14]) / 1e6 * 24 for k in r["keys"]]; lab += [l] * len(r["keys"])
    q, w, Fq, night, lab = np.concatenate(q), np.concatenate(w), np.concatenate(Fq), np.array(night), np.array(lab); U = [n for n in np.unique(night) if (night == n).sum() >= T2.MIN_PER_NIGHT]; k = np.isin(night, U)
    prof = {(n, p): T2.profile(min(T2.ERA5.glob(f"era5_{n}_*.npz"), key=lambda f: abs(int(f.stem[-2:]) - h)).stem[5:]) for n in U for p, h in ((0, 3), (1, 12))}; ix = np.flatnonzero(k)
    with ProcessPoolExecutor(a.workers) as ex: A = np.array(list(ex.map(T2._pred, [(g[i], [prof[n, int(hour[i] >= 8)] for n in U]) for i in ix], chunksize=8))) * Fq[ix][:, None, None, None]
    q, w, c, iN, lab = q[ix][:, T2.BAND], w[ix][:, T2.BAND], T2.axis_column([g[i] for i in ix])[:, T2.BAND], np.searchsorted(U, night[ix]), lab[ix]; n = len(U); rng = np.random.default_rng(1); print(f"{n} nights with at least {T2.MIN_PER_NIGHT} sections, {len(ix)} sections")
    ih = [int(np.argmin(np.abs(WC.HS - h))) for h in T2.HEIGHTS]; F = {}
    for name, P in [(f"{h / 1e3:.0f} km", A[:, :, i]) for i, h in enumerate(WC.HS)] + [("mean of 6, 8, 10 km", A[:, :, ih].mean(2))]:
        f = F[name] = T2.Fit(q, w, P[:, :, T2.BAND], c, iN, n); m, G = f.G(); sd = np.std([f.G(rng.integers(0, n, n))[0] for _ in range(2000)]); s = ", ".join(f"{l} {f.G(np.unique(iN[lab == l]))[0]:+.2f}" for l in dict.fromkeys(lab)); print(f"   {name:20s} m {m:+.3f} +- {sd:.3f}, G {G:.0f}, m > 0 on {(np.diag(f.Np) > 0).sum()} of {n}; {s}")
    print(f"   permutations, mean of 6, 8, 10 km: p = {f.p(rng, 1000000):.1e} (1000000)"); B = rng.integers(0, n, (4000, n))
    for x, y in (("10 km", "4 km"), ("10 km", "6 km"), ("10 km", "14 km")): print(f"   G at {x} above G at {y} in {100 * np.mean([F[x].G(b)[1] > F[y].G(b)[1] for b in B]):.1f}% of night bootstraps")
