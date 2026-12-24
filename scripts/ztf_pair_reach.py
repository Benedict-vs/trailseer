"""Reach of the two-satellite test on the planned pairs (design calculation; no observed correlation of new pairs is involved).
The REAL test's machinery (ztf_simul_common_motion: surrogate series from other exposures, injection with an unknown lag of up to
1 s, search over +-1.5 s, sum of best Z) is run on synthetic geometry: each planned satellite's quadrant timeline from
data/ztf/pair_plan.pkl, with quadrants and passes switched on at random with the yields of the earlier fetches.
Check: the same synthesis for the 8 analysed exposures, from their quadrants on disk, against the real test's own numbers.
  python scripts/ztf_pair_reach.py [band_lo band_hi]"""
import csv, glob, pickle, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"; BAND = ([x for x in sys.argv[1:] if x.replace(".", "").isdigit()] + ["45", "90"])[:2]; sys.argv = [sys.argv[0], "--band", *BAND]; sys.path[:0] = [str(ROOT / "scripts")]
import ztf_simul_common_motion as CM  # noqa: E402

G = CM.G; FS = (0.15, 0.2, 0.25, 0.3, 0.4); N0, N1, K = 60, 40, 6
P_PASS, P_Q = 0.57, 0.70                 # new Starlink pass has a usable streak; quadrant usable given that (0.7^2 = 0.49 = realised share of the analysed pairs)
SEEN8 = [("20220920517870", "STARLINK-4479", "STARLINK-4484"), ("20221014100926", "STARLINK-4287", "STARLINK-4342"), ("20221014521123", "STARLINK-1265", "STARLINK-4324"), ("20221015095532", "STARLINK-3722", "STARLINK-4323"),
         ("20221015108322", "STARLINK-4264", "STARLINK-5050"), ("20221106092014", "STARLINK-3843", "STARLINK-4344"), ("20221106093912", "STARLINK-1509", "ONEWEB-0267"), ("20221107086840", "STARLINK-4347", "STARLINK-4665")]


def segs(qs: list, prob, rng) -> list:
    """Quadrant series of one satellite: (start time, placeholder series of the right length, sky normal)."""
    out = []
    for t0, t1, n, p in qs:
        m = int((t1 - t0 - 0.06) / G)
        if m * G >= 0.4 and rng.random() < p * prob: out.append((t0, np.zeros(m), np.asarray(n) * rng.choice([-1, 1])))
    return out


def job(a: tuple) -> dict | None:
    k, qa, qb, pa, pb = a; rng = np.random.default_rng([20261225, k]); res = []
    for _ in range(K if (pa < 1 or pb < 1 or any(q[3] < 1 for q in qa + qb)) else 1):
        ua, ub = rng.random() < pa, rng.random() < pb; A, B = segs(qa, ua, rng), segs(qb, ub, rng)
        if not A or not B: res.append(None); continue
        z0 = CM.curve(CM.surrogate(A, "x", rng), CM.surrogate(B, "x", rng))
        if z0[2][np.abs(CM.KS * G) < .05].max() == 0: res.append(None); continue
        r = {0.: np.array([CM.curve(CM.surrogate(A, "x", rng), CM.surrogate(B, "x", rng))[0].max() for _ in range(N0)])}
        for F in FS: r[F] = np.array([CM.injected(A, B, F, "x", rng)[0].max() for _ in range(N1)])
        res.append(r)
    return res


def programme(R: list, rng, reps: int = 3000) -> tuple[dict, dict, float]:
    T = {F: np.zeros(reps) for F in (0., *FS)}; mu = np.zeros(reps); npair = np.zeros(reps)
    for res in R:
        k = rng.integers(0, len(res), reps)
        for j, r in enumerate(res):
            m = k == j
            if r is None or not m.any(): continue
            npair[m] += 1; mu[m] += r[0.].mean()
            for F in T: T[F][m] += rng.choice(r[F], m.sum())
    d = {F: T[F] - mu for F in T}; q = np.percentile(d[0.], 95); return {F: float(np.mean(d[F] > q)) for F in FS}, {F: float(np.mean(d[F] <= np.median(d[0.]))) for F in FS}, float(np.mean(npair))


if __name__ == "__main__":
    P = pickle.load(open(D / "pair_plan.pkl", "rb")); EX = {e["ff"]: e for e in P["E"]}; st = P["status"]; quad = {}
    for q in glob.glob(str(D / "v2_quadrants_*.csv")):
        for r in csv.DictReader(open(q)): quad[r["pass_id"], int(r["ccd"]), int(r["qid"])] = r["usable"] == "True" and not r["error"]
    J = []
    for i, p in enumerate(x for x in P["pairs"] if x.get("chosen")):
        row = []
        for s in (p["a"], p["b"]):
            known = st.get((p["ff"], s)) == "usable"; qs = []
            for q in EX[p["ff"]]["sats"][s]:
                k = quad.get((f"{p['ff']}_{s}", q["ccd"], q["qid"])); qs.append((q["t0"], q["t1"], q["n"], 0. if q["clash"] else (1. if k else 0.) if k is not None else P_Q))
            row += [qs, 1.0 if known else P_PASS]
        J.append((i, row[0], row[2], row[1], row[3]))
    # the 8 analysed pairs from their usable quadrants on disk
    seg8 = {}
    for m in glob.glob(str(D / "manifest_*.csv")):
        for r in csv.DictReader(open(m)):
            if r.get("pass_id") and quad.get((r["pass_id"], int(r["ccd"]), int(r["qid"]))) and r.get("t_in_s"): seg8.setdefault(tuple(r["pass_id"].split("_", 1)), {})[(r["ccd"], r["qid"])] = (float(r["t_in_s"]), float(r["t_out_s"]), (1., 0.), 1.)
    J8 = [(1000 + i, list(seg8[ff, a].values()), list(seg8[ff, b].values()), 1., 1.) for i, (ff, a, b) in enumerate(SEEN8)]
    with ProcessPoolExecutor(3) as ex: R8 = list(ex.map(job, J8)); R = list(ex.map(job, J, chunksize=2))
    rng = np.random.default_rng(4); s = lambda F: sum(rng.choice(r[0][F], 3000) for r in R8 if r[0] is not None)
    print(f"band {CM.BAND} Hz. CHECK, the 8 analysed pairs with synthetic geometry (all normals parallel): sum of best Z without common motion {s(0.).mean():.1f} +- {s(0.).std():.1f}; share 0.2: {s(.2).mean():.1f}; 0.3: {s(.3).mean():.1f} +- {s(.3).std():.1f}")
    ch = [x for x in P["pairs"] if x.get("chosen")]; both = [r for r, x in zip(R, ch) if x["status_a"] == x["status_b"] == "usable"]; one = [r for r, x in zip(R, ch) if {x["status_a"], x["status_b"]} == {"usable", "new"}]
    for lab, RR in (("the 8 analysed pairs", R8), ("new pairs with both satellites known to be bright (10)", both), ("those + pairs with one known bright (16)", both + one), ("all planned new pairs (36)", R), ("10 known-bright pairs + the 8 analysed", both + R8), ("all planned new pairs + the 8 analysed", R + R8)):
        pw, ex_, n = programme(RR, rng); print(f"{lab}: {n:.1f} pairs realised on average\n   chance to detect a common share (5% false alarms): " + ", ".join(f"{F}: {v:.2f}" for F, v in pw.items()) + "\n   chance that such a share would be excluded if nothing is there: " + ", ".join(f"{F}: {1 - v if False else v:.2f}" for F, v in ex_.items()))
