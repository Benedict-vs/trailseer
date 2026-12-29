"""Population statistics of the satellite offsets (docs/spec_satellite_positions.md). Exploratory; reads satpos_quadrants.csv and
satpos_ends.csv. Run from the repo root:  python scripts/ztf_satpos_population.py [--alt]   (--alt: other element sets, slower)"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
RNG = np.random.default_rng(20261229)
mad = lambda x: 1.4826 * np.median(np.abs(np.asarray(x) - np.median(x)))


def load(f: str) -> list[dict]:
    out = []
    for r in csv.DictReader(open(ROOT / "data/ztf" / f)):
        for k, v in r.items():
            if k not in ("sample", "pass_id", "night", "name", "end", "filt"):
                r[k] = float(v) if v not in ("", "None") else np.nan
        out.append(r)
    return out


def passes(Q: list[dict]) -> list[dict]:
    by = defaultdict(list)
    for q in Q:
        by[q["pass_id"]].append(q)
    out = []
    for v in by.values():
        p = dict(v[0]); p["nq"] = len(v)
        for k in ("off", "rho_km", "t_mid", "n_R", "n_T", "n_W", "a_R", "a_T", "a_W", "z", "rate", "vsite_n", "vsat"):
            p[k] = float(np.median([q[k] for q in v]))
        p["quads"] = v
        out.append(p)
    return out


def huber(X: np.ndarray, y: np.ndarray, n: int = 40) -> np.ndarray:
    w = np.ones(len(y))
    for _ in range(n):
        b = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0]
        r = y - X @ b; s = mad(r)
        w = np.sqrt(np.minimum(1, 1.345 * s / np.maximum(np.abs(r), 1e-9)))
    return b


def boot(rows: list[dict], fn, n: int = 1000) -> np.ndarray:
    by = defaultdict(list)
    for r in rows:
        by[r["night"]].append(r)
    N = list(by.values())
    return np.array([fn([r for k in RNG.integers(0, len(N), len(N)) for r in N[k]]) for _ in range(n)])


def main() -> None:
    Q, E = load("satpos_quadrants.csv"), load("satpos_ends.csv")
    Pp = passes(Q); per = {p["pass_id"]: p for p in Pp}
    m = lambda p: p["off"] * p["rho_km"] * 1e3 / 206264.806
    print(f"{len(Q)} quadrants, {len(Pp)} passes, {len({p['night'] for p in Pp})} nights")

    print("\n1. WITHIN A PASS (>= 4 quadrants): offsets about a straight line in time")
    res, resm, dof = [], [], 0
    for p in Pp:
        if p["nq"] < 4:
            continue
        t = np.array([q["t_mid"] for q in p["quads"]]); y = np.array([q["off"] for q in p["quads"]])
        c = np.polyfit(t - t.mean(), y, 1); r = (y - np.polyval(c, t - t.mean())) * np.sqrt(len(t) / (len(t) - 2))
        res += list(r); resm += list(r * p["rho_km"] * 1e3 / 206264.806)
    print(f"   {len(res)} quadrants: robust scatter {mad(res):.3f}\" ({mad(resm):.2f} m), rms {np.std(res):.3f}\"")

    print("\n2. OFFSET ACROSS THE MOTION, all passes")
    o = np.array([p["off"] for p in Pp]); om = np.array([m(p) for p in Pp])
    print(f"   offset [\"]: median {np.median(o):+.1f}, robust scatter {mad(o):.1f}, 95% of |offset| below {np.percentile(abs(o), 95):.0f}; "
          f"[m]: median |offset| {np.median(abs(om)):.0f}, robust scatter {mad(om):.0f}, 95% below {np.percentile(abs(om), 95):.0f}")
    old = np.array([p["old_off"] for p in Pp])
    print(f"   check against the line the download step used: difference median {np.median(o - old):+.2f}\", scatter {mad(o - old):.2f}\"")

    print("\n3. SHUTTER ENDS")
    for lab in ("open", "close"):
        v = [e for e in E if e["end"] == lab]; d = np.array([e["dt"] for e in v])
        b = boot(v, lambda L: np.median([e["dt"] for e in L]))
        print(f"   {lab:5s} {len(v):3d}: satellite time minus header: median {np.median(d):+.3f} +- {b.std():.3f} s, robust scatter {mad(d):.3f}, "
              f"quartiles {np.percentile(d, 25):+.3f} {np.percentile(d, 75):+.3f}; width {np.median([e['width'] for e in v]) * 1e3:.0f} ms")
    # same satellite, two ends within 10 min
    pairs = []
    for i, a in enumerate(E):
        for b_ in E[i + 1:]:
            if a["norad"] == b_["norad"] and abs(a["jd"] - b_["jd"]) * 1440 < 10:
                pairs.append((a, b_)); print(f"      {a['name']} {a['night']}: {a['end']} {a['dt']:+.3f}, {b_['end']} {b_['dt']:+.3f} ({abs(a['jd'] - b_['jd']) * 86400:.0f} s apart; ccd {a['ccd']:.0f}/{b_['ccd']:.0f})")

    print("\n4. MEAN DISPLACEMENT FROM THE LINE OFFSETS (radial, in-track, cross-track [km]; Huber, night bootstrap)")
    def fit(L):
        X = np.array([[p["n_R"], p["n_T"], p["n_W"]] for p in L]); return huber(X, np.array([p["off"] for p in L]))
    b = fit(Pp); s = boot(Pp, fit, 400).std(0)
    print(f"   R {b[0]:+.3f} +- {s[0]:.3f}, T {b[1]:+.3f} +- {s[1]:.3f}, W {b[2]:+.3f} +- {s[2]:.3f} km;  T as a lead in time: {b[1] / 7.6:+.3f} +- {s[1] / 7.6:.3f} s")
    print("   rms partial derivatives [\"/km]:", {k: round(float(np.sqrt(np.mean([p[k] ** 2 for p in Pp]))), 1) for k in ("n_R", "n_T", "n_W")})

    print("\n5. ENDS AGAINST LINE OFFSETS, pass by pass: off = n_T v (dt - clock) + n_R R + n_W W")
    ep = {}
    for e in E:
        ep.setdefault(e["pass_id"], []).append(e)
    L = [dict(per[k], dt=np.mean([e["dt"] for e in v])) for k, v in ep.items()]
    def fit2(L):
        X = np.array([[p["n_T"] * p["vsat"] / 1e3 * p["dt"], p["n_T"] * p["vsat"] / 1e3, p["n_R"], p["n_W"]] for p in L])
        b = huber(X, np.array([p["off"] for p in L])); return np.array([b[0], -b[1], b[2], b[3]])
    b = fit2(L); s = boot(L, fit2, 400).std(0)
    print(f"   {len(L)} passes: slope on dt {b[0]:+.2f} +- {s[0]:.2f} (1 = in-track orbit error), slope x clock {b[1]:+.3f} +- {s[1]:.3f} s, R {b[2]:+.3f} +- {s[2]:.3f}, W {b[3]:+.3f} +- {s[3]:.3f} km")

    print("\n6. AGE OF THE ELEMENTS (days, observation minus epoch)")
    a = np.array([p["age_d"] for p in Pp])
    for lo, hi in ((-9, -.25), (-.25, -.1), (-.1, 0), (0, .1), (.1, .25), (.25, .6), (.6, 9)):
        k = (a >= lo) & (a < hi); kk = [e["dt"] for e in E if lo <= e["age_d"] < hi]
        if k.sum():
            print(f"   {lo:+.2f} .. {hi:+.2f}: {k.sum():3d} passes, across: median |offset| {np.median(abs(om[k])):4.0f} m;  ends {len(kk):3d}: median {np.median(kk) if kk else np.nan:+.2f} s, scatter {mad(kk) if len(kk) > 3 else np.nan:.2f} s")


if __name__ == "__main__":
    main()
