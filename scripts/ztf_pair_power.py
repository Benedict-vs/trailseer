"""How sensitive would the two-satellite test be on the candidate pairs of data/ztf/pair_candidates.csv? (design calculation)
Each pair is simulated with real wobble series (data/ztf/simul_series.pkl, cut and joined at random) in its predicted geometry:
time on the detector of each satellite, overlap, angle between the tracks. Common motion of share F is injected as in
ztf_simul_common_motion.py (isotropic, unknown lag within +-0.5 s per pair, search +-1.5 s). Statistic per pair: best Z over the
lag. Combined: plain sum (as in the existing test) and a sum weighted by each pair's expected response.
First the simulator is checked on the eight analysed pairs against the real test's own numbers.
  python scripts/ztf_pair_power.py [band_lo band_hi]"""
import csv, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; BAND = ([x for x in sys.argv[1:] if x.replace(".", "").isdigit()] + ["45", "90"])[:2]; sys.argv = [sys.argv[0], "--band", *BAND]   # workers re-import this module with the patched argv; sys.path[:0] = [str(ROOT / "scripts")]
import ztf_simul_common_motion as CM  # noqa: E402

G = CM.G; POOL = [d["z"] for d in CM.D]; FS = (0.1, 0.15, 0.2, 0.3); N0, N1 = 300, 150
SEEN = [(2.4, 1.0), (1.4, .93), (1.0, .92), (7.1, .93), (1.4, .40), (2.7, .92), (4.7, .71), (2.9, .88)]      # realised overlap [s], |n1.n2| of the analysed pairs


def series(n: int, rng) -> np.ndarray:
    s = np.zeros(0)
    while len(s) < n + 1: x = POOL[rng.integers(len(POOL))]; s = np.concatenate([s, (x[::-1] if rng.random() < .5 else x) * rng.choice([-1, 1])])
    i = rng.integers(0, len(s) - n); return s[i:i + n]


def pair(a: tuple) -> dict:
    k, on_a, on_b, ov, w = a; rng = np.random.default_rng([20261224, k]); na, nb = int(on_a / G), int(on_b / G); tb = on_a - ov; nA = np.array([1., 0.]); nB = np.array([w, np.sqrt(max(1 - w * w, 0.))]) * rng.choice([-1, 1])
    out = {0.: np.array([CM.curve([(0., series(na, rng), nA)], [(tb, series(nb, rng), nB)])[0].max() for _ in range(N0)])}
    lo, hi = -3., max(on_a, tb + on_b) + 3.; n = int((hi - lo) / G); f = np.fft.rfftfreq(n, G); ok = (f >= CM.BAND[0]) & (f <= CM.BAND[1])
    for F in FS:
        z = []
        for _ in range(N1):
            c = np.array([np.fft.irfft(ok * (rng.standard_normal(len(f)) + 1j * rng.standard_normal(len(f))), n) for _ in range(2)]); c /= c.std(axis=1, keepdims=True); sh = rng.uniform(-.5, .5)
            add = lambda t0, x, nv, s: np.sqrt(1 - F) * x + np.sqrt(F) * (nv @ c[:, int((t0 + s - lo) / G):][:, :len(x)])
            z.append(CM.curve([(0., add(0., series(na, rng), nA, 0.), nA)], [(tb, add(tb, series(nb, rng), nB, sh), nB)])[0].max())
        out[F] = np.array(z)
    return out


def programme(R: list[dict], y: float, rng, reps: int = 4000) -> dict:
    """Detection power (one-sided 5%) and the smallest F excluded at 95% when nothing is there, for a random share y of the pairs."""
    res = {}
    for lab, wt in (("plain sum", np.ones(len(R))), ("weighted sum", np.array([max(r[0.2].mean() - r[0.].mean(), 0) / r[0.].var() for r in R]))):
        keep = rng.random((reps, len(R))) < y; T = {F: (keep * wt * np.array([rng.choice(r[F], reps) for r in R]).T).sum(1) for F in (0., *FS)}; mu = (keep * wt * np.array([r[0.].mean() for r in R])).sum(1)
        d = {F: T[F] - mu for F in T}; q = np.percentile(d[0.], 95); res[lab] = ({F: float(np.mean(d[F] > q)) for F in FS}, {F: float(np.mean(d[F] <= np.median(d[0.]))) for F in FS})
    return res


if __name__ == "__main__":
    P = [r for r in csv.DictReader(open(ROOT / "data/ztf/pair_candidates.csv")) if r["seen"] == "False" and float(r["overlap_s"]) >= 1.0]
    J = [(i, float(r["on_a"]), float(r["on_b"]), float(r["overlap_s"]), float(r["w"])) for i, r in enumerate(P)]; K = [(1000 + i, ov + .6, ov + .6, ov, w) for i, (ov, w) in enumerate(SEEN)]
    with ProcessPoolExecutor(2) as ex: RS = list(ex.map(pair, K)); R = list(ex.map(pair, J, chunksize=4))
    rng = np.random.default_rng(3); s = lambda F: sum(rng.choice(r[F], 4000) for r in RS)
    print(f"band {CM.BAND} Hz. Check on the eight analysed pairs (simplified geometry): sum of best Z, no common motion {s(0.).mean():.1f} +- {s(0.).std():.1f}; F = 0.2: {s(.2).mean():.1f}; F = 0.3: {s(.3).mean():.1f} +- {s(.3).std():.1f}   (the real test: see data/ztf/simul_45_90Hz.log or simul_common_motion.log)")
    a = programme(RS, 1.0, rng); print("   eight analysed pairs: " + "; ".join(f"{k}: power {v[0]}, P(excluded | nothing there) {v[1]}" for k, v in a.items()))
    print(f"{len(P)} candidate pairs with overlap >= 1 s (not yet analysed)")
    for y in (0.3, 0.5, 0.7):
        a = programme(R, y, rng); print(f"   share of pairs that turn out usable {y}: " + "; ".join(f"{k}: power {{F: chance of detection}} {a[k][0]}, chance to exclude F if nothing is there {a[k][1]}" for k in a))
