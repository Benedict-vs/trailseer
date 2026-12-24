"""Tables of docs/noise_floor.md from data/ztf/noise_floor.csv (written by ztf_noise_floor.py): extra white floor of real streaks
against the angle to the pixel rows, by sample, and a joint log-linear fit with pass-bootstrap errors."""
import csv, sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    R = list(csv.DictReader(open(ROOT / "data/ztf/noise_floor.csv"))); f = lambda r, k: float(r[k]) if r[k] not in ("", "nan") else np.nan; A = lambda k: np.array([f(r, k) for r in R])
    S = np.array([r["set"][:4] for r in R]); th = A("angle") % 180; a = np.minimum(th % 90, 90 - th % 90); e = A("W") - A("Wt"); ratio = A("W") / A("Wt"); pid = np.array([r["pass_id"] for r in R])
    print(f"{len(R)} quadrants; real / synthetic floor median {np.median(ratio):.2f}; extra floor median {np.median(e):.2e} arcsec^2/Hz; share with a negative extra floor {np.mean(e <= 0):.3f}")
    for s in ("SL19", "SL22", "OW"):
        print(f"   {s}: " + "; ".join(f"{lo}-{hi} deg: n {m.sum()}, ratio {np.median(ratio[m]):.2f}, extra {np.median(e[m]):.1e}" for lo, hi in ((0, 5), (5, 10), (10, 20), (20, 30), (30, 46)) if (m := (S == s) & (a >= lo) & (a < hi)).sum() > 4))
    X = np.c_[np.log10(A("amp")), np.log10(A("sig")), np.log10(A("dt")), np.sin(np.radians(2 * a)), np.log10(A("wob"))]; names = ("brightness", "blur", "time per px", "sin 2a", "wobble level")
    for s in ("SL19", "SL22", "OW"):
        g = (S == s) & (e > 0) & np.isfinite(X).all(1); B = np.c_[np.ones(g.sum()), X[g] - X[g].mean(0)]; y = np.log10(e[g]); b = np.linalg.lstsq(B, y, rcond=None)[0]; U = np.unique(pid[g]); ix = [np.flatnonzero(pid[g] == u) for u in U]; rng = np.random.default_rng(0); bs = []
        for _ in range(300): i = np.concatenate([ix[k] for k in rng.integers(0, len(U), len(U))]); bs.append(np.linalg.lstsq(B[i], y[i], rcond=None)[0])
        print(f"   {s} ({g.sum()} quadrants, {len(U)} passes): log extra floor = " + ", ".join(f"{n} {c:+.2f}±{d:.2f}" for n, c, d in zip(names, b[1:], np.std(bs, 0)[1:])))
