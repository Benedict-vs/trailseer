"""Measured passes against ALL element sets of the same satellite within +-6 days: how the error grows with the age of the
elements. Exploratory. Uses small displacements between two predicted tracks (error < 0.1" for the offsets seen here).
Run from the repo root:  python scripts/ztf_satpos_epochs.py  -> data/ztf/satpos_epochs.csv"""
import csv
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import orbits, satpos as P  # noqa: E402
import ztf_satpos_population as A  # noqa: E402

DAYS = 6.0


def one(a) -> list[dict]:
    warnings.simplefilter("ignore")
    p, tle0, sets, dts = a
    t0 = Time(p["jd_open"], format="jd", scale="utc")
    g = p["t_mid"] + np.array([-0.05, 0.0, 0.05])
    T0 = P.track(tle0, t0, g); e, n, rate = P.left_normal(T0, g[1])
    out = []
    for ep, l1, l2 in sets:
        try:
            T = P.track((l1, l2), t0, g)
        except RuntimeError:
            continue
        du = T.u[1] - T0.u[1]
        lead = float(du @ e) / rate            # s by which this set runs ahead of the reference set
        R, Tt, W = T0.rtn(); dr = T.r[1] - T0.r[1]
        out.append(dict(pass_id=p["pass_id"], night=p["night"], norad=p["norad"], age_d=p["jd_open"] - ep, off=p["off"] - float(du @ n) * P.ASEC,
                        off_m=(p["off"] - float(du @ n) * P.ASEC) * p["rho_km"] * 1e3 / P.ASEC, dt=(np.mean(dts) - lead) if dts else np.nan,
                        dT_km=float(dr @ Tt[1]) / 1e3, dR_km=float(dr @ R[1]) / 1e3, dW_km=float(dr @ W[1]) / 1e3))
    return out


def main() -> None:
    Pp = A.passes(A.load("satpos_quadrants.csv")); E = A.load("satpos_ends.csv")
    dts = {}
    for e in E:
        dts.setdefault(e["pass_id"], []).append(e["dt"])
    store = orbits.TLEStore.default(keep={int(p["norad"]) for p in Pp})
    jobs = []
    for p in Pp:
        s = store.sets[int(p["norad"])]
        near = min(s, key=lambda x: abs(x[0] - p["jd_open"]))
        uniq = {round(x[0], 5): x for x in s if abs(x[0] - p["jd_open"]) < DAYS}
        jobs.append((p, None, list(uniq.values()), dts.get(p["pass_id"], []), near))
    import pickle
    ref = {}
    for f in ("satpos_raw_windsign.pkl", "satpos_raw_conf.pkl"):
        for r in pickle.load(open(ROOT / "data/ztf" / f, "rb")):
            ref[r["pass_id"]] = r["tle"]
    jobs = [(p, ref[p["pass_id"]], u, d) for p, _, u, d, _ in jobs]
    with ProcessPoolExecutor(12) as ex:
        rows = [r for v in ex.map(one, jobs, chunksize=4) for r in v]
    with open(ROOT / "data/ztf/satpos_epochs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    a = np.array([r["age_d"] for r in rows]); om = np.array([r["off_m"] for r in rows]); dt = np.array([r["dt"] for r in rows])
    print(f"{len(rows)} (pass, element set) pairs, {len(Pp)} passes")
    for lo, hi in ((-6, -3), (-3, -1.5), (-1.5, -.75), (-.75, -.35), (-.35, 0), (0, .35), (.35, .75), (.75, 1.5), (1.5, 3), (3, 6)):
        k = (a >= lo) & (a < hi); d = dt[k & np.isfinite(dt)]
        if k.sum() > 3:
            print(f"  age {lo:+.2f} .. {hi:+.2f} d: {k.sum():5d} pairs, across: median |offset| {np.median(abs(om[k])):5.0f} m; ends {len(d):4d}: median {np.median(d) if len(d) else np.nan:+.2f} s, scatter {A.mad(d) if len(d) else np.nan:.2f} s")


if __name__ == "__main__":
    main()
