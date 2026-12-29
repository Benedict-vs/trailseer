"""Mean pattern of the line offsets (post hoc, docs/spec_satellite_positions.md): displacement of the published orbits in orbit axes (radial, in-track,
cross-track) or in local axes at Palomar (east, north, up), an aberration term, and the ends against the line offsets on the same passes.
Run from the repo root: python scripts/ztf_satpos_displacement.py"""
import pickle
import sys
import warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import erfa
import numpy as np
from astropy import units as u
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
import ztf_satpos_population as A  # noqa: E402
from trailseer import satpos as P  # noqa: E402

CLOCK = {"early": -0.306, "late": -0.266}      # s, docs/prereg_gnss_clock.md, post hoc values until October / from November 2022


def geometry(a: tuple) -> tuple[float, float, float, float]:
    """Line offset ["] for 1 km displacement of the satellite to the east, north, up; projection of v_earth/c ["]."""
    warnings.simplefilter("ignore"); tle, jd, tm = a
    t0 = Time(jd, format="jd", scale="utc"); t = t0 + tm * u.s; g = tm + np.array([-0.05, 0, 0.05])
    T = P.track(tle, t0, g); _, n, _ = P.left_normal(T, tm); s = P.SITE.get_gcrs_posvel(t); r = s[0].xyz.to_value(u.m)
    up = P.SITE_UP.get_gcrs_posvel(t)[0].xyz.to_value(u.m) - r; up /= np.linalg.norm(up); e = s[1].xyz.to_value(u.m / u.s); e /= np.linalg.norm(e)
    b = np.array(erfa.epv00(t.tdb.jd1, t.tdb.jd2)[1]["v"]) * 149597870700 / 86400 / 299792458
    return (*(float(x @ n) * 1e3 / T.rho[1] * P.ASEC for x in (e, np.cross(up, e), up)), float(b @ n) * P.ASEC)


def main() -> None:
    Pp = A.passes(A.load("satpos_quadrants.csv")); E = A.load("satpos_ends.csv")
    tle = {r["pass_id"]: r["tle"] for f in ("windsign", "conf") for r in pickle.load(open(ROOT / f"data/ztf/satpos_raw_{f}.pkl", "rb"))}
    with ProcessPoolExecutor(8) as ex:
        for p, z in zip(Pp, ex.map(geometry, [(tle[p["pass_id"]], p["jd_open"], p["t_mid"]) for p in Pp], chunksize=16)):
            p["E"], p["N"], p["U"], p["ab"] = z
    def fit(keys, L, lag=None):
        return A.huber(np.array([[p[k] for k in keys] for p in L]), np.array([p["off"] - (0 if lag is None else lag * 7.6 * p["n_T"]) for p in L]))
    print(f"{len(Pp)} passes; scatter of the offsets {A.mad([p['off'] for p in Pp]):.1f}\"")
    for keys, lag in ((["n_R", "n_T", "n_W"], None), (["E", "N", "U"], None), (["E", "N", "U"], -0.11), (["E", "N", "U", "ab"], None)):
        b = fit(keys, Pp, lag); s = A.boot(Pp, lambda L: fit(keys, L, lag), 300).std(0)
        res = [p["off"] - (0 if lag is None else lag * 7.6 * p["n_T"]) - sum(p[k] * x for k, x in zip(keys, b)) for p in Pp]
        print("  ", "" if lag is None else f"in-track lag fixed at {lag} s:", ", ".join(f"{k} {x * (1 if k == 'ab' else 1e3):+.{1 if k == 'ab' else 0}f} +- {q * (1 if k == 'ab' else 1e3):.{1 if k == 'ab' else 0}f}{'' if k == 'ab' else ' m'}" for k, x, q in zip(keys, b, s)), f"; remaining scatter {A.mad(res):.1f}\"")
    per = {p["pass_id"]: p for p in Pp}; by = defaultdict(list)
    for e in E:
        by[e["pass_id"]].append(e["dt"])
    L = [dict(per[k], lead=np.mean(v) - CLOCK["early" if per[k]["night"] < "202211" else "late"]) for k, v in by.items()]
    d = lambda L: np.median([p["lead"] for p in L]) - fit(["n_R", "n_T", "n_W"], L)[1] / 7.6
    b = A.boot(L, d, 1000); print(f"   ends minus line offsets, mean in-track lead on the same {len(L)} passes: {d(L):+.2f} s, 95% [{np.percentile(b, 2.5):+.2f}, {np.percentile(b, 97.5):+.2f}]")


if __name__ == "__main__":
    main()
