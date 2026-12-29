"""Satellite astrometry from the measured streaks: shutter ends, orbit offsets, repeat passes (docs/spec_satellite_positions.md).

Run from the repo root:  python scripts/ztf_satpos_analyse.py data/ztf/satpos_raw_windsign.pkl data/ztf/satpos_raw_conf.pkl
Writes data/ztf/satpos_quadrants.csv, satpos_ends.csv, satpos_passes.csv. Exploratory.
"""
import csv
import pickle
import sys
import warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.time import Time
from scipy.optimize import least_squares
from scipy.special import erf

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import orbits, satpos as P  # noqa: E402

W_RAMP = 0.045      # s, starting value of the step's Gaussian width


def fit_end(t: np.ndarray, f: np.ndarray, t_nom: float, sign: int) -> dict | None:
    """Half-light time of a shutter end near t_nom. sign +1: opening (light after the step), -1: closing."""
    o = np.argsort(t); t, f = t[o], f[o]
    ok = np.isfinite(f); t, f = t[ok], f[ok]
    if len(t) < 60:
        return None
    x = (t - t_nom) * sign
    # coarse position: best contrast between the 0.25 s before and the 0.3 s after, over +-2.5 s
    best = None
    for c in np.arange(-2.5, 2.5, 0.02):
        a, b = (x > c - 0.30) & (x < c - 0.05), (x > c + 0.05) & (x < c + 0.35)
        if x.min() > c - 0.25 or x.max() < c + 0.30 or a.sum() < 15 or b.sum() < 15:
            continue
        ma, mb = np.median(f[a]), np.median(f[b])
        sc = 1.4826 * np.median(np.abs(np.r_[f[a] - ma, f[b] - mb])) + 1e-9
        if best is None or (mb - ma) / sc > best[0]:
            best = ((mb - ma) / sc, c, ma, mb, sc)
    if best is None or best[0] < 8:
        return None
    snr, c, ma, mb, sc = best
    m = (x > c - 0.6) & (x < c + 0.8)
    X, F = x[m], f[m]
    if abs(ma) > 0.25 * (mb - ma):          # the 'dark' side must be dark: excludes stars and brightness jumps
        return None
    mod = lambda q: q[2] + (q[3] + q[4] * (X - q[0])) * 0.5 * (1 + erf((X - q[0]) / (np.sqrt(2) * q[1])))
    r = least_squares(lambda q: (mod(q) - F) / sc, [c, W_RAMP, ma, mb - ma, 0.0], loss="soft_l1", x_scale=[0.01, 0.01, sc, sc, sc],
                      bounds=([c - 0.3, 0.005, -np.inf, 0, -np.inf], [c + 0.3, 0.4, np.inf, np.inf, np.inf]))
    cov = np.linalg.pinv(r.jac.T @ r.jac)
    # x = sign (t - t_nom)
    return dict(dt=float(sign * r.x[0]), sig=float(np.sqrt(cov[0, 0])), width=float(r.x[1]), snr=float(snr),
                dark=float(r.x[2] / r.x[3]))


def quadrant(r: dict) -> tuple[dict, list[dict]]:
    warnings.simplefilter("ignore")
    t0, t1 = Time(r["SHUTOPEN"], scale="utc"), Time(r["SHUTCLSD"], scale="utc")
    texp = float((t1 - t0).sec)
    tm = float(np.median(r["t"]))
    g = np.arange(tm - 0.1, tm + 0.1001, 0.05)
    T = P.track(r["tle"], t0, g); k = 2
    e, n, rate = P.left_normal(T, tm)
    rho = float(T.rho[k])
    # partial derivatives of the line offset ["/km] for radial, in-track, cross-track displacement
    part = {}
    for name, dr in dict(R=(1000., 0, 0), T=(0, 1000., 0), W=(0, 0, 1000.)).items():
        S = P.track(r["tle"], t0, g, dr_rtn=dr)
        du = S.u[k] - T.u[k]
        part[f"n_{name}"] = float(du @ n) * P.ASEC; part[f"a_{name}"] = float(du @ e) * P.ASEC
    # observer's velocity across and along the line of motion ["/s]: a satellite early by eps shifts the line by v_site.n eps / rho
    vs = P.SITE.get_gcrs_posvel(t0 + tm * u.s)[1].xyz.to_value(u.m / u.s)
    v3 = float(np.linalg.norm(T.v[k]))
    ep = orbits.epoch_jd(r["tle"][0])
    q = dict(sample=r["sample"], pass_id=r["pass_id"], night=r["pass_id"][:8], name=r["name"], norad=r["norad"], ccd=r["ccd"], qid=r["qid"],
             jd=t0.jd, t_mid=tm, t_first=float(min(r["t"])), t_last=float(max(r["t"])), off=float(np.median(r["off"])),
             off_first=float(r["off"][0]), off_last=float(r["off"][-1]), old_off=r["old_offset"], rho_km=rho / 1e3, z=float(T.z_deg[k]),
             rate=rate * P.ASEC, vsite_n=float(vs @ n) / rho * P.ASEC, vsat=v3, asc=int(T.v[k][2] > 0), age_d=t0.jd - ep, texp=texp,
             scatter_px=r["scatter_px"], width_px=r["width_px"], n_good=r["n_good"], n_bins=r["n_bins"], angle=r["angle"],
             x=float(np.median(r["x"])), y=float(np.median(r["y"])), seeing=r["SEEING"], astrms=max(r["ASTRRMS1"], r["ASTRRMS2"]) * 3600,
             ha=r["HOURANGD"], filt=r["FILTER"], jd_open=t0.jd, **part)
    ends = []
    for lab, nom, sg in (("open", 0.0, 1), ("close", texp, -1)):
        f = fit_end(r["lc_t"], r["lc_f"], nom, sg)
        if f is not None:
            i = int(np.argmin(np.abs(r["lc_t"] - nom - f["dt"])))
            ends.append(dict(end=lab, **f, x=float(r["lc_x"][i]), y=float(r["lc_y"][i]),
                             **{c: q[c] for c in ("sample", "pass_id", "night", "name", "norad", "ccd", "qid", "off", "rho_km", "z", "rate", "vsite_n",
                                                  "vsat", "asc", "age_d", "ha", "texp", "jd", "n_R", "n_T", "n_W", "a_R", "a_T", "a_W")}))
    return q, ends



def write(rows: list[dict], path: Path) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def main() -> None:
    raw = [r for f in sys.argv[1:] for r in pickle.load(open(f, "rb"))]
    good = [r for r in raw if not r["error"]]
    print(f"{len(raw)} quadrants, {len(raw) - len(good)} errors")
    with ProcessPoolExecutor(14) as ex:
        res = list(ex.map(quadrant, good, chunksize=8))
    Q = [q for q, _ in res]; E = [e for _, v in res for e in v]
    write(Q, ROOT / "data/ztf/satpos_quadrants.csv"); write(E, ROOT / "data/ztf/satpos_ends.csv")
    for lab in ("open", "close"):
        v = [e for e in E if e["end"] == lab]
        d = np.array([e["dt"] for e in v]); w = np.array([e["width"] for e in v])
        print(f"{lab}: {len(v)} ends on {len({e['night'] for e in v})} nights; end minus header: median {np.median(d):+.3f} s, robust scatter "
              f"{1.4826 * np.median(np.abs(d - np.median(d))):.3f} s; step width {np.median(w) * 1e3:.0f} ms, formal error {np.median([e['sig'] for e in v]) * 1e3:.1f} ms")


if __name__ == "__main__":
    main()
