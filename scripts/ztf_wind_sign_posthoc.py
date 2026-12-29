#!/usr/bin/env python
"""Wind-sign test: checks made AFTER the result of 2026-12-29. Post hoc; none has weight in the verdict.

They read the result file of the registered run (data/ztf/wind_sign_new.pkl) and use the frozen chain's own functions.

swaps    the statistic G for EVERY way of giving each night another night's wind profile (14,833 arrangements of 8 nights
         with no night left in place) instead of the 2000 random ones of the registered test; the same with nights left
         in place allowed (40,320); G with one night's sections removed.
heights  how alike the predictions for the 4 km and the 10 km layer are, overall and night by night.
donors   for every night: how alike its own prediction (4 km) and the prediction with each other night's wind are, with
         the angle between the two winds; the same for its own 10 km wind.
dropped  re-runs the section step for the usable quadrants that are not among the analysed sections and prints the
         error of those the chain dropped in the cross-spectrum step.

usage: ztf_wind_sign_posthoc.py swaps|heights|donors|dropped [--workers 14]
"""
import argparse
import csv
import itertools
import pickle
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.argv, ARGV = sys.argv[:1], sys.argv          # the frozen scripts must not see this script's options when imported
sys.path[:0] = [str(ROOT / "scripts")]
import ztf_wind_sign_test as W  # noqa: E402
from ztf_wind_sign_test import FE2, FS, WC, K  # noqa: E402

warnings.simplefilter("ignore")


def load(workers: int) -> dict:
    """Result of run 0 and the prediction of every section for every night's wind profile: ALT[section, night, height, bin]."""
    r = pickle.load(open(W.D / "wind_sign_new.pkl", "rb")); U = list(r["U"]); ni = np.asarray(r["nights"])
    hrs = W.night_hours(W.D / "crossings_starlink_wind.csv"); profs = [W.profile(x, hrs[x], True)[0] for x in U]
    with ProcessPoolExecutor(workers) as ex: ALT = np.array(list(ex.map(WC.pred_all, [(g, list(profs)) for g in r["g"]], chunksize=4)))
    return dict(r=r, U=U, ni=ni, iN=np.searchsorted(U, ni), ALT=ALT, S=np.arange(len(ni)), profs=profs)


# wind at 4 km and 10 km above the telescope (east, north) [m/s], as registered in docs/prereg_wind_sign.md
WIND = {"20220424": ((15.9, -13.7), (34.6, -7.2)), "20220509": ((30.6, 2.9), (34.0, 12.8)), "20220610": ((-9.5, 1.8), (-14.4, -9.4)),
        "20220617": ((8.0, 14.8), (14.6, 32.2)), "20220921": ((13.3, 20.2), (23.0, 30.1)), "20221006": ((-1.1, -7.5), (9.1, -18.9)),
        "20221009": ((-4.3, -3.4), (5.0, -7.0)), "20221222": ((8.3, -13.1), (15.8, -24.8))}


def angle(a: tuple, b: tuple) -> float:
    """Angle between two wind vectors [deg]."""
    return float(np.degrees(np.arccos(np.clip(np.dot(a, b) / np.hypot(*a) / np.hypot(*b), -1, 1))))


def donors(workers: int) -> None:
    d = load(workers); r, U, ni, ALT = d["r"], d["U"], d["ni"], d["ALT"]; w, Fq = r["w"], r["Fq"]
    c = lambda a, b, k: float(np.nansum(w[k] * a * b) / np.sqrt(np.nansum(w[k] * a ** 2) * np.nansum(w[k] * b ** 2)))
    print("rows: the night whose sections are predicted; columns: the night whose 4 km wind is used. Each entry: weighted correlation with the")
    print("prediction from the night's own 4 km wind / angle between the two winds [deg]. Last column: the night's own 10 km wind.")
    print("night      " + "".join(f"{x[4:]:>12s}" for x in U) + "   own 10 km")
    for i, x in enumerate(U):
        k = ni == x; own = ALT[k, i, W.IH][:, W.BAND] * Fq[k, None]
        row = [f"{c(own, ALT[k, j, W.IH][:, W.BAND] * Fq[k, None], k):+.2f}/{angle(WIND[x][0], WIND[y][0]):3.0f}" for j, y in enumerate(U)]
        print(f"{x}   " + "".join(f"{e:>12s}" for e in row) + f"   {c(own, ALT[k, i, W.IH2][:, W.BAND] * Fq[k, None], k):+.2f}/{angle(WIND[x][0], WIND[x][1]):3.0f}")
    print("\nthe three exchanges that reach G, night by night: correlation with the own-wind prediction / angle between the winds")
    for lab, give in (("G +265.1", "0509 0424 1009 0921 0617 1222 0610 1006"), ("G +242.9", "0509 1222 1009 0921 0617 0424 0610 1006"), ("G +205.5", "0509 0424 1006 0921 0617 1222 0610 1009")):
        out = []
        for i, (x, y4) in enumerate(zip(U, give.split())):
            y = [u for u in U if u[4:] == y4][0]; j = U.index(y); k = ni == x; own = ALT[k, i, W.IH][:, W.BAND] * Fq[k, None]
            out.append(f"{x[4:]} gets {y4}: {c(own, ALT[k, j, W.IH][:, W.BAND] * Fq[k, None], k):+.2f}/{angle(WIND[x][0], WIND[y][0]):.0f}")
        print(f"   {lab}: " + "; ".join(out))


def swaps(workers: int) -> None:
    d = load(workers); r, U, ni, iN, ALT, S = d["r"], d["U"], d["ni"], d["iN"], d["ALT"], d["S"]; n = len(U); q, w, Fq = r["q"], r["w"], r["Fq"]
    for lab, ih in (("4 km (the test)", W.IH), ("10 km (comparison)", W.IH2)):
        pred = lambda assign: ALT[S, assign, ih][:, W.BAND] * Fq[:, None]
        m0, _, G0 = WC.stat(q, w, pred(iN)); print(f"layer {lab}: recomputed m {m0:+.4f}, G {G0:+.2f}  (log of run 0: {r['res'][ih]['m']:+.4f}, {r['res'][ih]['G']:+.2f})")
        every = list(itertools.permutations(range(n))); G = np.array([WC.stat(q, w, pred(np.array(p)[iN]))[2] for p in every])
        moved = np.array([all(p[i] != i for i in range(n)) for p in every]); true = np.array([p == tuple(range(n)) for p in every]); Gm = G[moved]
        print(f"   all {int(moved.sum())} arrangements with no night in place: {int((Gm >= G0).sum())} reach G ({100 * np.mean(Gm >= G0):.3f}%); mean {Gm.mean():+.1f}, SD {Gm.std():.1f}, "
              f"99% {np.percentile(Gm, 99):+.1f}, 99.9% {np.percentile(Gm, 99.9):+.1f}, highest {Gm.max():+.1f}")
        for j in np.flatnonzero(moved)[np.argsort(Gm)[::-1][:6]]: print(f"      G {G[j]:+7.1f}: " + ", ".join(f"{U[i][4:]} gets {U[every[j][i]][4:]}" for i in range(n)))
        print(f"   all {len(every)} arrangements, nights left in place allowed: the true one ranks {int((G[~true] > G0).sum()) + 1}; {int((G[~true] >= G0).sum())} others reach it ({100 * np.mean(G[~true] >= G0):.3f}%)")
        for x in U:
            k = ni != x; mm, _, GG = WC.stat(q[k], w[k], pred(iN)[k]); print(f"      without {x}: m {mm:+.3f}, G {GG:+.1f} ({int(k.sum())} sections)")


def heights(workers: int) -> None:
    d = load(workers); r, U, ni, iN, ALT, S = d["r"], d["U"], d["ni"], d["iN"], d["ALT"], d["S"]; q, w, Fq = r["q"], r["w"], r["Fq"]
    p4, p10 = (ALT[S, iN, ih][:, W.BAND] * Fq[:, None] for ih in (W.IH, W.IH2))
    c = lambda a, b, k: float(np.nansum(w[k] * a[k] * b[k]) / np.sqrt(np.nansum(w[k] * a[k] ** 2) * np.nansum(w[k] * b[k] ** 2)))
    al = np.ones(len(ni), bool); print(f"weighted correlation of the 4 km and the 10 km prediction over all bins of all sections: {c(p4, p10, al):+.3f}")
    print("night     sections   correlation   m 4 km   G 4 km   m 10 km  G 10 km   share of the summed squared prediction, 4 km / 10 km")
    t4, t10 = np.nansum(w * p4 ** 2), np.nansum(w * p10 ** 2)
    for x in U:
        k = ni == x; a, b = WC.stat(q[k], w[k], p4[k]), WC.stat(q[k], w[k], p10[k])
        print(f"{x}  {int(k.sum()):6d}     {c(p4, p10, k):+.3f}      {a[0]:+6.2f}  {a[2]:+7.1f}   {b[0]:+6.2f}  {b[2]:+7.1f}      {np.nansum(w[k] * p4[k] ** 2) / t4:.2f} / {np.nansum(w[k] * p10[k] ** 2) / t10:.2f}")


def one(a: tuple) -> tuple:
    row, jd = a; warnings.simplefilter("ignore"); key = (row["pass_id"], row["ccd"], row["qid"])
    r = FE2.quadrant(row)
    if r["error"]: return key, "series", r["error"]
    st = FS.quadrant(r); b = None if st["error"] else st.get(WC.PRIM)
    if b is None or not np.isfinite(b["star"]): return key, "star control", st["error"] or "fewer than four strips on the chip"
    if b["star"] > W.STAR_MAX or not b["15-45"] > 0: return key, "cuts", ""
    az, el, _ = K.altaz_track(row["tle1"], row["tle2"], jd + np.arange(-2, 3) * 0.25 / 86400)
    p = dict(jd=jd, az=float(az[2]), el=float(el[2]), X=1.0 / np.sin(np.radians(el[2])), vfp=K.footprint_velocity(az, el, 0.25, 1e4))
    return key, "cross-spectrum", WC.job((r, row, p))["error"]


def dropped(workers: int) -> None:
    res = pickle.load(open(W.D / "wind_sign_new.pkl", "rb")); done = set(res["keys"])
    rows = list(csv.DictReader(open(W.D / "manifest_windsign.csv"))); Q = {(q["pass_id"], q["ccd"], q["qid"]): q for q in csv.DictReader(open(W.D / "v2_quadrants_windsign.csv"))}
    use = [(r, float(Q[k]["jd_mid"])) for r in rows if (k := (r["pass_id"], r["ccd"], r["qid"])) in Q and Q[k]["usable"] == "True" and not Q[k]["error"] and k not in done]
    print(f"{len(use)} usable quadrants are not among the {len(done)} analysed sections; losses recorded by the run: {res['lost']}")
    with ProcessPoolExecutor(workers) as ex: out = list(ex.map(one, use, chunksize=2))
    for key, stage, err in out:
        if stage != "cuts" and err: print(f"   {key[0]} c{key[1]} q{key[2]}: dropped at '{stage}': {err[:160]}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["swaps", "heights", "donors", "dropped"]); ap.add_argument("--workers", type=int, default=14)
    a = ap.parse_args(ARGV[1:])
    {"swaps": swaps, "heights": heights, "donors": donors, "dropped": dropped}[a.mode](a.workers)
