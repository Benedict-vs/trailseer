"""How many exposures have two satellites on the detector at the same time? Local data only: cached exposure candidates
(data/ztf/crossings_*.csv), the local element store, and the focal-plane layout measured from image headers on disk.
Per candidate pair: time each satellite spends on any of the 64 quadrants during the 30 s exposure, the time both are on a quadrant at
once (overlap), the angle between their tracks (w = n1.n2), and whether a streak starts or ends inside a quadrant because the shutter
opened or closed (that fixes its absolute time). Sensitivity of the common-motion test per pair ~ w^2 x overlap.
Writes data/ztf/pair_candidates.csv; summary on stdout. No network access: uses only files that exist."""
import csv, glob, json, pickle, re, sys, warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.utils import iers
from astropy.wcs import WCS
from matplotlib.path import Path as MPath

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import orbits, stitch  # noqa: E402

iers.conf.auto_download = False; iers.conf.auto_max_age = None; warnings.simplefilter("ignore")
STEP = 0.05                                    # s
SEEN = {"20221014521123", "20221106093912", "20220920517870", "20221015095532", "20221106092014", "20221014100926", "20221015108322", "20221107086840"}


def gnomonic(ra, dec, ra0, dec0):
    a, d, a0, d0 = map(np.radians, (ra, dec, ra0, dec0)); c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return np.degrees(np.cos(d) * np.sin(a - a0) / c), np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c)


def layout() -> dict:
    """Corners of the 64 quadrants in the tangent plane at the field centre [deg], median over the image headers on disk."""
    f = D / "focal_plane_layout.pkl"
    if f.exists(): return pickle.load(open(f, "rb"))
    fc = orbits.field_centres(); acc = defaultdict(list)
    for d in sorted(glob.glob(str(D / "*_f*_c*_q*"))):
        m = re.search(r"_f(\d+)_c(\d+)_q(\d)$", d); g = glob.glob(d + "/*_mskimg.fits")
        if not m or not g or int(m[1]) not in fc or len(acc[int(m[2]), int(m[3])]) >= 12: continue
        h = fits.getheader(g[0]); w = WCS(h); nx, ny = h["NAXIS1"], h["NAXIS2"]; c = w.pixel_to_world([0, nx, nx, 0], [0, 0, ny, ny])
        acc[int(m[2]), int(m[3])].append(np.c_[gnomonic(c.ra.deg, c.dec.deg, *fc[int(m[1])])])
    L = {k: np.median(v, axis=0) for k, v in acc.items()}; sc = {k: float(np.max(np.std(v, axis=0))) * 3600 for k, v in acc.items() if len(v) > 2}
    print(f"layout: {len(L)} quadrants from headers; scatter of a corner between exposures: median {np.median(list(sc.values())):.0f}\", max {max(sc.values()):.0f}\""); pickle.dump(L, open(f, "wb")); return L


def exposure(a: tuple) -> list[dict]:
    ff, field, obsjd, sats, L, fc = a; warnings.simplefilter("ignore"); T = {}; jd1 = obsjd + 30 / 86400
    for norad, name, tle in sats:
        try: jd, c = stitch.track_icrs(name, obsjd, jd1, STEP, tle=tle)
        except Exception: continue
        x, y = gnomonic(c.ra.deg, c.dec.deg, *fc); P = np.c_[x, y]; on = np.zeros(len(jd), int) - 1
        for i, (k, poly) in enumerate(sorted(L.items())): on[MPath(poly).contains_points(P)] = i
        if (on >= 0).sum() * STEP < 0.5: continue
        v = np.gradient(P, STEP, axis=0)[on >= 0].mean(0); T[norad] = dict(name=name, on=on, u=v / np.hypot(*v), rate=float(np.hypot(*v)) * 3600, nq=len(set(on[on >= 0])))
    out = []
    for p, q in combinations(sorted(T), 2):
        A, B = T[p], T[q]; both = (A["on"] >= 0) & (B["on"] >= 0); ov = both.sum() * STEP; w = abs(float(A["u"] @ B["u"]))            # n1.n2 = +-u1.u2
        if ov <= 0: continue
        edge = lambda t: bool(t["on"][0] >= 0 or t["on"][-1] >= 0); same = bool((A["on"][0] >= 0 and B["on"][0] >= 0) or (A["on"][-1] >= 0 and B["on"][-1] >= 0)); qa = sorted(set(A["on"][both])); qb = sorted(set(B["on"][both]))
        out.append(dict(filefracday=ff, night=ff[:8], field=field, a=A["name"], b=B["name"], overlap_s=round(ov, 2), w=round(w, 3), S=round(w * w * ov, 3), on_a=round((A["on"] >= 0).sum() * STEP, 1), on_b=round((B["on"] >= 0).sum() * STEP, 1),
                        rate_a=round(A["rate"]), rate_b=round(B["rate"]), nq_overlap=len(qa) + len(qb), nq_a=A["nq"], nq_b=B["nq"], edge_a=edge(A), edge_b=edge(B), same_edge=same, seen=ff in SEEN))
    return out


if __name__ == "__main__":
    L = layout(); FC = orbits.field_centres(); C = {}
    for f in sorted(D.glob("crossings_*.csv")):
        for r in csv.DictReader(open(f)): C[r["filefracday"], int(r["norad"])] = r
    by = defaultdict(list)
    for (ff, n), r in C.items(): by[ff].append(r)
    by = {k: v for k, v in by.items() if len(v) >= 2}; ids = {int(r["norad"]) for v in by.values() for r in v}; store = orbits.TLEStore.default(keep=ids)
    J = []
    for ff, v in by.items():
        jd = float(v[0]["obsjd"]); sats = [(int(r["norad"]), r["name"], t) for r in v if (t := store.near(int(r["norad"]), jd)) is not None]
        if len(sats) >= 2: J.append((ff, int(v[0]["field"]), jd, sats, L, FC[int(v[0]["field"])]))
    print(f"{len({k[0] for k in C})} exposures with a candidate on {len({k[0][:8] for k in C})} nights; {len(by)} with two or more candidates; {len(J)} with elements for two or more", flush=True)
    with ProcessPoolExecutor(2) as ex: R = [r for x in ex.map(exposure, J, chunksize=4) for r in x]
    with open(D / "pair_candidates.csv", "w", newline="") as fh: w = csv.DictWriter(fh, R[0].keys()); w.writeheader(); w.writerows(R)
    A = lambda k, S=R: np.array([r[k] for r in S]); new = [r for r in R if not r["seen"]]; old = [r for r in R if r["seen"]]
    print(f"{len(R)} pairs with both satellites on a quadrant at the same time, in {len({r['filefracday'] for r in R})} exposures on {len({r['night'] for r in R})} nights ({len(old)} pairs in the 8 exposures already analysed)")
    for lab, S in (("already analysed", old), ("not yet analysed", new)):
        if S: print(f"   {lab}: {len(S)} pairs; overlap median {np.median(A('overlap_s', S)):.1f} s; sum of w^2 x overlap {A('S', S).sum():.0f} s; with overlap >= 1 s: {(A('overlap_s', S) >= 1).sum()}, >= 3 s: {(A('overlap_s', S) >= 3).sum()}, >= 5 s and w >= 0.8: {((A('overlap_s', S) >= 5) & (A('w', S) >= .8)).sum()}; both streaks with a shutter edge on a quadrant: {(A('edge_a', S) & A('edge_b', S)).sum()}, same edge: {A('same_edge', S).sum()}; quadrants to fetch for the overlaps: {A('nq_overlap', S).sum()}")
    for r in sorted(old, key=lambda r: r["filefracday"]): print("   seen:", r["filefracday"], r["a"], r["b"], "overlap", r["overlap_s"], "w", r["w"], "S", r["S"])
