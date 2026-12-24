"""Plan for the two-satellite test (docs/prereg_two_satellite_45_90.md): which exposures and quadrants to fetch.
Local data only (cached candidate lists, local element sets, focal-plane layout from headers on disk, earlier fetch logs).
Per exposure with two or more candidate satellites:
  - track of each satellite over the exposure (+-10 s as in the fetch), quadrant by quadrant;
  - the fetch's ambiguity rule, applied offline: a quadrant is skipped if another catalogued object's predicted track crosses it
    within 600 px (median distance);
  - what is already known: quadrants on disk and usable, passes that an earlier fetch dropped;
  - expected usable time in which both satellites are on a usable quadrant at once, with yields from the earlier fetch logs.
Writes data/ztf/pair_plan_pairs.csv (all pairs), pair_plan_fetch.csv (the fetch list, one row per exposure and satellite) and
pair_plan.pkl (quadrant timelines for the design simulation)."""
import csv, glob, pickle, re, sys, warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np
from astropy.utils import iers
from matplotlib.path import Path as MPath

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import orbits, stitch, ztf  # noqa: E402
from ztf_count_pairs import SEEN, gnomonic, layout  # noqa: E402

iers.conf.auto_download = False; iers.conf.auto_max_age = None; warnings.simplefilter("ignore")
STEP, PAD, CLASH_DEG = 0.05, 10.0, 600.0 * ztf.ZTF_PIXSCALE / 3600
# yields from the fetch logs (Starlink 2022 with all quadrants; OneWeb W1/W2), see docs/prereg_two_satellite_45_90.md
P_PASS = {"STARLINK": 0.69 * 0.83, "ONEWEB": 0.58 * 0.37}          # calibrated x has a detected streak
P_QUAD = {"STARLINK": 0.70 * 0.88 * 0.90, "ONEWEB": 0.60 * 0.84 * 0.42}   # detected x not flagged x usable after the v2 cuts
MB_SCI, MB_MSK, BUDGET_GB = 37.9, 18.9, 30.0
WIN_PAD = 0.7                                                        # s around the simultaneous window (layout 47", timing +-0.5 s)


def known() -> tuple[dict, dict, dict]:
    """(exposure, satellite) -> 'usable' | 'failed'; (pass, ccd, qid) -> usable?; (exposure, satellite) -> calibration offsets."""
    quad, off = {}, {}
    for q in glob.glob(str(D / "v2_quadrants_*.csv")):
        for r in csv.DictReader(open(q)): quad[r["pass_id"], int(r["ccd"]), int(r["qid"])] = r["usable"] == "True" and not r["error"]
    for m in glob.glob(str(D / "manifest_*.csv")):
        for r in csv.DictReader(open(m)):
            if r.get("pass_id") and r.get("dlon_deg"): off[tuple(r["pass_id"].split("_", 1))] = (float(r["dlon_deg"]), float(r["dlat_deg"]))
    st = {}
    for (pid, c, q), u in quad.items():
        k = tuple(pid.split("_", 1)); st[k] = "usable" if u or st.get(k) == "usable" else "failed"
    for f in glob.glob(str(D / "fetch_*.log")):                      # passes an earlier fetch finished without a usable quadrant
        cur, ok = None, False
        for line in open(f, errors="replace"):
            m = re.match(r"^(\d{14})_(\S+?): (.*)", line)
            if m:
                if cur and not ok: st.setdefault(cur, "failed")
                cur, ok = (m[1], m[2]), False
                if "dropped" in m[3]: st.setdefault(cur, "failed"); cur = None
            elif cur and ": OK " in line: ok = True
    return st, quad, off


def exposure(a: tuple) -> dict | None:
    ff, field, obsjd, sats, L, fc = a; warnings.simplefilter("ignore"); keys = sorted(L); polys = [MPath(L[k]) for k in keys]; T = {}
    for norad, name, tle in sats:
        try: jd, c = stitch.track_icrs(name, obsjd - PAD / 86400, obsjd + (30 + PAD) / 86400, STEP, tle=tle)
        except Exception: continue
        x, y = gnomonic(c.ra.deg, c.dec.deg, *fc); P = np.c_[x, y]; t = (jd - obsjd) * 86400; on = np.full(len(t), -1)
        for i, pl in enumerate(polys): on[pl.contains_points(P)] = i
        T[name] = dict(P=P, t=t, on=on, norad=norad)
    out = {}
    for name, s in T.items():
        lit = (s["t"] >= 0) & (s["t"] <= 30); qs = []
        for i in sorted(set(s["on"][lit & (s["on"] >= 0)])):
            m = lit & (s["on"] == i); A = s["P"][s["on"] == i]
            if m.sum() < 3 or len(A) < 3: continue
            u = A[-1] - A[0]; u /= np.hypot(*u); n = np.array([-u[1], u[0]]); p0 = A.mean(0); clash = ""
            for other, o in T.items():                                # the fetch's rule: any other catalogued object, whole padded track
                B = o["P"][o["on"] == i]
                if other != name and len(B) >= 3 and np.median(np.abs((B - p0) @ n)) < CLASH_DEG: clash = other
            qs.append(dict(ccd=keys[i][0], qid=keys[i][1], t0=float(s["t"][m][0]), t1=float(s["t"][m][-1]), n=n, clash=clash))
        if qs: out[name] = qs
    return dict(ff=ff, field=field, obsjd=obsjd, sats=out) if len(out) >= 2 else None


def kind(name: str) -> str: return "ONEWEB" if name.startswith("ONEWEB") else "STARLINK"


if __name__ == "__main__":
    L = layout(); FC = orbits.field_centres(); C = {}
    for f in sorted(D.glob("crossings_*.csv")):
        for r in csv.DictReader(open(f)): C[r["filefracday"], int(r["norad"])] = r
    by = defaultdict(list)
    for (ff, n), r in C.items(): by[ff].append(r)
    by = {k: v for k, v in by.items() if len(v) >= 2 and k not in SEEN}; store = orbits.TLEStore.default(keep={int(r["norad"]) for v in by.values() for r in v}); J = []
    for ff, v in by.items():
        jd = float(v[0]["obsjd"]); sats = [(int(r["norad"]), r["name"], t) for r in v if (t := store.near(int(r["norad"]), jd)) is not None]
        if len(sats) >= 2: J.append((ff, int(v[0]["field"]), jd, sats, L, FC[int(v[0]["field"])]))
    with ProcessPoolExecutor(3) as ex: E = [e for e in ex.map(exposure, J, chunksize=4) if e]
    status, quad, off = known(); tt = np.arange(0, 30.001, STEP); pairs = []

    def avail(ff: str, name: str, qs: list) -> tuple[np.ndarray, float]:
        """Probability per time sample that this satellite is on a usable quadrant, given that the pass is usable; pass probability."""
        st = status.get((ff, name)); pp = 1.0 if st == "usable" else 0.0 if st == "failed" else P_PASS[kind(name)]; p = np.zeros(len(tt))
        for q in qs:
            k = quad.get((f"{ff}_{name}", q["ccd"], q["qid"])); v = 0.0 if q["clash"] else (1.0 if k else 0.0) if k is not None else P_QUAD[kind(name)]
            p[(tt >= q["t0"]) & (tt <= q["t1"])] = v
        return p, pp

    for e in E:
        for a, b in combinations(sorted(e["sats"]), 2):
            pa, ppa = avail(e["ff"], a, e["sats"][a]); pb, ppb = avail(e["ff"], b, e["sats"][b])
            ona = np.zeros(len(tt), bool); onb = np.zeros(len(tt), bool); cla = np.zeros(len(tt), bool); clb = np.zeros(len(tt), bool)
            for q in e["sats"][a]: m = (tt >= q["t0"]) & (tt <= q["t1"]); ona |= m; cla |= m & bool(q["clash"])
            for q in e["sats"][b]: m = (tt >= q["t0"]) & (tt <= q["t1"]); onb |= m; clb |= m & bool(q["clash"])
            both = ona & onb
            if both.sum() * STEP < 1.0: continue
            na = np.mean([q["n"] for q in e["sats"][a]], 0); nb = np.mean([q["n"] for q in e["sats"][b]], 0); na /= np.hypot(*na); nb /= np.hypot(*nb)
            pairs.append(dict(ff=e["ff"], night=e["ff"][:8], field=e["field"], a=a, b=b, overlap=both.sum() * STEP, overlap_noclash=(both & ~cla & ~clb).sum() * STEP, expected=float(ppa * ppb * (pa * pb).sum() * STEP),
                              w=float(na @ nb), naE=float(na[0]), naN=float(na[1]), nbE=float(nb[0]), nbN=float(nb[1]), status_a=status.get((e["ff"], a), "new"), status_b=status.get((e["ff"], b), "new"), win=(float(tt[both][0]), float(tt[both][-1]))))
    # fetch cost per (exposure, satellite): quadrants in the union of its pairs' windows that are not on disk
    EX = {e["ff"]: e for e in E}

    def cost(ff: str, name: str, lo: float, hi: float) -> tuple[float, int]:
        st = status.get((ff, name)); pp = 1.0 if st == "usable" else P_PASS[kind(name)]; mb, n = 0.0, 0
        for q in EX[ff]["sats"][name]:
            if q["t1"] < lo - WIN_PAD or q["t0"] > hi + WIN_PAD or (f"{ff}_{name}", q["ccd"], q["qid"]) in quad: continue
            n += 1; mb += MB_MSK + (0 if q["clash"] else pp * 0.75 * MB_SCI)      # mask always; image if the mask line is found (~0.75 of non-flagged)
        return mb + (0 if (ff, name) in off else (1 - pp) * 4 * MB_MSK), n      # failed calibration tries several masks
    pairs = [p for p in pairs if p["expected"] > 0]; chosen, units, gb = [], {}, 0.0
    for p in sorted(pairs, key=lambda p: -p["expected"] / max(sum(cost(p["ff"], s, *p["win"])[0] for s in (p["a"], p["b"])), 20.0)):
        add = 0.0; new = {}
        for s in (p["a"], p["b"]):
            lo, hi = p["win"]; k = (p["ff"], s)
            if k in units: lo, hi = min(lo, units[k][0]), max(hi, units[k][1])
            new[k] = (lo, hi); add += cost(p["ff"], s, lo, hi)[0] - (cost(p["ff"], s, *units[k])[0] if k in units else 0.0)
        if gb + add / 1e3 > BUDGET_GB: continue
        gb += add / 1e3; units.update(new); p["chosen"] = True; chosen.append(p)
    with open(D / "pair_plan_pairs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, [k for k in pairs[0] if k != "win"] + ["t_lo", "t_hi", "chosen"]); w.writeheader()
        for p in pairs: w.writerow({**{k: (round(v, 3) if isinstance(v, float) else v) for k, v in p.items() if k != "win"}, "t_lo": p["win"][0], "t_hi": p["win"][1], "chosen": p.get("chosen", False)})
    with open(D / "pair_plan_fetch.csv", "w", newline="") as fh:
        cols = ["night", "filefracday", "field", "filtercode", "obsjd", "norad", "name", "min_sep_deg", "el_deg", "t_lo_s", "t_hi_s", "dlon_deg", "dlat_deg"]; w = csv.DictWriter(fh, cols); w.writeheader()
        for (ff, s), (lo, hi) in sorted(units.items()):
            r = next(r for (f2, n2), r in C.items() if f2 == ff and r["name"] == s); o = off.get((ff, s), ("", ""))
            w.writerow({**{k: r[k] for k in cols[:9]}, "t_lo_s": round(lo - WIN_PAD, 2), "t_hi_s": round(hi + WIN_PAD, 2), "dlon_deg": o[0], "dlat_deg": o[1]})
    pickle.dump(dict(E=E, pairs=pairs, status=status, units=units), open(D / "pair_plan.pkl", "wb"))
    S = lambda k, P=pairs: sum(p[k] for p in P); nq = sum(cost(ff, s, lo, hi)[1] for (ff, s), (lo, hi) in units.items())
    print(f"{len(E)} exposures with two or more satellites on a quadrant; {len(pairs)} pairs with >= 1 s together and a non-zero expectation")
    print(f"   time together: {S('overlap'):.0f} s; after the ambiguity rule: {S('overlap_noclash'):.0f} s; expected usable after all losses: {S('expected'):.1f} s")
    for lab, f in (("both satellites already usable on disk", lambda p: p["status_a"] == p["status_b"] == "usable"), ("one usable on disk, one new", lambda p: {p["status_a"], p["status_b"]} == {"usable", "new"}), ("both new", lambda p: p["status_a"] == p["status_b"] == "new")):
        Q = [p for p in pairs if f(p)]; print(f"   {lab}: {len(Q)} pairs, together {S('overlap', Q):.0f} s, expected usable {S('expected', Q):.1f} s; chosen {sum(1 for p in Q if p.get('chosen'))}")
    print(f"   with a OneWeb satellite: {sum(1 for p in pairs if 'ONEWEB' in p['a'] + p['b'])} pairs, expected {S('expected', [p for p in pairs if 'ONEWEB' in p['a'] + p['b']]):.1f} s")
    G = np.array([[p["naE"] * p["nbE"], p["naN"] * p["nbN"], p["naE"] * p["nbN"] + p["naN"] * p["nbE"]] for p in chosen]); wv = np.array([p["expected"] for p in chosen]); M = (G * wv[:, None]).T @ G
    print(f"CHOSEN: {len(chosen)} pairs in {len({p['ff'] for p in chosen})} exposures on {len({p['night'] for p in chosen})} nights; {len(units)} satellite passes, {nq} quadrants to fetch, expected {gb:.1f} GB (budget {BUDGET_GB:.0f}), about {gb * 1e3 / 0.65 / 3600:.1f} h")
    print(f"   expected usable time together {S('expected', chosen):.1f} s (the 8 analysed exposures: 24.8 s on disk); |n1.n2| >= 0.8 in {np.mean([abs(p['w']) >= .8 for p in chosen]):.0%}")
    print(f"   information on common motion along east-west {M[0, 0]:.1f}, north-south {M[1, 1]:.1f}, mixed {M[2, 2]:.1f} (expected seconds x projection^2); mean |n_E| {np.mean([abs(p['naE']) for p in chosen]):.2f}, mean |n_N| {np.mean([abs(p['naN']) for p in chosen]):.2f}")
