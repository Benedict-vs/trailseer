"""Overlap of the ZTF continuous-readout-mode (CRM) runs of Daniels et al. 2026 (arXiv:2609.22429, Table 1) with our
satellite-streak sample, and satellites crossing the CRM fields during the runs.

Table 1 gives one row per run: field, RA/Dec, duration [s], filter, UT start (to the second). Rows printed without a
field ID in the HTML rendering are assigned the preceding row's field (same night, minutes apart); the paper's PDF
should confirm this. Fields and coordinates were checked against data/catalogs/ZTF_Fields.txt (exact match).

1. Our analysed passes (data/ztf/kernelfix_passes.csv: Starlink 2019-21 / 2022, OneWeb; v2-usable) and screened
   candidates (data/ztf/crossings_*.csv) on the same UT dates: time offset from the run and sky separation of the
   ZTF field centres.
2. Every catalogued object in the local Space-Track 2022 bulk file (element set nearest the run, within 3 days),
   screened against the CRM field during the run (sunlit, el > 20 deg, within 5.3 deg of the field centre): these
   would be satellite streaks recorded at ~300 Hz row sampling in the CRM data themselves.
Offline only (local exposure logs, field grid, bulk elements). Writes data/ztf/crm_overlap_passes.csv and
data/ztf/crm_crossings.csv.
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import orbits  # noqa: E402

# (field, filter, UT start, duration [s]); field None = not printed in the table rendering -> preceding row's field
CRM_TABLE1 = [
    (798, "r", "2022-08-20 05:41:14", 60),
    (802, "i", "2022-10-14 04:03:38", 308),
    (None, "g", "2022-10-14 03:54:35", 308),
    (501, "g", "2022-10-14 06:32:33", 308),
    (None, "r", "2022-10-14 06:41:00", 308),
    (831, "i", "2022-10-17 03:39:29", 620),
    (None, "g", "2022-10-17 03:48:37", 308),
    (500, "r", "2022-10-17 06:04:30", 930),
    (686, "i", "2022-10-20 03:19:05", 620),
    (None, "g", "2022-10-20 03:33:11", 310),
    (640, "i", "2022-10-20 03:41:57", 620),
    (None, "g", "2022-10-20 03:55:03", 310),
    (449, "r", "2022-10-20 07:03:46", 620),
]
BULK = ROOT / "data/cache/orbits/bulk/tle2022.txt"
RADIUS = 5.3          # deg: field centre to the corner of the ~7.5 x 7.3 deg ZTF footprint, as in the crossing screen
WINDOW_H = 3.0        # report our passes within +-3 h of a run


def runs() -> list[dict]:
    out, last = [], None
    for field, filt, t, dur in CRM_TABLE1:
        inferred = field is None
        field = last if inferred else field
        last = field
        jd0 = Time(t.replace(" ", "T"), scale="utc").jd
        ra, dec = orbits.field_centres()[field]
        out.append(dict(field=field, field_inferred=inferred, filt=filt, start=t, dur=dur, jd0=jd0, jd1=jd0 + dur / 86400,
                        ra=ra, dec=dec, date=t[:10].replace("-", "")))
    return out


def sep_deg(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return float(np.degrees(np.arccos(np.clip(c, -1, 1))))


def bulk_elements(jds: list[float], max_age_d: float = 3.0) -> dict[float, dict[int, tuple[str, str]]]:
    """For each target jd: per NORAD id the element set with the nearest epoch (within max_age_d), from the bulk file."""
    best: dict[float, dict[int, tuple[float, str, str]]] = {j: {} for j in jds}
    l1 = None
    with open(BULK, errors="replace") as fh:
        for line in fh:
            line = line.rstrip().rstrip("\\").rstrip()
            if line.startswith("1 "):
                l1 = line; continue
            if not (line.startswith("2 ") and l1):
                continue
            ep = orbits.epoch_jd(l1)
            norad = int(l1[2:7])
            for j in jds:
                d = abs(ep - j)
                if d <= max_age_d and (norad not in best[j] or d < best[j][norad][0]):
                    best[j][norad] = (d, l1, line)
            l1 = None
    return {j: {k: (v[1], v[2]) for k, v in b.items()} for j, b in best.items()}


def main() -> None:
    R = runs()
    fc = orbits.field_centres()
    print("CRM runs (Daniels et al. 2026, Table 1):")
    for r in R:
        print(f"   {r['start']} UT  {r['dur']:4d} s  field {r['field']}{'*' if r['field_inferred'] else ' '} {r['filt']}  "
              f"RA {r['ra']:.2f} Dec {r['dec']:.2f}")
    print("   (* field not printed in the table rendering; assigned from the preceding row)")

    # 1. our passes near the runs
    man = {}
    for p in (ROOT / "data/ztf").glob("manifest_*.csv"):
        for m in csv.DictReader(open(p)):
            if m.get("pass_id") and m.get("field"):
                man.setdefault(m["pass_id"], int(m["field"]))
    P = list(csv.DictReader(open(ROOT / "data/ztf/kernelfix_passes.csv")))
    rows = []
    print(f"\n1. analysed passes within +-{WINDOW_H:.0f} h of a CRM run (usable v2 passes):")
    for r in R:
        near = []
        for p in P:
            dt_min = (float(p["jd"]) - r["jd0"]) * 1440
            if abs(dt_min) <= WINDOW_H * 60:
                f = man.get(p["pass_id"])
                s = sep_deg(r["ra"], r["dec"], *fc[f]) if f in fc else float("nan")
                near.append(dict(run=r["start"], run_field=r["field"], pass_id=p["pass_id"], name=p["name"], cons=p["cons"],
                                 dt_min=round(dt_min, 1), pass_field=f, sep_deg=round(s, 1), el=round(float(p["el"]), 1)))
        rows += near
        if near:
            print(f"   run {r['start']} field {r['field']}: {len(near)} passes; closest in time "
                  + "; ".join(f"{x['name']} {x['dt_min']:+.0f} min ({x['sep_deg']:.0f} deg away)"
                              for x in sorted(near, key=lambda x: abs(x["dt_min"]))[:4]))
        else:
            print(f"   run {r['start']} field {r['field']}: none")
    with open(ROOT / "data/ztf/crm_overlap_passes.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["run"]); w.writeheader(); w.writerows(rows)

    print("\n   screened candidates (crossings_*.csv, not necessarily fetched) on the CRM dates, within +-3 h:")
    cand = defaultdict(set)
    for f in (ROOT / "data/ztf").glob("crossings_*.csv"):
        for c in csv.DictReader(open(f)):
            for r in R:
                if c["night"] == r["date"] and abs(float(c["obsjd"]) - r["jd0"]) * 24 <= WINDOW_H:
                    cand[r["start"]].add((c["name"], c["filefracday"]))
    for r in R:
        print(f"   run {r['start']}: {len(cand[r['start']])} candidate (satellite, exposure) pairs")

    # 2. satellites crossing the CRM fields during the runs
    print("\n2. catalogued objects crossing a CRM field during the run (bulk 2022 elements, sunlit, el > 20 deg):")
    dates = sorted({r["date"] for r in R})
    jd_mid = {d: float(np.mean([r["jd0"] for r in R if r["date"] == d])) for d in dates}
    el_sets = bulk_elements(list(jd_mid.values()))
    sc = orbits.satcat()
    name_of = {int(v["NORAD_CAT_ID"]): k for k, v in sc.items()} if sc and "NORAD_CAT_ID" in next(iter(sc.values())) else {}
    out = []
    for r in R:
        tles = el_sets[jd_mid[r["date"]]]
        jd = (r["jd0"] + np.arange(0, r["dur"] + 1, 1.0) / 86400)[None]
        ids = list(tles)
        hits = [h for k in range(0, len(ids), 400)
                for h in orbits.screen({i: tles[i] for i in ids[k:k + 400]}, jd, np.array([r["ra"]]), np.array([r["dec"]]),
                                       radius_deg=RADIUS, min_el_deg=20.0)]
        for norad, _, s, el in hits:
            out.append(dict(run=r["start"], field=r["field"], filt=r["filt"], norad=norad, name=name_of.get(norad, ""),
                            min_sep_deg=round(s, 2), el_deg=round(el, 1)))
        print(f"   run {r['start']} field {r['field']} ({r['dur']} s, {len(tles)} objects with elements): {len(hits)} crossings"
              + ("".join(f"\n      NORAD {h[0]} {name_of.get(h[0], '')} min sep {h[2]:.2f} deg, el {h[3]:.0f}" for h in hits[:12])))
    with open(ROOT / "data/ztf/crm_crossings.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]) if out else ["run"]); w.writeheader(); w.writerows(out)


if __name__ == "__main__":
    main()
