"""Find ZTF exposures crossed by given satellites, from the public exposure log and local element sets only.

Run from the repo root:
  python -u scripts/ztf_find_crossings.py --validate                    # must re-find the known Starlink passes
  python -u scripts/ztf_find_crossings.py --prefix ONEWEB- --windows W1         # pre-registered night blocks
  python -u scripts/ztf_find_crossings.py --prefix ONEWEB- --random 200 --start 2021-01-01 --end 2023-12-31
Exposure log: one IBE query per UT night (ccdid=1, qid=1 rows: one per exposure), cached in data/ztf/exposures/.
Orbits: trailseer.orbits.TLEStore (local files only). Screen: satellite within 6 deg of the field centre at any
1 s sample of the 30 s exposure, sunlit, elevation > 25 deg; refined later by the fetch step (WCS, masks).
Writes data/ztf/crossings_<tag>.csv.
"""
import argparse
import csv
import json
import sys
import urllib.parse
from datetime import date, timedelta
from pathlib import Path

import numpy as np
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import orbits, ztf  # noqa: E402

EXPO = ROOT / "data/ztf/exposures"
T_SAMPLES = np.arange(0.0, 30.01, 1.0)      # s after OBSJD (exposure start)
SEED = 20261125


def exposures(night: str) -> list[dict]:
    """All science exposures of UT date `night` (YYYYMMDD); cached."""
    EXPO.mkdir(parents=True, exist_ok=True)
    f = EXPO / f"{night}.csv"
    if not f.exists():
        jd0 = Time(f"{night[:4]}-{night[4:6]}-{night[6:]}T00:00:00", scale="utc").jd
        q = urllib.parse.urlencode({"WHERE": f"obsjd BETWEEN {jd0} AND {jd0 + 1} AND ccdid=1 AND qid=1",
                                    "COLUMNS": "obsjd,field,filtercode,filefracday,exptime", "ct": "csv"})
        f.write_bytes(ztf._get(f"{ztf.IBE}/search/ztf/products/sci?{q}"))
    return list(csv.DictReader(open(f)))


def search_night(night: str, tles_for, names: dict[int, str]) -> list[dict]:
    ex = [e for e in exposures(night) if abs(float(e["exptime"]) - 30.0) < 1]
    if not ex:
        return []
    fc = orbits.field_centres()
    ex = [e for e in ex if int(e["field"]) in fc]
    jd = np.array([float(e["obsjd"]) for e in ex])[:, None] + T_SAMPLES[None] / 86400
    ra = np.array([fc[int(e["field"])][0] for e in ex]); dec = np.array([fc[int(e["field"])][1] for e in ex])
    tles = tles_for(float(np.median(jd)))
    if not tles:
        return []
    out = []
    # screen in chunks of satellites: the (sats, samples, 3) arrays reach ~10 GB for a whole Starlink catalogue
    ids = list(tles)
    hits = [h for k in range(0, len(ids), 400)
            for h in orbits.screen({i: tles[i] for i in ids[k:k + 400]}, jd, ra, dec)]
    for norad, i, sep, el in hits:
        e = ex[i]
        out.append(dict(night=night, filefracday=e["filefracday"], field=int(e["field"]), filtercode=e["filtercode"],
                        obsjd=e["obsjd"], norad=norad, name=names.get(norad, str(norad)), min_sep_deg=round(sep, 2),
                        el_deg=round(el, 1)))
    return out


def write(rows: list[dict], path: Path) -> None:
    if rows:
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)


def validate() -> None:
    """Known Starlink passes (stitched sample) must be re-found from the cached elements alone."""
    names = {v: k for k, v in json.load(open(ROOT / "data/cache/satcat_names.json")).items()}
    store = orbits.TLEStore.default(keep=set(names))
    passes = list(csv.DictReader(open(ROOT / "data/ztf/stitched_passes.csv")))
    nights = sorted({p["pass_id"][:8] for p in passes})
    found_all, hit = [], 0
    for n in nights:
        rows = search_night(n, lambda jd: {k: t for k in names if (t := store.near(k, jd)) is not None}, names)
        found_all += rows
        got = {(r["filefracday"], r["name"]) for r in rows}
        for p in passes:
            if p["pass_id"][:8] != n:
                continue
            ff, nm = p["pass_id"].split("_", 1)
            ok = (ff, nm) in got
            hit += ok
            print(f"  {n} {nm:14s} exposure {ff}: {'found' if ok else 'MISSED'}", flush=True)
    print(f"validation: {hit}/{len(passes)} known passes re-found; {len(found_all)} candidate crossings in total "
          f"for the {len(names)} cached satellites on {len(nights)} nights")
    write(found_all, ROOT / "data/ztf/crossings_validation.csv")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--prefix", default="ONEWEB-")
    ap.add_argument("--nights", default="", help="'sample' (Starlink stitched nights) or comma list YYYYMMDD")
    ap.add_argument("--windows", default="", help="pre-registered night blocks, e.g. W1,W2 (fetch_tles_satchecker.py)")
    ap.add_argument("--random", type=int, default=0)
    ap.add_argument("--start", default="2021-01-01"); ap.add_argument("--end", default="2023-12-31")
    a = ap.parse_args()
    if a.validate:
        validate(); return
    names = orbits.norad_ids(a.prefix)
    store = orbits.TLEStore.default(keep=set(names))
    print(f"{len(names)} catalogue objects with prefix {a.prefix}; element sets for {len(store.sets)}", flush=True)
    if a.windows:
        sys.path.insert(0, str(ROOT / "scripts"))
        from fetch_tles_satchecker import window_nights
        nights = [n for w in a.windows.split(",") for n in window_nights(w)]
    elif a.nights == "sample":
        nights = sorted({p["pass_id"][:8] for p in csv.DictReader(open(ROOT / "data/ztf/stitched_passes.csv"))})
    elif a.nights:
        nights = a.nights.split(",")
    else:
        d0, d1 = date.fromisoformat(a.start), date.fromisoformat(a.end)
        alln = [(d0 + timedelta(k)).strftime("%Y%m%d") for k in range((d1 - d0).days + 1)]
        nights = list(np.random.default_rng(SEED).choice(alln, a.random, replace=False))
    tag = a.prefix.strip("-").lower() + ("_sample" if a.nights == "sample" else f"_{a.windows.replace(',', '')}" if a.windows else "")
    out_path = ROOT / f"data/ztf/crossings_{tag}.csv"
    rows = []
    for n in nights:
        r = search_night(n, lambda jd: {k: t for k in names if (t := store.near(k, jd)) is not None}, names)
        rows += r
        print(f"  {n}: {len(r)} candidate crossings", flush=True)
        write(rows, out_path)
    print(f"done: {len(rows)} candidates on {len(nights)} nights -> {out_path}")


if __name__ == "__main__":
    main()
