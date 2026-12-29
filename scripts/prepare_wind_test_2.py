#!/usr/bin/env python
"""Nights and candidate list of the second wind test (docs/draft_wind_test_2.md). No image is requested; ZTF's exposure log is asked once per date.

  --stage pool    compares the exclusions of docs/draft_wind_test_2_winds.csv with every night named in a list of all files ever fetched (--files LIST ...) and
                  prints what is missing there; --write adds the missing nights ('seen') and their neighbours ('near') to the table.
  --stage orbits  writes the Starlink element sets of 2022 from the Space-Track file (--bulk) to one smaller file in the git-ignored data folder.
  --stage nights  follows the rule of select_wind_nights.py: dates are checked one at a time; a date without 30 s images or with fewer than MIN_CAND candidate
                  passes is removed and the choice is worked out again without it, until --n nights stand. Candidates: Starlink satellites within 6 deg of the
                  field centre, sunlit, above 25 deg (ztf_find_crossings.search_night, as for the first test), one line per exposure and satellite.
                  Writes data/ztf/crossings_starlink_wind2.csv: night after night in the order of the choice, each night's candidates in random order (SEED).
usage: prepare_wind_test_2.py --stage pool --files LIST [LIST ...] [--write] | --stage orbits --bulk FILE | --stage nights [--n 20]"""
import argparse
import csv
import re
import sys
from datetime import date
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import select_wind_nights as SW  # noqa: E402
from trailseer import orbits  # noqa: E402

TABLE, OUT, TLE = ROOT / "docs/draft_wind_test_2_winds.csv", ROOT / "data/ztf/crossings_starlink_wind2.csv", ROOT / "data/cache/orbits/tle/bulk2022_starlink_all.tle"
MIN_CAND, SEED, MAX_AGE = 25, 20261231, 3.0
day = lambda n: date(int(n[:4]), int(n[4:6]), int(n[6:8]))


def pool(files: list[str], write: bool) -> None:
    """A night counts as seen if any image folder data/ztf/YYYYMMDDffffff_f..._c.._q. was ever made for it."""
    seen = {m.group(1) for f in files for l in open(f) for m in [re.search(r"(?:^|/)(2022\d{4})\d{6}_f\d+_c\d+_q\d", l)] if m}; T = list(csv.DictReader(open(TABLE))); old = {r["date"] for r in T if r["excluded"] == "seen"}
    print(f"nights of 2022 with a fetched image: {len(seen)}; marked 'seen' in the table: {len(old)}\n   fetched but not marked: {sorted(seen - old)}\n   marked but no file in the lists: {sorted(old - seen)}"); al = seen | old; new = []
    for r in T:
        e = "seen" if r["date"] in al else "near" if any(abs((day(r["date"]) - day(s)).days) < 2 for s in al) else r["excluded"]
        if e != r["excluded"]: new.append((r["date"], r["excluded"] or "allowed", e)); r["excluded"] = e
    print(f"changes to the table: {new or 'none'}")
    if write and new:
        with open(TABLE, "w", newline="") as fh: w = csv.DictWriter(fh, list(T[0]), lineterminator="\n"); w.writeheader(); w.writerows(T)


def extract(bulk: str) -> None:
    ids = set(orbits.norad_ids("STARLINK-")); l1, n = None, 0; TLE.parent.mkdir(parents=True, exist_ok=True); tmp = TLE.with_suffix(".part")
    with open(bulk, errors="replace") as fh, open(tmp, "w") as fo:
        for l in fh:
            l = l.rstrip().rstrip("\\").rstrip()
            if l.startswith("1 "): l1 = l; continue
            if l.startswith("2 ") and l1 and l1[2:7].strip().isdigit() and int(l1[2:7]) in ids: fo.write(l1 + "\n" + l + "\n"); n += 1
            l1 = None
    tmp.rename(TLE); print(f"{n} Starlink element sets -> {TLE.relative_to(ROOT)}")


def nights(n_nights: int) -> None:
    import ztf_find_crossings as FC
    names = orbits.norad_ids("STARLINK-"); store = orbits.TLEStore([TLE], keep=set(names)); near = lambda jd: {i: t for i in names if (t := store.near(i, jd, MAX_AGE))}
    W = {r["date"]: np.array([float(r["east"]), float(r["north"])]) for r in csv.DictReader(open(TABLE)) if not r["excluded"]}; good: dict[str, list] = {}
    while True:
        o = SW.order(W, n_nights); k = next((n for n in o if n not in good), None)
        if k is None: break
        r = FC.search_night(k, near, names); print(f"{k} ({W[k][0]:+.0f}, {W[k][1]:+.0f}) m/s: {len(r)} candidates -> {'kept' if len(r) >= MIN_CAND else 'removed'}", flush=True)
        if len(r) >= MIN_CAND: good[k] = r
        else: del W[k]
    rng = np.random.default_rng(SEED); rows = []
    for k in o: r = sorted(good[k], key=lambda x: (x["filefracday"], x["norad"])); rows += [r[i] for i in rng.permutation(len(r))]
    with open(OUT, "w", newline="") as fh: w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"{len(o)} nights: {' '.join(o)}\n{len(rows)} candidates -> {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", required=True, choices=("pool", "orbits", "nights")); ap.add_argument("--files", nargs="*", default=[]); ap.add_argument("--bulk", default=""); ap.add_argument("--write", action="store_true"); ap.add_argument("--n", type=int, default=20); a = ap.parse_args()
    {"pool": lambda: pool(a.files, a.write), "orbits": lambda: extract(a.bulk), "nights": lambda: nights(a.n)}[a.stage]()
