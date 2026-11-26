"""Fetch historical element sets for one constellation and the pre-registered OneWeb night blocks from the
IAU CPS SatChecker (docs/prereg_oneweb_test.md, amendment 2026-11-26).

Run from the repo root:  python -u scripts/fetch_tles_satchecker.py --prefix ONEWEB- --windows W1
One request per (payload in orbit during the block, block), covering the block +- 2 days; paced at one
request per PACE_S seconds; cached (resumable); the run stops at the first error of any kind.
"""
import argparse
import sys
import time
from datetime import date, timedelta
from pathlib import Path

from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import orbits  # noqa: E402

WINDOWS = {"W1": "2022-10-14", "W2": "2022-11-01", "W3": "2022-09-11", "W4": "2022-04-03", "W5": "2022-01-27",
           "W6": "2023-09-11", "W7": "2022-08-09", "W8": "2022-07-09", "W9": "2023-05-04"}
NIGHTS_PER_WINDOW = 12
PACE_S = 2.0


def window_nights(w: str) -> list[str]:
    d = date.fromisoformat(WINDOWS[w])
    return [(d + timedelta(k)).strftime("%Y%m%d") for k in range(NIGHTS_PER_WINDOW)]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", default="ONEWEB-")
    ap.add_argument("--windows", required=True, help="comma list, e.g. W1,W2")
    a = ap.parse_args()
    for w in a.windows.split(","):
        d0 = date.fromisoformat(WINDOWS[w]); d1 = d0 + timedelta(NIGHTS_PER_WINDOW)
        jd0 = Time(str(d0 - timedelta(2))).jd; jd1 = Time(str(d1 + timedelta(2))).jd
        sats = sorted(int(r["NORAD_CAT_ID"]) for n, r in orbits.satcat().items()
                      if n.startswith(a.prefix) and r["OBJECT_TYPE"] == "PAY" and r["LAUNCH_DATE"] <= str(d1)
                      and (not r["DECAY_DATE"] or r["DECAY_DATE"] >= str(d0)))
        todo = [n for n in sats if not (orbits.ORB / "tle" / f"satchecker_{n}_{jd0:.1f}_{jd1:.1f}.tle").exists()]
        print(f"{w} {d0}..{d1}: {len(sats)} payloads, {len(todo)} to fetch (~{len(todo) * PACE_S / 60:.0f} min)", flush=True)
        empty = 0
        for i, n in enumerate(todo):
            try:
                p = orbits.fetch_satchecker(n, jd0, jd1)
            except Exception as e:
                print(f"STOPPED at NORAD {n}: {type(e).__name__}: {e}", flush=True)
                return
            empty += p.stat().st_size == 0
            if (i + 1) % 50 == 0:
                print(f"  {i + 1}/{len(todo)} fetched ({empty} without data)", flush=True)
            time.sleep(PACE_S)
        print(f"{w} done ({empty} objects without element sets in the block)", flush=True)


if __name__ == "__main__":
    main()
