#!/usr/bin/env python
"""ztf_fetch_crossings.py for the second wind test: a stop per night, and candidates that cannot be fetched are recorded as lost.

Stop: once a night has CAP usable passes in the pass table its remaining candidates are skipped.
Lost: a candidate whose file the archive twice says it does not have (HTTP 404 or 410) is written to data/ztf/lost_<tag>.csv and not replaced.
Any other error that is not a network error fails as in the plain fetch, and after the second time the supervisor ends with 'halted': somebody looks. A fault on our side is repaired;
then a line '=== cleared: <reason>' in the log and a restart fetch the candidate again. If the file itself is at fault, its pass id is added to the lost list by hand first.
Both get a line of their own ('<pass id>: skipped, ...', '<pass id>: lost, ...'), which fetch_supervised.py counts as finished. Everything else is the unchanged fetch.
Before anything is requested, every candidate must have orbit elements in the data folder.
All quadrants of a pass are fetched: any --max-quadrants other than 0 (the supervisor's default) is refused.

Run only through the supervisor, one stream:
  python -u scripts/fetch_supervised.py --script scripts/ztf_fetch_crossings_capped.py --candidates data/ztf/crossings_starlink_wind2.csv \\
         --all-candidates data/ztf/crossings_starlink_wind2.csv --tag wind2 --log data/ztf/fetch_wind2.log --max-cycles 1000"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ztf_fetch_crossings as FC  # noqa: E402

CAP, TRIES, GONE = 25, 2, (404, 410)


def table(path: Path) -> list[dict]: return list(csv.DictReader(open(path))) if path.exists() else []


def capped(run, manifest: Path, lost: Path):
    faults = lost.with_name(lost.name.replace("lost_", "faults_"))

    def add(path: Path, **row) -> None:
        new = not path.exists()
        with open(path, "a", newline="") as fh:
            w = csv.DictWriter(fh, list(row))
            if new: w.writeheader()
            w.writerow(row)

    def f(cand, others, store, max_quadrants):
        night, pid = cand["filefracday"][:8], f"{cand['filefracday']}_{cand['name']}"
        if len({r["pass_id"] for r in table(manifest) if r["pass_id"][:8] == night}) >= CAP: print(f"{pid}: skipped, the night has its {CAP} passes", flush=True); return []
        if pid in {r["pass_id"] for r in table(lost)}: print(f"{pid}: lost, as listed", flush=True); return []
        try: return run(cand, others, store, max_quadrants)
        except FC.ztf.ServerBusy: raise
        except Exception as e:
            err = type(e).__name__
            if getattr(e, "code", None) not in GONE: raise
            add(faults, pass_id=pid, error=err, text=str(e)[:200])
            if sum(r["pass_id"] == pid for r in table(faults)) < TRIES: raise
            add(lost, pass_id=pid, error=err, text=str(e)[:200]); print(f"{pid}: lost, failed {TRIES} times (HTTP {e.code})", flush=True); return []
    return f


if __name__ == "__main__":
    arg = lambda n, d: sys.argv[sys.argv.index(n) + 1] if n in sys.argv else d
    if arg("--max-quadrants", "0") != "0": sys.exit("the second wind test uses all quadrants of a pass: --max-quadrants must be 0")
    C = table(FC.ROOT / arg("--all-candidates", "")); st = FC.orbits.TLEStore.default(keep={int(r["norad"]) for r in C})
    if no := [r["name"] for r in C if st.near(int(r["norad"]), float(r["obsjd"])) is None]: sys.exit(f"{len(no)} of {len(C)} candidates without orbit elements: wrong data folder?")
    FC.run = capped(FC.run, FC.DATA / f"manifest_{arg('--tag', '')}.csv", FC.DATA / f"lost_{arg('--tag', '')}.csv"); FC.main()
