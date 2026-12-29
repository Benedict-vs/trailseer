#!/usr/bin/env python
"""ztf_fetch_crossings.py for the second wind test: a stop per night, and candidates that cannot be fetched are recorded as lost.

Stop: once a night has CAP usable passes in the pass table its remaining candidates are skipped.
Lost: a candidate that fails twice for a reason other than the network (list of fetch_supervised.py) is written to data/ztf/lost_<tag>.csv and not replaced.
The plain fetch would make the supervisor end with 'halted' at that point.
Both get a line of their own ('<pass id>: skipped, ...', '<pass id>: lost, ...'), which fetch_supervised.py counts as finished. Everything else is the unchanged fetch.
All quadrants of a pass are fetched: any --max-quadrants other than 0 (the supervisor's default) is refused.

Run only through the supervisor, one stream:
  python -u scripts/fetch_supervised.py --script scripts/ztf_fetch_crossings_capped.py --candidates data/ztf/crossings_starlink_wind2.csv \\
         --all-candidates data/ztf/crossings_starlink_wind2.csv --tag wind2 --log data/ztf/fetch_wind2.log --max-cycles 1000"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch_supervised as FS, ztf_fetch_crossings as FC  # noqa: E402

CAP, TRIES = 25, 2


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
        try: return run(cand, others, store, max_quadrants)
        except FC.ztf.ServerBusy: raise
        except Exception as e:
            err = type(e).__name__
            if err in FS.NETWORK: raise
            add(faults, pass_id=pid, error=err, text=str(e)[:200])
            if sum(r["pass_id"] == pid for r in table(faults)) < TRIES: raise
            add(lost, pass_id=pid, error=err, text=str(e)[:200]); print(f"{pid}: lost, failed {TRIES} times ({err})", flush=True); return []
    return f


if __name__ == "__main__":
    arg = lambda n, d: sys.argv[sys.argv.index(n) + 1] if n in sys.argv else d
    if arg("--max-quadrants", "0") != "0": sys.exit("the second wind test uses all quadrants of a pass: --max-quadrants must be 0")
    FC.run = capped(FC.run, FC.DATA / f"manifest_{arg('--tag', '')}.csv", FC.DATA / f"lost_{arg('--tag', '')}.csv"); FC.main()
