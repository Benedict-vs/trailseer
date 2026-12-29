#!/usr/bin/env python
"""ztf_fetch_crossings.py with a stop per night (second wind test): once a night has CAP usable passes in the pass table its remaining candidates are skipped.
A skipped candidate gets a line of its own ('<pass id>: skipped, ...'), which fetch_supervised.py counts as finished. Everything else is the unchanged fetch.
Run only through the supervisor: fetch_supervised.py --script scripts/ztf_fetch_crossings_capped.py --max-quadrants 1 ... (same arguments, same log lines)."""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ztf_fetch_crossings as FC  # noqa: E402

CAP = 25


def capped(run, manifest: Path):
    def f(cand, others, store, max_quadrants):
        night, pid = cand["filefracday"][:8], f"{cand['filefracday']}_{cand['name']}"
        have = {r["pass_id"] for r in csv.DictReader(open(manifest)) if r["pass_id"][:8] == night} if manifest.exists() else set()
        if len(have) >= CAP: print(f"{pid}: skipped, the night has its {CAP} passes", flush=True); return []
        return run(cand, others, store, max_quadrants)
    return f


if __name__ == "__main__":
    FC.run = capped(FC.run, FC.DATA / f"manifest_{sys.argv[sys.argv.index('--tag') + 1]}.csv"); FC.main()
