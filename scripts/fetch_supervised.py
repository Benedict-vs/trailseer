"""Supervise a long single-stream IRSA fetch (ztf_fetch_crossings.py): resume, back off when IRSA is busy, and restart
a run whose log stalls (a request hung on a dead socket after laptop sleep or a network change never returns).

Run from the repo root, e.g.
  python -u scripts/fetch_supervised.py --candidates data/ztf/crossings_starlink_samenight.csv \
      --all-candidates data/ztf/crossings_starlink.csv --tag starlink2022 --log data/ztf/fetch_starlink2022.log
Policy (IRSA): one stream only; on 'STOPPED: server busy' wait 30 min, then one health-check request per 30 min;
never re-request candidates already completed (in the manifest, or finished — dropped or not — in the log).
"""
import argparse
import csv
import re
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# 30 min: when IRSA serves 0.13 MB/s (2026-12-27), a calibration reads up to 8 masks without a log line (19 min);
# the earlier 10 min stopped a working run
STALL_S = 1800
BUSY_WAIT_S = 1800
# shared across parallel supervisors: when any stream sees IRSA busy, all pause (and running fetches are stopped)
FLAG = ROOT / "data/ztf/_irsa_busy.flag"
HEALTH_FILE = ("https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/2022/1019/130938/"
               "ztf_20221019130938_000586_zi_c10_o_q4_mskimg.fits")
HEALTH = ("https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?WHERE=filefracday%3D20221022131331%20AND%20"
          "ccdid%3D1%20AND%20qid%3D1&COLUMNS=field&ct=csv")


def completed(log: Path, manifest: Path) -> set[str]:
    """Pass ids finished in an earlier run: in the manifest, or with a header line not followed by an interruption."""
    done = {r["pass_id"] for r in csv.DictReader(open(manifest))} if manifest.exists() else set()
    if not log.exists():
        return done
    cur = None
    for line in log.read_text(errors="replace").splitlines():
        m = re.match(r"^(\d{14}_\S+?): ", line)
        if m:
            if cur:
                done.add(cur)
            cur = m.group(1); continue
        if line.startswith(("STOPPED", "=== killed")) or re.match(r"\s*FAILED ", line):
            cur = None
        elif line.startswith("done:") and cur:
            done.add(cur); cur = None
    return done


def healthy() -> bool:
    """Search service answers AND an image file is served (2026-12-04: searches passed while /data/ returned 503)."""
    try:
        # same limit as one try of the fetch's own search (ztf._get): with 60 s a slow but correct search service
        # (30-130 s per query on 2026-12-26) kept the fetch locked out for 13 hours
        with urllib.request.urlopen(HEALTH, timeout=120) as r:
            if r.read(5) != b"field":
                return False
        req = urllib.request.Request(HEALTH_FILE, method="HEAD")
        with urllib.request.urlopen(req, timeout=60) as r:
            return r.status == 200
    except Exception:
        return False


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", required=True); ap.add_argument("--all-candidates", required=True)
    ap.add_argument("--tag", required=True); ap.add_argument("--log", required=True)
    ap.add_argument("--max-cycles", type=int, default=100)
    ap.add_argument("--max-quadrants", type=int, default=0)
    a = ap.parse_args()
    log, manifest = ROOT / a.log, ROOT / f"data/ztf/manifest_{a.tag}.csv"
    todo_path = ROOT / f"data/ztf/_todo_{a.tag}.csv"
    say = lambda s: open(log, "a").write(f"=== {s} {time.strftime('%b %d %H:%M')}\n")
    busy = False
    for _ in range(a.max_cycles):
        if not busy and FLAG.exists() and time.time() - FLAG.stat().st_mtime < BUSY_WAIT_S:
            busy = True; say("another stream flagged IRSA busy: pausing")
        if busy:
            time.sleep(BUSY_WAIT_S)
            ok = healthy(); say(f"health check: {'ok' if ok else 'busy'}")
            if not ok:
                FLAG.touch(); continue
            FLAG.unlink(missing_ok=True); busy = False
        rows = list(csv.DictReader(open(ROOT / a.candidates)))
        done = completed(log, manifest)
        left = [r for r in rows if f"{r['filefracday']}_{r['name']}" not in done]
        if not left:
            say("all candidates completed"); return
        with open(todo_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(left)
        say(f"run ({len(left)} left)")
        with open(log, "a") as fh:
            p = subprocess.Popen([sys.executable, "-u", str(ROOT / "scripts/ztf_fetch_crossings.py"), "--candidates",
                                  str(todo_path.relative_to(ROOT)), "--all-candidates", a.all_candidates, "--tag", a.tag,
                                  "--max-quadrants", str(a.max_quadrants)],
                                 cwd=ROOT, stdout=fh, stderr=subprocess.STDOUT)
        killed, t_start = False, time.time()
        while p.poll() is None:
            time.sleep(30)
            if FLAG.exists() and FLAG.stat().st_mtime > t_start:
                p.kill(); p.wait(); say("stopped: another stream flagged IRSA busy"); busy = True; break
            if time.time() - log.stat().st_mtime > STALL_S:
                p.kill(); p.wait(); killed = True
        if busy:
            continue
        if killed:
            # a stall before any candidate completed means IRSA itself is not answering: back off like a 503
            progressed = len(completed(log, manifest)) > len(done)
            say(f"killed: no progress for {STALL_S // 60} min" + ("" if progressed else " (nothing completed: treat as busy)"))
            busy = not progressed
            if busy:
                FLAG.touch()
            continue
        tail = log.read_text(errors="replace").splitlines()[-3:]
        if any(t.startswith("STOPPED") for t in tail):
            busy = True; FLAG.touch(); continue
        say("fetch finished"); return
    say("max cycles reached")


if __name__ == "__main__":
    main()
