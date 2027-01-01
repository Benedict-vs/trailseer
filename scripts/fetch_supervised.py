"""Supervise a long single-stream IRSA fetch (ztf_fetch_crossings.py): resume, back off when IRSA is busy, and restart
a run whose log stalls (a request hung on a dead socket after laptop sleep or a network change never returns).

Run from the repo root, e.g.
  python -u scripts/fetch_supervised.py --candidates data/ztf/crossings_starlink_samenight.csv \
      --all-candidates data/ztf/crossings_starlink.csv --tag starlink2022 --log data/ztf/fetch_starlink2022.log
Policy (IRSA): one stream only; on 'STOPPED: server busy' wait 30 min, then one health-check request per 30 min;
never re-request candidates already completed (in the manifest, or finished — dropped or not — in the log).
Ends only with 'all candidates completed' (every candidate finished) or 'halted' (a candidate failed twice with
something other than a network error, or a run made no progress): candidates that failed are retried after a pause.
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
# the health check reads this much of HEALTH_FILE and wants it within HEALTH_READ_S (0.07 MB/s; below that a pass
# cannot finish inside STALL_S)
HEALTH_BYTES, HEALTH_READ_S = 2_000_000, 30.0
HEADER = re.compile(r"^(\d{14}_.+?): ")                     # names may hold a space: "STARLINK-1130 (DARKSAT)"
FAILED = re.compile(r"\s*FAILED (\d{14}_.+?): (\w+)")
# exception names (as ztf_fetch_crossings.py prints them) that mean the transfer broke; anything else is a fault of
# the candidate itself and is not retried for ever
NETWORK = {"ConnectionResetError", "ConnectionAbortedError", "ConnectionRefusedError", "BrokenPipeError", "TimeoutError",
           "URLError", "IncompleteRead", "RemoteDisconnected", "SSLError", "SSLEOFError", "gaierror"}
FAIL_RUN = 3     # candidates failing one after the other: the server is not delivering, stop asking


def completed(log: Path, manifest: Path) -> set[str]:
    """Pass ids finished in an earlier run: in the manifest, or with a header line not followed by an interruption.
    Every line of the supervisor ('=== ...') counts as one: after a crash of the supervisor itself the log goes on with '=== run'."""
    done = {r["pass_id"] for r in csv.DictReader(open(manifest))} if manifest.exists() else set()
    if not log.exists():
        return done
    cur = None
    for line in log.read_text(errors="replace").splitlines():
        m = HEADER.match(line)
        if m:
            if cur:
                done.add(cur)
            cur = m.group(1); continue
        f = FAILED.match(line)
        if f:
            if cur and cur != f.group(1):      # the failure belongs to the next candidate: the one before it finished
                done.add(cur)
            cur = None
        elif line.startswith(("STOPPED", "=== ")) or re.match(r"\s*FAILED ", line):
            cur = None
        elif line.startswith("done:") and cur:
            done.add(cur); cur = None
    return done


def failed_in_a_row(lines: list[str]) -> int:
    """Number of candidates that failed one after the other at the end of `lines` (the log lines of one run)."""
    streak, pending = 0, None
    for line in lines:
        m = HEADER.match(line)
        if m:
            if pending:                        # the candidate before got past its header and did not fail
                streak = 0
            pending = m.group(1); continue
        f = FAILED.match(line)
        if f:
            if pending and pending != f.group(1):
                streak = 0
            streak += 1; pending = None
    return streak


def faulty(log: Path) -> dict[str, list[str]]:
    """Candidates that failed at least twice with something other than a network error: pass id -> error names.
    A line '=== cleared: <reason>', written by hand into the log once the cause is repaired, starts the count again."""
    seen: dict[str, list[str]] = {}
    for line in log.read_text(errors="replace").splitlines() if log.exists() else []:
        if line.startswith("=== cleared"):
            seen.clear()
        f = FAILED.match(line)
        if f and f.group(2) not in NETWORK:
            seen.setdefault(f.group(1), []).append(f.group(2))
    return {k: v for k, v in seen.items() if len(v) >= 2}


def healthy() -> tuple[bool, str]:
    """Search service answers AND an image file is really transferred. Returns (ok, what was measured).
    2026-12-04: searches passed while /data/ returned 503. 2026-12-27: a HEAD request on the file passed for hours
    while every transfer was reset after about 0.2 MB, so the start of the file is read and must come at a usable rate."""
    t0 = time.time()
    try:
        # same limit as one try of the fetch's own search (ztf._get): with 60 s a slow but correct search service
        # (30-130 s per query on 2026-12-26) kept the fetch locked out for 13 hours
        with urllib.request.urlopen(HEALTH, timeout=120) as r:
            if r.read(5) != b"field":
                return False, "search answered with something else"
    except Exception as e:
        return False, f"search {type(e).__name__} after {time.time() - t0:.0f} s"
    t_search, t0, n = time.time() - t0, time.time(), 0
    try:
        with urllib.request.urlopen(HEALTH_FILE, timeout=60) as r:
            while n < HEALTH_BYTES and time.time() - t0 <= HEALTH_READ_S:
                b = r.read(65536)
                if not b:
                    break
                n += len(b)
    except Exception as e:
        return False, f"search {t_search:.0f} s, image {type(e).__name__} after {n / 1e6:.2f} MB"
    return n >= HEALTH_BYTES, f"search {t_search:.0f} s, image {n / 1e6 / max(time.time() - t0, 1e-3):.2f} MB/s"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", required=True); ap.add_argument("--all-candidates", required=True)
    ap.add_argument("--tag", required=True); ap.add_argument("--log", required=True)
    ap.add_argument("--max-cycles", type=int, default=100)
    ap.add_argument("--max-quadrants", type=int, default=0)
    ap.add_argument("--script", default="scripts/ztf_fetch_crossings.py",
                    help="fetch script to supervise: same arguments, same log lines ('<pass id>: ...', 'FAILED <pass id>: ...', 'done:')")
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
            ok, what = healthy(); say(f"health check: {'ok' if ok else 'busy'} ({what})")
            if not ok:
                FLAG.touch(); continue
            FLAG.unlink(missing_ok=True); busy = False
        rows = list(csv.DictReader(open(ROOT / a.candidates)))
        done = completed(log, manifest)
        left = [r for r in rows if f"{r['filefracday']}_{r['name']}" not in done]
        if not left:
            say("all candidates completed"); return
        bad = {k: v for k, v in faulty(log).items() if k in {f"{r['filefracday']}_{r['name']}" for r in left}}
        if bad:
            say("halted: failed twice without a network error: " + ", ".join(f"{k} ({v[-1]})" for k, v in bad.items())); return
        with open(todo_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(left)
        say(f"run ({len(left)} left)")
        n_run = len(log.read_text(errors="replace").splitlines())
        with open(log, "a") as fh:
            p = subprocess.Popen([sys.executable, "-u", str(ROOT / a.script), "--candidates",
                                  str(todo_path.relative_to(ROOT)), "--all-candidates", a.all_candidates, "--tag", a.tag,
                                  "--max-quadrants", str(a.max_quadrants)],
                                 cwd=ROOT, stdout=fh, stderr=subprocess.STDOUT)
        run_lines = lambda: log.read_text(errors="replace").splitlines()[n_run:]
        killed, failing, t_start = False, False, time.time()
        while p.poll() is None:
            time.sleep(30)
            if FLAG.exists() and FLAG.stat().st_mtime > t_start:
                p.kill(); p.wait(); say("stopped: another stream flagged IRSA busy"); busy = True; break
            if failed_in_a_row(run_lines()) >= FAIL_RUN:
                p.kill(); p.wait(); failing = True; break
            if time.time() - log.stat().st_mtime > STALL_S:
                p.kill(); p.wait(); killed = True
        if busy:
            continue
        if failing:
            # each failure writes a line, so the stall rule never sees this (2026-12-27: 17 candidates in 2.5 h)
            say(f"killed: {FAIL_RUN} candidates failed in a row (treat as busy)"); busy = True; FLAG.touch(); continue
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
        # The run went through its list. Until 2026-12-27 the supervisor ended here with "fetch finished", also when
        # candidates had failed in the run and were still missing. Now only the count at the top of the loop ends it.
        if any(FAILED.match(l) for l in run_lines()):
            say("run ended with failed candidates: retry after a pause"); busy = True; FLAG.touch()
        elif len(completed(log, manifest)) == len(done):
            say("halted: a run ended without completing a candidate"); return
    say("max cycles reached")


if __name__ == "__main__":
    main()
