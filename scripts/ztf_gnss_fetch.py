"""Download the science images of docs/gnss_clock_candidates.csv (one per navigation-satellite trail), one at a time.
Run only through scripts/fetch_supervised.py --script scripts/ztf_gnss_fetch.py; same log lines as ztf_fetch_crossings.py."""
import argparse
import csv
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import ztf  # noqa: E402

SIZE = 37_872_000


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", required=True); ap.add_argument("--all-candidates"); ap.add_argument("--tag", required=True)
    ap.add_argument("--max-quadrants")
    a = ap.parse_args()
    out = ROOT / f"data/ztf/manifest_{a.tag}.csv"
    rows = list(csv.DictReader(open(out))) if out.exists() else []
    for r in csv.DictReader(open(ROOT / a.candidates)):
        pid = f"{r['filefracday']}_{r['name']}"
        if pid in {x["pass_id"] for x in rows}:
            continue
        d = ROOT / f"data/ztf/{r['filefracday']}_f{int(r['field'])}_c{int(r['ccd']):02d}_q{r['qid']}"
        rec = dict(filefracday=r["filefracday"], field=r["field"], filtercode=r["filt"], ccdid=r["ccd"], qid=r["qid"], imgtypecode="o")
        t0 = time.time()
        try:
            f = ztf.download(rec, "sciimg.fits", d); n = f.stat().st_size
            if n != SIZE:
                raise ValueError(f"size {n}")
        except ztf.ServerBusy as e:
            print(f"STOPPED: server busy ({e})", flush=True); return
        except Exception as e:
            print(f"  FAILED {pid}: {type(e).__name__}: {e}", flush=True); time.sleep(2); continue
        print(f"{pid}: {f.name} {n / 1e6:.1f} MB in {time.time() - t0:.0f} s", flush=True)
        rows.append(dict(pass_id=pid, night=r["night"], sat=r["sat"], dir=str(d.relative_to(ROOT)), sci=f.name))
        with open(out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        time.sleep(1)
    print(f"done: {len(rows)} images -> {out}")


if __name__ == "__main__":
    main()
