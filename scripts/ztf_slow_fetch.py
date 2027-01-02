"""Download the science images of docs/slow_satellites/passes.csv, one at a time. Not to be run before the registration.
  python -u scripts/fetch_supervised.py --script scripts/ztf_slow_fetch.py --candidates docs/slow_satellites/passes.csv --all-candidates docs/slow_satellites/passes.csv --tag slow --log data/ztf/fetch_slow.log --max-cycles 1000"""
import argparse, csv, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
from trailseer import ztf  # noqa: E402

SIZE = 37_872_000


def main() -> None:
    ap = argparse.ArgumentParser(); [ap.add_argument(x) for x in ("--candidates", "--all-candidates", "--tag", "--max-quadrants")]; a = ap.parse_args()
    out = ROOT / f"data/ztf/manifest_{a.tag}.csv"; rows = list(csv.DictReader(open(out))) if out.exists() else []
    for r in csv.DictReader(open(ROOT / a.candidates)):
        pid = f"{r['filefracday']}_{r['name']}"                            # as the supervisor builds it
        if pid in {x["pass_id"] for x in rows}: continue
        d = ROOT / f"data/ztf/{r['filefracday']}_f{int(r['field'])}_c{int(r['ccd']):02d}_q{r['qid']}"; t0 = time.time()
        try:
            f = ztf.download(dict(filefracday=r["filefracday"], field=r["field"], filtercode=r["filt"], ccdid=r["ccd"], qid=r["qid"], imgtypecode="o"), "sciimg.fits", d); n = f.stat().st_size
            if n != SIZE: f.unlink(); raise ValueError(f"size {n}")
        except ztf.ServerBusy as e: print(f"STOPPED: server busy ({e})", flush=True); return
        except Exception as e: print(f"  FAILED {pid}: {type(e).__name__}: {e}", flush=True); time.sleep(2); continue
        print(f"{pid}: {f.name} {n / 1e6:.1f} MB in {time.time() - t0:.0f} s", flush=True); rows.append(dict(pass_id=pid, dir=str(d.relative_to(ROOT)), sci=f.name))
        with open(out, "w", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        time.sleep(1)
    print(f"done: {len(rows)} images -> {out}")


if __name__ == "__main__": main()
