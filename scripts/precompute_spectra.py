"""Cache per-quadrant spectra for a manifest without printing any fitted quantity (keeps a test blind).

Run from the repo root:  python scripts/precompute_spectra.py data/ztf/manifest_oneweb.csv [workers]
For a quiet machine on macOS:  taskpolicy -c background python scripts/precompute_spectra.py <manifest> 2
(efficiency cores only: slower, but low power so the fans stay off).
"""
import csv
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
import ztf_stitched_test as st  # noqa: E402

if __name__ == "__main__":
    warnings.simplefilter("ignore")
    rows = list(csv.DictReader(open(ROOT / sys.argv[1])))
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as ex:
        res = list(ex.map(st.quadrant, rows))
    err = [r for r in res if r["error"]]
    print(f"spectra cached for {len(res) - len(err)}/{len(res)} quadrants; errors: {len(err)}")
    for r in err[:5]:
        print("  ", r["pass_id"], r["ccd"], r["qid"], r["error"][:120])
