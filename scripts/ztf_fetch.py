"""Select and download Starlink-streaked ZTF quadrants for the pseudo-wind scaling test.

Run from the repo root:  python scripts/ztf_fetch.py [--per-group 8]

Selection (fixed before looking at any spectrum):
  * Mróz+2022 rows with 2 < mag < 6, trail-centre elevation > 40 deg.
  * Two orbit groups: LOW (sat altitude <= 430 km, orbit raising) and HIGH (520-560 km, operational).
    The kinematic lever is omega x airmass ~ v_perp / h_sat, which differs ~1.4x between groups.
  * Within each group, elevation strata [40,55), [55,70), [70,90] get equal quotas; inside a stratum,
    candidates are taken in random order (fixed seed), at most one per night.
  * A candidate is kept if IBE finds the quadrant containing the trail centre, infobits == 0, and the
    mask track (bit 0) spans >= 1500 px along its principal axis.
Writes data/ztf/<filefracday>_f<field>_c<ccd>_q<qid>/{sciimg,mskimg} and data/ztf/manifest.csv.
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import streak, ztf  # noqa: E402

GROUPS = {"LOW": (300.0, 430.0), "HIGH": (520.0, 560.0)}
STRATA = [(40.0, 55.0), (55.0, 70.0), (70.0, 90.1)]
MIN_TRACK_PX = 1500.0
DATA = ROOT / "data/ztf"


def track_length(mask: np.ndarray) -> float:
    try:
        g = streak.geometry_from_mask(mask)
    except ValueError:
        return 0.0
    yy, xx = np.nonzero(mask.astype(np.int64) & 1)
    s = (xx - g.centre[0]) * g.u[0] + (yy - g.centre[1]) * g.u[1]
    return float(np.percentile(s, 99.5) - np.percentile(s, 0.5))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-group", type=int, default=8)
    ap.add_argument("--seed", type=int, default=20261124)
    args = ap.parse_args()
    rows = ztf.read_mroz_table(ROOT / "data/catalogs/mroz2022_starlink_table1.txt")
    rng = np.random.default_rng(args.seed)
    manifest = DATA / "manifest.csv"
    done = {}
    if manifest.exists():
        done = {int(r["row"]): r for r in csv.DictReader(open(manifest))}
    out_rows = list(done.values())
    quota = int(np.ceil(args.per_group / len(STRATA)))
    for gname, (hlo, hhi) in GROUPS.items():
        n_group = sum(1 for r in out_rows if r["group"] == gname)
        for elo, ehi in STRATA:
            cand = [r for r in rows if 2 < r.mag < 6 and hlo <= r.sat_alt_km < hhi and elo <= r.alt < ehi]
            rng.shuffle(cand)
            n_stratum = sum(1 for r in out_rows if r["group"] == gname and elo <= float(r["alt"]) < ehi)
            nights = {int(float(r["jd"]) - 0.5) for r in out_rows}
            for r in cand:
                if n_stratum >= quota or n_group >= args.per_group:
                    break
                if r.row in done or int(r.jd - 0.5) in nights:
                    continue
                try:
                    recs = [q for q in ztf.find_quadrants(r) if int(q["infobits"]) == 0]
                except Exception as e:  # network hiccup: skip candidate
                    print(f"  {r.name} query failed: {e}")
                    continue
                if not recs:
                    print(f"  {r.name} row {r.row}: no clean quadrant")
                    continue
                q = recs[0]
                d = DATA / f"{q['filefracday']}_f{int(q['field'])}_c{int(q['ccdid']):02d}_q{q['qid']}"
                mpath = ztf.download(q, "mskimg.fits", d)
                L = track_length(fits.getdata(mpath))
                if L < MIN_TRACK_PX:
                    print(f"  {r.name} row {r.row}: track {L:.0f} px < {MIN_TRACK_PX:.0f}, skipped")
                    continue
                spath = ztf.download(q, "sciimg.fits", d)
                h = fits.getheader(spath)
                rec = dict(row=r.row, group=gname, name=r.name, jd=r.jd, filt=r.filt, mag=r.mag, alt=r.alt, az=r.az,
                           sat_alt_km=r.sat_alt_km, ang_vel=r.ang_vel, omega_airmass=r.omega_airmass,
                           range_km=r.range_km, field=q["field"], ccd=q["ccdid"], qid=q["qid"],
                           seeing_px=h.get("SEEING"), airmass_hdr=h.get("AIRMASS"), windspd=h.get("WINDSPD"),
                           track_px=round(L), dir=str(d.relative_to(ROOT)), sci=spath.name, msk=mpath.name)
                out_rows.append({k: str(v) for k, v in rec.items()})
                nights.add(int(r.jd - 0.5))
                n_stratum += 1
                n_group += 1
                print(f"+ {gname} {r.name} mag {r.mag:.1f} el {r.alt:.0f} orbit {r.sat_alt_km:.0f} km "
                      f"omega*X {r.omega_airmass:.3f} track {L:.0f} px -> {d.name}")
                with open(manifest, "w", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
                    w.writeheader()
                    w.writerows(out_rows)
    print(f"{len(out_rows)} frames in {manifest}")


if __name__ == "__main__":
    main()
