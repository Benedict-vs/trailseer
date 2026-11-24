"""Select and download same-night streak pairs for a controlled pseudo-wind test.

Run from the repo root:  python -u scripts/ztf_fetch_pairs.py

Pair types (selection fixed before any spectrum is seen):
  REPEAT  same satellite, exposures <= 60 s apart (incl. the same exposure on two CCDs/quadrants):
          same atmosphere and nearly the same geometry -> measurement-repeatability control.
  ORBIT   LOW (<= 430 km) x HIGH (>= 520 km) satellites on the same night, <= 30 min apart:
          same atmosphere (to the extent the profile is stable over 30 min), pseudo-wind kernel
          differs by ~1.3-1.9x.
  Cuts: mag < 6, trail-centre elevation > 40 deg; at most 2 ORBIT pairs per night; random order (fixed seed).
  Each frame must pass: IBE quadrant found with infobits == 0, mask track >= 1500 px, and a detected
  streak (median Gaussian peak > 20 sky sigma over 9 probe bins along the line).
Writes data/ztf/<...>/ and data/ztf/manifest_pairs.csv (one row per frame, with pair_id and pair_type).
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import streak, ztf  # noqa: E402
from ztf_fetch import MIN_TRACK_PX, track_length  # noqa: E402

N_REPEAT, N_ORBIT_NIGHTS, MAX_ORBIT_PER_NIGHT = 10, 14, 2
DATA = ROOT / "data/ztf"
OUT = DATA / "manifest_pairs.csv"


def streak_detected(img: np.ndarray, msk: np.ndarray) -> tuple[bool, float]:
    """Median fitted Gaussian peak over 9 probe bins along the mask line, in units of sky sigma."""
    g = streak.refine_geometry(img, streak.geometry_from_mask(msk))
    f = streak.fit_bins_gaussian(img, g, bin_px=5.0, s_range=(-800, 800))
    sky = np.median(img)
    sig = 1.4826 * np.median(np.abs(img - sky))
    amp = np.nanmedian(f.amp[::max(1, len(f.amp) // 9)])
    snr = float(amp / sig) if np.isfinite(amp) else 0.0
    return snr > 20 and np.nanmedian(f.width) > 0.5, snr


def fetch(r: ztf.MrozRow) -> dict | None:
    try:
        recs = [q for q in ztf.find_quadrants(r) if int(q["infobits"]) == 0]
    except Exception as e:
        print(f"    {r.name}: query failed ({e})", flush=True)
        return None
    if not recs:
        print(f"    {r.name} row {r.row}: no clean quadrant", flush=True)
        return None
    q = recs[0]
    d = DATA / f"{q['filefracday']}_f{int(q['field'])}_c{int(q['ccdid']):02d}_q{q['qid']}"
    mpath = ztf.download(q, "mskimg.fits", d)
    msk = fits.getdata(mpath)
    L = track_length(msk)
    if L < MIN_TRACK_PX:
        print(f"    {r.name} row {r.row}: track {L:.0f} px, skipped", flush=True)
        return None
    spath = ztf.download(q, "sciimg.fits", d)
    ok, snr = streak_detected(fits.getdata(spath).astype(float), msk)
    if not ok:
        print(f"    {r.name} row {r.row}: streak not detected at mask line (peak {snr:.1f} sky sigma), skipped", flush=True)
        return None
    return dict(row=r.row, name=r.name, jd=r.jd, filt=r.filt, mag=r.mag, alt=r.alt, az=r.az, sat_alt_km=r.sat_alt_km,
                ang_vel=r.ang_vel, omega_airmass=r.omega_airmass, range_km=r.range_km, field=q["field"],
                ccd=q["ccdid"], qid=q["qid"], track_px=round(L), peak_snr=round(snr, 1),
                dir=str(d.relative_to(ROOT)), sci=spath.name, msk=mpath.name)


def main() -> None:
    rng = np.random.default_rng(20261125)
    rows = [r for r in ztf.read_mroz_table(ROOT / "data/catalogs/mroz2022_starlink_table1.txt") if r.mag < 6 and r.alt > 40]
    night = defaultdict(list)
    for r in rows:
        night[int(r.jd - 0.5)].append(r)
    repeats, orbit = [], defaultdict(list)
    for n, rs in night.items():
        rs.sort(key=lambda r: r.jd)
        for i in range(len(rs)):
            for j in range(i + 1, len(rs)):
                a, b = rs[i], rs[j]
                dt = (b.jd - a.jd) * 86400
                if a.name == b.name and dt <= 60:
                    repeats.append((a, b))
                elif a.name != b.name and dt <= 1800 and min(a.sat_alt_km, b.sat_alt_km) <= 430 \
                        and max(a.sat_alt_km, b.sat_alt_km) >= 520:
                    orbit[n].append((a, b))
    print(f"candidates: {len(repeats)} REPEAT pairs, ORBIT pairs on {len(orbit)} nights", flush=True)
    out, pid = [], 0
    cache = {}

    def get(r):
        if r.row not in cache:
            cache[r.row] = fetch(r)
        return cache[r.row]

    def add(kind, a, b):
        nonlocal pid
        fa = get(a)
        if fa is None:
            return False
        fb = get(b)
        if fb is None or (fa["dir"] == fb["dir"]):
            return False
        pid += 1
        for f in (fa, fb):
            out.append({**f, "pair_id": pid, "pair_type": kind})
        print(f"+ {kind} pair {pid}: {a.name} ({a.sat_alt_km:.0f} km, el {a.alt:.0f}) / {b.name} ({b.sat_alt_km:.0f} km, "
              f"el {b.alt:.0f}), dt {(b.jd - a.jd) * 86400:.0f} s", flush=True)
        with open(OUT, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
            w.writeheader()
            w.writerows(out)
        return True

    rng.shuffle(repeats)
    n_rep = 0
    for a, b in repeats:
        if n_rep >= N_REPEAT:
            break
        n_rep += add("REPEAT", a, b)
    nights = list(orbit)
    rng.shuffle(nights)
    n_nights = 0
    for n in nights:
        if n_nights >= N_ORBIT_NIGHTS:
            break
        ps = orbit[n]
        rng.shuffle(ps)
        k = 0
        for a, b in ps:
            if k >= MAX_ORBIT_PER_NIGHT:
                break
            k += add("ORBIT", a, b)
        n_nights += k > 0
    print(f"done: {n_rep} REPEAT pairs, ORBIT pairs on {n_nights} nights, {len(out)} frame rows -> {OUT}", flush=True)


if __name__ == "__main__":
    main()
