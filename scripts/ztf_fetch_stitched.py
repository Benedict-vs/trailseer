"""Download every quadrant a satellite crosses within the exposures already analysed.

Run from the repo root:  python -u scripts/ztf_fetch_stitched.py [--only REPEAT|ORBIT|DISCOVERY] [--limit N]

Passes: one per (exposure, satellite) in data/ztf/scaling_results.csv and data/ztf/pairs_results.csv with
snr_5_50 >= 10 (the frames already used, so stitched and single-quadrant results compare directly).
Per pass (trailseer.stitch): SGP4 track over SHUTOPEN..SHUTCLSD +- PAD_S, shifted cross-track onto the
streak in the seed quadrant (pass skipped if the angles disagree by > 1 deg) -> quadrants crossed -> 
per quadrant, in this order (cheapest first):
  1. infobits == 0;
  2. mask (has WCS) -> predicted line; keep satellite-track mask pixels within BAND_PX of it;
  3. ambiguity: drop the quadrant if any *other* Mróz satellite of the same exposure predicts a line
     within CLASH_PX of ours inside the quadrant (trains: same shell, near-parallel tracks);
  4. measured track length of the kept mask >= MIN_TRACK_PX (predicted chords are wrong at the track ends);
  5. science image; streak detected at the kept mask line (> 20 sky sigma, as in ztf_fetch_pairs).
Writes data/ztf/<filefracday>_f<field>_c<ccd>_q<qid>/ (shared cache with the earlier fetches) and
data/ztf/manifest_stitched.csv (one row per usable quadrant, keyed by pass_id).
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import stitch, ztf  # noqa: E402
from ztf_fetch import MIN_TRACK_PX, track_length  # noqa: E402
from ztf_fetch_pairs import streak_detected  # noqa: E402

BAND_PX = 150.0           # > residual line error after the seed calibration (tens of px), << spacing of unrelated streaks
PAD_S = 10.0              # along-track TLE timing error is seconds: look for crossings beyond the shutter window
CLASH_PX = 600.0          # other satellites' predictions are uncalibrated (up to ~350 px off): wider exclusion
DATA = ROOT / "data/ztf"
OUT = DATA / "manifest_stitched.csv"


def passes() -> list[dict]:
    """Unique (exposure, satellite) passes from the earlier results, labelled by the sample they came from."""
    out = {}
    for path, default in [(DATA / "scaling_results.csv", "DISCOVERY"), (DATA / "pairs_results.csv", None)]:
        for r in csv.DictReader(open(path)):
            if float(r["snr_5_50"]) < 10:
                continue
            ff, field = r["sci"].split("_")[1], int(r["sci"].split("_")[2])
            key = (ff, r["name"])
            p = out.setdefault(key, dict(pass_id=f"{ff}_{r['name']}", filefracday=ff, field=field, name=r["name"],
                                         jd=r["jd"], alt=r["alt"], az=r["az"], sat_alt_km=r["sat_alt_km"],
                                         ang_vel=r["ang_vel"], seed_dir=r["dir"], seed_sci=r["sci"], samples=set(),
                                         pair_ids=set()))
            p["samples"].add(default or r["pair_type"])
            if default is None:
                p["pair_ids"].add(f"{r['pair_type']}{r['pair_id']}")
    return list(out.values())


def run_pass(p: dict, mroz: list[ztf.MrozRow]) -> list[dict]:
    h = fits.getheader(ROOT / p["seed_dir"] / p["seed_sci"])
    jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
    jd, c = stitch.track_icrs(p["name"], jd0 - PAD_S / 86400, jd1 + PAD_S / 86400)
    seed_msk = ROOT / p["seed_dir"] / p["seed_sci"].replace("sciimg", "mskimg")
    dlon, dlat, d_px, dang = stitch.seed_offset(fits.getheader(seed_msk), fits.getdata(seed_msk), jd, c)
    if abs(dang) > 1.0:
        print(f"{p['pass_id']}: seed mask line {dang:+.1f} deg off the prediction -> identity unclear, pass skipped", flush=True)
        return []
    c = stitch.shift_track(c, dlon, dlat)
    others = {r.name for r in mroz if abs(r.jd - float(h["OBSJD"])) < 5e-5 and r.name != p["name"]}
    other_tracks = {n: stitch.track_icrs(n, jd0 - PAD_S / 86400, jd1 + PAD_S / 86400) for n in others}
    xs = stitch.crossings(stitch.exposure_quadrants(p["filefracday"], p["field"]), jd, c)
    print(f"{p['pass_id']}  ({'/'.join(sorted(p['samples']))} {' '.join(sorted(p['pair_ids']))}): seed offset "
          f"{d_px:+.0f} px, {dang:+.2f} deg; {len(xs)} quadrants on padded track, {len(others)} other catalogued "
          f"satellites in exposure", flush=True)
    rows = []
    for x in xs:
        q = x.rec
        x.t_in_s, x.t_out_s = x.t_in_s - PAD_S, x.t_out_s - PAD_S          # seconds after shutter open
        tag = f"    c{int(q['ccdid']):02d} q{q['qid']} t={x.t_in_s:5.2f}-{x.t_out_s:5.2f} s"
        if int(q["infobits"]) != 0:
            print(f"{tag}: infobits {q['infobits']}, skipped", flush=True)
            continue
        d = DATA / f"{q['filefracday']}_f{int(q['field'])}_c{int(q['ccdid']):02d}_q{q['qid']}"
        mpath = ztf.download(q, "mskimg.fits", d)
        msk, mh = fits.getdata(mpath), fits.getheader(mpath)
        trk = stitch.quadrant_track(mh, jd, c)
        if trk is None:
            print(f"{tag}: track misses the pixel grid, skipped", flush=True)
            continue
        clash = []
        for n, (jo, co) in other_tracks.items():
            to = stitch.quadrant_track(mh, jo, co)
            if to is not None and np.median(trk.distance(to.x, to.y)) < CLASH_PX:
                clash.append(n)
        if clash:
            print(f"{tag}: ambiguous, {', '.join(clash)} within {CLASH_PX:.0f} px, skipped", flush=True)
            continue
        sel, nkept = stitch.select_mask(msk, trk, BAND_PX)
        L = track_length(sel)
        if nkept < 100 or L < MIN_TRACK_PX:
            print(f"{tag}: measured track {L:.0f} px ({nkept} mask px near prediction), skipped", flush=True)
            continue
        spath = ztf.download(q, "sciimg.fits", d)
        ok, snr = streak_detected(fits.getdata(spath).astype(float), sel)
        if not ok:
            print(f"{tag}: streak not detected (peak {snr:.1f} sky sigma), skipped", flush=True)
            continue
        print(f"{tag}: OK  track {L:.0f} px, {trk.rate_px_s:.0f} px/s, peak {snr:.0f} sky sigma", flush=True)
        rows.append(dict(pass_id=p["pass_id"], name=p["name"], samples="/".join(sorted(p["samples"])),
                         pair_ids=" ".join(sorted(p["pair_ids"])), jd=p["jd"], alt=p["alt"], az=p["az"],
                         sat_alt_km=p["sat_alt_km"], ang_vel=p["ang_vel"], field=q["field"], ccd=q["ccdid"],
                         qid=q["qid"], t_in_s=round(x.t_in_s, 3), t_out_s=round(x.t_out_s, 3),
                         rate_px_s=round(trk.rate_px_s, 2), track_px=round(L), peak_snr=round(snr, 1),
                         seed=int(str(d.relative_to(ROOT)) == p["seed_dir"]), dlon_deg=dlon, dlat_deg=dlat,
                         seed_offset_px=round(d_px, 1), dir=str(d.relative_to(ROOT)),
                         sci=spath.name, msk=mpath.name))
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=["REPEAT", "ORBIT", "DISCOVERY"])
    ap.add_argument("--limit", type=int, default=0, help="max passes (0 = all)")
    a = ap.parse_args()
    mroz = ztf.read_mroz_table(ROOT / "data/catalogs/mroz2022_starlink_table1.txt")
    ps = [p for p in passes() if a.only is None or a.only in p["samples"]]
    ps.sort(key=lambda p: (sorted(p["pair_ids"]), p["pass_id"]))     # keeps REPEAT partners adjacent
    if a.limit:
        ps = ps[:a.limit]
    done = {}
    if OUT.exists():
        for r in csv.DictReader(open(OUT)):
            done.setdefault(r["pass_id"], []).append(r)
    rows = [r for v in done.values() for r in v]
    for p in ps:
        if p["pass_id"] in done:
            continue
        try:
            new = run_pass(p, mroz)
        except ztf.ServerBusy as e:
            print(f"STOPPED: server busy ({e}); resume later", flush=True)
            break
        except Exception as e:
            print(f"  FAILED {p['pass_id']}: {e}", flush=True)
            continue
        rows += new
        if rows:
            with open(OUT, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
    n_pass = len({r["pass_id"] for r in rows})
    print(f"done: {len(rows)} usable quadrants over {n_pass} passes -> {OUT}", flush=True)


if __name__ == "__main__":
    main()
