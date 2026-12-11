"""Stitched download of satellite passes found by ztf_find_crossings.py (no Mróz seed; local orbits only).

Run from the repo root:
  python -u scripts/ztf_fetch_crossings.py --candidates data/ztf/crossings_validation.csv --tag validation --known
  python -u scripts/ztf_fetch_crossings.py --candidates data/ztf/crossings_oneweb_sample.csv --tag oneweb
Per candidate (exposure, satellite), as in ztf_fetch_stitched.py except for the calibration:
  1. SGP4 track from the local TLE store over the exposure +- PAD_S; quadrants crossed (IBE corners).
  2. Seedless cross-track calibration (stitch.seedless_offset): try crossed quadrants with the longest predicted
     chord first (at most N_CAL masks); the first with a mask line within 600 px and 1 deg of the prediction
     calibrates the whole pass. None found -> pass dropped.
  3. Per quadrant: infobits == 0; ambiguity vs every other catalogued object predicted in the exposure
     (CLASH_PX); mask selection within BAND_PX; measured track >= MIN_TRACK_PX; streak detected (> 20 sky sigma).
Element sets used are written into the manifest (tle1, tle2), so the analysis never needs a live query.
--known: restrict to passes in data/ztf/stitched_passes.csv (validation against the seeded calibration).
Writes data/ztf/manifest_<tag>.csv.
"""
import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import orbits, stitch, ztf  # noqa: E402
from ztf_fetch import MIN_TRACK_PX, track_length  # noqa: E402
from ztf_fetch_pairs import streak_detected  # noqa: E402

BAND_PX, PAD_S, CLASH_PX, N_CAL = 150.0, 10.0, 600.0, 8
PAUSE_S = 2.0      # between candidates; one stream only (parallel streams drew IRSA 503s on 2026-11-26)
DATA = ROOT / "data/ztf"


def mean_altitude_km(l2: str) -> float:
    """Altitude of a circular orbit with the TLE mean motion (rev/day); Starlink/OneWeb eccentricities < 0.002."""
    n = float(l2[52:63]) * 2 * np.pi / 86400.0
    return (398600.4418 / n ** 2) ** (1 / 3) - orbits.R_EARTH


def run(cand: dict, others: list[dict], store: orbits.TLEStore, max_q: int = 0) -> list[dict]:
    """max_q > 0: keep only the first max_q usable quadrants in order of decreasing chord length (2026-12-11: the
    amplitude statistic gains little from more quadrants per pass, and IRSA serves ~0.65 MB/s per connection)."""
    norad, name, ff, field = int(cand["norad"]), cand["name"], cand["filefracday"], int(cand["field"])
    jd0 = float(cand["obsjd"]); jd1 = jd0 + 30.0 / 86400
    tle = store.near(norad, jd0)
    jd, c = stitch.track_icrs(name, jd0 - PAD_S / 86400, jd1 + PAD_S / 86400, tle=tle)
    recs = stitch.exposure_quadrants(ff, field)
    xs = [x for x in stitch.crossings(recs, jd, c) if int(x.rec["infobits"]) == 0]
    cal = None
    for x in sorted(xs, key=lambda x: -x.chord_px)[:N_CAL]:
        q = x.rec
        d = DATA / f"{q['filefracday']}_f{int(q['field'])}_c{int(q['ccdid']):02d}_q{q['qid']}"
        mpath = ztf.download(q, "mskimg.fits", d)
        off = stitch.seedless_offset(fits.getheader(mpath), fits.getdata(mpath), jd, c)
        if off is not None:
            cal = (off, f"c{int(q['ccdid']):02d}q{q['qid']}")
            break
    if cal is None:
        print(f"{ff}_{name}: no mask line near the prediction in {min(N_CAL, len(xs))} quadrants, dropped", flush=True)
        return []
    (dlon, dlat, d_px, dang), cq = cal
    c = stitch.shift_track(c, dlon, dlat)
    xs = stitch.crossings(recs, jd, c)
    if max_q:
        xs = sorted(xs, key=lambda x: -x.chord_px)
    oth = {}
    for o in others:
        if int(o["norad"]) != norad and (t := store.near(int(o["norad"]), jd0)) is not None:
            oth[o["name"]] = stitch.track_icrs(o["name"], jd0 - PAD_S / 86400, jd1 + PAD_S / 86400, tle=t)
    print(f"{ff}_{name}: calibrated on {cq}: {d_px:+.0f} px, {dang:+.2f} deg; {len(xs)} quadrants on track; "
          f"{len(oth)} other catalogued objects in exposure", flush=True)
    rows = []
    for x in xs:
        if max_q and len(rows) >= max_q:
            break
        q = x.rec
        t_in, t_out = x.t_in_s - PAD_S, x.t_out_s - PAD_S
        tag = f"    c{int(q['ccdid']):02d} q{q['qid']} t={t_in:5.2f}-{t_out:5.2f} s"
        if int(q["infobits"]) != 0:
            print(f"{tag}: infobits {q['infobits']}, skipped", flush=True); continue
        d = DATA / f"{q['filefracday']}_f{int(q['field'])}_c{int(q['ccdid']):02d}_q{q['qid']}"
        mpath = ztf.download(q, "mskimg.fits", d)
        msk, mh = fits.getdata(mpath), fits.getheader(mpath)
        trk = stitch.quadrant_track(mh, jd, c)
        if trk is None:
            print(f"{tag}: track misses the pixel grid, skipped", flush=True); continue
        clash = [n for n, (jo, co) in oth.items()
                 if (to := stitch.quadrant_track(mh, jo, co)) is not None and np.median(trk.distance(to.x, to.y)) < CLASH_PX]
        if clash:
            print(f"{tag}: ambiguous ({', '.join(clash)}), skipped", flush=True); continue
        sel, nkept = stitch.select_mask(msk, trk, BAND_PX)
        L = track_length(sel)
        if nkept < 100 or L < MIN_TRACK_PX:
            print(f"{tag}: measured track {L:.0f} px, skipped", flush=True); continue
        spath = ztf.download(q, "sciimg.fits", d)
        ok, snr = streak_detected(fits.getdata(spath).astype(float), sel)
        if not ok:
            print(f"{tag}: streak not detected (peak {snr:.1f} sky sigma), skipped", flush=True); continue
        print(f"{tag}: OK  track {L:.0f} px, {trk.rate_px_s:.0f} px/s, peak {snr:.0f} sky sigma", flush=True)
        rows.append(dict(pass_id=f"{ff}_{name}", name=name, norad=norad, samples=cand.get("samples", ""), pair_ids="",
                         jd=cand["obsjd"], alt=cand["el_deg"], az="", sat_alt_km=round(mean_altitude_km(tle[1]), 1), ang_vel="",
                         field=q["field"], ccd=q["ccdid"], qid=q["qid"], t_in_s=round(t_in, 3), t_out_s=round(t_out, 3),
                         rate_px_s=round(trk.rate_px_s, 2), track_px=round(L), peak_snr=round(snr, 1), seed=0,
                         dlon_deg=dlon, dlat_deg=dlat, seed_offset_px=round(d_px, 1), calib_quadrant=cq,
                         dir=str(d.relative_to(ROOT)), sci=spath.name, msk=mpath.name, tle1=tle[0], tle2=tle[1]))
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", required=True); ap.add_argument("--tag", required=True)
    ap.add_argument("--known", action="store_true"); ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--all-candidates", default="", help="full candidate list for the ambiguity check (when sharded)")
    ap.add_argument("--max-quadrants", type=int, default=0, help="keep at most N usable quadrants per pass (longest chords first)")
    a = ap.parse_args()
    cands = list(csv.DictReader(open(ROOT / a.candidates)))
    allc = list(csv.DictReader(open(ROOT / a.all_candidates))) if a.all_candidates else cands
    if a.known:
        known = {tuple(p["pass_id"].split("_", 1)) for p in csv.DictReader(open(DATA / "stitched_passes.csv"))}
        todo = [r for r in cands if (r["filefracday"], r["name"]) in known]
        keep = set(json.load(open(ROOT / "data/cache/satcat_names.json")).values())
    else:
        todo = cands
        keep = {int(r["norad"]) for r in allc}
    if a.limit:
        todo = todo[:a.limit]
    store = orbits.TLEStore.default(keep=keep)
    out = DATA / f"manifest_{a.tag}.csv"
    done = {r["pass_id"] for r in csv.DictReader(open(out))} if out.exists() else set()
    rows = list(csv.DictReader(open(out))) if out.exists() else []
    for cnd in todo:
        if f"{cnd['filefracday']}_{cnd['name']}" in done:
            continue
        others = [r for r in allc if r["filefracday"] == cnd["filefracday"]]
        try:
            rows += run(cnd, others, store, a.max_quadrants)
        except ztf.ServerBusy as e:
            print(f"STOPPED: server busy ({e}); resume later, single stream", flush=True)
            break
        except Exception as e:
            print(f"  FAILED {cnd['filefracday']}_{cnd['name']}: {type(e).__name__}: {e}", flush=True)
        time.sleep(PAUSE_S)
        if rows:
            with open(out, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"done: {len(rows)} usable quadrants over {len({r['pass_id'] for r in rows})} passes -> {out}")


if __name__ == "__main__":
    main()
