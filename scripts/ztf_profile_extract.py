"""Keep every cross-track profile of a few streak quadrants together with the pipeline's template fit (for judging the fit).
Quadrants: those at the 90/70/50/25th brightness percentile of the flicker sample after its control cut (no other choice).
Writes data/ztf/profile_examples.pkl."""
import csv, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import map_coordinates, median_filter

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_flicker_check as FC, ztf_flicker_extract as FE  # noqa: E402
from trailseer import stitch, streak  # noqa: E402


def job(row: dict) -> dict:
    warnings.simplefilter("ignore")
    d = ROOT / row["dir"]; h = fits.getheader(d / row["sci"]); hm = fits.getheader(d / row["msk"])
    fs = pickle.load(open(d / f"framespectrum_v2_{row['name']}.pkl", "rb")); jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
    gain, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7))
    jd, c = stitch.track_icrs(row["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(row["tle1"], row["tle2"]))
    trk = stitch.quadrant_track(hm, jd, stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"])))
    sel, _ = stitch.select_mask(fits.getdata(d / row["msk"]), trk, 150.0); img = fits.getdata(d / row["sci"]).astype(float)
    geom, ft, tpl = streak.extract(img, sel, method="template", gain=gain, read_noise_e=rn)
    s, p, fi = streak.band_coords(img.shape, geom, 12.0)
    w0, w1 = fs.meta["s_window"]; m = (ft.s >= w0) & (ft.s < w1)
    return dict(pass_id=row["pass_id"], q=(row["ccd"], row["qid"]), geom=geom, fit={k: getattr(ft, k)[m] for k in ft.__dataclass_fields__}, tp=tpl.p, tT=tpl.T,
                s=s, p=p, v=img.ravel()[fi], gain=gain, rn=rn, dt=fs.dt, sigma_px=fs.sigma_px, wob=fs.y)


if __name__ == "__main__":
    R = [r for r in pickle.load(open(ROOT / "data/ztf/flicker_spectra.pkl", "rb")) if FC.bands(r)["ctrl_abs"] <= FC.CTRL_MAX]
    R.sort(key=lambda r: r["counts"]); pick = [R[int(q * (len(R) - 1))] for q in (.9, .7, .5, .25)]
    M = {(r["pass_id"], r["ccd"], r["qid"]): r for _, ms in FE.SETS for m in ms for r in csv.DictReader(open(ROOT / "data/ztf" / m))}
    with ProcessPoolExecutor(4) as ex: out = list(ex.map(job, [M[(r["pass_id"], r["ccd"], r["qid"])] for r in pick]))
    for o, r in zip(out, pick): o["counts"] = r["counts"]; print(o["pass_id"], o["q"], f"{r['counts']:.0f} e-/bin, {len(o['fit']['s'])} bins, median chi2/dof {np.nanmedian(o['fit']['chi2']):.2f}, dt {1e3 * o['dt']:.2f} ms")
    pickle.dump(out, open(ROOT / "data/ztf/profile_examples.pkl", "wb"))
