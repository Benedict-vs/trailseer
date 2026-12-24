"""Where does the extra high-frequency jitter of real streaks come from? (exploratory; docs/noise_floor.md)
Per usable quadrant: white level of the position series (0.6-0.95 Nyquist, lattice bins masked) of the real streak and of the
pipeline's synthetic streak (photon + read noise, same geometry and profile), with everything that could drive the difference.
Writes data/ztf/noise_floor.csv."""
import csv, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import quality as Q  # noqa: E402

SETS = (("SL19", "v2_quadrants_starlink.csv", ["manifest_stitched.csv"]), ("SL22", "v2_quadrants_starlink2022.csv", ["manifest_starlink2022.csv"]),
        ("SL22c", "v2_quadrants_starlink2022c.csv", ["manifest_starlink2022c.csv", "manifest_starlink2022c_iwr.csv"]), ("OW", "v2_quadrants_oneweb.csv", ["manifest_oneweb.csv"]))
HDR = ("GAIN", "READNOI", "SEEING", "AIRMASS", "FILTERID", "MAGLIM", "SATURATE", "EXPTIME")


def row(a: tuple) -> dict:
    tag, q, m = a; warnings.simplefilter("ignore"); d = ROOT / m["dir"]; fs = pickle.load(open(d / f"framespectrum_v2_{q['name']}.pkl", "rb")); h = fits.getheader(d / m["sci"])
    f, fn = fs.f, .5 / fs.dt; lat = Q.lattice_mask(f, fs.dt, fs.angle_deg); w = lat & (f > .6 * fn) & (f < .95 * fn); w0, w1 = fs.meta["s_window"]; s = fs.meta["s_bins"]; amp = fs.meta["amp"][(s >= w0) & (s < w1)]
    out = dict(set=tag, pass_id=q["pass_id"], name=q["name"], night=q["pass_id"][:8], ccd=q["ccd"], qid=q["qid"], W=np.median(fs.P[w]), Wt=np.median(fs.P_ctrl_t[w]), Wg=np.median(fs.P_ctrl_g[w]), amp=np.nanmedian(amp), sig=fs.sigma_px, dt=fs.dt, angle=fs.angle_deg, chi2=fs.chi2_template, n=fs.n_samples, el=q["el"])
    for i, (lo, hi) in enumerate(((.2, .3), (.3, .4), (.4, .5), (.5, .6), (.6, .7), (.7, .8), (.8, .9), (.9, .99))):
        k = lat & (f > lo * fn) & (f <= hi * fn); out[f"r{i}"] = np.median(fs.P[k]) if k.sum() > 3 else np.nan; out[f"c{i}"] = np.median(fs.P_ctrl_t[k]) if k.sum() > 3 else np.nan
    k = lat & fs.keep & (f >= 15) & (f <= 45); out["wob"] = np.mean((fs.P[k] - np.median(fs.P[w])) * (f[k] / 25) ** 2) if k.sum() > 2 else np.nan
    out.update({x: h.get(x, np.nan) for x in HDR}); return out


if __name__ == "__main__":
    J = []
    for tag, qf, ms in SETS:
        M = {(r["pass_id"], r["ccd"], r["qid"]): r for m in ms for r in csv.DictReader(open(D / m))}
        J += [(tag, r, M[(r["pass_id"], r["ccd"], r["qid"])]) for r in csv.DictReader(open(D / qf)) if r["usable"] == "True" and not r["error"]]
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(row, J, chunksize=8))
    with open(D / "noise_floor.csv", "w", newline="") as fh: w = csv.DictWriter(fh, R[0].keys()); w.writeheader(); w.writerows(R)
    print(len(R), "quadrants")
