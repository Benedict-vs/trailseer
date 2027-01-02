#!/usr/bin/env python
"""How much wobble should a streak show when the satellite moves slowly? (feasibility of a speed test, no data of any test used)
Frozen layers (shapes and profiles of ztf_consistency_scan.py) seen from satellites of different angular rate, with ERA5 winds of cached nights.
usage: ztf_sweep_expected.py ERA5_DIR [ERA5_DIR ...]"""
import sys, warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
warnings.simplefilter("ignore")
import ztf_consistency_scan as CS  # noqa: E402
from trailseer import ztf  # noqa: E402

AS = 206264.8; X = 1.5                                                      # airmass at which all satellites are compared
RATES = {"Starlink 550 km (2000)": 2000., "OneWeb 1200 km (1000)": 1000., "1500 km (750)": 750., "3000 km (350)": 350., "5000 km (200)": 200., "7000 km (130)": 130., "GPS 20200 km (35)": 35., "star (0)": 0.}
BANDS = ((5., 10.), (10., 15.), (15., 25.), (15., 45.))


def level(h, c, w, rate, sh, f):
    """Mean PSD over random streak directions of the layers (h, c) for wind vectors w(h) at airmass X [arcsec^2/Hz]."""
    out = 0.
    for a in np.radians(np.arange(0, 360, 45)):
        u = np.array([np.cos(a), np.sin(a)]); v = rate / AS * h[:, None] * X * u - w      # projection of the wind on the sky left out: 20-30% of a 20 m/s vector
        V = np.maximum(np.hypot(*v.T), .5); th = np.arctan2(v @ [-u[1], u[0]], v @ u)
        out = out + sum(ci * X / CS.J_REF * sh(f, Vi, t) for ci, Vi, t in zip(c, V, th))
    return out / 8


if __name__ == "__main__":
    files = sorted(f for d in sys.argv[1:] for f in Path(d).glob("*.npz"))[::6]; f = np.arange(5., 46., 2.5); P = CS.profiles(); print(f"{len(files)} ERA5 hours; airmass {X}; wobble power relative to the Starlink row, median over the hours [10-90%]")
    for L0 in (8., 25.):
        sh = CS.Shape2(L0)
        for pn in ("single 6 km", "single 10 km", "single 14 km", "HV-5/7 free", "HV-5/7 full"):
            h, c = P[pn]; R = {}
            for k, r in RATES.items():
                R[k] = []
                for g in files:
                    d = np.load(g); w = np.stack([np.interp(ztf.ZTF_ALT + h, d["z_m"], d[q]) for q in "uv"], 1); R[k].append(level(h, c, w, r, sh, f))
            R = {k: np.array(v) for k, v in R.items()}; ref = R["Starlink 550 km (2000)"]; print(f"\n{pn}, L0 {L0:.0f} m; Starlink level at 25 Hz {np.median(ref[:, f == 25]):.1e} arcsec^2/Hz; seeing of these layers at zenith {CS.seeing(c.sum()):.2f} arcsec")
            print("   " + " " * 24 + "".join(f"{f'{a:.0f}-{b:.0f} Hz':>22s}" for a, b in BANDS))
            for k, v in R.items():
                q = [np.percentile((v / ref)[:, (f >= a) & (f <= b)].mean(1), [50, 10, 90]) for a, b in BANDS]; print(f"   {k:24s}" + "".join(f"{x[0]:8.3f} [{x[1]:.3f}-{x[2]:.3f}]".rjust(22) for x in q))
