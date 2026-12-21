"""Reference numbers for the pre-registered star test on ZTF continuous-readout (CRM) data (docs/prereg_crm_star_test.md).

CRM facts used (Daniels et al. 2026, arXiv:2609.22429, Sec. II, Table 1, Fig. 2): shutter open while charge scrolls;
~308 rows per second (Fig. 2: "308 pixels = 1 second"), 1.01"/px ("308 pixels = 312 arcseconds"), PSF FWHM ~2 px = 6 ms,
10 s images of ~3080 rows. Field 802 (RA 324.38344, Dec 54.95): runs 2022-10-14 03:54:35 UT (g) and 04:03:38 UT (i),
308 s each (1976 images over all 64 quadrants).

Computes, offline:
  1. Field-802 elevation / airmass / azimuth / parallactic angle at both runs.
  2. ERA5 wind profile of that hour (cached), jet maximum.
  3. The streak level that night: our analysed passes on 2022-10-14 (amplitude at 25 Hz, 15-45 Hz band, the same
     estimator as the amplitude tests), each mapped to the field-802 airmass with airmass^1 (measured exponent at fixed
     sweep speed 1.04 [0.74, 1.34]); sensitivity for exponents 0.7 and 1.4.
  4. The CRM transfer function H(f) of a star's cross-scan centroid (PSF crossing one row + row boxcar).
  5. A rough photon-noise floor per star at 308 Hz sampling, and the statistical precision of a pair cross-spectrum.
Writes data/ztf/crm_star_predictions.log via stdout.
"""
import csv
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import forward_model as FM, kinematics as K, orbits, spectra, ztf  # noqa: E402

iers.conf.auto_download = False
iers.conf.auto_max_age = None
warnings.simplefilter("ignore")

ROW_HZ = 308.0                  # rows per second (Fig. 2)
PIX = 1.013                     # arcsec per pixel (Fig. 2: 308 px = 312")
SIGMA_PX = 2.0 / 2.355          # PSF sigma in px (FWHM ~2 px, Sec. II)
RUNS = (("g", "2022-10-14T03:54:35", 308.0), ("i", "2022-10-14T04:03:38", 308.0))
NIGHT = "20221014"


def geometry() -> list[dict]:
    ra, dec = orbits.field_centres()[802]
    loc = EarthLocation(lat=ztf.ZTF_LAT * u.deg, lon=ztf.ZTF_LON * u.deg, height=ztf.ZTF_ALT * u.m)
    out = []
    for filt, t0, dur in RUNS:
        t = Time(t0, scale="utc") + dur / 2 * u.s
        c = SkyCoord(ra * u.deg, dec * u.deg)
        aa = c.transform_to(AltAz(obstime=t, location=loc))
        lst = t.sidereal_time("apparent", longitude=ztf.ZTF_LON * u.deg).rad
        ha = lst - np.radians(ra)
        phi, d = np.radians(ztf.ZTF_LAT), np.radians(dec)
        q = np.degrees(np.arctan2(np.sin(ha), np.tan(phi) * np.cos(d) - np.sin(d) * np.cos(ha)))   # parallactic angle
        out.append(dict(filt=filt, t=t, az=float(aa.az.deg), el=float(aa.alt.deg), X=1 / np.sin(aa.alt.rad), q=float(q)))
    return out


def era5(t: Time) -> dict:
    tt = Time(round(t.jd * 24) / 24, format="jd").datetime
    d = np.load(K.CACHE / "era5" / f"era5_{tt:%Y%m%d_%H}.npz")
    return {k: d[k] for k in d.files}


def streak_level(X802: float) -> None:
    P = [p for p in csv.DictReader(open(ROOT / "data/ztf/amplitude_passes.csv")) if p["night"] == NIGHT]
    print(f"\n3. Streak level on {NIGHT}: {len(P)} analysed passes with an amplitude "
          f"({sum(p['cons'] == 'SL' for p in P)} Starlink, {sum(p['cons'] == 'OW' for p in P)} OneWeb); elevations "
          f"{min(float(p['el']) for p in P):.0f}-{max(float(p['el']) for p in P):.0f} deg")
    for gamma in (1.0, 0.7, 1.4):
        for lab, sel in (("all", P), ("Starlink", [p for p in P if p["cons"] == "SL"]), ("OneWeb", [p for p in P if p["cons"] == "OW"])):
            if not sel:
                continue
            x = np.array([float(p["logA"]) - gamma * float(p["lam"]) for p in sel]) + gamma * np.log10(X802)
            med = np.median(x)
            se = 1.2533 * x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 2 else np.nan
            print(f"   airmass^{gamma:.1f}  {lab:8s} (n={len(sel):2d}): S_streak(25 Hz) = {10 ** med:.2e} arcsec^2/Hz "
                  f"(median log {med:+.3f}, SE {se:.3f} dex; pass SD {x.std(ddof=1):.2f} dex; IQR {10 ** np.percentile(x, 25):.1e}-{10 ** np.percentile(x, 75):.1e})")


def main() -> None:
    G = geometry()
    print("1. Field 802 geometry (mid-run):")
    for g in G:
        print(f"   {g['filt']} run {g['t'].iso[:19]}: az {g['az']:.1f}, el {g['el']:.1f}, airmass {g['X']:.3f}, parallactic angle {g['q']:+.1f} deg")
    X802 = float(np.mean([g["X"] for g in G]))

    prof = era5(G[0]["t"])
    z, sp = prof["z_m"], np.hypot(prof["u"], prof["v"])
    dirn = (np.degrees(np.arctan2(-prof["u"], -prof["v"])) % 360)    # meteorological direction (from)
    print("\n2. ERA5 wind (cached hour), height above sea level:")
    for zz in (2000, 4000, 6000, 8000, 10000, 12000, 14000, 16000):
        i = int(np.argmin(abs(z - zz)))
        print(f"   z {z[i]:7.0f} m: {sp[i]:5.1f} m/s from {dirn[i]:5.1f} deg")
    m = (z > 6000) & (z < 16000)
    print(f"   jet maximum (6-16 km): {sp[m].max():.1f} m/s at {z[m][np.argmax(sp[m])]:.0f} m")

    streak_level(X802)

    f = np.array([10.0, 15.0, 25.0, 45.0, 60.0, 100.0, 150.0])
    H = spectra.transfer_along_track(f, 1 / ROW_HZ, SIGMA_PX)
    print("\n4. CRM cross-scan centroid transfer H(f) (PSF crossing one row, sigma 0.85 px, plus row boxcar):")
    print("   " + "  ".join(f"{a:.0f} Hz: {b:.3f}" for a, b in zip(f, H)))
    print("   -> 15-45 Hz usable (H >= 0.5); 100-150 Hz carries < 1% of the signal: white floor estimated there.")

    print("\n5. Rough photon-noise floor per star (forward_model zero point, throughput 0.3, PSF sigma 0.86\"; order of magnitude only):")
    omega = (PIX / FM.ARCSEC) * ROW_HZ
    for mag in (8, 10, 11, 12):
        Pn, dt, N, sc = FM.centroid_noise_psd(omega, ztf.ZTF_APERTURE * np.sqrt(1 - ztf.ZTF_EPS ** 2), mag=mag, pix=PIX,
                                              sigma_psf=SIGMA_PX * PIX, thru=0.3)
        print(f"   mag {mag:2d}: {N:9.0f} e-/sample, sigma_c {sc:.4f}\", white floor {Pn:.1e} arcsec^2/Hz")
    seg, band = 0.2, (15.0, 45.0)
    n_seg = int(2 * 10.0 / seg - 1) * int(308 // 10)
    n_bins = int((band[1] - band[0]) / (1 / seg)) + 1
    print(f"\n   Precision: 0.2 s Welch segments, 50% overlap -> {n_seg} segments per 308 s run per star, {n_bins} bins in "
          f"15-45 Hz: one pair's band-averaged cross-spectrum has a relative SE ~ 1/sqrt({n_seg * n_bins}) = "
          f"{1 / np.sqrt(n_seg * n_bins):.3f} of sqrt(P_x P_y) (noise-dominated stars), and no noise bias.")


if __name__ == "__main__":
    main()
