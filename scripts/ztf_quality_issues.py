"""What needs fixing before new data: three pipeline problems, shown on real OneWeb quadrants (post hoc diagnostics).

Run from the repo root:  python -u scripts/ztf_quality_issues.py
Local data only. Writes figures/ztf_quality_issues.png.
  Row 1  a quadrant corrupted by a non-atmospheric excursion (ONEWEB-0319 c7q4) vs its clean neighbour (c7q1)
  Row 2  (left, middle) the pixel-lattice line: streak crossing pixel columns at rate*|u_x| (ONEWEB-0319 c11q1),
         unmasked, and what it does to the fitted V; (right) the noise control vs the actual white level, all quadrants
"""
import csv
import dataclasses
import pickle
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import pipeline, spectra, stitch, streak, ztf  # noqa: E402

GRID = np.linspace(0.8, 3.4, 131)
SHAPE = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
PID = "20221014496065_ONEWEB-0319"
QCSV = ROOT / "data/ztf/stitched_quadrants_oneweb.csv"


def rows() -> dict[str, dict]:
    out = {}
    for r in csv.DictReader(open(QCSV)):
        if r["pass_id"] == PID and not r["error"]:
            r["fs"] = pickle.load(open(ROOT / r["dir"] / f"framespectrum_{r['name']}.pkl", "rb"))
            out[f"c{r['ccd']}q{r['qid']}"] = r
    return out


def extract(r: dict):
    d = ROOT / r["dir"]
    img = fits.getdata(d / r["sci"]).astype(float)
    h = fits.getheader(d / r["sci"])
    jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
    jd, c = stitch.track_icrs(r["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(r["tle1"], r["tle2"]))
    c = stitch.shift_track(c, float(r["dlon_deg"]), float(r["dlat_deg"]))
    trk = stitch.quadrant_track(fits.getheader(d / r["msk"]), jd, c)
    sel, _ = stitch.select_mask(fits.getdata(d / r["msk"]), trk, 150.0)
    g, ft, _ = streak.extract(img, sel, method="template", gain=float(h.get("GAIN", 6.0)),
                              read_noise_e=float(h.get("READNOI", 8.7)))
    return img, g, ft


def fit(fs) -> tuple[float, np.ndarray, np.ndarray]:
    nll, best = pipeline.one_layer_profile(fs, SHAPE, GRID)
    return 10 ** best[1], nll, best


def main() -> None:
    warnings.simplefilter("ignore")
    R = rows()
    bad, good, lat = R["c7q4"], R["c7q1"], R["c11q1"]
    fig, ax = plt.subplots(2, 3, figsize=(19, 10.5))

    # ---- row 1: corrupted quadrant
    a = ax[0, 0]
    for r, c, off, lab in [(good, "C1", 0.0, "c7q1 (clean)"), (bad, "C3", -4.0, "c7q4 (corrupted, offset −4″)")]:
        fs = r["fs"]
        a.plot(fs.t, fs.y + off, color=c, lw=0.5,
               label=f"{lab}: rms {np.std(fs.y):.2f}″, rms/MAD {np.std(fs.y) / (1.4826 * np.median(np.abs(fs.y - np.median(fs.y)))):.1f}")
    a.axhspan(-0.3, 0.3, color="C2", alpha=0.08, label="typical atmospheric tilt range (±0.3″)")
    a.set_xlabel("time along the streak [s]"); a.set_ylabel("detrended cross-track centroid [″]")
    a.legend(fontsize=7.5, loc="lower left"); a.grid(alpha=0.25)
    a.set_title("1a  Same pass, neighbouring quadrants: one wobble is ~10× too large", fontsize=9.5)

    img, g, ft = extract(bad)
    fs = bad["fs"]
    i = int(np.argmax(np.abs(fs.y)))
    sc = streak.centroid_series(ft, pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=float(bad["rate_px_s"]) * ztf.ZTF_PIXSCALE,
                                trim=pipeline.TRIM)["s"][i]           # along-track position of the largest excursion
    sky = np.median(img)
    ss, pp = np.meshgrid(np.arange(sc - 90, sc + 90.25, 0.5), np.arange(-14, 14.1, 0.2))
    X = g.centre[0] + ss * g.u[0] + pp * g.n[0]; Y = g.centre[1] + ss * g.u[1] + pp * g.n[1]
    z = map_coordinates(img - sky, [Y, X], order=1)
    a = ax[0, 1]
    a.imshow(z, origin="lower", cmap="magma", aspect="auto", extent=(sc - 90, sc + 90, -14, 14), vmin=0,
             vmax=np.percentile(z[np.abs(pp) < 1.5], 95))
    m = (ft.s > sc - 90) & (ft.s < sc + 90)
    a.plot(ft.s[m], ft.mu[m], color="c", lw=0.9, label="fitted centroid per 1-px bin")
    a.axvline(sc, color="w", ls=":", lw=0.8)
    a.set_ylim(-14, 14); a.legend(fontsize=7.5, loc="upper right")
    a.set_xlabel("along track s [px]"); a.set_ylabel("cross track p [px]")
    a.set_title(f"1b  c7q4 at its largest excursion (dotted): NO streak here. The track runs {float(bad['t_in_s']):.1f}–"
                f"{float(bad['t_out_s']):.1f} s,\nbut the shutter closes at 30 s: the fit chases noise and hits its ±6 px bounds",
                fontsize=9.5)

    a = ax[0, 2]
    for r, c, lab in [(good, "C1", "c7q1 clean"), (bad, "C3", "c7q4 corrupted")]:
        V, _, best = fit(r["fs"])
        fs = r["fs"]
        a.plot(fs.f, fs.P, color=c, lw=1.0, label=f"{lab}: fitted V = {V:.0f} m/s, 'SNR' = {float(r['snr_5_50']):.0f}")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=7.5)
    a.set_xlabel("frequency [Hz]"); a.set_ylabel("PSD [arcsec²/Hz]")
    a.set_title("1c  The excursions add broadband power: huge 'SNR', biased V\n"
                "(rms > 0.4″: OneWeb 26/135, Starlink 11/154; V +0.18 dex high.\nAbout half: track runs past shutter open/close; rest: stars, dense fields)", fontsize=9.5)

    # ---- row 2 left/middle: pixel-lattice line
    fs = lat["fs"]
    f_lat = abs(np.cos(np.radians(fs.angle_deg))) / fs.dt     # streak crosses pixel columns at rate*|u_x|
    a = ax[1, 0]
    a.plot(fs.f, fs.P, color="0.4", lw=1.0, label="data (c11q1)")
    a.plot(fs.f[fs.keep], fs.P[fs.keep], ".", color="C1", ms=4, label="bins used in the fit")
    a.plot(fs.f[~fs.keep], fs.P[~fs.keep], "x", color="C3", ms=5, label="bins masked by artefact_mask")
    a.plot(fs.f, fs.P_ctrl_t, color="C0", lw=1.0, label="noise control (synthetic straight streak)")
    for k in (1, 2):
        if k * f_lat < 1 / (2 * fs.dt):
            a.axvline(k * f_lat, color="C2", ls="--", lw=1)
            a.text(k * f_lat, 0.97, f" {k}× pixel-crossing\n {k * f_lat:.0f} Hz", transform=a.get_xaxis_transform(),
                   color="C2", fontsize=7.5, va="top")
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(20, 1 / (2 * fs.dt)); a.grid(True, which="both", alpha=0.2)
    a.legend(fontsize=7.5, loc="lower left"); a.set_xlabel("frequency [Hz]"); a.set_ylabel("PSD [arcsec²/Hz]")
    a.set_title(f"2a  Streak at {fs.angle_deg:.0f}° crosses pixel columns at rate·|cos θ| = {f_lat:.0f} Hz:\n"
                "a strong line inside the fit band that the mask does not catch", fontsize=9.5)

    a = ax[1, 1]
    V0, nll0, _ = fit(fs)
    keep2 = fs.keep & ~np.any([np.abs(fs.f - k * f_lat) < 2.5 * (fs.f[1] - fs.f[0]) for k in (1, 2)], axis=0)
    V1, nll1, _ = fit(dataclasses.replace(fs, keep=keep2))
    a.plot(10 ** GRID, nll0 - nll0.min(), color="C3", lw=1.6, label=f"as in the analysis: V = {V0:.0f} m/s")
    a.plot(10 ** GRID, nll1 - nll1.min(), color="C0", lw=1.6, label=f"lattice line (±2 bins) masked: V = {V1:.0f} m/s")
    a.set_xscale("log"); a.set_xlim(30, 600); a.set_ylim(0, 30); a.grid(True, which="both", alpha=0.2)
    a.legend(fontsize=7.5); a.set_xlabel("1-layer speed V [m/s]"); a.set_ylabel("Δ negative log-likelihood")
    a.set_title(f"2b  Effect on this quadrant's fit: {np.log10(V1 / V0):+.2f} dex\n"
                "here the line LOWERS V; OneWeb streaks lie nearer the pixel axes, so their lines fall in band far more often", fontsize=9.5)

    # ---- row 2 right: noise control vs actual white level, all quadrants
    a = ax[1, 2]
    for lab, qf, c in [("Starlink", "data/ztf/stitched_quadrants.csv", "C0"),
                       ("OneWeb", "data/ztf/stitched_quadrants_oneweb.csv", "C1")]:
        ratios = []
        F = np.geomspace(20, 800, 60)
        for r in csv.DictReader(open(ROOT / qf)):
            if r["error"] or float(r["snr_5_50"]) < 10:
                continue
            f_ = pickle.load(open(ROOT / r["dir"] / f"framespectrum_{r['name']}.pkl", "rb"))
            q = np.interp(F, f_.f, f_.P / f_.P_ctrl_t, right=np.nan)
            q[F > 1 / (2 * f_.dt)] = np.nan
            ratios.append(q)
        ratios = np.array(ratios)
        med = np.nanmedian(ratios, 0)
        a.fill_between(F, *np.nanpercentile(ratios, [25, 75], 0), color=c, alpha=0.2)
        a.plot(F, med, color=c, lw=1.8, label=f"{lab}: median data / control (25–75%)")
    a.axhline(1, color="k", lw=1, label="what a correct noise control gives at high f")
    a.set_xscale("log"); a.set_yscale("log"); a.set_ylim(0.5, 300); a.grid(True, which="both", alpha=0.2)
    a.legend(fontsize=7.5); a.set_xlabel("frequency [Hz]"); a.set_ylabel("PSD data / PSD noise control")
    a.set_title("3   The 'noise floor' is 3–4× below the real white level:\n"
                "SNR is overstated, 'floor-subtracted' spectra keep excess power", fontsize=9.5)
    for a in ax.ravel():
        a.xaxis.set_minor_formatter(NullFormatter())        # avoid overlapping minor labels on log axes
    fig.suptitle("What needs fixing before new data (post hoc diagnostics on ONEWEB-0319 and all quadrants)", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_quality_issues.png", dpi=140); plt.close(fig)
    print(f"written; c7q4 vs c7q1 and lattice refit: V {V0:.0f} -> {V1:.0f} m/s at f_lat {f_lat:.0f} Hz")


if __name__ == "__main__":
    main()
