"""Step-by-step walkthrough, Starlink vs OneWeb: image -> cross-track fit -> wobble -> spectrum -> layer fit ->
predicted vs measured speed -> the whole sample.

Run from the repo root:  python -u scripts/ztf_oneweb_walkthrough.py
Local data only (cached images, spectra, ERA5 profiles, element sets); nothing is downloaded.
Example passes: chosen (after the analysis) as typical ones, i.e. V_pass close to their sample median, >= 4 usable
quadrants and low internal scatter. They illustrate the method; the last figure shows every pass.
  Starlink 20201104509745_STARLINK-1117 (550 km shell, 4 quadrants, V = 160 m/s)
  OneWeb   20221014496065_ONEWEB-0319   (1200 km,       5 quadrants, V = 93 m/s)
Writes figures/ztf_oneweb_walkthrough/01_image.png ... 06_sample.png.
"""
import csv
import json
import pickle
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import map_coordinates
from scipy.signal import periodogram

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import kinematics as K, orbits, pipeline, spectra, stitch, streak, ztf  # noqa: E402

OUT = ROOT / "figures/ztf_oneweb_walkthrough"
GRID = np.linspace(0.8, 3.4, 131)                      # log10 V [m/s], as in ztf_stitched_test
SHAPE = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
H10 = 10e3
EXAMPLES = [("Starlink", "20201104509745_STARLINK-1117", "data/ztf/stitched_quadrants.csv", "C0"),
            ("OneWeb", "20221014496065_ONEWEB-0319", "data/ztf/stitched_quadrants_oneweb.csv", "C1")]


def load(label: str, pid: str, qcsv: str, color: str) -> dict:
    rows = [r for r in csv.DictReader(open(ROOT / qcsv))
            if r["pass_id"] == pid and not r["error"] and float(r["snr_5_50"]) >= 10]
    for r in rows:
        r["fs"] = pickle.load(open(ROOT / r["dir"] / f"framespectrum_{r['name']}.pkl", "rb"))
    rows.sort(key=lambda r: float(r["t_in_s"]))
    snr = np.array([float(r["snr_5_50"]) for r in rows])
    r = rows[int(np.argsort(snr)[len(snr) // 2])]       # the median-SNR quadrant is the worked example
    d = ROOT / r["dir"]
    img = fits.getdata(d / r["sci"]).astype(float)
    h = fits.getheader(d / r["sci"])
    jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
    if r.get("tle1"):
        tle = (r["tle1"], r["tle2"])
    else:                                                # Starlink rows predate stored elements: local store only
        norad = json.load(open(ROOT / "data/cache/satcat_names.json"))[r["name"]]
        tle = orbits.TLEStore.default(keep={norad}).near(norad, jd0)
    jd, c = stitch.track_icrs(r["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=tle)
    c = stitch.shift_track(c, float(r["dlon_deg"]), float(r["dlat_deg"]))
    mh, msk = fits.getheader(d / r["msk"]), fits.getdata(d / r["msk"])
    trk = stitch.quadrant_track(mh, jd, c)
    sel, _ = stitch.select_mask(msk, trk, 150.0)
    geom, ft, tpl = streak.extract(img, sel, method="template", gain=float(h.get("GAIN", 6.0)),
                                   read_noise_e=float(h.get("READNOI", 8.7)))
    prof = K.era5_profile(float(r["jd_mid"]))
    return dict(label=label, pid=pid, color=color, rows=rows, r=r, fs=r["fs"], img=img, trk=trk, geom=geom, ft=ft,
                tpl=tpl, prof=prof, vfp10=np.array([float(r["vfp_e"]), float(r["vfp_n"])]),
                hsat=float(r["sat_alt_km"]), rate=float(r["rate_px_s"]))


def fig_image(E: list[dict]) -> None:
    fig, ax = plt.subplots(2, 3, figsize=(17, 9.5), gridspec_kw=dict(width_ratios=[1, 1.5, 1]))
    for i, e in enumerate(E):
        img, g, ft, tpl = e["img"], e["geom"], e["ft"], e["tpl"]
        sky = np.median(img); sig = 1.4826 * np.median(np.abs(img - sky))
        a = ax[i, 0]
        a.imshow(np.arcsinh((img - sky) / (3 * sig))[::4, ::4], origin="lower", cmap="gray", vmin=-1, vmax=4,
                 extent=(0, img.shape[1], 0, img.shape[0]))
        a.plot(e["trk"].x, e["trk"].y, color="C3", lw=0.7, alpha=0.6, label="SGP4 track (calibrated)")
        a.set_xlim(0, img.shape[1]); a.set_ylim(0, img.shape[0]); a.set_xticks([]); a.set_yticks([])
        a.set_title(f"{e['label']}: {e['r']['name']}, CCD {e['r']['ccd']} q{e['r']['qid']}\n"
                    f"one 3072 × 3080 px quadrant (1 px = 1.01″), 30 s exposure", fontsize=9)
        a.legend(fontsize=7, loc="lower right")
        # straightened stretch: 160 px along the streak, +-12 px across
        ss, pp = np.meshgrid(np.arange(-80, 80.25, 0.5), np.arange(-12, 12.1, 0.2))
        X = g.centre[0] + ss * g.u[0] + pp * g.n[0]; Y = g.centre[1] + ss * g.u[1] + pp * g.n[1]
        z = map_coordinates(img - sky, [Y, X], order=1)
        a = ax[i, 1]
        a.imshow(z, origin="lower", cmap="magma", aspect="auto", extent=(-80, 80, -12, 12), vmin=0,
                 vmax=np.percentile(z[np.abs(pp) < 1.5], 95))
        m = (ft.s > -80) & (ft.s < 80)
        a.plot(ft.s[m], ft.mu[m], color="c", lw=0.9, label="fitted centroid per 1-px bin")
        a.set_xlabel("along track s [px]"); a.set_ylabel("cross track p [px]"); a.legend(fontsize=7, loc="upper right")
        dt_ms = ztf.ZTF_PIXSCALE / (e["rate"] * ztf.ZTF_PIXSCALE) * 1e3
        a.set_title(f"Streak straightened (160 px ≈ {160 * dt_ms:.0f} ms): each column is one moment in time "
                    f"({dt_ms:.2f} ms/px)", fontsize=9)
        # one bin's cross-track profile and its template fit
        k = int(np.nanargmin(np.abs(ft.s)))
        s, p, fi = streak.band_coords(img.shape, g, 12.0)
        inb = (s >= ft.s[k] - 0.5) & (s < ft.s[k] + 0.5)
        v = img.ravel()[fi][inb]
        a = ax[i, 2]
        a.plot(p[inb], v - ft.bkg[k], "o", ms=3.5, color="0.35", label="pixels in this bin")
        x = np.linspace(-12, 12, 600)
        w = ft.width[k] if np.isfinite(ft.width[k]) else 1.0
        spl = tpl.spline()
        t = np.nan_to_num(spl(np.clip((x - ft.mu[k]) / w, tpl.p[0], tpl.p[-1])))
        a.plot(x, ft.amp[k] * t, color=e["color"], lw=1.8, label="template fit  A·T((p − μ)/w) + B")
        a.axvline(ft.mu[k], color="c", lw=1.2, label=f"centroid μ = {ft.mu[k]:+.3f} px ± {ft.sig_mu[k]:.3f}")
        a.set_xlim(-8, 8); a.grid(alpha=0.25); a.legend(fontsize=7)
        a.set_xlabel("cross track p [px]"); a.set_ylabel("counts above background [DN]")
        a.set_title(f"Cross-track fit of one 1-px bin (peak {ft.amp[k]:.0f} DN)\n"
                    "T = empirical profile stacked along this streak", fontsize=9)
    fig.suptitle("Step 1 — from the image to a centroid per pixel along the streak", fontsize=11)
    fig.tight_layout(); fig.savefig(OUT / "01_image.png", dpi=140); plt.close(fig)


def fig_wobble(E: list[dict]) -> None:
    fig, ax = plt.subplots(2, 2, figsize=(16, 7.5))
    for i, e in enumerate(E):
        fs, ft = e["fs"], e["ft"]
        ts = streak.centroid_series(ft, pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=e["rate"] * ztf.ZTF_PIXSCALE,
                                    trim=pipeline.TRIM)
        trend = ts["mu"] - spectra.detrend_poly(ts["t"], ts["mu"], pipeline.DETREND_DEG)
        a = ax[0, i]
        a.plot(ts["t"], ts["mu"], color="0.6", lw=0.4, label="raw centroid")
        a.plot(ts["t"], trend, color="k", lw=1.2, label=f"cubic trend (removed: line curvature, slow guiding)")
        a.plot(fs.t, fs.y - 1.0, color=e["color"], lw=0.4, label="detrended wobble (offset −1″)")
        a.set_xlabel("time along the streak in this quadrant [s]"); a.set_ylabel("cross-track centroid [″]")
        a.set_title(f"{e['label']}: {len(fs.y)} samples × {fs.dt * 1e3:.2f} ms = {len(fs.y) * fs.dt:.2f} s of turbulence",
                    fontsize=9)
        a.legend(fontsize=7); a.grid(alpha=0.25)
        a = ax[1, i]
        m = fs.t < 0.25
        a.plot(fs.t[m] * 1e3, fs.y[m], color=e["color"], lw=0.9)
        a.set_xlabel("time [ms]"); a.set_ylabel("wobble [″]"); a.grid(alpha=0.25)
        a.set_title(f"Zoom: first 250 ms (rms over the quadrant {np.std(fs.y):.2f}″)", fontsize=9)
    fig.suptitle("Step 2 — the centroid along the streak is a time series of the image motion (tilt)", fontsize=11)
    fig.tight_layout(); fig.savefig(OUT / "02_wobble.png", dpi=140); plt.close(fig)


def fig_spectrum(E: list[dict]) -> None:
    fig, ax = plt.subplots(1, 2, figsize=(16, 5.8), sharey=True)
    for i, e in enumerate(E):
        fs = e["fs"]
        n = int(round(pipeline.SEG_S / fs.dt))
        f1, P1 = periodogram(fs.y[:n], fs=1 / fs.dt, window="hann", detrend="linear")
        a = ax[i]
        a.plot(f1[1:], P1[1:], color="0.75", lw=0.6, label="FFT of one 0.2 s Hann-windowed segment (|X|², noisy)")
        a.plot(fs.f, fs.P, color=e["color"], lw=1.6, label=f"Welch: average of K = {fs.K} overlapping segments")
        a.plot(fs.f, fs.P_ctrl_t, color="C3", lw=1.1, label="noise floor: same pipeline on a synthetic straight streak")
        a.axvspan(*pipeline.FIT_BAND, color="C2", alpha=0.06, label=f"fit band {pipeline.FIT_BAND[0]:.0f}–{pipeline.FIT_BAND[1]:.0f} Hz")
        a.axvline(1 / (2 * fs.dt), color="0.4", ls=":", lw=1)
        a.text(1 / (2 * fs.dt), 0.97, "Nyquist ", fontsize=7, color="0.4", ha="right", va="top", transform=a.get_xaxis_transform())
        band = (fs.f >= 5) & (fs.f < 50)
        a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=7.5)
        a.set_xlabel("frequency [Hz]"); a.set_ylabel("PSD of the wobble [arcsec²/Hz]")
        a.set_title(f"{e['label']}: SNR(5–50 Hz) = {np.median(fs.P[band] / fs.P_ctrl_t[band]):.0f} "
                    f"(signal / noise floor); 5 Hz floor = 1 / segment length", fontsize=9)
    fig.suptitle("Step 3 — spectrum of the wobble (Welch: FFTs of short segments, averaged)", fontsize=11)
    fig.tight_layout(); fig.savefig(OUT / "03_spectrum.png", dpi=140); plt.close(fig)


def fig_fit(E: list[dict]) -> list[float]:
    fig, ax = plt.subplots(2, 2, figsize=(16, 10))
    vpass = []
    for i, e in enumerate(E):
        fs = e["fs"]
        nll, best = pipeline.one_layer_profile(fs, SHAPE, GRID)
        H = spectra.transfer_along_track(fs.f, fs.dt, fs.sigma_px)
        lay = 10 ** best[0] * SHAPE(fs.f, 10 ** best[1]) * H
        a = ax[0, i]
        a.plot(fs.f, fs.P, color="0.5", lw=0.8, label="data (Welch)")
        a.plot(fs.f[~fs.keep], fs.P[~fs.keep], "x", color="C3", ms=3, label="not fitted (pixel-lattice artefacts / band)")
        a.plot(fs.f, lay + 10 ** best[2], color="k", lw=1.6, label=f"1 frozen-flow layer + white floor, V = {10 ** best[1]:.0f} m/s")
        a.plot(fs.f, lay, "k--", lw=0.9, label="layer term")
        a.axhline(10 ** best[2], color="C3", ls=":", lw=1, label="white floor")
        for V, ls in [(10 ** best[1] * 0.5, ":"), (10 ** best[1] * 2, "-.")]:
            a.plot(fs.f, 10 ** best[0] * SHAPE(fs.f, V) * H + 10 ** best[2], color=e["color"],
                   ls=ls, lw=0.9, alpha=0.8, label=f"same amplitude, V = {V:.0f} m/s")
        fc = 10 ** best[1] / (np.pi * ztf.ZTF_APERTURE)
        a.axvline(fc, color="C2", lw=1)
        a.text(fc, 0.03, f" knee V/(πD) = {fc:.0f} Hz", transform=a.get_xaxis_transform(), color="C2", fontsize=8)
        a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(4, 1.6 / fs.dt / 2); a.grid(True, which="both", alpha=0.2)
        a.set_ylim(fs.P[fs.keep].min() * 0.3, fs.P[fs.keep].max() * 3)
        a.set_xlabel("frequency [Hz]"); a.set_ylabel("PSD [arcsec²/Hz]"); a.legend(fontsize=7)
        a.set_title(f"{e['label']}: Whittle fit of the model to one quadrant — V sets where the spectrum bends", fontsize=9)
        a = ax[1, i]
        tot, lvs = np.zeros_like(GRID), []
        for r in e["rows"]:
            nq, _ = pipeline.one_layer_profile(r["fs"], SHAPE, GRID)
            tot += nq; lvs.append(GRID[np.argmin(nq)])
            a.plot(10 ** GRID, nq - nq.min(), color="0.6", lw=0.9)
        v = 10 ** np.mean(lvs); vpass.append(v)
        a.plot([], [], color="0.6", label=f"each of the {len(lvs)} quadrants of this pass")
        a.axvline(v, color=e["color"], lw=1.6, label=f"V_pass = {v:.0f} m/s (mean of quadrant log V; spread {np.std(lvs, ddof=1):.2f} dex)")
        a.set_xscale("log"); a.set_xlim(30, 1000); a.set_ylim(0, 30); a.grid(True, which="both", alpha=0.2)
        a.set_xlabel("1-layer speed V [m/s]"); a.set_ylabel("Δ negative log-likelihood"); a.legend(fontsize=7.5)
        a.set_title("Likelihood of V per quadrant (ΔNLL = 0.5 ↔ 1σ); the pass value averages the quadrants", fontsize=9)
    fig.suptitle("Step 4 — fitting the layer model: the one number per pass is the frozen-flow speed V", fontsize=11)
    fig.tight_layout(); fig.savefig(OUT / "04_fit.png", dpi=140); plt.close(fig)
    return vpass


def fig_prediction(E: list[dict], vpass: list[float]) -> None:
    fig, ax = plt.subplots(2, 3, figsize=(18, 10.5), gridspec_kw=dict(width_ratios=[1, 1, 1.05]))
    hk = np.linspace(0.2, 16, 200)
    for i, (e, V) in enumerate(zip(E, vpass)):
        pr = e["prof"]; z = ztf.ZTF_ALT + hk * 1e3
        u, v = np.interp(z, pr["z_m"], pr["u"]), np.interp(z, pr["z_m"], pr["v"])
        vfp = e["vfp10"][None] * (hk / 10)[:, None]
        Vp = np.hypot(u - vfp[:, 0], v - vfp[:, 1])
        a = ax[i, 0]
        a.plot(np.hypot(u, v), hk, color="C2", lw=1.6, label="ERA5 wind speed |w(h)|")
        a.plot(np.hypot(*vfp.T), hk, color="0.4", ls="--", lw=1.2, label="sweep |v_fp(h)| = ω·h (satellite motion)")
        a.set_xlabel("speed [m/s]"); a.set_ylabel("height above ZTF [km]"); a.grid(alpha=0.25); a.legend(fontsize=7.5)
        a.set_title(f"{e['label']} ({e['hsat']:.0f} km): what moves the turbulence across the beam", fontsize=9)
        a = ax[i, 1]
        a.plot(Vp, hk, color="k", lw=1.6, label="predicted layer speed |w(h) − v_fp(h)|")
        a.axvline(V, color=e["color"], lw=2, label=f"measured V_pass = {V:.0f} m/s")
        a.axhline(10, color="0.5", ls=":", lw=1)
        a.set_xlabel("speed [m/s]"); a.set_ylabel("height above ZTF [km]"); a.grid(alpha=0.25); a.legend(fontsize=7.5)
        a.set_title(f"Prediction vs measurement: at 10 km {np.interp(10, hk, Vp):.0f} m/s predicted, {V:.0f} measured", fontsize=9)
        # velocity plane at 10 km: all winds consistent with the measured V lie on a circle around v_fp
        a = ax[i, 2]
        w10 = np.array([np.interp(ztf.ZTF_ALT + H10, pr["z_m"], pr["u"]), np.interp(ztf.ZTF_ALT + H10, pr["z_m"], pr["v"])])
        th = np.linspace(0, 2 * np.pi, 300)
        a.plot(e["vfp10"][0] + V * np.cos(th), e["vfp10"][1] + V * np.sin(th), color=e["color"], lw=1.8,
               label=f"winds consistent with V = {V:.0f} m/s (circle around v_fp)")
        a.annotate("", xy=e["vfp10"], xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="0.4", lw=1.5))
        a.text(*(e["vfp10"] * 0.55), " v_fp(10 km)", color="0.4", fontsize=8)
        a.plot(*w10, "o", color="C2", ms=8, label=f"ERA5 wind at 10 km ({np.hypot(*w10):.0f} m/s)")
        a.plot(0, 0, "k+", ms=10)
        a.set_aspect("equal"); a.grid(alpha=0.25); a.legend(fontsize=7.5, loc="lower left")
        lim = np.abs(e["vfp10"]).max() + V + 20
        a.set_xlim(-lim, lim); a.set_ylim(-lim, lim)
        a.set_xlabel("east [m/s]"); a.set_ylabel("north [m/s]")
        a.set_title("Velocity plane, 10 km layer: measured V constrains the wind to a circle", fontsize=9)
    fig.suptitle("Step 5 — the measured speed vs the SGP4 + ERA5 prediction for this pass", fontsize=11)
    fig.tight_layout(); fig.savefig(OUT / "05_prediction.png", dpi=140); plt.close(fig)


def fig_sample(E: list[dict], vpass: list[float]) -> None:
    sys.path.insert(0, str(ROOT / "scripts"))
    import ztf_oneweb_wind as W
    S = W.load(ROOT / "data/ztf/stitched_passes.csv", 1)
    O = W.load(ROOT / "data/ztf/stitched_passes_oneweb.csv", 2)
    i10 = int(np.argmin(np.abs(W.H_GRID - H10)))
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.8))
    a = ax[0]
    F = np.geomspace(8, 300, 70)
    norm = lambda P: P / np.trapezoid(P[F < 50], F[F < 50])
    for e in E:
        fs = e["fs"]
        _, best = pipeline.one_layer_profile(fs, SHAPE, GRID)
        lay = 10 ** best[0] * SHAPE(F, 10 ** best[1]) * spectra.transfer_along_track(F, fs.dt, fs.sigma_px)
        d = np.interp(F, fs.f, fs.P - fs.P_ctrl_t)
        a.plot(F, norm(d), color=e["color"], lw=1.2, alpha=0.8, label=f"{e['label']}: data − noise control")
        a.plot(F, norm(lay), color=e["color"], ls="--", lw=1.8,
               label=f"{e['label']}: fitted layer term, knee {10 ** best[1] / (np.pi * ztf.ZTF_APERTURE):.0f} Hz")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=7.5)
    a.set_ylim(1e-5, 0.3)
    a.set_xlabel("frequency [Hz]"); a.set_ylabel("PSD normalised to 8–50 Hz [1/Hz]")
    a.set_title("Worked quadrants: the fitted layer knee moves down for OneWeb (dashed),\n"
                "but above ~60 Hz OneWeb has extra power the layer model does not describe", fontsize=9)
    a = ax[1]
    for L, c, lab in [(S, "C0", "Starlink"), (O, "C1", "OneWeb")]:
        a.scatter([p["x10"] for p in L], [10 ** p["y"] for p in L], s=16, color=c, alpha=0.75, label=f"{lab} ({len(L)} passes)")
        a.plot(np.median([p["x10"] for p in L]), 10 ** np.median([p["y"] for p in L]), "s", ms=11, mec="k", color=c)
    xs = np.array([55, 260]); Vs = 10 ** np.median([p["y"] for p in S]); xs0 = np.median([p["x10"] for p in S])
    a.plot(xs, Vs * xs / xs0, "k--", lw=1, label="knee follows the sweep only (b = 1, no wind)")
    a.axhline(Vs, color="0.5", lw=1, label="knee fixed in Hz (b = 0)")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=7.5)
    a.set_xlabel("sweep kernel |v_fp(10 km)| [m/s]"); a.set_ylabel("measured V_pass [m/s]")
    a.set_title("Pre-registered test: medians (squares) give b = 0.60 [0.44, 0.98] → inconclusive", fontsize=9)
    a = ax[2]
    for L, c, lab in [(S, "C0", "Starlink"), (O, "C1", "OneWeb")]:
        x = [10 ** p["lpred"][i10] for p in L]; y = [10 ** p["y"] for p in L]
        a.scatter(x, y, s=16, color=c, alpha=0.75, label=lab)
        a.plot(np.median(x), np.median(y), "s", ms=11, mec="k", color=c)
    xx = np.array([30, 300]); P0 = 10 ** np.median([p["lpred"][i10] for p in S])
    a.plot(xx, Vs * xx / P0, "k--", lw=1, label="V ∝ prediction (through Starlink median)")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=7.5)
    a.set_xlabel("predicted |w(10 km) − v_fp(10 km)|, SGP4 + ERA5 [m/s]"); a.set_ylabel("measured V_pass [m/s]")
    a.set_title("Post hoc, wind included: the medians follow the prediction,\nindividual passes do not (r ≈ 0 within each)", fontsize=9)
    fig.suptitle("Step 6 — the whole sample: OneWeb vs Starlink", fontsize=11)
    fig.tight_layout(); fig.savefig(OUT / "06_sample.png", dpi=140); plt.close(fig)


def main() -> None:
    warnings.simplefilter("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    E = [load(*x) for x in EXAMPLES]
    for e in E:
        print(f"{e['label']}: {e['pid']}, worked quadrant c{e['r']['ccd']}q{e['r']['qid']}, {len(e['rows'])} quadrants", flush=True)
    fig_image(E); print("01 written", flush=True)
    fig_wobble(E); print("02 written", flush=True)
    fig_spectrum(E); print("03 written", flush=True)
    vpass = fig_fit(E); print("04 written", flush=True)
    fig_prediction(E, vpass); print("05 written", flush=True)
    fig_sample(E, vpass); print("06 written", flush=True)


if __name__ == "__main__":
    main()
