"""Pseudo-wind scaling test on the frames in data/ztf/manifest.csv.

Run from the repo root:  python scripts/ztf_scaling_test.py

Statistic per frame: speed V of a `1 layer + floor` frozen-flow fit (Whittle, annular pupil,
frozen choices in trailseer.pipeline), with its profile-likelihood interval.

Hypotheses for log V = a + b log(omega) + c log(airmass):
  atmosphere (pseudo-wind, V_ps = omega * h * airmass):  b = 1, c = 1
  instrument (fixed in Hz):                                 b = 0, c = 0
  pixel/extraction artefact (fixed in cycles/px, f ~ omega): b = 1, c = 0
Pre-registered pass criterion (written before running): the slope of log V on log(omega*airmass)
is > 0 at >= 2 sigma and consistent with 1 within 2 sigma, AND the 2-parameter fit excludes
(b, c) = (0, 0) at >= 2 sigma. Real wind (|V_wind| ~ 20-60 m/s at the jet vs V_ps ~ 150 m/s) and
layer-mix variations enter as intrinsic scatter, fitted as an extra variance term.
Writes figures/ztf_scaling_*.png and data/ztf/scaling_results.csv.
"""
import csv
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import pipeline, spectra, ztf  # noqa: E402

GRID = np.linspace(0.8, 3.4, 131)   # log10 V [m/s]


def field_radius_deg(h: fits.Header) -> float:
    """Angular distance of the quadrant centre from the telescope pointing (proxy for obscuration/vignetting)."""
    w = WCS(h)
    c = w.pixel_to_world(h["NAXIS1"] / 2, h["NAXIS2"] / 2)
    return float(c.separation(SkyCoord(h["TELRAD"], h["TELDECD"], unit="deg")).deg)


def analyse(rec: dict, shape: spectra.LayerShape) -> dict:
    d = ROOT / rec["dir"]
    cache = d / "framespectrum.pkl"
    img = fits.getdata(d / rec["sci"]).astype(float)
    h = fits.getheader(d / rec["sci"])
    rate = float(rec["ang_vel"]) * 3600.0
    if cache.exists():
        fs = pickle.load(open(cache, "rb"))
    else:
        fs = pipeline.analyse_frame(img, fits.getdata(d / rec["msk"]), rate,
                                    gain=float(h.get("GAIN", 6.0)), read_noise_e=float(h.get("READNOI", 8.7)))
        pickle.dump(fs, open(cache, "wb"))
    nll, best = pipeline.one_layer_profile(fs, shape, GRID)
    lv, lo, hi = pipeline.logV_interval(GRID, nll)
    sens = [pipeline.logV_interval(GRID, pipeline.one_layer_profile(fs, shape, GRID, width_scale=w)[0])[0]
            for w in (0.7, 1.4)]
    band = (fs.f >= 5) & (fs.f < 50)
    out = dict(rec)
    out.update(logV=lv, logV_lo=lo, logV_hi=hi, logV_w07=sens[0], logV_w14=sens[1],
               n=fs.n_samples, dt_ms=fs.dt * 1e3, angle=fs.angle_deg, sigma_px=fs.sigma_px,
               chi2_tpl=fs.chi2_template, snr_5_50=float(np.median(fs.P[band] / fs.P_ctrl_t[band])),
               field_r_deg=field_radius_deg(h), airmass=1 / np.sin(np.radians(float(rec["alt"]))))
    out["_fs"] = fs
    return out


def regress(X: np.ndarray, y: np.ndarray, sy: np.ndarray):
    """Weighted LS with fitted intrinsic scatter tau: y ~ N(X beta, sy^2 + tau^2). Returns beta, cov, tau."""
    def nll(lt):
        w = 1 / (sy ** 2 + np.exp(2 * lt))
        W = np.diag(w)
        beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ y)
        r = y - X @ beta
        return 0.5 * np.sum(w * r ** 2 - np.log(w))
    lt = minimize(lambda q: nll(q[0]), [np.log(0.1)], method="Nelder-Mead").x[0]
    w = 1 / (sy ** 2 + np.exp(2 * lt))
    W = np.diag(w)
    cov = np.linalg.inv(X.T @ W @ X)
    return cov @ X.T @ W @ y, cov, float(np.exp(lt))


def main() -> None:
    recs = list(csv.DictReader(open(ROOT / "data/ztf/manifest.csv")))
    # reference frame (used to freeze the analysis) is included and flagged
    recs.append(dict(row="-1", group="REF", name="STARLINK-1038", jd="2458832.04574", filt="g", mag="2.42",
                     alt="55.86", az="161.74", sat_alt_km="474.684", ang_vel="0.712",
                     omega_airmass=str(0.712 / np.sin(np.radians(55.86))), range_km="529.803", field="420",
                     ccd="14", qid="1", dir="data/ztf/20191214_f420_c14_q1",
                     sci="ztf_20191214545683_000420_zg_c14_o_q1_sciimg.fits",
                     msk="ztf_20191214545683_000420_zg_c14_o_q1_mskimg.fits"))
    shape = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
    res = []
    for r in recs:
        try:
            a = analyse(r, shape)
        except Exception as e:
            print(f"FAILED {r['name']} {r['dir']}: {e}")
            continue
        res.append(a)
        print(f"{a['group']:4s} {a['name']:14s} mag {float(a['mag']):.1f} el {float(a['alt']):4.1f} orbit {float(a['sat_alt_km']):5.0f} "
              f"wX {float(a['omega_airmass']):.3f}  V={10**a['logV']:6.1f} [{10**a['logV_lo']:.0f},{10**a['logV_hi']:.0f}] "
              f"w0.7/1.4: {10**a['logV_w07']:.0f}/{10**a['logV_w14']:.0f}  N={a['n']} angle {a['angle']:6.1f} "
              f"r_field {a['field_r_deg']:.2f} SNR(5-50) {a['snr_5_50']:.0f}")
    keys = [k for k in res[0] if not k.startswith("_")]
    with open(ROOT / "data/ztf/scaling_results.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(res)

    # POST-HOC quality cut (not in the pre-registered criterion): frames whose 5-50 Hz wobble power is
    # < 10x the control are extraction failures (no streak at the fitted line: amplitude ~ sky noise,
    # width at the fit bound). The cut does not look at V.
    n_all = len(res)
    bad = [a for a in res if a["snr_5_50"] < 10]
    res = [a for a in res if a["snr_5_50"] >= 10]
    print(f"\npost-hoc detection cut (SNR_5-50 >= 10): kept {len(res)}/{n_all}; dropped "
          + ", ".join(a["name"] for a in bad))
    logV = np.array([a["logV"] for a in res])
    sV = np.array([max((a["logV_hi"] - a["logV_lo"]) / 2, 0.01) for a in res])
    lw = np.log10([float(a["ang_vel"]) for a in res])
    lX = np.log10([a["airmass"] for a in res])
    lwX = lw + lX
    # 1) slope on log(omega*airmass)
    b1, c1, t1 = regress(np.vstack([np.ones_like(lwX), lwX]).T, logV, sV)
    # 2) separate omega and airmass
    b2, c2, t2 = regress(np.vstack([np.ones_like(lw), lw, lX]).T, logV, sV)
    se1 = np.sqrt(np.diag(c1)); se2 = np.sqrt(np.diag(c2))
    print(f"\nslope d logV / d log(omega*X) = {b1[1]:.2f} +/- {se1[1]:.2f}   (atmosphere 1, instrument 0); tau = {t1:.3f} dex")
    print(f"b (omega) = {b2[1]:.2f} +/- {se2[1]:.2f},  c (airmass) = {b2[2]:.2f} +/- {se2[2]:.2f};  tau = {t2:.3f} dex")
    ci = np.linalg.inv(c2[1:, 1:])
    for name, h0 in [("atmosphere (1,1)", (1, 1)), ("instrument (0,0)", (0, 0)), ("pixel (1,0)", (1, 0))]:
        dlt = b2[1:] - np.array(h0)
        print(f"  chi2 vs {name}: {float(dlt @ ci @ dlt):.1f} (2 dof; 2sigma = 6.2)")
    h_eff = 10 ** b1[0] if abs(b1[1] - 1) < 3 * se1[1] else np.nan
    slope_pass = (b1[1] / se1[1] >= 2) and (abs(b1[1] - 1) <= 2 * se1[1])
    d00 = b2[1:]
    excl00 = float(d00 @ ci @ d00) >= 6.18
    print(f"PASS criterion: slope>0 at 2sigma & consistent with 1: {slope_pass}; (0,0) excluded: {excl00}")

    # figure 1: V vs omega*airmass, and vs omega
    fig, ax = plt.subplots(1, 3, figsize=(16, 5))
    col = {"LOW": "C3", "HIGH": "C0", "REF": "k"}
    wX_rad = np.radians(10 ** lwX)
    for a_, x, xl in [(ax[0], 10 ** lwX, "ω · airmass [deg/s]"), (ax[1], 10 ** lw, "ω [deg/s]")]:
        for g in col:
            m = np.array([a["group"] == g for a in res])
            if m.any():
                a_.errorbar(x[m], 10 ** logV[m], yerr=[10 ** logV[m] - 10 ** (logV[m] - sV[m]), 10 ** (logV[m] + sV[m]) - 10 ** logV[m]],
                            fmt="o", color=col[g], label={"LOW": "orbit ≤ 430 km", "HIGH": "orbit 520–560 km", "REF": "reference frame"}[g])
        a_.set_xscale("log"); a_.set_yscale("log"); a_.set_xlabel(xl); a_.set_ylabel("fitted layer speed V [m/s]")
        a_.grid(True, which="both", alpha=0.25)
    xx = np.linspace(10 ** lwX.min() * 0.9, 10 ** lwX.max() * 1.1, 50)
    for hk, ls in [(5, ":"), (10, "--"), (15, "-.")]:
        ax[0].plot(xx, np.radians(xx) * hk * 1e3, color="0.5", ls=ls, lw=1, label=f"pure pseudo-wind, h = {hk} km")
    ax[0].plot(xx, 10 ** (b1[0] + b1[1] * np.log10(xx)), color="C2", lw=1.5,
               label=f"fit: slope {b1[1]:.2f} ± {se1[1]:.2f}, τ = {t1:.2f} dex")
    ax[0].legend(fontsize=7.5); ax[0].set_title("Atmosphere predicts slope 1; instrument predicts slope 0", fontsize=9)
    ax[1].set_title("Pixel artefact predicts V ∝ ω", fontsize=9)
    # covariance ellipse in (b, c)
    a_ = ax[2]
    ev, evec = np.linalg.eigh(c2[1:, 1:])
    tt = np.linspace(0, 2 * np.pi, 200)
    for k, ls in [(1, "-"), (2, "--")]:
        e = (evec @ np.diag(np.sqrt(ev) * k) @ np.vstack([np.cos(tt), np.sin(tt)])).T + b2[1:]
        a_.plot(e[:, 0], e[:, 1], color="C2", ls=ls, label=f"{k}σ")
    a_.plot(*b2[1:], "C2o")
    for (x, y), lab in [((1, 1), "atmosphere"), ((0, 0), "instrument"), ((1, 0), "pixel artefact")]:
        a_.plot(x, y, "k*", ms=12); a_.annotate(lab, (x, y), textcoords="offset points", xytext=(6, 6), fontsize=9)
    a_.set_xlabel("b: exponent of ω"); a_.set_ylabel("c: exponent of airmass"); a_.grid(alpha=0.25); a_.legend(fontsize=8)
    a_.set_title("log V = a + b log ω + c log airmass", fontsize=9)
    fig.suptitle(f"ZTF Starlink streaks: pseudo-wind scaling test ({len(res)} of {n_all} quadrants; {n_all - len(res)} failed extractions removed post hoc)", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_scaling_test.png", dpi=140); plt.close(fig)

    # figure 2: spectra vs f and vs f / (omega*airmass)
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.5))
    cmap = plt.get_cmap("viridis")
    lo_, hi_ = lwX.min(), lwX.max()
    for a, x in zip(res, lwX):
        fs = a["_fs"]; m = fs.keep
        c = cmap((x - lo_) / max(hi_ - lo_, 1e-9))
        norm = np.median(fs.P[(fs.f >= 10) & (fs.f < 20)])
        ax[0].loglog(fs.f[m], fs.P[m] / norm, color=c, lw=0.9)
        ax[1].loglog(fs.f[m] / np.radians(10 ** x), fs.P[m] / norm, color=c, lw=0.9)
    ax[0].set_xlabel("frequency [Hz]"); ax[1].set_xlabel("f / (ω · airmass)  [1/m of layer height]  (∝ 1/h for pseudo-wind)")
    for a_ in ax:
        a_.set_ylabel("PSD / PSD(10–20 Hz)"); a_.grid(True, which="both", alpha=0.25)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(10 ** lo_, 10 ** hi_))
    fig.colorbar(sm, ax=ax, label="ω · airmass [deg/s]")
    fig.suptitle("Atmosphere: spectra align in the right panel; instrument: in the left panel", fontsize=11)
    fig.savefig(ROOT / "figures/ztf_scaling_spectra.png", dpi=140); plt.close(fig)
    print("figures written")


if __name__ == "__main__":
    main()
