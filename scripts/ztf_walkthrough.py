"""Step-by-step figures of the streak-wobble measurement on one ZTF frame.

Run from the repo root:  python scripts/ztf_walkthrough.py
Needs data/ztf/20191214_f420_c14_q1/{sciimg,mskimg} and data/catalogs/mroz2022_starlink_table1.txt
(see scripts/ztf_fetch.py). Writes figures/ztf_walkthrough/0*_*.png.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.visualization import ZScaleInterval
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import spectra, streak, ztf  # noqa: E402

FRAME = ROOT / "data/ztf/20191214_f420_c14_q1/ztf_20191214545683_000420_zg_c14_o_q1_"
OUT = ROOT / "figures/ztf_walkthrough"
OUT.mkdir(parents=True, exist_ok=True)
GAIN, RN = 6.0, 8.7

row = next(r for r in ztf.read_mroz_table(ROOT / "data/catalogs/mroz2022_starlink_table1.txt")
           if r.name == "STARLINK-1038" and abs(r.jd - 2458832.04574) < 1e-4)
RATE = row.ang_vel * 3600.0                     # arcsec/s
OMA = np.radians(row.omega_airmass)             # rad/s; V_ps(h) = OMA * h (h above site)
TITLE = (f"{row.name}, ZTF field 420 CCD 14 q1, g band, 2019-12-14 13:05:51 UTC, el {row.alt:.0f}°, "
         f"mag {row.mag:.1f}, {row.ang_vel:.3f}°/s")

img = fits.getdata(str(FRAME) + "sciimg.fits").astype(float)
msk = fits.getdata(str(FRAME) + "mskimg.fits").astype(np.int64)
hdr = fits.getheader(str(FRAME) + "sciimg.fits")

geom0 = streak.geometry_from_mask(msk)
geom = streak.refine_geometry(img, geom0, gain=GAIN, read_noise_e=RN)
fg = streak.fit_bins_gaussian(img, geom, gain=GAIN, read_noise_e=RN)
_, ft, tpl = streak.extract(img, msk, method="template", gain=GAIN, read_noise_e=RN)
print(f"angle {geom.angle_deg:.3f} deg; gaussian chi2 {np.nanmedian(fg.chi2):.0f}, template chi2 {np.nanmedian(ft.chi2):.0f}")

zs = ZScaleInterval()

# ---------------------------------------------------------------- 1: the frame
fig, ax = plt.subplots(1, 2, figsize=(14, 6.6))
lo, hi = zs.get_limits(img)
ax[0].imshow(img, origin="lower", cmap="gray", vmin=lo, vmax=hi)
ax[0].set_title("1a  Science image (sciimg, native pixels, zscale)")
ax[1].imshow(img, origin="lower", cmap="gray", vmin=lo, vmax=hi)
trk = (msk & 1) > 0
ax[1].imshow(np.ma.masked_where(~trk, trk), origin="lower", cmap="autumn", alpha=0.35)
L = 2400
for g, col, lab in [(geom0, "C0", "principal axis of mask"), (geom, "C2", "refined line (20-px Gaussian bins)")]:
    a, b = g.centre - L * g.u, g.centre + L * g.u
    ax[1].plot([a[0], b[0]], [a[1], b[1]], color=col, lw=1, ls="--", label=lab)
ax[1].set_xlim(0, img.shape[1]); ax[1].set_ylim(0, img.shape[0])
ax[1].set_title("1b  ZTF track mask (bit 0, orange) and fitted line"); ax[1].legend(loc="upper right", fontsize=8)
for a_ in ax:
    a_.set_xlabel("x [px]"); a_.set_ylabel("y [px]")
fig.suptitle(TITLE, fontsize=10); fig.tight_layout(); fig.savefig(OUT / "01_frame.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- 2: zooms along the streak
fig, ax = plt.subplots(1, 3, figsize=(15, 5.2))
for a_, s0 in zip(ax, [-1500, 0, 1500]):
    c = geom.centre + s0 * geom.u
    h = 40
    x0, y0 = int(c[0]) - h, int(c[1]) - h
    cut = img[y0:y0 + 2 * h, x0:x0 + 2 * h]
    a_.imshow(cut, origin="lower", cmap="magma", extent=(x0 - .5, x0 + 2 * h - .5, y0 - .5, y0 + 2 * h - .5),
              vmin=np.median(img), vmax=np.percentile(cut, 99.5))
    for off, ls in [(0, "-"), (-6, ":"), (6, ":")]:
        a, b = geom.centre + (s0 - 60) * geom.u + off * geom.n, geom.centre + (s0 + 60) * geom.u + off * geom.n
        a_.plot([a[0], b[0]], [a[1], b[1]], color="w", lw=0.8, ls=ls)
    a_.set_xlim(x0, x0 + 2 * h); a_.set_ylim(y0, y0 + 2 * h)
    a_.set_title(f"along-track s = {s0:+d} px"); a_.set_xlabel("x [px]"); a_.set_ylabel("y [px]")
fig.suptitle("2  Zooms (80×80 px): fitted line (solid) and ±6 px (dotted). Each pixel is a different instant "
             f"(~{1.012 / RATE * 1e3:.2f} ms/px along the streak)", fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "02_zooms.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- 3: cross-track profile fits
s_all, p_all, fi = streak.band_coords(img.shape, geom, 12.0)
v_all = img.ravel()[fi]
fig = plt.figure(figsize=(15, 8.5)); gsp = fig.add_gridspec(2, 4)
spl = tpl.spline()
for j, k in enumerate(np.searchsorted(fg.s, [-1200, -400, 400, 1200])):
    a_ = fig.add_subplot(gsp[0, j])
    sel = (s_all >= fg.s[k] - 0.5) & (s_all < fg.s[k] + 0.5)
    pk, vk = p_all[sel], v_all[sel]
    a_.plot(pk, vk, "k.", ms=5, label=f"{sel.sum()} pixels")
    pp = np.linspace(-12, 12, 400)
    a_.plot(pp, fg.amp[k] * np.exp(-0.5 * ((pp - fg.mu[k]) / fg.width[k]) ** 2) + fg.bkg[k], "C0", lw=1,
            label=f"Gaussian μ={fg.mu[k]:+.2f}, χ²ν={fg.chi2[k]:.0f}")
    x = (pp - ft.mu[k]) / ft.width[k]
    a_.plot(pp, ft.amp[k] * np.nan_to_num(spl(x)) + ft.bkg[k], "C3", lw=1,
            label=f"template μ={ft.mu[k]:+.2f}, χ²ν={ft.chi2[k]:.0f}")
    a_.set_title(f"one 1-px bin at s = {fg.s[k]:.0f} px", fontsize=9)
    a_.set_xlabel("cross-track offset p [px]"); a_.set_ylabel("DN"); a_.legend(fontsize=7)
a_ = fig.add_subplot(gsp[1, :2])
a_.plot(tpl.p, tpl.T, "C3", lw=1.5, label="stacked template (shift-and-stack, median)")
sig = np.nanmedian(fg.width)
a_.plot(tpl.p, np.exp(-0.5 * (tpl.p / sig) ** 2), "C0", ls="--", label=f"Gaussian σ={sig:.2f} px")
a_.set_yscale("log"); a_.set_ylim(1e-3, 1.5); a_.set_xlabel("p − μ [px]"); a_.set_ylabel("normalised")
a_.set_title("3e  Pixel-integrated cross-track profile: asymmetric, with extended wings", fontsize=9); a_.legend(fontsize=8)
a_ = fig.add_subplot(gsp[1, 2:])
a_.hist(np.log10(fg.chi2[np.isfinite(fg.chi2)]), bins=60, alpha=0.6, label="Gaussian")
a_.hist(np.log10(ft.chi2[np.isfinite(ft.chi2)]), bins=60, alpha=0.6, color="C3", label="template (+width stretch)")
a_.set_xlabel("log10 reduced χ² per bin"); a_.set_ylabel("bins"); a_.legend(fontsize=8)
a_.set_title("3f  Fit quality over all 1-px bins", fontsize=9)
fig.suptitle("3  Cross-track fits per along-track bin (no image resampling: each pixel sits at its own sub-pixel p)", fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "03_profile_fits.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- 4: straightened streak (display only)
ok = np.isfinite(ft.mu)
fig, ax = plt.subplots(3, 1, figsize=(15, 8.2), gridspec_kw=dict(height_ratios=[1, 1, 1.3]))
for a_, (s_lo, s_hi) in zip(ax[:2], [(-1900, 0), (0, 1900)]):
    ss = np.arange(s_lo, s_hi, 1.0); pp = np.arange(-8, 8.01, 0.25)
    S, Pp = np.meshgrid(ss, pp)
    X = geom.centre[0] + S * geom.u[0] + Pp * geom.n[0]; Y = geom.centre[1] + S * geom.u[1] + Pp * geom.n[1]
    strip = map_coordinates(img, [Y, X], order=1)
    a_.imshow(strip, origin="lower", aspect="auto", cmap="magma", extent=(s_lo, s_hi, -8, 8),
              vmin=np.median(img), vmax=np.percentile(strip, 99.7))
    m = (ft.s >= s_lo) & (ft.s < s_hi) & ok
    a_.plot(ft.s[m], ft.mu[m], color="c", lw=0.6)
    a_.set_ylabel("p [px]")
ax[0].set_title("4a,b  Streak resampled onto (s, p) for display only; cyan = fitted centroid μ(s). "
                "Vertical scale stretched ~25×", fontsize=9)
a_ = ax[2]
a_.fill_between(ft.s[ok], (ft.mu - 3 * ft.sig_mu)[ok], (ft.mu + 3 * ft.sig_mu)[ok], color="C3", alpha=0.25,
                label="template ±3σ (fit error)")
a_.plot(fg.s, fg.mu, color="C0", lw=0.5, alpha=0.8, label="Gaussian μ")
a_.plot(ft.s[ok], ft.mu[ok], color="C3", lw=0.5, label="template μ")
lim = np.nanpercentile(ft.mu, [0.2, 99.8]); a_.set_ylim(lim[0] - 0.3, lim[1] + 0.3)
a_.set_xlabel("along-track s [px]"); a_.set_ylabel("μ [px]"); a_.legend(fontsize=8, ncol=3)
a_.set_title("4c  Cross-track centroid per 1-px bin", fontsize=9)
fig.tight_layout(); fig.savefig(OUT / "04_straightened.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- 5: time series
ts = streak.centroid_series(ft, pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=RATE)
tsg = streak.centroid_series(fg, pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=RATE)
t, mu = ts["t"], ts["mu"]
y = spectra.detrend_poly(t, mu, 3)
fig, ax = plt.subplots(2, 1, figsize=(14, 7.5), sharex=True)
ax[0].plot(t, mu, "k", lw=0.5, label="template μ(t)")
for deg, col in [(1, "C0"), (3, "C3"), (5, "C2")]:
    ax[0].plot(t, np.polyval(np.polyfit(t, mu, deg), t), color=col, lw=1.2,
               label=f"poly {deg}: residual rms {spectra.detrend_poly(t, mu, deg).std():.3f}″")
ax[0].set_ylabel("cross-track [arcsec]"); ax[0].legend(fontsize=8)
ax[0].set_title(f"5a  Time axis t = s · {ztf.ZTF_PIXSCALE}″ / {RATE:.0f}″/s  (Δt = {ts['dt'] * 1e3:.3f} ms, "
                f"{len(t)} samples, {ts['n_clipped']} clipped, {ts['n_filled']} interpolated)", fontsize=9)
ax[1].plot(t, y, "k", lw=0.5, label="template − cubic")
ax[1].plot(tsg["t"], spectra.detrend_poly(tsg["t"], tsg["mu"], 3) - 1.2, "C0", lw=0.5, label="Gaussian − cubic (offset −1.2″)")
ax[1].set_xlabel("time along streak [s]"); ax[1].set_ylabel("residual [arcsec]"); ax[1].legend(fontsize=8)
ax[1].set_title("5b  Detrended wobble: the input to the spectrum", fontsize=9)
fig.suptitle(TITLE, fontsize=10); fig.tight_layout(); fig.savefig(OUT / "05_timeseries.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- 6: control + spectrum + fits
rng = np.random.default_rng(3)
prof_v = tpl.T * np.nanmedian(ft.amp)
ctrl = streak.synthetic_straight_streak(img.shape, geom, tpl.p, prof_v, sky=float(np.nanmedian(ft.bkg)),
                                        gain=GAIN, read_noise_e=RN, rng=rng)
_, fc, _ = streak.extract(ctrl, msk, method="template", gain=GAIN, read_noise_e=RN)
_, fcg, _ = streak.extract(ctrl, msk, method="gaussian", gain=GAIN, read_noise_e=RN)
yc = spectra.detrend_poly(*(lambda d: (d["t"], d["mu"]))(streak.centroid_series(fc, pixscale=1.012, rate_arcsec_s=RATE)))
ycg = spectra.detrend_poly(*(lambda d: (d["t"], d["mu"]))(streak.centroid_series(fcg, pixscale=1.012, rate_arcsec_s=RATE)))
yg = spectra.detrend_poly(tsg["t"], tsg["mu"], 3)
dt = ts["dt"]
f, P, K = spectra.psd(y, dt, 0.2); _, Pc, _ = spectra.psd(yc, dt, 0.2); _, Pcg, _ = spectra.psd(ycg, dt, 0.2)
_, Pg, _ = spectra.psd(yg, dt, 0.2); fl, Pl, _ = spectra.psd(y, dt, 0.8)
H = spectra.transfer_along_track(f, dt, float(np.nanmedian(fg.width)))
keep = spectra.artefact_mask(f, Pcg) & spectra.artefact_mask(f, Pc) & (f >= 5) & (f <= 400)
shape = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
fits_ = spectra.standard_fits(f[keep], P[keep], K, H[keep], shape)
for k, r in fits_.items():
    print(f"{k:18s} AIC {r.aic:10.1f}  params {np.round(r.params, 3)}")
best_aic = min(r.aic for r in fits_.values())

fig, ax = plt.subplots(1, 2, figsize=(15, 6))
a_ = ax[0]
a_.loglog(fl, Pl, color="0.75", lw=0.6, label="real, template (0.8 s segments)")
a_.loglog(f, P, "k", lw=1.5, label="real, template (0.2 s segments)")
a_.loglog(f, Pg, "C0", lw=0.9, alpha=0.8, label="real, Gaussian")
a_.loglog(f, Pc, "C3", lw=1.0, label="control (straight streak, measured profile), template")
a_.loglog(f, Pcg, "C1", lw=1.0, alpha=0.8, label="control, Gaussian")
a_.set_xlabel("frequency [Hz]"); a_.set_ylabel("cross-track PSD [arcsec²/Hz]"); a_.set_ylim(3e-9, 3e-2)
a_.grid(True, which="both", alpha=0.2); a_.legend(fontsize=7.5, loc="lower left")
a_.set_title("6a  Measured wobble vs method floor (identical extraction on a straight synthetic streak)", fontsize=9)
a_ = ax[1]
a_.loglog(f, P, color="0.6", lw=0.8, label="real (all bins)")
a_.loglog(f[keep], P[keep], "k.", ms=3, label="bins used: 5–400 Hz, control-spectrum lines masked")
for (k, r), col, ls in zip(fits_.items(), ["C3", "C0", "C2"], ["--", "-.", ":"]):
    a_.loglog(f[keep], r.model, color=col, ls=ls, lw=1.6, label=f"{k}: ΔAIC = {r.aic - best_aic:+.1f}")
p2 = fits_["2 layers + floor"].params
a_.text(0.98, 0.97, f"power-law slope α = {fits_['power law + floor'].params[1]:.2f}\n"
        f"2-layer speeds: {10 ** p2[1]:.0f}, {10 ** p2[3]:.0f} m/s → h ≈ {10 ** p2[1] / OMA / 1e3:.1f}, "
        f"{10 ** p2[3] / OMA / 1e3:.1f} km if pure pseudo-wind\n"
        f"along-track smoothing σ_t = {np.nanmedian(fg.width) * dt * 1e3:.2f} ms included",
        transform=a_.transAxes, ha="right", va="top", fontsize=8)
a_.set_xlabel("frequency [Hz]"); a_.set_ylabel("cross-track PSD [arcsec²/Hz]"); a_.set_ylim(3e-9, 3e-2)
a_.grid(True, which="both", alpha=0.2); a_.legend(fontsize=7.5, loc="lower left")
a_.set_title(f"6b  Whittle fits (pupil {ztf.ZTF_APERTURE:.2f} m, obscuration ε={ztf.ZTF_EPS}, frozen flow along streak)", fontsize=9)
fig.suptitle(TITLE, fontsize=10); fig.tight_layout(); fig.savefig(OUT / "06_spectrum_fits.png", dpi=130); plt.close(fig)
for lo_, hi_ in [(5, 50), (50, 150), (150, 400), (400, 1266)]:
    m = (f >= lo_) & (f < hi_)
    print(f"{lo_}-{hi_} Hz: real/control {np.median(P[m] / Pc[m]):.0f}")
print("saved to", OUT)
