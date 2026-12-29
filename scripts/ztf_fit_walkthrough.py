"""Pictures of every step of the frozen streak fit, from the archive image to the wobble spectrum, for one SEEN quadrant,
and of the reason why two machines give slightly different fits.

Nothing in the frozen chain is changed or re-fitted: the figures are drawn from the stage records that
`ztf_machine_check.py record` wrote (one from each machine) and from the frozen functions themselves. Where a frozen
function returns only its result (the profile stack), its few lines are repeated here and the outcome is checked
against the record, so that the picture shows what the code did.

  stats    for every bin: number of separate minima of the fit's cost along the stretch parameter (frozen profile and a
           smoothed one) and how far above the lowest nearby cost the frozen fit ended   -> OUT/objective_stats.npz
  figures  all figures as PNG, in a light and a dark version                             -> OUT/NN_name_{light,dark}.png
           and the numbers quoted with them                                              -> OUT/numbers.json

usage: ztf_fit_walkthrough.py stats|figures --records DIR --out DIR
       (DIR of the records holds laptop.npz and server.npz of the pass in ztf_machine_check.PASS)"""
from __future__ import annotations

import argparse
import csv
import json
import pickle
import sys
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates
from scipy.signal import find_peaks, savgol_filter

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
warnings.simplefilter("ignore")
import ztf_machine_check as MC  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.time import Time  # noqa: E402
from trailseer import pipeline, quality, spectra, stitch, streak, ztf  # noqa: E402

HALF_WIDTH = 12.0            # px, the frozen fit's band on each side of the line
SMOOTH_BINS = 21             # Savitzky-Golay window of the smoothed comparison profile (21 x 0.05 px = 1.05 px)
OBJECTIVE_BIN = 2083         # bin with the largest round-1 difference between the two machines

# surfaces and inks of the page the figures sit on; three categorical hues (blue, orange, aqua) and a one-hue ramp
THEMES = {
    "light": dict(bg="#fcfcfb", fg="#0b0b0b", muted="#52514e", grid="#e3e2dc", c1="#2a78d6", c2="#eb6834", c3="#1baf7a",
                  ramp=["#fcfcfb", "#cde2fb", "#9ec5f4", "#5598e7", "#256abf", "#104281", "#0d366b"]),
    "dark": dict(bg="#1a1a19", fg="#f0efec", muted="#c3c2b7", grid="#363632", c1="#3987e5", c2="#d95926", c3="#199e70",
                 ramp=["#1a1a19", "#0d366b", "#184f95", "#256abf", "#5598e7", "#9ec5f4", "#cde2fb"]),
}
ON_IMAGE = dict(line="#ff8a57", bin="#3fd6a0", band="#7db4f5")     # overlays on the grey sky image (same in both themes)


@dataclass
class Data:
    """Everything the figures need about the one quadrant."""
    img: np.ndarray
    msk: np.ndarray
    sel: np.ndarray
    trk: stitch.QuadrantTrack
    row: dict
    header: fits.Header
    gain: float
    read_noise: float
    L: dict                      # laptop record
    S: dict                      # server record
    g0: streak.StreakGeometry    # principal axis of the mask
    geom: streak.StreakGeometry  # refined line
    s: np.ndarray                # band pixels, sorted by bin
    p: np.ndarray
    v: np.ndarray
    xpix: np.ndarray
    ypix: np.ndarray
    starts: np.ndarray
    edges: np.ndarray
    fitted: np.ndarray           # bins with at least 10 pixels: one row of the records' `ends_*` each
    fs: pipeline.FrameSpectrum   # the laptop's stored spectrum of this quadrant
    numbers: dict = field(default_factory=dict)

    def bin_pixels(self, k: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Cross-track coordinate, value and 1-sigma noise of the pixels of bin k."""
        a, b = self.starts[k], self.starts[k + 1]
        return self.p[a:b], self.v[a:b], streak._noise_sigma(self.v[a:b], self.gain, self.read_noise)

    def status(self, rec: dict, stage: str) -> np.ndarray:
        """How each bin's fit ended (scipy least_squares status), -1 where no fit was made."""
        out = np.full(len(self.edges) - 1, -1)
        out[self.fitted] = rec[f"ends_{stage}"][:, 0]
        return out


def load(records: Path) -> Data:
    row = next(r for m in MC.MANIFESTS for r in csv.DictReader(open(MC.D / m)) if r["pass_id"] == MC.PASS)
    d = ROOT / row["dir"]
    header = fits.getheader(d / row["sci"])
    jd0, jd1 = Time(header["SHUTOPEN"]).jd, Time(header["SHUTCLSD"]).jd
    jd, c = stitch.track_icrs(row["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(row["tle1"], row["tle2"]))
    trk = stitch.quadrant_track(fits.getheader(d / row["msk"]), jd,
                                stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"])))
    msk = fits.getdata(d / row["msk"])
    sel, _ = stitch.select_mask(msk, trk, 150.0)
    img = fits.getdata(d / row["sci"]).astype(float)
    gain, rn = float(header.get("GAIN", 6.0)), float(header.get("READNOI", 8.7))
    L, S = dict(np.load(records / "laptop.npz")), dict(np.load(records / "server.npz"))

    g0 = streak.geometry_from_mask(sel)
    geom = streak.refine_geometry(img, g0, gain=gain, read_noise_e=rn)
    assert np.allclose(np.r_[geom.centre, geom.u], L["geom"], atol=1e-9), "refined line differs from the record"

    # the band and its bins exactly as fit_bins_gaussian / fit_bins_template build them
    s, p, fi = streak.band_coords(img.shape, geom, HALF_WIDTH)
    v = img.ravel()[fi].astype(float)
    edges = np.arange(np.floor(s.min()), s.max(), 1.0)
    order, starts = streak._group(s, edges)
    fi = fi[order]
    fitted = np.flatnonzero(np.diff(starts)[:len(edges) - 1] >= 10)
    assert len(fitted) == len(L["ends_tpl2"]), "bins and record rows do not match"
    fs = pickle.load(open(d / f"framespectrum_v2_{row['name']}.pkl", "rb"))
    return Data(img, msk, sel, trk, row, header, gain, rn, L, S, g0, geom, s[order], p[order], v[order],
                fi % img.shape[1], fi // img.shape[1], starts, edges, fitted, fs)


def bin_fits(rec: dict, stage: str) -> streak.BinFits:
    return streak.BinFits(*(rec[f"{stage}_{k}"] for k in MC.FIELDS))


def profile_model(tp: np.ndarray, tT: np.ndarray):
    """The frozen model's profile part: spline through the stack, zero outside its range."""
    spl = CubicSpline(tp, tT, extrapolate=False)
    return lambda x: np.where((x > tp[0]) & (x < tp[-1]), spl(np.clip(x, tp[0], tp[-1])), 0.0)


def chi2_linear(d: Data, k: int, prof, mu: np.ndarray, w: np.ndarray) -> np.ndarray:
    """chi2 of bin k at position mu and stretch w (arrays of one shape). Amplitude and background enter the model
    linearly, so they are solved exactly at every point: what is left is the cost as a function of (mu, w) alone."""
    pk, vk, err = d.bin_pixels(k)
    t = prof((pk - mu[..., None]) / w[..., None])
    wt = 1.0 / err ** 2
    sw, st, stt, sv, stv = wt.sum(), (wt * t).sum(-1), (wt * t * t).sum(-1), (wt * vk).sum(), (wt * t * vk).sum(-1)
    det = sw * stt - st ** 2
    amp, bkg = (sw * stv - st * sv) / det, (stt * sv - st * stv) / det
    return (wt * (amp[..., None] * t + bkg[..., None] - vk) ** 2).sum(-1)


def smoothed(tT: np.ndarray) -> np.ndarray:
    out = savgol_filter(tT, SMOOTH_BINS, 3, mode="interp")
    return out / out.max()


# ----------------------------------------------------------------------------------------------------------- stats
def stats(d: Data, out: Path) -> None:
    res = {}
    for stage in ("tpl1", "tpl2"):
        tp, tT = d.L[f"{stage}_p"], d.L[f"{stage}_T"]
        prof, prof_s = profile_model(tp, tT), profile_model(tp, smoothed(tT))
        nmin, nmin_s, excess = [], [], []
        for k in d.fitted:
            mu0, w0 = d.L[f"{stage}_mu"][k], d.L[f"{stage}_width"][k]
            if not np.isfinite(mu0):
                nmin.append(-1); nmin_s.append(-1); excess.append(np.nan); continue
            ww = np.linspace(max(w0 - 0.15, 0.5), min(w0 + 0.15, 2.0), 601)
            for store, pr in ((nmin, prof), (nmin_s, prof_s)):
                cut = chi2_linear(d, k, pr, np.full_like(ww, mu0), ww)
                dips, _ = find_peaks(-cut, prominence=0.05)        # a dip counts when it is at least 0.05 deep in chi2
                store.append(max(len(dips), 1))
            mu_grid, w_grid = np.meshgrid(np.linspace(mu0 - 0.05, mu0 + 0.05, 41), ww[::4])
            excess.append(chi2_linear(d, k, prof, np.array([mu0]), np.array([w0]))[0]
                          - chi2_linear(d, k, prof, mu_grid, w_grid).min())
        res.update({f"{stage}_nmin": np.array(nmin), f"{stage}_nmin_smooth": np.array(nmin_s),
                    f"{stage}_excess": np.array(excess)})
        print(f"{stage}: minima along w, frozen profile median {np.median(np.array(nmin)[np.array(nmin) > 0]):.0f}, "
              f"smoothed {np.median(np.array(nmin_s)[np.array(nmin_s) > 0]):.0f}; excess median {np.nanmedian(excess):.2f}")
    np.savez(out / "objective_stats.npz", fitted=d.fitted, **res)


# --------------------------------------------------------------------------------------------------------- figures
class Painter:
    def __init__(self, d: Data, theme: str, out: Path, st: dict):
        self.d, self.t, self.theme, self.out, self.st = d, THEMES[theme], theme, out, st
        t = self.t
        plt.rcParams.update({
            "font.family": ["Helvetica Neue", "Arial", "DejaVu Sans"], "font.size": 10.5,
            "figure.facecolor": t["bg"], "axes.facecolor": t["bg"], "savefig.facecolor": t["bg"],
            "text.color": t["fg"], "axes.labelcolor": t["muted"], "axes.edgecolor": t["grid"],
            "xtick.color": t["muted"], "ytick.color": t["muted"], "xtick.labelcolor": t["muted"],
            "ytick.labelcolor": t["muted"], "axes.grid": True, "grid.color": t["grid"], "grid.linewidth": 0.6,
            "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": 10.5, "axes.titleweight": "bold",
            "axes.titlelocation": "left", "axes.titlepad": 8, "legend.frameon": False, "lines.linewidth": 1.8,
            "axes.axisbelow": True, "xtick.major.size": 0, "ytick.major.size": 0, "xtick.minor.size": 0,
            "ytick.minor.size": 0, "mathtext.default": "regular"})
        self.ramp = LinearSegmentedColormap.from_list("ramp", t["ramp"])
        # example bin for the walk-through: near the middle, ended by a small cost change in both rounds on both machines
        ok = np.ones(len(d.edges) - 1, bool)
        for rec in (d.L, d.S):
            for stage in ("tpl1", "tpl2"):
                ok &= d.status(rec, stage) == 2
        cand = np.flatnonzero(ok & (np.abs(d.L["tpl2_s"]) < 250))
        self.k0 = int(cand[np.argmin(np.abs(d.L["tpl2_chi2"][cand] - 1.0))])

    def save(self, fig, name: str) -> None:
        fig.savefig(self.out / f"{name}_{self.theme}.png", dpi=180)
        plt.close(fig)

    def image_axes(self, ax) -> None:
        ax.grid(False)
        for side in ax.spines.values():
            side.set_visible(False)

    def stretch(self, img: np.ndarray) -> tuple[np.ndarray, float]:
        sky = float(np.median(img)); noise = 1.4826 * float(np.median(np.abs(img - sky)))
        return np.arcsinh((img - sky + noise) / (4.0 * noise)), float(np.arcsinh(30.0))

    def pt(self, geom: streak.StreakGeometry, s: float, p: float) -> np.ndarray:
        return geom.centre + s * geom.u + p * geom.n

    # 1 ---------------------------------------------------------------------------------------------- image and mask
    def image_and_mask(self) -> None:
        d, t = self.d, self.t
        fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.95), constrained_layout=True)
        scaled, vmax = self.stretch(d.img)
        a.imshow(scaled, origin="lower", cmap="gray", vmin=0, vmax=vmax, interpolation="antialiased")
        a.set_title("A  Science image from the archive (3072 × 3080 px)")
        half = 260; cx, cy = (int(round(q)) for q in d.geom.centre)
        a.plot([cx - half, cx + half, cx + half, cx - half, cx - half], [cy - half, cy - half, cy + half, cy + half, cy - half],
               color=ON_IMAGE["band"], lw=1.2)
        a.annotate("B", (cx - half, cy + half), xytext=(-6, 2), textcoords="offset points", color=ON_IMAGE["band"], ha="right", fontsize=10, fontweight="bold")
        bit = (d.msk.astype(np.int64) & 1).astype(bool); kept = (d.sel.astype(np.int64) & 1).astype(bool)
        b.imshow(scaled, origin="lower", cmap="gray", vmin=0, vmax=vmax, interpolation="nearest")
        overlay = np.zeros(bit.shape + (4,)); overlay[kept] = matplotlib.colors.to_rgba(ON_IMAGE["band"], 0.45)
        overlay[bit & ~kept] = matplotlib.colors.to_rgba("#bbbbbb", 0.45)
        b.imshow(overlay, origin="lower", interpolation="nearest")
        x, y = d.trk.x, d.trk.y
        n = np.array([-(y[-1] - y[0]), x[-1] - x[0]]); n /= np.hypot(*n)
        b.plot(x, y, color=ON_IMAGE["line"], lw=1.1)
        for sgn in (-1, 1):
            b.plot(x + sgn * 150 * n[0], y + sgn * 150 * n[1], color=ON_IMAGE["line"], lw=1.1, ls=(0, (4, 3)))
        b.set_xlim(cx - half, cx + half); b.set_ylim(cy - half, cy + half)
        b.set_title("B  Enlarged: track flag, prediction, selection band")
        note = dict(color="white", fontsize=9.5, textcoords="axes fraction", arrowprops=dict(arrowstyle="-", color="white", lw=0.8))
        at = lambda yy: int(np.argmin(np.abs(y - yy)))            # index of the predicted track at image row yy
        sgn = -1.0 if n[0] > 0 else 1.0                           # the band edge at smaller x
        xe, ye = x + sgn * 150 * n[0], y + sgn * 150 * n[1]; ie = int(np.argmin(np.abs(ye - (cy + 150))))
        labels = [b.annotate("track flag of\nthe archive mask", (x[at(cy + 70)] + 5, cy + 70), xytext=(0.66, 0.74), **note),
                  b.annotate("line predicted\nfrom the orbit", (x[at(cy - 110)], cy - 110), xytext=(0.60, 0.12), **note),
                  b.annotate("selection band:\n150 px to either side", (xe[ie], ye[ie]), xytext=(0.03, 0.93), va="center", **note)]
        for lab in labels:
            lab.set_in_layout(False)
        for ax in (a, b):
            self.image_axes(ax); ax.set_xlabel("x: column [px]"); ax.set_ylabel("y: row [px]")
        d.numbers.update(mask_flagged=int(bit.sum()), mask_kept=int(kept.sum()), mask_dropped=int((bit & ~kept).sum()),
                         track_offset_px=float(np.median(d.geom.n @ (np.vstack([x, y]) - d.geom.centre[:, None]))),
                         mask_width_px=float(kept.sum() / float(d.row["track_px"])))
        self.save(fig, "01_image_and_mask")

    @staticmethod
    def label_xy(x: np.ndarray, y: np.ndarray, frac: float) -> tuple[float, float]:
        i = int(frac * (len(x) - 1)); return float(x[i]), float(y[i])

    # 2 ---------------------------------------------------------------------------------------------------- geometry
    def geometry(self) -> None:
        d, t = self.d, self.t
        fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.7), constrained_layout=True, gridspec_kw=dict(width_ratios=[1, 1.25]))
        kept = (d.sel.astype(np.int64) & 1).astype(bool)
        rgb = np.empty(kept.shape + (3,)); rgb[:] = matplotlib.colors.to_rgb(t["bg"]); rgb[kept] = matplotlib.colors.to_rgb(t["c1"])
        a.imshow(rgb, origin="lower", interpolation="antialiased")
        c, u, n = d.g0.centre, d.g0.u, d.g0.n
        a.plot(*c, "o", color=t["fg"], ms=5)
        for vec, length, lab, off in ((u, 900, "u (along)", (10, 4)), (n, 500, "n (across)", (-8, 8))):
            a.annotate("", c + length * vec, c, arrowprops=dict(arrowstyle="-|>", color=t["fg"], lw=1.6, shrinkA=0, shrinkB=0))
            a.annotate(lab, c + length * vec, xytext=off, textcoords="offset points", color=t["fg"], fontsize=10,
                       ha="left" if off[0] > 0 else "right")
        a.annotate("c", c, xytext=(8, -12), textcoords="offset points", color=t["fg"], fontsize=10)
        a.plot([c[0], c[0] + 700], [c[1], c[1]], color=t["muted"], lw=0.9, ls=(0, (3, 3)))
        a.annotate(f"{d.g0.angle_deg:.2f}°", c + np.array([330, 110]), color=t["fg"], fontsize=10)
        self.image_axes(a); a.set_xlabel("x [px]"); a.set_ylabel("y [px]")
        a.set_title("A  Principal axis of the flagged pixels")

        coarse0 = streak.fit_bins_gaussian(d.img, d.g0, half_width=25.0, bin_px=20.0, gain=d.gain, read_noise_e=d.read_noise)
        coarse1 = streak.fit_bins_gaussian(d.img, d.geom, half_width=25.0, bin_px=20.0, gain=d.gain, read_noise_e=d.read_noise)
        ok = np.isfinite(coarse0.mu); slope, icpt = np.polyfit(coarse0.s[ok], coarse0.mu[ok], 1)
        lim = 2.6
        for cf, col in ((coarse0, t["c2"]), (coarse1, t["c1"])):
            far = np.abs(cf.mu) > lim
            b.plot(cf.s[~far], cf.mu[~far], "o", ms=3.2, color=col, mec="none")
            b.plot(cf.s[far], np.sign(cf.mu[far]) * (lim - 0.08), ls="none", marker="D", ms=3.6, color=col, mec="none", clip_on=False)
        b.plot(coarse0.s, slope * coarse0.s + icpt, color=t["c2"], lw=1.4)
        b.axhline(0, color=t["muted"], lw=0.8); b.set_ylim(-lim, lim)
        far0 = np.abs(coarse0.mu) > lim
        note = dict(color=t["fg"], fontsize=9.5, textcoords="offset points", arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        b.annotate("straight line fitted to the\nsection centres (mask axis)", (coarse0.s[ok][20], (slope * coarse0.s + icpt)[ok][20]), xytext=(-6, 34), va="bottom", **note)
        j = int(np.argmin(np.abs(coarse1.s - 1150)))
        b.annotate("the same centres, measured\nfrom the refined line", (coarse1.s[j], coarse1.mu[j] - 0.06), xytext=(0, -58), ha="center", va="top", **note)
        j = int(np.flatnonzero(far0)[np.argmin(np.abs(coarse0.s[far0] - 600))])
        b.annotate("off the scale:\na star in the section", (coarse0.s[j] - 15, np.sign(coarse0.mu[j]) * (lim - 0.1)), xytext=(-150, 22 if coarse0.mu[j] < 0 else -34), ha="center", **note)
        b.set_xlabel("s: position along the streak [px]"); b.set_ylabel("streak centre across the line [px]")
        b.set_title("B  Refinement with 20-px sections")
        d.numbers.update(angle_mask=d.g0.angle_deg, angle_refined=d.geom.angle_deg, refine_rotation_deg=float(np.degrees(np.arctan(slope))),
                         refine_shift_px=float(icpt), coarse_bins=int(ok.sum()), coarse_far=int(far0.sum()),
                         coarse_median_before=float(np.nanmedian(coarse0.mu)), coarse_median_after=float(np.nanmedian(coarse1.mu)),
                         coarse_residual_rms_px=float(np.nanstd(coarse1.mu - np.polyval(np.polyfit(coarse1.s[np.isfinite(coarse1.mu)], coarse1.mu[np.isfinite(coarse1.mu)], 1), coarse1.s))))
        self.save(fig, "02_geometry")

    # 3 ------------------------------------------------------------------------------------------------- coordinates
    def coordinates(self) -> None:
        d, t, k = self.d, self.t, self.k0
        fig = plt.figure(figsize=(10, 5.6), constrained_layout=True)
        gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1], height_ratios=[1.45, 1])
        a, b, c = fig.add_subplot(gs[:, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])
        s_mid = 0.5 * (d.edges[k] + d.edges[k + 1]); mid = self.pt(d.geom, s_mid, 0.0); half = 15
        x0, y0 = int(round(mid[0])) - half, int(round(mid[1])) - half
        cut = d.img[y0:y0 + 2 * half + 1, x0:x0 + 2 * half + 1]
        sky = float(np.median(d.img)); a.imshow(cut, origin="lower", cmap="gray", interpolation="nearest",
                                                extent=(x0 - 0.5, x0 + 2 * half + 0.5, y0 - 0.5, y0 + 2 * half + 0.5),
                                                vmin=sky - 30, vmax=np.percentile(cut, 99.7))
        for sgn in (-1, 1):       # edges of the band
            a.plot(*np.array([self.pt(d.geom, s_mid + q, sgn * HALF_WIDTH) for q in (-40, 40)]).T, color=ON_IMAGE["band"], lw=1.1, ls=(0, (4, 3)))
        a.plot(*np.array([self.pt(d.geom, s_mid + q, 0.0) for q in (-40, 40)]).T, color=ON_IMAGE["line"], lw=1.3)
        for j in range(-6, 8):    # bin edges: lines of constant s, one pixel apart
            e = d.edges[k] + j; strong = j in (0, 1)
            a.plot(*np.array([self.pt(d.geom, e, q) for q in (-HALF_WIDTH, HALF_WIDTH)]).T, color=ON_IMAGE["bin"],
                   lw=1.3 if strong else 0.5, alpha=1.0 if strong else 0.55)
        sl = slice(d.starts[k], d.starts[k + 1])
        a.plot(d.xpix[sl], d.ypix[sl], "o", ms=4.2, color=ON_IMAGE["bin"], mec="black", mew=0.5)
        o = self.pt(d.geom, s_mid - 11.5, -10.5)
        for vec, lab in ((d.geom.u, "u"), (d.geom.n, "n")):
            a.annotate("", o + 5 * vec, o, arrowprops=dict(arrowstyle="-|>", color="white", lw=1.5, shrinkA=0, shrinkB=0))
            a.annotate(lab, o + 5.9 * vec, color="white", fontsize=11, ha="center", va="center")
        a.set_xlim(x0 - 0.5, x0 + 2 * half + 0.5); a.set_ylim(y0 - 0.5, y0 + 2 * half + 0.5)
        self.image_axes(a); a.set_xlabel("x [px]"); a.set_ylabel("y [px]")
        a.set_title(f"A  One bin on the pixel grid ({d.starts[k + 1] - d.starts[k]} pixels)")

        pk, vk, err = d.bin_pixels(k)
        b.errorbar(pk, vk, err, fmt="o", ms=4.5, color=t["c3"], ecolor=t["muted"], elinewidth=0.9, mec="none")
        b.set_xlabel("p: distance of the pixel centre from the line [px]"); b.set_ylabel("pixel value [DN]")
        b.set_title("B  The same pixels, sorted by their distance p"); b.set_xlim(-HALF_WIDTH - 0.5, HALF_WIDTH + 0.5)

        for j, kk in enumerate(range(k - 3, k + 4)):
            pj = d.p[d.starts[kk]:d.starts[kk + 1]]
            c.plot(pj, np.full_like(pj, j - 3), "|", ms=9, mew=1.6, color=t["c3"] if kk == k else t["muted"])
        c.set_xlim(-4.2, 4.2); c.set_yticks(range(-3, 4)); c.set_ylim(-3.7, 3.7); c.grid(False)
        c.set_xlabel("p [px]"); c.set_ylabel("neighbouring bin")
        c.set_title("C  Where each bin samples the profile (middle part)")
        d.numbers.update(example_bin=k, example_bin_s=float(s_mid), example_bin_pixels=int(d.starts[k + 1] - d.starts[k]),
                         pixels_in_band=int(len(d.p)), bins=int(len(d.edges) - 1), bins_fitted=int(len(d.fitted)),
                         pixels_per_bin_median=float(np.median(np.diff(d.starts)[d.fitted])))
        self.save(fig, "03_coordinates")

    # 4 ---------------------------------------------------------------------------------------------- Gaussian stage
    def gaussian(self) -> None:
        d, t, k = self.d, self.t, self.k0
        fig = plt.figure(figsize=(10, 5.4), constrained_layout=True)
        gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.25])
        a, b, c = fig.add_subplot(gs[:, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])
        pk, vk, err = d.bin_pixels(k); g = d.L
        q = (g["gauss_amp"][k], g["gauss_mu"][k], g["gauss_width"][k], g["gauss_bkg"][k]); pp = np.linspace(-HALF_WIDTH, HALF_WIDTH, 600)
        a.errorbar(pk, vk, err, fmt="o", ms=4.5, color=t["c3"], ecolor=t["muted"], elinewidth=0.9, mec="none", zorder=3)
        a.plot(pp, streak._gauss(q, pp), color=t["c1"])
        a.axvline(q[1], color=t["c1"], lw=0.9, ls=(0, (3, 3)))
        a.annotate(f"centre μ = {q[1]:+.3f} px", (q[1], q[3] + 0.93 * q[0]), xytext=(16, 0), textcoords="offset points",
                   color=t["fg"], fontsize=9.5, va="center")
        a.text(0.03, 0.96, f"height A = {q[0]:.0f} DN\nwidth σ = {q[2]:.2f} px\nbackground B = {q[3]:.0f} DN\n"
               f"error of μ = {g['gauss_sig_mu'][k]:.3f} px", transform=a.transAxes, va="top", fontsize=9.5, color=t["fg"])
        a.set_xlabel("p [px]"); a.set_ylabel("pixel value [DN]"); a.set_title(f"A  Gaussian + constant, bin at s = {g['gauss_s'][k]:+.1f} px")
        b.plot(g["gauss_s"], g["gauss_mu"], color=t["c1"], lw=0.7)
        b.set_ylabel("centre μ [px]"); b.set_title("B  All bins: first estimate of the centre"); b.tick_params(labelbottom=False)
        lo, hi = np.nanpercentile(g["gauss_mu"], [0.5, 99.5]); b.set_ylim(lo - 0.4, hi + 0.4)
        c.plot(g["gauss_s"], g["gauss_amp"], color=t["c1"], lw=0.7)
        c.set_ylim(0, np.nanpercentile(g["gauss_amp"], 99.5) * 1.25)
        c.set_xlabel("s: position along the streak [px]"); c.set_ylabel("height A [DN]"); c.set_title("C  All bins: height of the profile")
        ends = g["ends_gauss"][:, 0].astype(int)
        d.numbers.update(gauss_example=dict(A=float(q[0]), mu=float(q[1]), sigma=float(q[2]), B=float(q[3]), sig_mu=float(g["gauss_sig_mu"][k])),
                         gauss_sigma_median=float(np.nanmedian(g["gauss_width"])), gauss_status={int(s_): int((ends == s_).sum()) for s_ in np.unique(ends)},
                         gauss_machine_diff_median=float(np.nanmedian(np.abs(g["gauss_mu"] - d.S["gauss_mu"]))))
        self.save(fig, "04_gaussian")

    # 5 --------------------------------------------------------------------------------------------- stacked profile
    def stack(self) -> None:
        d, t = self.d, self.t
        g = d.L; ok = np.isfinite(g["gauss_mu"]) & np.isfinite(g["gauss_amp"]) & np.isfinite(g["gauss_bkg"]); sb = g["gauss_s"]
        # the lines of streak.stack_template, repeated to keep the single pixels; the result is checked below
        inside = (d.s > sb[ok][0]) & (d.s < sb[ok][-1])
        x = (d.p - np.interp(d.s, sb[ok], g["gauss_mu"][ok]))[inside]
        y = ((d.v - np.interp(d.s, sb[ok], g["gauss_bkg"][ok])) / np.interp(d.s, sb[ok], g["gauss_amp"][ok]))[inside]
        tpl = streak.stack_template(d.img, d.geom, sb, g["gauss_mu"], g["gauss_bkg"], g["gauss_amp"], half_width=HALF_WIDTH)
        assert np.allclose(tpl.T, g["tpl1_T"], atol=1e-12), "stack differs from the record"
        step = tpl.p[1] - tpl.p[0]; counts = np.histogram(x, np.r_[tpl.p - step / 2, tpl.p[-1] + step / 2])[0]
        peak_raw = float(np.max([np.median(y[(x >= e) & (x < e + step)]) for e in tpl.p[np.abs(tpl.p) < 0.6] - step / 2]))

        fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.6), constrained_layout=True)
        H, xe, ye = np.histogram2d(x, y / peak_raw, bins=[np.arange(-8, 8.001, 0.05), np.arange(-0.25, 1.6, 0.0125)])
        a.pcolormesh(xe, ye, np.sqrt(H.T), cmap=self.ramp, rasterized=True)
        a.plot(tpl.p, tpl.T, color=t["c2"], lw=1.6)
        a.annotate("median in steps of 0.05 px:\nthe stacked profile T", (0.75, float(np.interp(0.75, tpl.p, tpl.T))), xytext=(32, 26),
                   textcoords="offset points", color=t["fg"], fontsize=9.5, arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        a.set_xlim(-8, 8); a.set_ylim(-0.25, 1.6); a.grid(False)
        a.set_xlabel("p − μ(s): distance from the fitted centre [px]"); a.set_ylabel("(value − B) / A")
        a.set_title(f"A  All {len(x):,} pixels, shifted and scaled")

        sig = float(np.nanmedian(g["gauss_width"])); m = (tpl.p > 1.6) & (tpl.p < 6.0)
        b.plot(tpl.p[m], tpl.T[m], "o", ms=2.6, color=t["c2"], mec="none")
        fine = np.linspace(1.6, 6.0, 3000); b.plot(fine, CubicSpline(tpl.p, tpl.T)(fine), color=t["c2"], lw=0.9)
        b.plot(fine, np.exp(-0.5 * (fine / sig) ** 2), color=t["c1"], lw=1.5)
        b.set_ylim(-0.012, 0.075); b.set_xlim(1.6, 6.0); b.set_xticks([2, 3, 4, 5])
        b.annotate(f"Gaussian of the fitted width\n(σ = {sig:.2f} px)", (2.03, float(np.exp(-0.5 * (2.03 / sig) ** 2))), xytext=(20, 26),
                   textcoords="offset points", color=t["fg"], fontsize=9.5, arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        b.annotate("stacked profile and the\ncurve drawn through its points", (3.6, float(np.interp(3.6, tpl.p, tpl.T))), xytext=(24, 34),
                   textcoords="offset points", color=t["fg"], fontsize=9.5, arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        b.set_xlabel("distance from the centre [px]"); b.set_ylabel("profile (peak = 1)"); b.set_title("B  The wing, enlarged")
        d.numbers.update(stack_pixels=int(len(x)), stack_step_px=float(step), stack_bins=int(len(tpl.p)), stack_per_bin_median=float(np.median(counts)),
                         stack_point_scatter=float(np.std(np.diff(tpl.T, 2)) / np.sqrt(6)), stack_range=[float(tpl.p[0]), float(tpl.p[-1])],
                         stack_edge_values=[float(tpl.T[0]), float(tpl.T[-1])], stack_wing_at_3px=float(np.interp(3.0, tpl.p, tpl.T)),
                         gauss_at_3px=float(np.exp(-0.5 * (3.0 / sig) ** 2)))
        self.save(fig, "05_stack")

    # 6 ------------------------------------------------------------------------------------------------- profile fit
    def profile_fit(self) -> None:
        d, t, k = self.d, self.t, self.k0
        fig = plt.figure(figsize=(10, 5.5), constrained_layout=True)
        gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1], height_ratios=[3, 1])
        a, r, b = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
        pk, vk, err = d.bin_pixels(k); g = d.L; pp = np.linspace(-HALF_WIDTH, HALF_WIDTH, 1200)
        prof = profile_model(g["tpl2_p"], g["tpl2_T"]); A, mu, B, w = g["tpl2_amp"][k], g["tpl2_mu"][k], g["tpl2_bkg"][k], g["tpl2_width"][k]
        gq = (g["gauss_amp"][k], g["gauss_mu"][k], g["gauss_width"][k], g["gauss_bkg"][k])
        a.errorbar(pk, vk, err, fmt="o", ms=4.5, color=t["c3"], ecolor=t["muted"], elinewidth=0.9, mec="none", zorder=3)
        a.plot(pp, streak._gauss(gq, pp), color=t["c1"], lw=1.2, ls=(0, (4, 2)))
        a.plot(pp, A * prof((pp - mu) / w) + B, color=t["c2"])
        a.text(0.97, 0.96, f"scale A = {A:.0f} DN\ncentre μ = {mu:+.3f} px\nbackground B = {B:.0f} DN\nstretch w = {w:.3f}\n"
               f"error of μ = {g['tpl2_sig_mu'][k]:.3f} px", transform=a.transAxes, va="top", ha="right", fontsize=9.5, color=t["fg"])
        a.annotate("stacked profile", (mu + 1.25 * w, float(A * prof(np.array([1.25]))[0] + B)), xytext=(30, 22), textcoords="offset points",
                   color=t["fg"], fontsize=9.5, arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        a.annotate("Gaussian", (gq[1] - 0.55, float(streak._gauss(gq, gq[1] - 0.55))), xytext=(-36, 14), textcoords="offset points",
                   color=t["fg"], fontsize=9.5, ha="right", arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        a.set_ylabel("pixel value [DN]"); a.tick_params(labelbottom=False); a.set_xlim(-HALF_WIDTH - 0.5, HALF_WIDTH + 0.5)
        a.set_title("A  Final fit of the example bin: A · T((p − μ) / w) + B")
        r.axhline(0, color=t["muted"], lw=0.8)
        r.plot(pk, (vk - streak._gauss(gq, pk)) / err, "o", ms=3.6, color=t["c1"], mec="none")
        r.plot(pk, (vk - (A * prof((pk - mu) / w) + B)) / err, "o", ms=3.6, color=t["c2"], mec="none")
        r.set_xlim(a.get_xlim()); r.set_xlabel("p [px]"); r.set_ylabel("residual / noise")

        labels, rows = [], []
        for stage, name in (("tpl1", "round 1"), ("tpl2", "round 2")):
            st = d.status(d.L, stage)[d.fitted]
            rows.append([int(np.isin(st, (2, 4)).sum()), int((st == 3).sum()), int((st == 0).sum()), int(np.isin(st, (1,)).sum())]); labels.append(name)
        rows = np.array(rows); left = np.zeros(len(rows)); ypos = np.arange(len(rows))[::-1]
        for j, (col, lab) in enumerate(((t["c1"], "cost stopped\nchanging"), (t["c3"], "step became\ntoo small"), (t["c2"], "stopped at the limit\nof 400 evaluations"))):
            b.barh(ypos, rows[:, j], left=left, height=0.46, color=col, edgecolor=t["bg"], linewidth=2)
            for yy, ll, vv in zip(ypos, left, rows[:, j]):
                b.text(ll + vv / 2, yy - 0.30, f"{vv}", ha="center", va="top", color=t["fg"], fontsize=10)
            b.text(left[0] + rows[0, j] / 2, ypos[0] + 0.30, lab, ha="center", va="bottom", color=t["fg"], fontsize=9.5)
            left += rows[:, j]
        b.set_yticks(ypos, labels); b.set_xlim(0, len(d.fitted)); b.set_ylim(-0.75, 2.15); b.grid(False)
        b.tick_params(labelbottom=False); b.spines["bottom"].set_visible(False); b.spines["left"].set_visible(False)
        b.set_title(f"B  How the {len(d.fitted)} fits of each round ended")
        d.numbers.update(final_example=dict(A=float(A), mu=float(mu), B=float(B), w=float(w), sig_mu=float(g["tpl2_sig_mu"][k]), chi2=float(g["tpl2_chi2"][k])),
                         status_laptop={st_: {int(s_): int((d.status(d.L, st_)[d.fitted] == s_).sum()) for s_ in (0, 1, 2, 3, 4)} for st_ in ("tpl1", "tpl2")},
                         status_server={st_: {int(s_): int((d.status(d.S, st_)[d.fitted] == s_).sum()) for s_ in (0, 1, 2, 3, 4)} for st_ in ("tpl1", "tpl2")},
                         amp_median=float(np.nanmedian(g["tpl2_amp"])), bkg_median=float(np.nanmedian(g["tpl2_bkg"])), sig_mu_median=float(np.nanmedian(g["tpl2_sig_mu"])),
                         w_5_50_95=[float(q) for q in np.nanpercentile(g["tpl2_width"], [5, 50, 95])], chi2_median=float(np.nanmedian(g["tpl2_chi2"])),
                         evals_median={st_: float(np.median(g[f"ends_{st_}"][:, 1])) for st_ in ("gauss", "tpl1", "tpl2")})
        self.save(fig, "06_profile_fit")

    # 7 ------------------------------------------------------------------------------------------------------ series
    def series(self) -> None:
        d, t = self.d, self.t
        ft = bin_fits(d.L, "tpl2"); win = quality.lit_window(ft.s, ft.amp)
        m = (ft.s >= win[0]) & (ft.s < win[1]); cut = streak.BinFits(*(getattr(ft, k)[m] for k in MC.FIELDS))
        rate = float(d.row["rate_px_s"]) * ztf.ZTF_PIXSCALE
        ts = streak.centroid_series(cut, pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=rate, trim=pipeline.TRIM)
        y = spectra.detrend_poly(ts["t"], ts["mu"], pipeline.DETREND_DEG)
        assert np.allclose(y, d.L["y"], atol=1e-12), "series differs from the record"
        trend = ts["mu"] - y

        fig = plt.figure(figsize=(10, 7.4), constrained_layout=True)
        gs = fig.add_gridspec(3, 1, height_ratios=[1.05, 1, 1])
        a, b, c = (fig.add_subplot(gs[i]) for i in range(3))
        i0 = len(ts["s"]) // 2 - 350; sec = slice(i0, i0 + 700); half = 5.0
        pgrid = np.arange(-half, half + 1e-9, 0.1); S_, P_ = np.meshgrid(ts["s"][sec], pgrid)
        strip = map_coordinates(d.img, [d.geom.centre[1] + S_ * d.geom.u[1] + P_ * d.geom.n[1],
                                        d.geom.centre[0] + S_ * d.geom.u[0] + P_ * d.geom.n[0]], order=1)
        tsec = ts["t"][sec] * 1e3
        a.imshow(strip, origin="lower", aspect="auto", cmap="gray", extent=(tsec[0], tsec[-1], -half, half),
                 vmin=np.median(d.img) - 20, vmax=np.percentile(strip, 99.8), interpolation="antialiased")
        a.plot(tsec, ts["mu"][sec] / ztf.ZTF_PIXSCALE, color=ON_IMAGE["line"], lw=1.2)
        self.image_axes(a); a.set_ylabel("p [px]"); a.set_xlabel("time since the first sample [ms]")
        a.set_title("A  700 bins of the streak, straightened for display only, with the fitted centre")
        b.plot(ts["t"], ts["mu"], color=t["c1"], lw=0.8); b.plot(ts["t"], trend, color=t["c2"], lw=1.4)
        b.annotate("cubic trend (removed)", (ts["t"][len(y) // 9], trend[len(y) // 9]), xytext=(34, -52), textcoords="offset points",
                   color=t["fg"], fontsize=9.5, arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        b.set_ylabel("centre μ [arcsec]"); b.tick_params(labelbottom=False); b.set_title("B  Centre of every bin against time")
        c.plot(ts["t"], y, color=t["c1"], lw=0.8); c.axhline(0, color=t["muted"], lw=0.8)
        c.set_xlabel("time [s]"); c.set_ylabel("wobble y [arcsec]"); c.set_title("C  The wobble series that goes into the spectrum")
        for ax in (b, c):
            ax.set_xlim(ts["t"][0], ts["t"][-1])
        d.numbers.update(lit_window=[float(win[0]), float(win[1])], series_samples=int(len(y)), dt_ms=float(ts["dt"] * 1e3), n_filled=int(ts["n_filled"]),
                         n_clipped=int(ts["n_clipped"]), series_rms_arcsec=float(y.std()), series_span_s=float(ts["t"][-1]),
                         rate_px_s=float(d.row["rate_px_s"]), rate_arcsec_s=rate, trend_range_arcsec=float(np.ptp(trend)))
        self.save(fig, "07_series")

    # 8 ---------------------------------------------------------------------------------------------------- spectrum
    def spectrum(self) -> None:
        d, t, fs = self.d, self.t, self.d.fs
        fig, a = plt.subplots(figsize=(10, 4.9), constrained_layout=True)
        lat = quality.lattice_mask(fs.f, fs.dt, fs.angle_deg)
        clean = spectra.artefact_mask(fs.f, fs.P_ctrl_t) & spectra.artefact_mask(fs.f, fs.P_ctrl_g) & lat
        white = quality.white_level(fs.f, fs.P, fs.dt, clean)
        a.axvspan(pipeline.FIT_BAND[0], pipeline.FIT_BAND[1], color=t["grid"], alpha=0.45, lw=0)
        a.loglog(fs.f, fs.P, color=t["c1"], lw=1.9)
        a.loglog(fs.f, fs.P_ctrl_t, color=t["c2"], lw=1.2)
        a.axhline(white, color=t["muted"], lw=1.0, ls=(0, (4, 3)))
        lines = quality.lattice_frequencies(fs.dt, fs.angle_deg); lines = lines[lines > fs.f[0]]
        ymax = float(fs.P.max()) * 3
        for fl in lines:
            a.plot([fl, fl], [ymax / 2.2, ymax], color=t["c3"], lw=1.4)
        a.set_ylim(min(fs.P_ctrl_t.min(), fs.P.min()) / 2, ymax); a.set_xlim(fs.f[0], fs.f[-1])
        a.annotate("wobble of the streak", (20, float(np.interp(20, fs.f, fs.P))), xytext=(18, 18), textcoords="offset points", color=t["fg"], fontsize=9.5,
                   arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        a.annotate("control: straight synthetic streak,\nsame profile, brightness and noise", (30, float(np.interp(30, fs.f, fs.P_ctrl_t))), xytext=(0, -42),
                   textcoords="offset points", color=t["fg"], fontsize=9.5, ha="center", arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        a.annotate("white level of this quadrant", (fs.f[2], white), xytext=(0, 6), textcoords="offset points", color=t["fg"], fontsize=9.5)
        a.annotate("frequencies at which the streak\ncrosses pixel rows and columns", (lines[len(lines) // 2], ymax / 2.2), xytext=(-14, -34), textcoords="offset points",
                   color=t["fg"], fontsize=9.5, ha="right", arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        a.set_xlabel("frequency [Hz]"); a.set_ylabel("power [arcsec² / Hz]")
        a.set_title("Wobble spectrum of the quadrant (Welch, 0.2-s segments); shaded: the 5–400 Hz band")
        a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        band = (fs.f >= 5) & (fs.f < 50)
        d.numbers.update(psd_bins=int(len(fs.f)), psd_df=float(fs.f[1] - fs.f[0]), psd_K=int(fs.K), nyquist=float(0.5 / fs.dt), white=float(white),
                         snr=float(np.median(fs.P[band] / white)), lattice_lines=[float(x) for x in lines], seg_samples=int(round(pipeline.SEG_S / fs.dt)),
                         kept_bins=int((fs.keep & lat).sum()), sigma_px=float(fs.sigma_px), control_ratio_20hz=float(np.interp(20, fs.f, fs.P) / np.interp(20, fs.f, fs.P_ctrl_t)))
        self.save(fig, "08_spectrum")

    # 9 ---------------------------------------------------------------------------------------------- the two machines
    def machines(self) -> None:
        d, t = self.d, self.t
        fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.6), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.35, 1]))
        out = {}
        for stage, col, lab, xy in (("gauss", t["c1"], "Gaussian fits", (2.2e-12, 0.50)), ("tpl1", t["c3"], "profile fits,\nround 1", (2.5e-6, 0.60)),
                                    ("tpl2", t["c2"], "profile fits,\nround 2 (final)", (3e-7, 0.22))):
            dd = np.abs(d.L[f"{stage}_mu"] - d.S[f"{stage}_mu"]); dd = np.sort(np.clip(dd[np.isfinite(dd)], 1e-13, None))
            a.semilogx(dd, np.arange(1, len(dd) + 1) / len(dd), color=col)
            a.annotate(lab, xy, color=t["fg"], fontsize=9.5, ha="left", va="center")
            out[stage] = dict(median=float(np.median(dd)), over_1e6=float(np.mean(dd > 1e-6)), over_1e3=float(np.mean(dd > 1e-3)), over_1e2=float(np.mean(dd > 1e-2)), largest=float(dd.max()))
        sig = float(np.nanmedian(d.L["tpl2_sig_mu"])); a.axvline(sig, color=t["muted"], lw=1.0, ls=(0, (4, 3)))
        a.annotate("noise of one\nposition", (sig, 0.50), xytext=(7, 0), textcoords="offset points", ha="left", va="center", color=t["fg"], fontsize=9.5)
        a.set_xlim(1e-13, 1); a.set_ylim(0, 1.02); a.set_xlabel("difference of the fitted centre, laptop − server [px]"); a.set_ylabel("share of bins below")
        a.set_title("A  Where the two machines part"); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        dT = d.L["tpl2_T"] - d.S["tpl2_T"]
        b.plot(d.L["tpl2_p"], dT * 1e3, color=t["c2"], lw=0.9); b.axhline(0, color=t["muted"], lw=0.8)
        b.set_xlabel("distance from the centre [px]"); b.set_ylabel("profile, laptop − server [10⁻³ of the peak]")
        b.set_title("B  The second stack already differs")
        d.numbers.update(machine_diff=out, stack2_diff=dict(bins_over_1e6=int((np.abs(dT) > 1e-6).sum()), bins_over_1e4=int((np.abs(dT) > 1e-4).sum()),
                                                            largest=float(np.abs(dT).max()), stack1_largest=float(np.abs(d.L["tpl1_T"] - d.S["tpl1_T"]).max())),
                         series_corr=float(np.corrcoef(d.L["y"], d.S["y"])[0, 1]))
        self.save(fig, "09_machines")

    # 10 --------------------------------------------------------------------------------------- the cost of one bin
    def objective(self) -> None:
        d, t, k = self.d, self.t, OBJECTIVE_BIN
        tp, tT = d.L["tpl1_p"], d.L["tpl1_T"]; prof = profile_model(tp, tT)
        muL, wL, muS, wS = d.L["tpl1_mu"][k], d.L["tpl1_width"][k], d.S["tpl1_mu"][k], d.S["tpl1_width"][k]
        mu = np.linspace(muL - 0.10, muL + 0.10, 401); w = np.linspace(wL - 0.085, wL + 0.14, 451); MU, WW = np.meshgrid(mu, w)
        C = chi2_linear(d, k, prof, MU, WW); cmin = float(C.min())
        fig = plt.figure(figsize=(10, 5.3), constrained_layout=True)
        gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1])
        a, b, c = fig.add_subplot(gs[:, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])
        im = a.pcolormesh(mu, w, np.clip(C - cmin, 0, 8), cmap=self.ramp.reversed(), vmin=0, vmax=8, rasterized=True)
        cb = fig.colorbar(im, ax=a, pad=0.02, shrink=0.9); cb.set_label("χ² above the lowest value (clipped at 8)", color=t["muted"]); cb.outline.set_visible(False)
        mark = dict(mec=t["c2"], mfc="none", mew=2.0, ls="none")
        a.plot(d.L["gauss_mu"][k], 1.0, marker="^", ms=8, mec=t["fg"], mfc=t["bg"], mew=1.4, ls="none")
        a.plot(muL, wL, marker="o", ms=11, **mark); a.plot(muS, wS, marker="s", ms=10, **mark)
        note = dict(color=t["fg"], fontsize=9.5, bbox=dict(boxstyle="round,pad=0.25", fc=t["bg"], ec="none", alpha=0.85))
        a.annotate("start", (d.L["gauss_mu"][k], 1.0), xytext=(10, 4), textcoords="offset points", **note)
        a.annotate("laptop ends here", (muL, wL), xytext=(16, -24), textcoords="offset points", **note)
        a.annotate("server ends here", (muS, wS), xytext=(-18, 18), textcoords="offset points", ha="right", **note)
        a.set_xlabel("centre μ [px]"); a.set_ylabel("stretch w"); a.grid(False); a.set_title(f"A  Cost of one bin's fit (round 1, bin {k})")
        a.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
        ww = np.linspace(w[0], w[-1], 4001); cw = chi2_linear(d, k, prof, np.full_like(ww, muL), ww)
        b.plot(ww, cw - cmin, color=t["c1"], lw=1.2); b.set_ylim(-0.3, 8); b.set_xlim(ww[0], ww[-1])
        for x_, m_ in ((wL, "o"), (wS, "s")):
            b.plot(x_, float(chi2_linear(d, k, prof, np.array([muL]), np.array([x_]))[0] - cmin), marker=m_, ms=9, **mark)
        b.set_xlabel("stretch w (centre held at the laptop's value)"); b.set_ylabel("χ² above lowest"); b.set_title("B  Cut along the stretch: many separate dips")
        jump = int(np.argmax(np.abs(np.diff(cw)) * (np.abs(cw[:-1] - cmin) < 8)))      # largest step inside the plotted range
        b.annotate("edge\nstep", (ww[jump], float(cw[jump:jump + 2].min() - cmin) + 0.1), xytext=(-5, 0), textcoords="offset points", ha="right", va="bottom",
                   color=t["fg"], fontsize=9.5)
        mm = np.linspace(mu[0], mu[-1], 2001); cm = chi2_linear(d, k, prof, mm, np.full_like(mm, wL))
        c.plot(mm, cm - cmin, color=t["c1"], lw=1.2); c.set_ylim(-0.3, 8); c.set_xlim(mm[0], mm[-1])
        c.plot(muL, float(chi2_linear(d, k, prof, np.array([muL]), np.array([wL]))[0] - cmin), marker="o", ms=9, **mark)
        c.set_xlabel("centre μ (stretch held at the laptop's value) [px]"); c.set_ylabel("χ² above lowest"); c.set_title("C  Cut along the centre: one smooth dip")
        c.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
        dips, _ = find_peaks(-cw, prominence=0.05); j = self.d.fitted.tolist().index(k)
        d.numbers.update(objective=dict(bin=k, dmu=float(abs(muL - muS)), dw=float(abs(wL - wS)), laptop=[float(muL), float(wL)], server=[float(muS), float(wS)],
                                        dips_along_w=int(len(dips)), w_range=[float(ww[0]), float(ww[-1])], sig_mu=float(d.L["tpl1_sig_mu"][k]),
                                        status_laptop=int(d.L["ends_tpl1"][j, 0]), status_server=int(d.S["ends_tpl1"][j, 0]),
                                        evals=[int(d.L["ends_tpl1"][j, 1]), int(d.S["ends_tpl1"][j, 1])],
                                        laptop_above_min=float(chi2_linear(d, k, prof, np.array([muL]), np.array([wL]))[0] - cmin),
                                        server_above_min=float(chi2_linear(d, k, prof, np.array([muS]), np.array([wS]))[0] - cmin)))
        self.save(fig, "10_objective")

    # 11 ------------------------------------------------------------------------------------------ cause and remedy
    def cause(self) -> None:
        d, t, k, st = self.d, self.t, OBJECTIVE_BIN, self.st
        tp, tT = d.L["tpl1_p"], d.L["tpl1_T"]; Ts = smoothed(tT); prof, prof_s = profile_model(tp, tT), profile_model(tp, Ts)
        fig, (a, b, c) = plt.subplots(1, 3, figsize=(10, 4.2), constrained_layout=True)
        m = (tp > 2.6) & (tp < 5.4); fine = np.linspace(2.6, 5.4, 2500)
        a.plot(fine, CubicSpline(tp, tT)(fine), color=t["c1"], lw=1.0); a.plot(tp[m], tT[m], "o", ms=2.4, color=t["c1"], mec="none")
        a.plot(fine, CubicSpline(tp, Ts)(fine), color=t["c2"], lw=1.8)
        a.set_xlim(2.6, 5.4); a.set_xlabel("distance from the centre [px]"); a.set_ylabel("profile (peak = 1)"); a.set_title("A  Profile in the wing")
        a.annotate("as stacked", (3.02, float(CubicSpline(tp, tT)(3.02))), xytext=(22, 16), textcoords="offset points", color=t["fg"], fontsize=9.5,
                   arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        a.annotate("smoothed\nover 1 px", (4.3, float(CubicSpline(tp, Ts)(4.3))), xytext=(4, 30), textcoords="offset points", color=t["fg"], fontsize=9.5,
                   arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        muL, wL = d.L["tpl1_mu"][k], d.L["tpl1_width"][k]; ww = np.linspace(wL - 0.085, wL + 0.14, 4001)
        c1 = chi2_linear(d, k, prof, np.full_like(ww, muL), ww); c2 = chi2_linear(d, k, prof_s, np.full_like(ww, muL), ww)
        b.plot(ww, c1 - c1.min(), color=t["c1"], lw=1.1); b.plot(ww, c2 - c2.min(), color=t["c2"], lw=1.8)
        b.set_ylim(-0.3, 8); b.set_xlim(ww[0], ww[-1]); b.set_xlabel("stretch w"); b.set_ylabel("χ² above lowest"); b.set_title(f"B  Cost along the stretch, bin {k}")
        b.annotate("as stacked", (0.905, 4.25), xytext=(16, -6), textcoords="offset points", color=t["fg"], fontsize=9.5, arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        b.annotate("smoothed", (ww[np.argmin(c2)], 0.0), xytext=(34, 22), textcoords="offset points", color=t["fg"], fontsize=9.5, arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        n1, n2 = st["tpl2_nmin"], st["tpl2_nmin_smooth"]; ok = n1 > 0; top = 22; x = np.arange(1, top + 1)
        h1 = np.array([(np.clip(n1[ok], None, top) == i).mean() for i in x]); h2 = np.array([(np.clip(n2[ok], None, top) == i).mean() for i in x])
        c.bar(x - 0.21, 100 * h1, width=0.38, color=t["c1"]); c.bar(x + 0.21, 100 * h2, width=0.38, color=t["c2"])
        c.set_xlabel("separate dips along the stretch (w ± 0.15)"); c.set_ylabel("share of bins [%]"); c.set_title("C  All bins of the final round")
        c.set_xticks([1, 5, 10, 15, 20]); c.grid(axis="x", visible=False)
        c.annotate("as stacked", (float(np.median(n1[ok])), 100 * h1.max()), xytext=(0, 8), textcoords="offset points", ha="center", color=t["fg"], fontsize=9.5)
        c.annotate("smoothed", (float(x[np.argmax(h2)]), 100 * h2.max()), xytext=(8, 2), textcoords="offset points", ha="left", color=t["fg"], fontsize=9.5)
        ex = st["tpl2_excess"]
        d.numbers.update(minima=dict(frozen_median=float(np.median(n1[ok])), frozen_10_90=[float(q) for q in np.percentile(n1[ok], [10, 90])], frozen_single=float(np.mean(n1[ok] == 1)),
                                     smooth_median=float(np.median(n2[ok])), smooth_10_90=[float(q) for q in np.percentile(n2[ok], [10, 90])], smooth_single=float(np.mean(n2[ok] == 1)),
                                     round1_frozen_median=float(np.median(st["tpl1_nmin"][st["tpl1_nmin"] > 0])), round1_smooth_single=float(np.mean(st["tpl1_nmin_smooth"][st["tpl1_nmin_smooth"] > 0] == 1))),
                         excess=dict(median=float(np.nanmedian(ex)), over_0p1=float(np.nanmean(ex > 0.1)), over_1=float(np.nanmean(ex > 1)), over_4=float(np.nanmean(ex > 4))),
                         cut_dips=dict(frozen=int(len(find_peaks(-c1, prominence=0.05)[0])), smooth=int(max(len(find_peaks(-c2, prominence=0.05)[0]), 1))))
        self.save(fig, "11_cause")

    def all(self) -> None:
        for step in (self.image_and_mask, self.geometry, self.coordinates, self.gaussian, self.stack, self.profile_fit, self.series, self.spectrum,
                     self.machines, self.objective, self.cause):
            step()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("stats", "figures")); ap.add_argument("--records", required=True, type=Path); ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--only", default="", help="comma-separated method names of Painter, for a quick look at single figures")
    a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
    d = load(a.records)
    if a.mode == "stats":
        stats(d, a.out); return
    st = dict(np.load(a.out / "objective_stats.npz"))
    for theme in THEMES:
        painter = Painter(d, theme, a.out, st)
        if a.only:
            for name in a.only.split(","):
                getattr(painter, name)()
        else:
            painter.all()
    h = d.header
    d.numbers.update(pass_id=MC.PASS, image_shape=list(d.img.shape), gain=d.gain, read_noise=d.read_noise, pixscale=ztf.ZTF_PIXSCALE,
                     header={k: h.get(k) for k in ("EXPTIME", "FILTER", "SEEING", "AIRMASS", "SHUTOPEN", "ELVATION")},
                     ccd=d.row["ccd"], qid=d.row["qid"], field=d.row["field"], sat_alt_km=d.row["sat_alt_km"], track_px=d.row["track_px"])
    if not a.only:
        json.dump(d.numbers, open(a.out / "numbers.json", "w"), indent=1, default=float)
    print(json.dumps(d.numbers, indent=1, default=float))


if __name__ == "__main__":
    main()
