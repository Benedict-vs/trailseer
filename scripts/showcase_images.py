"""Two presentation images (talks, web profiles) from one ZTF frame: the streak, and its wobble.

Run from the repo root:  python scripts/showcase_images.py
Needs data/ztf/20191214_f420_c14_q1/{sciimg,mskimg} and the cached orbit data/cache/gp_44743_2458832.tle.
Writes figures/showcase/{1_streak,2_wobble}.png (2400 x 1350 px).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from matplotlib.figure import Figure
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import stitch, streak, ztf  # noqa: E402

FRAME = ROOT / "data/ztf/20191214_f420_c14_q1/ztf_20191214545683_000420_zg_c14_o_q1_"
OUT = ROOT / "figures/showcase"
GAIN, RN = 6.0, 8.7
JD_START, EXPTIME_S = 2458832.045729200, 30.0

SIZE_IN, DPI = (16.0, 9.0), 150
BACKGROUND, INK, INK_MUTED, GRID = "#0b0a10", "#f4f1ec", "#a9a4b0", "#2a2733"
ACCENT = "#fd9a6a"                              # one step of magma, so curve and strip read as one object
CREDIT = "Image data: Zwicky Transient Facility (ZTF) / IRSA"

plt.rcParams.update({"font.family": ["Helvetica Neue", "Arial", "DejaVu Sans"], "text.color": INK,
                     "axes.edgecolor": GRID, "axes.labelcolor": INK_MUTED,
                     "xtick.color": INK_MUTED, "ytick.color": INK_MUTED})


def satellite_motion(header: fits.Header, geom: streak.StreakGeometry) -> tuple[float, int]:
    """(angular speed [arcsec/s], +1 if the satellite moves along geom.u, else -1), from SGP4."""
    jd, coords = stitch.track_icrs("STARLINK-1038", JD_START, JD_START + EXPTIME_S / 86400.0)
    track = stitch.quadrant_track(header, jd, coords)
    if track is None:
        raise RuntimeError("the predicted track misses this quadrant")
    cosine = float(track.direction @ geom.u)
    if abs(cosine) < 0.99:                      # the orbit must run along the streak, or it is the wrong object
        raise RuntimeError(f"orbit and streak are not parallel (cos = {cosine:.3f})")
    return track.rate_px_s * ztf.ZTF_PIXSCALE, int(np.sign(cosine))


def streak_photo(img: np.ndarray) -> Figure:
    """The frame as the sky appears (north up, east left); only a brightness stretch is applied."""
    rows = slice(716, 716 + 1728)               # 16:9 over the full 3072 px; keeps stars out of the text
    _, sky, noise = sigma_clipped_stats(img, sigma=3.0)
    scaled = np.arcsinh(np.clip((img[rows] - sky + 1.0 * noise) / (6.0 * noise), 0.0, None))
    fig = plt.figure(figsize=SIZE_IN, dpi=DPI, facecolor="black")
    ax = fig.add_axes((0, 0, 1, 1)); ax.set_axis_off()
    # rows increase towards the south and columns towards the west, so origin="upper" gives the sky view
    ax.imshow(scaled, origin="upper", cmap="gray", vmin=0.0, vmax=np.arcsinh(12.0), aspect="auto",
              interpolation="antialiased")
    fig.text(0.035, 0.940, "A Starlink satellite crosses the sky", fontsize=30, weight="bold", va="center")
    fig.text(0.035, 0.888, "30-second exposure, 14 December 2019", fontsize=19, va="center")
    fig.text(0.965, 0.045, CREDIT, fontsize=14, ha="right", va="center")
    return fig


def wobble_figure(img: np.ndarray, geom: streak.StreakGeometry, series: dict, direction: int) -> Figure:
    """Straightened streak (display only) above the sideways shift fitted to the original pixels."""
    order = slice(None, None, direction)        # first-exposed end on the left
    s, shift = series["s"][order], series["mu"][order]
    shift = shift - np.median(shift)
    t = np.arange(len(s)) * series["dt"]

    half = 4.0                                  # arcsec shown on each side of the streak
    p = np.arange(-half, half + 1e-6, 0.1) / ztf.ZTF_PIXSCALE + np.median(series["mu"]) / ztf.ZTF_PIXSCALE
    S, P = np.meshgrid(s, p)
    strip = map_coordinates(img, [geom.centre[1] + S * geom.u[1] + P * geom.n[1],
                                  geom.centre[0] + S * geom.u[0] + P * geom.n[0]], order=1)

    fig = plt.figure(figsize=SIZE_IN, dpi=DPI, facecolor=BACKGROUND)
    left, width = 0.085, 0.88
    top = fig.add_axes((left, 0.525, width, 0.27))
    low = fig.add_axes((left, 0.135, width, 0.33), sharex=top)
    top.imshow(strip, origin="lower", aspect="auto", cmap="magma", extent=(t[0], t[-1], -half, half),
               vmin=np.median(img), vmax=np.percentile(strip, 99.5), interpolation="antialiased")
    top.tick_params(labelbottom=False, length=0, labelsize=15); top.set_yticks([-3, 0, 3])
    low.axhline(0.0, color=GRID, lw=1.5)
    low.plot(t, shift, color=ACCENT, lw=1.6)
    low.set_facecolor(BACKGROUND)
    low.set_xlim(t[0], t[-1]); low.set_ylim(-1.15, 1.15); low.set_yticks([-1, 0, 1])
    low.tick_params(length=0, labelsize=15)
    for side in ("top", "right", "left"):
        low.spines[side].set_visible(False)
    for ax in (top, low):
        ax.set_ylabel("sideways [arcsec]", fontsize=16); ax.yaxis.set_label_coords(-0.045, 0.5)
    # the narrow bright line in the strip is a star lying on the trail; its bins are replaced in the curve
    raw_peak = strip.max(axis=0); star_t = t[int(np.argmax(raw_peak))]
    top.annotate("background star", (star_t, -3.2), xytext=(12, 0), textcoords="offset points",
                 fontsize=14, color=INK, va="center")
    for spine in top.spines.values():
        spine.set_visible(False)
    low.set_xlabel("time along the trail [s]", fontsize=16, labelpad=8)

    stretch = (width * SIZE_IN[0] / (len(s) * ztf.ZTF_PIXSCALE)) ** -1 * (0.27 * SIZE_IN[1] / (2 * half))
    fig.text(left, 0.925, "The trail is not straight: it wobbles", fontsize=30, weight="bold", va="center")
    fig.text(left, 0.868, f"The same trail, straightened and stretched {round(stretch, -1):.0f}× sideways. Each pixel is "
             f"{series['dt'] * 1e3:.1f} ms later than the last.", fontsize=19, color=INK_MUTED, va="center")
    fig.text(left + width, 0.035, CREDIT, fontsize=14, color=INK_MUTED, ha="right", va="center")
    print(f"stretch {stretch:.1f}x, {t[-1]:.2f} s, rms {shift.std():.3f} arcsec, "
          f"range {shift.min():.2f} to {shift.max():.2f} arcsec")
    return fig


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    img = fits.getdata(str(FRAME) + "sciimg.fits").astype(float)
    msk = fits.getdata(str(FRAME) + "mskimg.fits").astype(np.int64)
    header = fits.getheader(str(FRAME) + "sciimg.fits")
    geom, fits_, _ = streak.extract(img, msk, method="template", gain=GAIN, read_noise_e=RN)
    rate, direction = satellite_motion(header, geom)
    series = streak.centroid_series(fits_, pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=rate)
    print(f"SGP4 rate {rate:.0f} arcsec/s, direction {direction:+d} along u, dt {series['dt'] * 1e3:.3f} ms, "
          f"{len(series['t'])} samples, {series['n_clipped']} replaced (star on the streak)")
    for name, fig in [("1_streak", streak_photo(img)), ("2_wobble", wobble_figure(img, geom, series, direction))]:
        fig.savefig(OUT / f"{name}.png", dpi=DPI, facecolor=fig.get_facecolor()); plt.close(fig)


if __name__ == "__main__":
    main()
