"""Frozen per-frame analysis: extraction -> control -> spectrum -> fits.

Analysis choices were fixed on STARLINK-1038 (ZTF 2019-12-14) before the multi-frame run:
template + width-stretch extraction, 40-bin edge trim, cubic detrend, 0.2 s Welch segments,
fit band 5-400 Hz, control-spectrum line mask, annular pupil (ZTF_APERTURE, ZTF_EPS),
along-track transfer with the frame's own Gaussian cross-track sigma.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import spectra, streak, ztf

FIT_BAND = (5.0, 400.0)   # Hz
SEG_S = 0.2               # Welch segment [s]
DETREND_DEG = 3
TRIM = 40


@dataclass
class FrameSpectrum:
    dt: float                    # s per sample
    t: np.ndarray
    y: np.ndarray                # detrended centroid [arcsec]
    f: np.ndarray
    P: np.ndarray
    K: int
    P_ctrl_t: np.ndarray         # control, template extraction
    P_ctrl_g: np.ndarray         # control, Gaussian extraction
    keep: np.ndarray             # fit-band & artefact mask
    sigma_px: float              # Gaussian cross-track sigma (along-track transfer width)
    angle_deg: float
    n_samples: int
    chi2_template: float
    meta: dict = field(default_factory=dict)


def _series(fits_: streak.BinFits, rate: float) -> tuple[np.ndarray, np.ndarray, float]:
    ts = streak.centroid_series(fits_, pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=rate, trim=TRIM)
    return ts["t"], spectra.detrend_poly(ts["t"], ts["mu"], DETREND_DEG), ts["dt"]


def analyse_frame(img: np.ndarray, msk: np.ndarray, rate_arcsec_s: float, *, gain: float = 6.0,
                  read_noise_e: float = 8.7, seed: int = 0,
                  s_window: tuple[float, float] | None = None, trim_dark: bool = False) -> FrameSpectrum:
    """`s_window` restricts the along-track range (for split-half tests); None = whole streak.
    `trim_dark` (pipeline v2): restrict to the longest lit run of bins, so track sections without satellite
    light (past shutter open/close) are not fitted as noise; the window is stored in meta."""
    geom, ft, tpl = streak.extract(img, msk, method="template", gain=gain, read_noise_e=read_noise_e)
    if trim_dark and s_window is None:
        from . import quality
        s_window = quality.lit_window(ft.s, ft.amp)
    fg = streak.fit_bins_gaussian(img, geom, gain=gain, read_noise_e=read_noise_e)
    sigma_px = float(np.nanmedian(fg.width))
    rng = np.random.default_rng(seed)
    ctrl = streak.synthetic_straight_streak(img.shape, geom, tpl.p, tpl.T * np.nanmedian(ft.amp),
                                            sky=float(np.nanmedian(ft.bkg)), gain=gain,
                                            read_noise_e=read_noise_e, rng=rng)
    _, fct, _ = streak.extract(ctrl, msk, method="template", gain=gain, read_noise_e=read_noise_e)
    _, fcg, _ = streak.extract(ctrl, msk, method="gaussian", gain=gain, read_noise_e=read_noise_e)

    def cut(b: streak.BinFits) -> streak.BinFits:
        if s_window is None:
            return b
        m = (b.s >= s_window[0]) & (b.s < s_window[1])
        return streak.BinFits(*(getattr(b, k)[m] for k in streak.BinFits.__dataclass_fields__))

    t, y, dt = _series(cut(ft), rate_arcsec_s)
    _, yct, _ = _series(cut(fct), rate_arcsec_s)
    _, ycg, _ = _series(cut(fcg), rate_arcsec_s)
    f, P, K = spectra.psd(y, dt, SEG_S)
    _, Pct, _ = spectra.psd(yct, dt, SEG_S)
    _, Pcg, _ = spectra.psd(ycg, dt, SEG_S)
    keep = (spectra.artefact_mask(f, Pct) & spectra.artefact_mask(f, Pcg)
            & (f >= FIT_BAND[0]) & (f <= FIT_BAND[1]))
    return FrameSpectrum(dt, t, y, f, P, K, Pct, Pcg, keep, sigma_px, geom.angle_deg, len(y),
                         float(np.nanmedian(ft.chi2)),
                         meta=dict(s_window=s_window, s_bins=ft.s, amp=ft.amp) if trim_dark else {})


def one_layer_profile(fs: FrameSpectrum, shape: spectra.LayerShape, logV_grid: np.ndarray,
                      width_scale: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Profile Whittle NLL of log10 V for `1 layer + floor` (amplitude and floor re-optimised).
    Returns (nll(logV), best params [logA, logV, logFloor])."""
    f, P = fs.f[fs.keep], fs.P[fs.keep]
    H = spectra.transfer_along_track(f, fs.dt, fs.sigma_px * width_scale)
    nll = np.empty_like(logV_grid)
    best, q = None, [0.0, -7.0]
    for i, lv in enumerate(logV_grid):
        S = shape(f, 10 ** lv) * H
        r = spectra.whittle_fit(f, P, fs.K, lambda qq: 10 ** qq[0] * S + 10 ** qq[1], q, "", starts=(0.0,))
        nll[i] = r.nll
        q = list(r.params)
        if best is None or r.nll < best[0]:
            best = (r.nll, [r.params[0], lv, r.params[1]])
    return nll, np.array(best[1])


def logV_interval(logV_grid: np.ndarray, nll: np.ndarray, delta: float = 0.5) -> tuple[float, float, float]:
    """Best log10 V and the delta-NLL = 0.5 (1-sigma) interval from a profile."""
    i = int(np.argmin(nll))
    inside = logV_grid[nll <= nll[i] + delta]
    return float(logV_grid[i]), float(inside.min()), float(inside.max())
