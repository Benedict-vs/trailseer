"""Pipeline v2 quality tools (docs/prereg_pipeline_v2.md): lit-run trimming, analytic pixel-lattice mask,
empirical white level and series-shape flags. Thresholds live here so the rerun script cannot drift from them."""
from __future__ import annotations

import numpy as np

LIT_WINDOW = 51          # bins, running median of the fitted amplitude
LIT_FRAC = 0.25          # lit = running median > LIT_FRAC x its 90th percentile
MIN_LIT_BINS = 600       # after the pipeline's end trim
SNR_MIN = 10.0
RMS_MAD_MAX = 1.5        # Gaussian tilt ~1.0
EXCURSION_MAX = 10.0     # max |y - median| in robust sigma (Gaussian ~4 for a few thousand samples)
WHITE_BAND = (0.6, 0.95)  # fraction of Nyquist
LATTICE_HALF_BINS = 1  # amended 2026-12-03 (was 2): see docs/prereg_pipeline_v2.md


def lit_window(s: np.ndarray, amp: np.ndarray) -> tuple[float, float] | None:
    """Along-track range [px] of the longest contiguous run of bins carrying the streak's light."""
    from scipy.ndimage import median_filter
    a = np.where(np.isfinite(amp), amp, 0.0)
    rm = median_filter(a, LIT_WINDOW, mode="nearest")
    lit = rm > LIT_FRAC * np.percentile(rm, 90)
    if not lit.any():
        return None
    # longest run of True
    d = np.diff(np.r_[0, lit.astype(int), 0])
    starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    k = int(np.argmax(ends - starts))
    return float(s[starts[k]]), float(s[ends[k] - 1]) + 0.5


def lattice_frequencies(dt: float, angle_deg: float) -> np.ndarray:
    """Pixel-lattice line frequencies [Hz], folded into [0, Nyquist]: the streak crosses columns at
    f_x = |cos θ|/dt and rows at f_y = |sin θ|/dt (dt = time per 1-px bin along the streak)."""
    fx, fy = abs(np.cos(np.radians(angle_deg))) / dt, abs(np.sin(np.radians(angle_deg))) / dt
    fn = 0.5 / dt
    # orders i + j <= 2 only (amended: the i, j <= 2 set plus 3rd/4th harmonics masked ~60 % of the fit band)
    cand = [abs(i * fx + sgn * j * fy) for i in range(3) for j in range(3) for sgn in (1, -1) if 0 < i + j <= 2]
    folded = [abs(((c + fn) % (2 * fn)) - fn) for c in cand]   # alias into [0, fn]
    return np.unique(np.round(folded, 3))


def lattice_mask(f: np.ndarray, dt: float, angle_deg: float) -> np.ndarray:
    """True where a frequency bin is free of predicted lattice lines (± LATTICE_HALF_BINS bins)."""
    df = f[1] - f[0]
    ok = np.ones_like(f, dtype=bool)
    for fl in lattice_frequencies(dt, angle_deg):
        ok &= np.abs(f - fl) > (LATTICE_HALF_BINS + 0.5) * df
    return ok


def white_level(f: np.ndarray, P: np.ndarray, dt: float, keep: np.ndarray) -> float:
    """Median PSD over usable bins in the top of the band: the quadrant's own white (centroid-noise) level."""
    fn = 0.5 / dt
    m = keep & (f >= WHITE_BAND[0] * fn) & (f <= WHITE_BAND[1] * fn)
    return float(np.median(P[m])) if m.sum() >= 5 else float("nan")


def series_flags(y: np.ndarray) -> dict:
    """Shape of the detrended centroid series: atmospheric tilt is close to Gaussian; dark sections, star hits
    and glitches give heavy tails."""
    med = np.median(y)
    sig = 1.4826 * np.median(np.abs(y - med))
    return dict(rms_mad=float(np.std(y) / sig), excursion=float(np.max(np.abs(y - med)) / sig))
