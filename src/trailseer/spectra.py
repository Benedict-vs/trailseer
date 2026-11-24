"""Wobble spectra: detrending, Welch PSD, measurement transfer function, simple spectral models and
a Whittle-likelihood fit.

Units: time [s], frequency [Hz], centroid [arcsec], PSD one-sided [arcsec^2/Hz].
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np
from scipy.optimize import minimize
from scipy.signal import welch

from .forward_model import ARCSEC, tilt_psd


def detrend_poly(t: np.ndarray, y: np.ndarray, deg: int = 3) -> np.ndarray:
    """Remove a polynomial in time. Absorbs orbit/TLE errors and the static line misfit; also removes
    real power below ~ (deg+1) / (2 T) Hz, which sets the lowest usable frequency."""
    return y - np.polyval(np.polyfit(t, y, deg), t)


def psd(y: np.ndarray, dt: float, seg_s: float = 0.2) -> tuple[np.ndarray, np.ndarray, int]:
    """Welch PSD (Hann, 50% overlap). Returns f, P, and the number of segments K
    (for the averaged-periodogram likelihood: P_hat ~ P * chi2_2K / 2K, approximately)."""
    n = int(round(seg_s / dt))
    n = min(n, len(y))
    f, P = welch(y, fs=1.0 / dt, nperseg=n, detrend="linear")
    K = max(1, 2 * len(y) // n - 1)
    return f[1:], P[1:], K


def transfer_along_track(f: np.ndarray, dt: float, sigma_px: float) -> np.ndarray:
    """Power transfer of the per-bin centroid relative to the instantaneous tilt.

    A 1-px bin integrates light while the PSF crosses it: a Gaussian window of sigma_t = sigma_px * dt
    convolved with a 1-px boxcar. Valid for a PSF roughly round, i.e. along-track width ~ cross-track width.
    """
    return np.exp(-(2 * np.pi * f * sigma_px * dt) ** 2) * np.sinc(f * dt) ** 2


def comb_mask(f: np.ndarray, angle_deg: float, dt: float, *, nmax: int = 3, halfwidth_hz: float = 6.0,
              fmin: float = 0.0) -> np.ndarray:
    """True where f is NOT near a pixel-lattice beat frequency of a streak at `angle_deg`.

    Pixel-phase bias is periodic in the along-track coordinate with spatial frequencies
    |k1 u_x + k2 u_y| (cycles/px, folded into [0, 0.5]) for small integers k1, k2.
    """
    ux, uy = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
    keep = np.ones_like(f, dtype=bool)
    for k1 in range(-nmax, nmax + 1):
        for k2 in range(-nmax, nmax + 1):
            if k1 == 0 and k2 == 0:
                continue
            q = abs(k1 * ux + k2 * uy) % 1.0
            q = min(q, 1.0 - q)
            fb = q / dt
            if fb > fmin:
                keep &= np.abs(f - fb) > halfwidth_hz
    return keep


class LayerShape:
    """Frozen-flow single-layer G-tilt PSD shape for screen motion along the streak (theta = 0).

    Exact scaling P(f; V) = F(f / V) / V lets one tabulation serve all speeds.
    Normalised to r0 = 0.1 m at `lam`; amplitude parameters multiply this.
    """

    def __init__(self, D: float, lam: float = 480e-9, L0: float = 25.0, eps: float = 0.0):
        self.kap = np.logspace(-4, 2.5, 700)  # f / V [1/m]
        self.F = tilt_psd(self.kap, 0.1, 1.0, 0.0, D, lam=lam, L0=L0, ns=80001, eps=eps) * ARCSEC ** 2

    def __call__(self, f: np.ndarray, V: float) -> np.ndarray:
        return np.interp(np.log(f / V), np.log(self.kap), self.F, left=self.F[0], right=0.0) / V


@dataclass
class FitResult:
    name: str
    params: np.ndarray
    nll: float
    aic: float
    model: np.ndarray


def whittle_fit(f: np.ndarray, P: np.ndarray, K: int, fn: Callable[[np.ndarray], np.ndarray],
                q0: list[float], name: str, starts: tuple[float, ...] = (0.0, 0.3, -0.3)) -> FitResult:
    """Minimise K * sum(log M + P/M) (Whittle likelihood for a K-segment averaged periodogram)."""
    def nll(q):
        M = fn(q)
        if not np.all(np.isfinite(M)) or np.any(M <= 0):
            return 1e30
        return K * np.sum(np.log(M) + P / M)

    best = min((minimize(nll, np.asarray(q0) + d, method="Nelder-Mead",
                         options=dict(maxiter=40000, xatol=1e-7, fatol=1e-7)) for d in starts),
               key=lambda r: r.fun)
    return FitResult(name, best.x, best.fun, 2 * best.fun + 2 * len(q0), fn(best.x))


def standard_fits(f: np.ndarray, P: np.ndarray, K: int, H: np.ndarray, shape: LayerShape) -> dict[str, FitResult]:
    """Power law + floor, 1 layer + floor, 2 layers + floor. log10 parameters throughout."""
    models = {
        "power law + floor": (lambda q: 10 ** q[0] * f ** (-q[1]) * H + 10 ** q[2], [-1.0, 2.0, -7.0]),
        "1 layer + floor": (lambda q: 10 ** q[0] * shape(f, 10 ** q[1]) * H + 10 ** q[2], [0.0, 2.0, -7.0]),
        "2 layers + floor": (lambda q: (10 ** q[0] * shape(f, 10 ** q[1]) + 10 ** q[2] * shape(f, 10 ** q[3])) * H
                             + 10 ** q[4], [0.0, 1.3, -0.5, 2.3, -7.0]),
    }
    return {k: whittle_fit(f, P, K, fn, q0, k) for k, (fn, q0) in models.items()}


def artefact_mask(f: np.ndarray, P_control: np.ndarray, *, thresh: float = 4.0, window: int = 31,
                  grow: int = 1) -> np.ndarray:
    """True where the control spectrum (straight synthetic streak, same geometry and extraction)
    is free of lines: P_control < thresh x running median. Data-driven alternative to `comb_mask`,
    exact for the frame's geometry and profile."""
    from scipy.ndimage import binary_dilation, median_filter
    bad = P_control > thresh * median_filter(P_control, window, mode="nearest")
    return ~binary_dilation(bad, iterations=grow)
