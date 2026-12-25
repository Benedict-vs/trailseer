"""Flux scintillation of a point source seen through frozen turbulent layers by a (annular) aperture.

Weak-scintillation, thin-layer theory (Rytov; Roddier 1981): a layer at distance z with phase spectrum Phi_phi produces
intensity fluctuations with 2-D spectrum
    Phi_I(k) = 4 Phi_phi(k) sin^2(pi lam z_eff k^2) |A(k)|^2 ,     z_eff = z (1 - z / R)   (source at finite range R),
A(k) = aperture filter. Frozen flow at speed V turns k_x into f = V k_x; the 1-D temporal spectrum is
    P(f) = (2 / V) int dk_y Phi_I(f / V, k_y)     [1/Hz, one-sided, of dI/<I>],   so P(f; V) = F(f / V) / V.
Valid for scintillation index << 1. For D >> sqrt(lam z) (7 cm at 10 km) the result is achromatic and sigma_I^2 ->
17.34 D^(-7/3) z^2 Cn2 dh (circular aperture). Outer scale: not included in LayerFlux; it lowers the aperture flicker by
10-40% at 5-15 Hz for L0 = 8 m and by < 15% above (wave-optics check); streak_flux_psd takes L0. Source size s blurs the layer
pattern by s z / R (~4 cm for 3 m at 800 km), negligible against D = 1.2 m.
SI units; spatial frequencies in cycles/m.
"""
from __future__ import annotations

import numpy as np
from scipy.special import j1


def _jinc(x: np.ndarray) -> np.ndarray:
    x = np.where(np.abs(x) < 1e-9, 1e-9, x)
    return 2 * j1(np.pi * x) / (np.pi * x)


def intensity_spectrum(k: np.ndarray, z: float, D: float, eps: float = 0.0, lam: float = 600e-9,
                       R: float = np.inf) -> np.ndarray:
    """2-D spectrum of dI/<I> [m^2] for a layer of unit C_n^2 dh along the line of sight (1 m^(1/3)) at distance z."""
    r0_m53 = 0.423 * (2 * np.pi / lam) ** 2
    phase = 0.0229 * r0_m53 * k ** (-11 / 3)
    zeff = z * (1 - z / R)
    A = (_jinc(D * k) - eps ** 2 * _jinc(eps * D * k)) / (1 - eps ** 2)
    return 4 * phase * np.sin(np.pi * lam * zeff * k ** 2) ** 2 * A ** 2


class LayerFlux:
    """Tabulated F(nu) with P(f; V) = J F(f / V) / V for a layer at distance z [m]; J = C_n^2 dh along the line of sight."""

    def __init__(self, z: float, D: float, eps: float = 0.0, lam: float = 600e-9, R: float = np.inf):
        self.nu = np.logspace(-3, 1.3, 260)
        ky = np.r_[0.0, np.logspace(-4, 1.5, 4000)]
        k = np.hypot(self.nu[:, None], ky[None])
        self.F = 2 * 2 * np.trapezoid(intensity_spectrum(k, z, D, eps, lam, R), ky, axis=1)   # +-k_y; one-sided

    def __call__(self, f: np.ndarray, V: float) -> np.ndarray:
        x = np.log(np.asarray(f, float) / V)
        return np.exp(np.interp(x, np.log(self.nu), np.log(self.F))) / V

    def variance(self) -> float:
        return float(np.trapezoid(self.F, self.nu))


def streak_flux_psd(f: np.ndarray, V: np.ndarray, beam: np.ndarray, cos_a: np.ndarray, z: np.ndarray, J: np.ndarray, D: float,
                    eps: float = 0.0, L0: float = np.inf, n: int = 500) -> np.ndarray:
    """One-sided PSD [1/Hz] of the light per unit STREAK LENGTH, summed over frozen layers (arrays V, beam, cos_a, z, J).

    A streak records brightness per unit length, not the light entering the aperture (`LayerFlux`). Along-track focusing
    brightens the source but also speeds up its image by the same factor, so for static air it cancels (surface-brightness
    conservation) and only cross-track focusing remains. With a layer velocity w relative to the ground:
        dF/F = z d(theta_y)/dy + (w . grad) theta_x / omega  ->  amplitude weight k^2 - k_x f / (omega z)  instead of k^2
    (x along the streak; f = k . v_rel). Geometric optics, valid for D >> sqrt(lam z). Checked by wave optics
    (scripts/sim_streak_waveoptics.py). V: speed of the layer across the beam; beam = omega z: speed of the line of sight at
    the layer; cos_a: cosine between the relative motion and the streak; z: distance to the layer; J: C_n^2 dz along it.
    """
    kp = np.r_[-np.logspace(1.2, -3.5, n // 2), np.logspace(-3.5, 1.2, n // 2)]
    kk = np.logspace(-4, 1.4, 1500)
    A2 = ((_jinc(D * kk) - eps ** 2 * _jinc(eps * D * kk)) / (1 - eps ** 2)) ** 2
    out = np.zeros(len(f))
    for v, b, c, zi, Ji in zip(V, beam, cos_a, z, J):
        kl = np.asarray(f)[:, None] / v
        k2 = kl ** 2 + kp[None] ** 2
        kx = kl * c - kp[None] * np.sqrt(max(1 - c * c, 0.0))
        wt = (k2 - kx * np.asarray(f)[:, None] / b) ** 2
        phi = 4 * 0.0229 * 0.423 * 4 * np.pi ** 2 * (k2 + L0 ** -2) ** (-11 / 6) * (np.pi * zi) ** 2 * wt      # wavelength cancels
        out += 2 / v * Ji * np.trapezoid(phi * np.interp(k2 ** .5, kk, A2, right=0.0), kp, axis=1)
    return out


def streak_cross_psd(f: np.ndarray, V: np.ndarray, beam: np.ndarray, cos_a: np.ndarray, sin_a: np.ndarray, z: np.ndarray, J: np.ndarray,
                     D: float, eps: float = 0.0, L0: float = np.inf, n: int = 500) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Wobble PSD [rad^2/Hz], PSD of the light per unit streak length [1/Hz] and their quadrature cross-spectrum
    Im <W* F> [rad/Hz] (all one-sided), summed over frozen layers. Arrays V, beam, z, J as in `streak_flux_psd`.

    Frame: x along the streak in the direction of the satellite's motion, y the positive direction of the wobble W.
    (cos_a, sin_a) is the direction of v_rel = beam * x_hat - wind, the path of the line of sight through the layer. With
    theta = (lam / 2 pi) grad(phi) the apparent image displacement (a common sign drops out of every spectrum here):
        W = theta_y,    dF/F = z d(theta_y)/dy + (w . grad) theta_x / omega
    so for a Fourier component k of the screen, seen at f = k . v_rel:
        W ~ i k_y,      F ~ -(k_y^2 + k_x (k . w) / beam) z,      W* F ~ +i k_y (k_y^2 + ...) z
    The wobble is odd in k_y and the flicker even, so without cross-track wind (sin_a = 0) the cross-spectrum vanishes. With
    it the line f = k . v_rel is tilted and one sign of k_y carries more power: Im <W* F> has the sign of sin_a, which is
    the sign of MINUS the wind component along +y. The real part vanishes for a frozen layer.
    Geometric optics as `streak_flux_psd` (D >> sqrt(lam z)); wavelength cancels.
    """
    kp = np.r_[-np.logspace(1.2, -3.5, n // 2), np.logspace(-3.5, 1.2, n // 2)]
    kk = np.logspace(-4, 1.4, 1500)
    A2 = ((_jinc(D * kk) - eps ** 2 * _jinc(eps * D * kk)) / (1 - eps ** 2)) ** 2
    f = np.asarray(f, float); PW, PF, QI = np.zeros(len(f)), np.zeros(len(f)), np.zeros(len(f))
    for v, b, c, s, zi, Ji in zip(V, beam, cos_a, sin_a, z, J):
        kl = f[:, None] / v
        kx, ky, k2 = kl * c - kp[None] * s, kl * s + kp[None] * c, kl ** 2 + kp[None] ** 2
        wt = k2 - kx * f[:, None] / b
        base = 0.0229 * 0.423 * (k2 + L0 ** -2) ** (-11 / 6) * np.interp(k2 ** .5, kk, A2, right=0.0)     # phase spectrum / ((2 pi / lam)^2 J)
        PW += 2 / v * Ji * np.trapezoid(base * (2 * np.pi) ** 2 * ky ** 2, kp, axis=1)
        PF += 2 / v * Ji * np.trapezoid(base * (2 * np.pi) ** 4 * zi ** 2 * wt ** 2, kp, axis=1)
        QI += 2 / v * Ji * np.trapezoid(base * (2 * np.pi) ** 3 * zi * ky * wt, kp, axis=1)
    return PW, PF, QI
