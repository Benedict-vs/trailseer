"""Flux scintillation of a point source seen through frozen turbulent layers by a (annular) aperture.

Weak-scintillation, thin-layer theory (Rytov; Roddier 1981): a layer at distance z with phase spectrum Phi_phi produces
intensity fluctuations with 2-D spectrum
    Phi_I(k) = 4 Phi_phi(k) sin^2(pi lam z_eff k^2) |A(k)|^2 ,     z_eff = z (1 - z / R)   (source at finite range R),
A(k) = aperture filter. Frozen flow at speed V turns k_x into f = V k_x; the 1-D temporal spectrum is
    P(f) = (2 / V) int dk_y Phi_I(f / V, k_y)     [1/Hz, one-sided, of dI/<I>],   so P(f; V) = F(f / V) / V.
Valid for scintillation index << 1. For D >> sqrt(lam z) (7 cm at 10 km) the result is achromatic and sigma_I^2 ->
17.34 D^(-7/3) z^2 Cn2 dh (circular aperture). Outer scale: irrelevant here (k^4 weight). Source size s blurs the layer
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
