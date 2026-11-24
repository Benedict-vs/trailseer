"""Analytic forward model for streak tomography.

One-axis (streak-perpendicular) G-tilt temporal PSD of a layered von Karman
atmosphere under frozen flow. Each layer's screen moves across the pupil at
(real wind) + (pseudo-wind from line-of-sight slew), where
pseudo-wind(h) = omega * range_to_layer  ~=  v_perp * h / h_sat.

Units: SI internally, PSD returned in rad^2/Hz (multiply by ARCSEC**2 for arcsec^2/Hz).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.special import j1

ARCSEC = 206264.8
R_EARTH = 6371e3


@dataclass
class Layer:
    name: str
    h: float          # altitude [m]
    frac: float       # fraction of total r0^{-5/3} (i.e. of integrated Cn2)
    wind: float       # real wind speed [m/s]
    wind_dir: float   # wind direction relative to streak axis [deg]


@dataclass
class Orbit:
    h_sat: float = 550e3   # orbit altitude [m] (Starlink ~550 km, OneWeb ~1200 km)
    v_orb: float = 7.6e3   # orbital speed [m/s]


def slant_range(el_rad: float, h_sat: float) -> float:
    s = np.sin(el_rad)
    return np.sqrt((R_EARTH + h_sat) ** 2 - (R_EARTH * np.cos(el_rad)) ** 2) - R_EARTH * s


def _airy_amp(x):
    return np.where(x > 1e-9, 2 * j1(x) / np.where(x > 1e-9, x, 1.0), 1.0)


def _pupil_filter(x, eps=0.0):
    """Fourier transform of the (annular) pupil indicator, normalised to 1 at x = 0; x = pi D f."""
    if eps == 0.0:
        return _airy_amp(x)
    return (_airy_amp(x) - eps ** 2 * _airy_amp(eps * x)) / (1 - eps ** 2)


def tilt_psd(nu, r0, V, theta, D, lam=550e-9, L0=25.0, smax=400.0, ns=8001, eps=0.0):
    """One-sided PSD [rad^2/Hz] of streak-perpendicular G-tilt for a single layer.

    nu    : array of temporal frequencies [Hz]
    r0    : Fried parameter of this layer alone [m]
    V     : speed of the frozen screen across the pupil [m/s]
    theta : direction of screen motion relative to the streak axis [rad]
    D     : aperture diameter [m]
    eps   : linear central obscuration (annular pupil, G-tilt = mean gradient over the annulus)
    """
    e_par = np.array([np.cos(theta), np.sin(theta)])
    e_perp = np.array([-np.sin(theta), np.cos(theta)])
    s = np.linspace(-smax, smax, ns)  # spatial frequency along e_perp [cycles/m]
    ds = s[1] - s[0]
    out = np.empty_like(np.asarray(nu, dtype=float))
    for i, n in enumerate(np.atleast_1d(nu)):
        fpar = n / V
        fx = fpar * e_par[0] + s * e_perp[0]
        fy = fpar * e_par[1] + s * e_perp[1]
        f = np.hypot(fx, fy)
        W = 0.023 * r0 ** (-5 / 3) * (f ** 2 + L0 ** -2) ** (-11 / 6)
        x = np.pi * D * f
        A = _pupil_filter(x, eps) ** 2
        filt = lam ** 2 * fy ** 2   # streak axis = x; we measure y-tilt
        out[i] = 2 * np.sum(filt * W * A) * ds / V
    return out


def layer_kinematics(layers, el_deg, orbit: Orbit, r0_zen):
    """Per-layer r0 (at this elevation), effective speed, direction and pseudo-wind."""
    el = np.radians(el_deg)
    R = slant_range(el, orbit.h_sat)
    omega = orbit.v_orb / R            # rad/s, culmination approximation
    airmass = 1 / np.sin(el)
    res = []
    for L in layers:
        r0_i = (L.frac * airmass * r0_zen ** (-5 / 3)) ** (-3 / 5)
        Vps = omega * L.h * airmass
        Vvec = np.array([Vps, 0.0]) + L.wind * np.array(
            [np.cos(np.radians(L.wind_dir)), np.sin(np.radians(L.wind_dir))]
        )
        res.append(dict(name=L.name, r0=r0_i, V=float(np.hypot(*Vvec)),
                        theta=float(np.arctan2(Vvec[1], Vvec[0])), Vps=float(Vps)))
    return omega, R, res


def centroid_noise_psd(omega, D, mag=6.0, pix=0.78, sigma_psf=0.40, thru=0.5):
    """White centroid-noise floor. Returns (one-sided PSD [arcsec^2/Hz], dt [s], N e-/sample, sigma_c [arcsec])."""
    dt = (pix / ARCSEC) / omega
    flux0 = 1000 * 1500  # ph/s/cm^2 for mag 0 over ~150 nm (rough V-band zero point)
    N = flux0 * 10 ** (-0.4 * mag) * np.pi * (D * 100 / 2) ** 2 * thru * dt
    sig_c = sigma_psf / np.sqrt(N)
    return 2 * sig_c ** 2 * dt, dt, N, sig_c


DEFAULT_LAYERS = [
    Layer("ground", 0.0, 0.55, 5.0, 60.0),
    Layer("2 km", 2.0e3, 0.15, 10.0, 30.0),
    Layer("10 km", 10.0e3, 0.30, 30.0, 20.0),
]
