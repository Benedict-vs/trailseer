"""Satellite positions from streaks: predicted track in the star frame, measured streak line, shutter ends.

Star frame = ICRS catalogue directions, which is what the image's WCS returns (calibrated on Gaia stars). A satellite's
predicted direction has to be brought into that frame before arcseconds can be compared:
  light time            satellite taken at t - range/c          (~5" along the track at 1000 km)
  aberration            annual, removed as for the stars         (up to 20"; diurnal part cancels to first order)
  parallactic refraction the ray from a satellite at finite range leaves the air displaced from a star's ray:
                        dz = N / range * tan z * sec z towards the horizon, N = int (n-1) dh ~ 1.9 m at 1668 m (~1" at z = 60)
All positions: metres; angles: arcsec at the interfaces; times: UTC Julian date split as (day, fraction).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.coordinates import GCRS, ICRS, TEME, CartesianDifferential, CartesianRepresentation, EarthLocation, SkyCoord
from astropy.time import Time

from . import streak, ztf

C_KM_S = 299792.458
ASEC = 206264.806
N_REFR_M = 1.9           # (n0 - 1) * scale height above the site (2.3 m at sea level x pressure ratio 0.82)
SITE = EarthLocation(lat=ztf.ZTF_LAT * u.deg, lon=ztf.ZTF_LON * u.deg, height=ztf.ZTF_ALT * u.m)
SITE_UP = EarthLocation(lat=ztf.ZTF_LAT * u.deg, lon=ztf.ZTF_LON * u.deg, height=(ztf.ZTF_ALT + 1000) * u.m)


@dataclass
class Track:
    t: np.ndarray        # s after the reference time
    u: np.ndarray        # (N, 3) unit vectors in the star frame (ICRS axes)
    rho: np.ndarray      # range [m]
    r: np.ndarray        # (N, 3) satellite position, geocentric inertial axes [m]
    v: np.ndarray        # (N, 3) satellite velocity [m/s]
    z_deg: np.ndarray    # zenith distance

    def rtn(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Radial, in-track, cross-track (orbit normal) unit vectors, (N, 3) each."""
        R = self.r / np.linalg.norm(self.r, axis=1)[:, None]
        W = np.cross(self.r, self.v); W /= np.linalg.norm(W, axis=1)[:, None]
        return R, np.cross(W, R), W


def sat_gcrs(tle: tuple[str, str], t: Time) -> tuple[np.ndarray, np.ndarray]:
    """SGP4 position [m] and velocity [m/s] in geocentric inertial (GCRS) axes at times t."""
    from sgp4.api import Satrec
    s = Satrec.twoline2rv(*tle)
    e, r, v = s.sgp4_array(np.atleast_1d(t.utc.jd1), np.atleast_1d(t.utc.jd2))
    if np.any(e):
        raise RuntimeError(f"SGP4 error codes {set(e.tolist())}")
    c = TEME(CartesianRepresentation(r.T * u.km, differentials=CartesianDifferential(v.T * u.km / u.s)), obstime=t)
    g = c.transform_to(GCRS(obstime=t))
    return g.cartesian.xyz.to_value(u.m).T, g.velocity.d_xyz.to_value(u.m / u.s).T


def track(tle: tuple[str, str], t0: Time, t_s: np.ndarray, dr_rtn: tuple[float, float, float] = (0.0, 0.0, 0.0),
          light_time: bool = True, refraction: bool = True) -> Track:
    """Predicted star-frame track at t0 + t_s. dr_rtn [m] displaces the satellite (used for partial derivatives)."""
    t = t0 + t_s * u.s
    r, v = sat_gcrs(tle, t)
    s = SITE.get_gcrs_posvel(t)[0].xyz.to_value(u.m).T
    up = SITE_UP.get_gcrs_posvel(t)[0].xyz.to_value(u.m).T - s
    up /= np.linalg.norm(up, axis=1)[:, None]
    if any(dr_rtn):
        R, T, W = Track(t_s, r, r, r, v, r).rtn()
        r = r + dr_rtn[0] * R + dr_rtn[1] * T + dr_rtn[2] * W
    d = r - s
    if light_time:       # one iteration: the next term is v^2/c^2 * range < 1 mm
        d = d - v * (np.linalg.norm(d, axis=1) / (C_KM_S * 1e3))[:, None]
    rho = np.linalg.norm(d, axis=1)
    w = d / rho[:, None]
    cz = np.sum(w * up, 1); sz = np.sqrt(1 - cz ** 2)
    if refraction:       # plane-parallel, valid below ~75 deg zenith distance
        down = (w * cz[:, None] - up) / sz[:, None]        # unit vector towards larger zenith distance
        w = w + down * (N_REFR_M / rho * sz / cz ** 2)[:, None]
        w /= np.linalg.norm(w, axis=1)[:, None]
    # direction in the geocentre's frame -> ICRS (removes annual aberration as the star catalogue does)
    c = SkyCoord(GCRS(CartesianRepresentation(w.T), obstime=t)).transform_to(ICRS())
    return Track(np.asarray(t_s, float), c.cartesian.xyz.value.T, rho, r, v, np.degrees(np.arccos(cz)))


def unit(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    a, d = np.radians(ra_deg), np.radians(dec_deg)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


def project(q: np.ndarray, trk: Track) -> tuple[np.ndarray, np.ndarray]:
    """Closest approach of sky directions q (M, 3) to the predicted track.
    Returns (t [s] at which the prediction is abreast of q, signed offset [arcsec]); positive offset = towards
    n = u x du/dt, which on the sky, seen from the ground, lies to the RIGHT of the motion."""
    k = np.clip(np.argmax(q @ trk.u.T, axis=1), 1, len(trk.t) - 2)
    a, b = trk.u[k - 1], trk.u[k + 1]
    e = (b - a); L = np.linalg.norm(e, axis=1); e = e / L[:, None]
    m = trk.u[k]
    x = np.sum((q - m) * e, 1)
    # quadratic interpolation of the track around sample k (step 0.02 s ~ 40": curvature term << 1 mas)
    h = trk.t[k + 1] - trk.t[k]
    rate = L / (2 * h)
    n = np.cross(m, e); n /= np.linalg.norm(n, axis=1)[:, None]
    return trk.t[k] + x / rate, np.sum((q - m) * n, 1) * ASEC


def left_normal(trk: Track, t: float) -> tuple[np.ndarray, np.ndarray, float]:
    """(along e, normal n = u x e, rate [rad/s]) of the predicted motion at time t. Despite the function's name, n points to the right of the motion on the sky."""
    k = int(np.clip(np.searchsorted(trk.t, t), 1, len(trk.t) - 2))
    e = trk.u[k + 1] - trk.u[k - 1]; L = np.linalg.norm(e)
    e = e / L; n = np.cross(trk.u[k], e)
    return e, n / np.linalg.norm(n), float(L / (trk.t[k + 1] - trk.t[k - 1]))


# ---------------------------------------------------------------- image side

def streak_line(img: np.ndarray, sel: np.ndarray, *, gain: float, read_noise_e: float, bin_px: float = 20.0) -> dict:
    """Robust centre line of the streak: Gaussian fits in 20-px bins, twice (+-25 px about the mask line, then +-12 px about
    the refined line), then a quadratic in s by sigma clipping (3 x robust scatter; stars and dark bins drop out).
    Returns geometry, the coefficients (px, highest power first, s scaled by 1500 px), clipped bins and scatter."""
    geom = streak.geometry_from_mask(sel)
    kw = dict(gain=gain, read_noise_e=read_noise_e, bin_px=bin_px)
    for hw, deg in ((25.0, 1), (12.0, 2)):
        f = streak.fit_bins_gaussian(img, geom, half_width=hw, **kw)
        good = np.isfinite(f.mu) & (f.width > 0.5) & (f.width < 4) & (f.amp > 0.25 * np.nanpercentile(f.amp, 75))
        for _ in range(8):
            c = np.polyfit(f.s[good] / 1500, f.mu[good], deg)
            r = f.mu - np.polyval(c, f.s / 1500)
            sc = 1.4826 * np.median(np.abs(r[good] - np.median(r[good])))
            new = np.isfinite(r) & (f.width > 0.5) & (f.width < 4) & (f.amp > 0.25 * np.nanpercentile(f.amp, 75)) & (np.abs(r) < 3 * sc + 1e-3)
            if (new == good).all():
                break
            good = new
        if deg == 1:
            a = np.arctan(c[0] / 1500)
            n0 = geom.n
            un, nn = streak._orient(np.cos(a) * geom.u + np.sin(a) * geom.n)
            geom = streak.StreakGeometry(geom.centre + c[1] * n0, un, nn)
    return dict(geom=geom, coef=c, s=f.s, mu=f.mu, good=good, scatter_px=float(sc), width_px=float(np.median(f.width[good])),
                amp=f.amp)


def line_xy(ln: dict, s: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Pixel positions (0-based x, y) of the fitted centre line at along-track coordinates s [px]."""
    p = np.polyval(ln["coef"], s / 1500)
    q = ln["geom"].centre + s[:, None] * ln["geom"].u + p[:, None] * ln["geom"].n
    return q[:, 0], q[:, 1]


def light_curve(img: np.ndarray, ln: dict, *, bin_px: float = 10.0, r_in: float = 6.0, r_bg: tuple[float, float] = (10.0, 25.0)):
    """Brightness per bin along the streak over the WHOLE chord of the image (also where the streak is dark):
    mean of +-r_in px across the line minus the median of both side strips, times the strip width.
    Bins with bright stars in the side strips or on the line are left to the robust fit. Returns (s, flux, side level)."""
    ny, nx = img.shape
    s, p, fi = streak.band_coords(img.shape, ln["geom"], r_bg[1])
    p = p - np.polyval(ln["coef"], s / 1500)
    v = img.ravel()[fi].astype(float)
    lo, hi = np.floor(s.min() / bin_px), np.ceil(s.max() / bin_px)
    k = np.floor(s / bin_px).astype(int) - int(lo); nb = int(hi - lo)
    out, bg = np.full(nb, np.nan), np.full(nb, np.nan)
    o = np.argsort(k, kind="stable"); ks, ps, vs = k[o], np.abs(p[o]), v[o]
    st = np.searchsorted(ks, np.arange(nb + 1))
    for j in range(nb):
        a, b = st[j], st[j + 1]
        pp, vv = ps[a:b], vs[a:b]
        i, e = pp < r_in, pp > r_bg[0]
        if i.sum() < 0.9 * 2 * r_in * bin_px or e.sum() < 100:
            continue
        bg[j] = np.median(vv[e]); out[j] = (vv[i].mean() - bg[j]) * 2 * r_in
    return (lo + 0.5 + np.arange(nb)) * bin_px, out, bg
