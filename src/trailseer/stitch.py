"""Follow one satellite pass across every ZTF quadrant it crosses within a single exposure.

A Starlink at ~2000"/s crosses a 0.86 deg quadrant in ~1.5 s, but stays in the 47 deg^2 focal plane for
~10 s of the 30 s exposure. Each crossed quadrant is an independent stretch of the same pass (same
atmosphere, nearly the same geometry), so per-pass statistics can average over all of them.

Geometry: SGP4 (Space-Track elements) -> topocentric AltAz -> ICRS direction. The telescope tracks
sidereally, so the ICRS track *is* the track on the detector; projecting it through each quadrant's WCS
gives the predicted streak line and its pixel rate directly (no separate sidereal correction).
Accuracy: TLE cross-track error puts the predicted line 30-350 px off the real streak (parallel to it
within 0.1 deg), so each pass is calibrated on its 'seed' quadrant, where the streak is already
confirmed (`seed_offset`). Along-track error shifts the streak in time by up to several seconds, so
the time window is padded and measured track lengths, not predicted chords, decide usability.
"""
from __future__ import annotations

import csv
import io
import urllib.parse
from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord
from astropy.time import Time
from astropy.wcs import WCS
from matplotlib.path import Path as MPath

from . import kinematics as K
from . import ztf

LOC = EarthLocation(lat=ztf.ZTF_LAT * u.deg, lon=ztf.ZTF_LON * u.deg, height=ztf.ZTF_ALT * u.m)
NX, NY = 3072, 3080                       # ZTF science-quadrant size [px]
_COLS = "obsjd,field,ccdid,qid,filtercode,filefracday,imgtypecode,infobits,ra,dec," + \
        ",".join(f"ra{i},dec{i}" for i in range(1, 5))


@dataclass
class Crossing:
    """Predicted passage of the satellite through one quadrant."""
    rec: dict                 # IBE metadata row of the quadrant
    t_in_s: float             # seconds after shutter open
    t_out_s: float
    chord_px: float           # predicted in-quadrant track length (unreliable at the track ends)


@dataclass
class QuadrantTrack:
    """Predicted streak in one quadrant's pixel frame (0-based pixel coordinates)."""
    x: np.ndarray
    y: np.ndarray
    rate_px_s: float          # median |d(x, y)/dt| over the in-quadrant samples

    @property
    def point(self) -> np.ndarray:
        return np.array([np.mean(self.x), np.mean(self.y)])

    @property
    def direction(self) -> np.ndarray:
        d = np.array([self.x[-1] - self.x[0], self.y[-1] - self.y[0]])
        return d / np.hypot(*d)

    def distance(self, px: np.ndarray, py: np.ndarray) -> np.ndarray:
        """Perpendicular distance [px] of pixels from the predicted line."""
        n = np.array([-self.direction[1], self.direction[0]])
        return np.abs((px - self.point[0]) * n[0] + (py - self.point[1]) * n[1])


def exposure_quadrants(filefracday: str, field: int) -> list[dict]:
    """IBE metadata (incl. sky corners ra1..dec4) for all 64 quadrants of one exposure."""
    q = urllib.parse.urlencode({"WHERE": f"filefracday={filefracday} AND field={int(field)}",
                                "COLUMNS": _COLS, "ct": "csv"})
    return list(csv.DictReader(io.StringIO(ztf._get(f"{ztf.IBE}/search/ztf/products/sci?{q}").decode())))


def track_icrs(name: str, jd0: float, jd1: float, step_s: float = 0.05,
               tle: tuple[str, str] | None = None) -> tuple[np.ndarray, SkyCoord]:
    """Topocentric ICRS direction of satellite `name` between UTC Julian dates jd0 and jd1.
    `tle` given: use these elements (local store) instead of the kinematics lookup."""
    jd = np.arange(jd0, jd1, step_s / 86400)
    l1, l2 = tle if tle is not None else K.tle_near(K.norad_id(name), jd0)
    az, el, _ = K.altaz_track(l1, l2, jd)
    # no pressure given -> no refraction model; light-time/annual aberration (~20") are a few px, below TLE error
    c = SkyCoord(alt=el * u.deg, az=az * u.deg, frame=AltAz(obstime=Time(jd, format="jd"), location=LOC)).icrs
    return jd, c


def crossings(recs: list[dict], jd: np.ndarray, c: SkyCoord) -> list[Crossing]:
    """Quadrants whose sky footprint contains part of the track, in time order."""
    ra0 = np.mean([float(r["ra"]) for r in recs]); de0 = np.mean([float(r["dec"]) for r in recs])
    frame = SkyCoord(ra0 * u.deg, de0 * u.deg).skyoffset_frame()

    def proj(cc: SkyCoord) -> np.ndarray:
        o = cc.transform_to(frame)
        return np.c_[o.lon.deg, o.lat.deg]

    trk = proj(c)
    out = []
    for r in recs:
        corners = SkyCoord([float(r[f"ra{i}"]) for i in range(1, 5)] * u.deg,
                           [float(r[f"dec{i}"]) for i in range(1, 5)] * u.deg)
        m = MPath(proj(corners)).contains_points(trk)
        if m.sum() < 2:
            continue
        i = np.flatnonzero(m)
        chord = np.hypot(*(trk[i[-1]] - trk[i[0]])) * 3600 / ztf.ZTF_PIXSCALE
        out.append(Crossing(r, (jd[i[0]] - jd[0]) * 86400, (jd[i[-1]] - jd[0]) * 86400, float(chord)))
    return sorted(out, key=lambda x: x.t_in_s)


def quadrant_track(header, jd: np.ndarray, c: SkyCoord) -> QuadrantTrack | None:
    """Predicted streak in the pixel frame of the quadrant with FITS `header` (None if it misses)."""
    x, y = WCS(header).world_to_pixel(c)
    m = (x >= 0) & (x < NX) & (y >= 0) & (y < NY)
    if m.sum() < 3:
        return None
    dt = np.diff(jd[m]) * 86400
    return QuadrantTrack(x[m], y[m], float(np.median(np.hypot(np.diff(x[m]), np.diff(y[m])) / dt)))


def seed_offset(header, msk: np.ndarray, jd: np.ndarray, c: SkyCoord) -> tuple[float, float, float, float]:
    """Cross-track TLE error measured in a quadrant where the streak is known (the 'seed').
    Returns the sky offset (d_lon, d_lat) [deg, spherical-offset convention] that moves the predicted line
    onto the mask line, the pixel offset, and the angle difference [deg]. Starlink elements are often
    ~1 km off cross-track (~300 px at 600 km range); the offset is applied to the whole pass, valid
    while the range changes little over the ~10 s in the field (residual << the selection band)."""
    from . import streak
    trk = quadrant_track(header, jd, c)
    if trk is None:
        raise ValueError("predicted track misses the seed quadrant")
    g = streak.geometry_from_mask(msk)
    n = np.array([-trk.direction[1], trk.direction[0]])
    d_px = float((g.centre - trk.point) @ n)
    dang = float((np.degrees(np.arctan2(g.u[1], g.u[0]) - np.arctan2(*trk.direction[::-1])) + 90) % 180 - 90)
    w = WCS(header)
    p0 = w.pixel_to_world(*trk.point)
    p1 = w.pixel_to_world(*(trk.point + d_px * n))
    dlon, dlat = p0.spherical_offsets_to(p1)
    return float(dlon.deg), float(dlat.deg), d_px, dang


def seedless_offset(header, msk: np.ndarray, jd: np.ndarray, c: SkyCoord, search_px: float = 1000.0,
                    min_px: int = 300, max_dang: float = 0.2, bit: int = 0):
    """Cross-track calibration without a known streak: the densest line of satellite-track mask pixels within
    `search_px` of the predicted line (5-px histogram of perpendicular offsets, >= `min_px` pixels in the
    +-15 px slab around the peak), accepted only if parallel to the prediction within `max_dang` deg
    (validation on 41 known Starlink passes: correct lines agree to <= 0.05 deg; a wrong line at 0.76 deg was
    accepted with a 1 deg tolerance).
    Returns seed_offset(...) on that slab, or None."""
    trk = quadrant_track(header, jd, c)
    if trk is None:
        return None
    yy, xx = np.nonzero(msk.astype(np.int64) & (1 << bit))
    if len(xx) < min_px:
        return None
    n = np.array([-trk.direction[1], trk.direction[0]])
    d = (xx - trk.point[0]) * n[0] + (yy - trk.point[1]) * n[1]
    m = np.abs(d) < search_px
    if m.sum() < min_px:
        return None
    h, e = np.histogram(d[m], bins=np.arange(-search_px, search_px + 5, 5))
    pk = 0.5 * (e[np.argmax(h)] + e[np.argmax(h) + 1])
    slab = m & (np.abs(d - pk) < 15)
    if slab.sum() < min_px:
        return None
    sel = np.zeros_like(msk)
    sel[yy[slab], xx[slab]] = 1 << bit
    out = seed_offset(header, sel, jd, c)
    return out if abs(out[3]) <= max_dang else None


def shift_track(c: SkyCoord, dlon: float, dlat: float) -> SkyCoord:
    return c.spherical_offsets_by(dlon * u.deg, dlat * u.deg)


def select_mask(msk: np.ndarray, trk: QuadrantTrack, band_px: float = 150.0, bit: int = 0) -> tuple[np.ndarray, int]:
    """Copy of `msk` with the satellite-track bit kept only within `band_px` of the predicted line, so
    other streaks in the quadrant (aircraft, other satellites) cannot pull the geometry fit.
    Returns (mask, number of flagged pixels kept)."""
    out = msk.copy()
    yy, xx = np.nonzero(msk.astype(np.int64) & (1 << bit))
    far = trk.distance(xx, yy) > band_px
    out[yy[far], xx[far]] &= ~np.array(1 << bit, dtype=msk.dtype)
    return out, int((~far).sum())
