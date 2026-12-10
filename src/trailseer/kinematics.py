"""Satellite pass kinematics (Space-Track + SGP4) and ERA5 winds -> effective screen speed per layer.

Geometry (flat Earth over the ~10 km of interest; error < 1% above 30 deg elevation):
the line of sight at azimuth az, elevation el pierces a layer at height h (above the site) at the
horizontal offset  r_h = h / tan(el) * (sin az, cos az)  [east, north]. Its velocity v_fp = d r_h / dt
is the footprint speed; a frozen screen moving with wind w crosses the beam at  w - v_fp.
|v_fp| = omega * h * airmass when the motion is perpendicular to the line of sight.
Credentials: Space-Track login from ~/.netrc (machine www.space-track.org); ERA5 from ~/.cdsapirc.
"""
from __future__ import annotations

import json
import netrc
from functools import lru_cache
from pathlib import Path

import numpy as np

from . import ztf

CACHE = Path(__file__).resolve().parents[2] / "data/cache"


def _spacetrack():
    # Space-Track policy: SATCAT <= 1/day, GP_HISTORY once per object per lifetime, bulk history via the
    # yearly zip files, never one query per satellite. Per-name SATCAT calls from norad_id() broke that
    # policy, so live access now needs an explicit, deliberate opt-in.
    import os
    if os.environ.get("TRAILSEER_SPACETRACK_LIVE") != "1":
        raise RuntimeError("Space-Track network access is disabled; use the local catalogue/TLE store "
                           "(set TRAILSEER_SPACETRACK_LIVE=1 only for a planned, policy-compliant request)")
    from spacetrack import SpaceTrackClient
    login, _, password = netrc.netrc().authenticators("www.space-track.org")
    return SpaceTrackClient(identity=login, password=password)


@lru_cache(maxsize=None)
def norad_id(name: str) -> int:
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / "satcat_names.json"
    tab = json.loads(f.read_text()) if f.exists() else {}
    if name not in tab:
        rows = _spacetrack().satcat(satname=name, format="json")
        rows = json.loads(rows) if isinstance(rows, str) else rows
        if not rows:
            raise LookupError(name)
        tab[name] = int(rows[0]["NORAD_CAT_ID"])
        f.write_text(json.dumps(tab, indent=1))
    return tab[name]


def tle_near(norad: int, jd: float, days: float = 2.0) -> tuple[str, str]:
    """Element set with epoch closest to jd (cached per NORAD/day)."""
    from astropy.time import Time
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"gp_{norad}_{int(jd)}.tle"
    if not f.exists():
        t0 = Time(jd - days, format="jd").datetime.strftime("%Y-%m-%d")
        t1 = Time(jd + days, format="jd").datetime.strftime("%Y-%m-%d")
        txt = _spacetrack().gp_history(norad_cat_id=norad, epoch=f"{t0}--{t1}", orderby="epoch", format="tle")
        f.write_text(txt)
    lines = [l for l in f.read_text().splitlines() if l.strip()]
    pairs = list(zip(lines[0::2], lines[1::2]))
    if not pairs:
        raise LookupError(f"no elements for {norad} near JD {jd}")

    def epoch_jd(l1: str) -> float:
        yy, doy = int(l1[18:20]), float(l1[20:32])
        year = 2000 + yy if yy < 57 else 1900 + yy
        return Time(f"{year}-01-01T00:00:00", scale="utc").jd + doy - 1

    return min(pairs, key=lambda p: abs(epoch_jd(p[0]) - jd))


def altaz_track(l1: str, l2: str, jd: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Topocentric (az, el) [deg] and range [km] at the ZTF site for UTC Julian dates `jd`."""
    from astropy import units as u
    from astropy.coordinates import TEME, AltAz, CartesianDifferential, CartesianRepresentation, EarthLocation
    from astropy.time import Time
    from sgp4.api import Satrec
    sat = Satrec.twoline2rv(l1, l2)
    jd = np.atleast_1d(jd)
    e, r, v = sat.sgp4_array(np.floor(jd - 0.5) + 0.5, jd - (np.floor(jd - 0.5) + 0.5))
    if np.any(e):
        raise RuntimeError(f"SGP4 error codes {set(e.tolist())}")
    t = Time(jd, format="jd", scale="utc")
    teme = TEME(CartesianRepresentation(r.T * u.km, differentials=CartesianDifferential(v.T * u.km / u.s)), obstime=t)
    loc = EarthLocation(lat=ztf.ZTF_LAT * u.deg, lon=ztf.ZTF_LON * u.deg, height=ztf.ZTF_ALT * u.m)
    aa = teme.transform_to(AltAz(obstime=t, location=loc))
    return aa.az.deg, aa.alt.deg, aa.distance.km


def footprint_velocity(az: np.ndarray, el: np.ndarray, dt: float, h: float) -> np.ndarray:
    """Mean horizontal velocity [m/s, (east, north)] of the line-of-sight piercing point at height h [m]."""
    a, e = np.radians(az), np.radians(el)
    r = (h / np.tan(e))[:, None] * np.vstack([np.sin(a), np.cos(a)]).T
    return (r[-1] - r[0]) / (dt * (len(az) - 1))


def los_transverse(v: np.ndarray, az_deg: float, el_deg: float) -> float:
    """|component of a horizontal velocity v [m/s, (east, north)] perpendicular to the line of sight| [m/s].

    Frozen flow moves the screen across the beam only with the velocity component transverse to the beam; for a
    horizontal velocity the along-azimuth part is foreshortened by sin(el), the cross-azimuth part is unchanged.
    For the piercing-point velocity this gives omega * h / sin(el), as forward_model.layer_kinematics.
    (Bug found 2026-12-10: footprint_velocity/effective_speed used the full horizontal speed, too large by up to
    1/sin(el) for motion along the azimuth.)"""
    a = np.radians(az_deg)
    along = v[0] * np.sin(a) + v[1] * np.cos(a)
    cross = v[0] * np.cos(a) - v[1] * np.sin(a)
    return float(np.hypot(cross, along * np.sin(np.radians(el_deg))))


ARCO_ERA5 = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"


def era5_profile(jd: float, out_dir: Path | None = None, source: str = "arco") -> dict:
    """ERA5 wind profile at the ZTF site, nearest hour. source='arco': Google's public ARCO-ERA5 copy
    (anonymous, ~20 s per profile, nearest 0.25 deg grid point); source='cds': Copernicus CDS
    (needs ~/.cdsapirc; queue can take hours). Results cached as .npz."""
    from astropy.time import Time
    out_dir = out_dir or CACHE / "era5"
    out_dir.mkdir(parents=True, exist_ok=True)
    t = Time(round(jd * 24) / 24, format="jd").datetime
    npz = out_dir / f"era5_{t:%Y%m%d_%H}.npz"
    if npz.exists():
        d = np.load(npz)
        return {k: d[k] for k in d.files}
    prof = _era5_arco(t) if source == "arco" else _era5_cds(t, out_dir)
    np.savez(npz, **prof)
    return prof


def _era5_arco(t) -> dict:
    import xarray as xr
    ds = xr.open_zarr(ARCO_ERA5, chunks=None, storage_options=dict(token="anon"))
    pt = ds[["u_component_of_wind", "v_component_of_wind", "geopotential"]].sel(
        time=np.datetime64(t.replace(tzinfo=None), "h"), latitude=ztf.ZTF_LAT, longitude=ztf.ZTF_LON % 360,
        method="nearest").load()
    z = pt.geopotential.values / 9.80665
    o = np.argsort(z)
    return dict(p_hpa=pt.level.values[o].astype(float), z_m=z[o], u=pt.u_component_of_wind.values[o],
                v=pt.v_component_of_wind.values[o])


def _era5_cds(t, out_dir: Path) -> dict:
    import cdsapi
    import xarray as xr
    f = out_dir / f"era5_{t:%Y%m%d_%H}.grib"
    levels = ["1000", "925", "850", "700", "600", "500", "400", "350", "300", "250", "225", "200",
              "175", "150", "125", "100", "70", "50"]
    if not f.exists():
        cdsapi.Client(quiet=False, progress=False).retrieve("reanalysis-era5-pressure-levels", {
            "product_type": ["reanalysis"], "variable": ["u_component_of_wind", "v_component_of_wind", "geopotential"],
            "pressure_level": levels, "year": [f"{t:%Y}"], "month": [f"{t:%m}"], "day": [f"{t:%d}"],
            "time": [f"{t:%H}:00"], "area": [33.75, -117.25, 33.0, -116.5], "data_format": "grib"}, str(f))
    ds = xr.open_dataset(f, engine="cfgrib", indexpath="")
    pt = dict(latitude=ztf.ZTF_LAT, longitude=ztf.ZTF_LON)
    u = ds.u.interp(**pt).values; v = ds.v.interp(**pt).values
    z = ds.z.interp(**pt).values / 9.80665                       # geopotential height ~ geometric (<0.3% at 15 km)
    p = ds.isobaricInhPa.values
    o = np.argsort(z)
    return dict(p_hpa=p[o], z_m=z[o], u=u[o], v=v[o])


def effective_speed(h_above_site: float, v_fp: np.ndarray, prof: dict,
                    los: tuple[float, float] | None = None) -> float:
    """|wind(h) - v_fp| [m/s]: speed of the frozen screen across the beam at that layer.
    los = (az_deg, el_deg) projects it transverse to the line of sight (correct); None keeps the horizontal
    speed used by the analyses frozen before 2026-12-10 (reproducibility only)."""
    z = ztf.ZTF_ALT + h_above_site
    w = np.array([np.interp(z, prof["z_m"], prof["u"]), np.interp(z, prof["z_m"], prof["v"])])
    if los is not None:
        return los_transverse(w - v_fp, *los)
    return float(np.hypot(*(w - v_fp)))
