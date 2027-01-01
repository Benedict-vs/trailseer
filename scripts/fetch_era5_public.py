#!/usr/bin/env python
"""ERA5 wind profiles at Palomar for given UT hours from Google's public copy (ARCO-ERA5, no login), made as kinematics._era5_cds makes them from a
Copernicus file: the same 18 pressure levels, linear interpolation between the four grid points around the telescope.
Checked on 2022-06-10 09 UT, 2022-09-21 12 UT and 2022-12-22 02 UT: wind within 0.001 m/s and heights within 0.02 m of the Copernicus profiles.
Written to data/cache/era5_public/, apart from data/cache/era5/, whose content the first test's rehearsals depend on.

Needs xarray, zarr, gcsfs and scipy (own environment; not part of the analysis environment).
usage: fetch_era5_public.py YYYYMMDD_HH [YYYYMMDD_HH ...]          Contains modified Copernicus Climate Change Service information 2026."""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

LAT, LON = 33.3573, -116.8598                    # as trailseer.ztf.ZTF_LAT, ZTF_LON
LEVELS = [1000, 925, 850, 700, 600, 500, 400, 350, 300, 250, 225, 200, 175, 150, 125, 100, 70, 50]
OUT = Path(__file__).resolve().parents[1] / "data/cache/era5_public"


def profile(ds: xr.Dataset, key: str) -> dict:
    t = np.datetime64(f"{key[:4]}-{key[4:6]}-{key[6:8]}T{key[9:11]}", "ns")
    get = lambda v: ds[v].sel(time=t, level=LEVELS, latitude=slice(33.75, 33.0), longitude=slice(242.75, 243.5)).load().astype("f8").interp(latitude=LAT, longitude=LON % 360).values
    with ThreadPoolExecutor(3) as ex: u, v, z = ex.map(get, ("u_component_of_wind", "v_component_of_wind", "geopotential"))
    z = z / 9.80665; o = np.argsort(z); r = dict(p_hpa=np.array(LEVELS, float)[o], z_m=z[o], u=u[o], v=v[o])
    if not all(np.isfinite(x).all() for x in r.values()): raise ValueError(f"{key}: profile with missing values")
    return r


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); todo = [k for k in sys.argv[1:] if not (OUT / f"era5_{k}.npz").exists()]
    ds = xr.open_zarr("gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3", chunks=None, storage_options=dict(token="anon"))
    for k in todo: np.savez(OUT / f"era5_{k}.npz", **profile(ds, k)); print(k, flush=True)
    print(f"{len(todo)} fetched, {len(sys.argv) - 1 - len(todo)} already there")
