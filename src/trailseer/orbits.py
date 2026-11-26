"""Local orbit data and fast satellite-exposure screening. No live queries inside any loop.

Sources, each fetched once and kept under data/cache/orbits/:
  satcat_<NAME>.csv  CelesTrak SATCAT records for one name query (e.g. ONEWEB), via
                 https://celestrak.org/satcat/records.php?NAME=<NAME>&FORMAT=CSV. Usage policy
                 (https://celestrak.org/usage-policy.php, read 2026-11-25): "only download data once per
                 update" (SATCAT updates manually once or twice a day); stop on any non-200 response (500/503:
                 at least 15 min); prefer CSV and compression. Hence: one request per name, cached forever,
                 never retried automatically.
  tle/*.txt|zip  historical element sets: Space-Track yearly bulk TLE zips (their recommended route for
                 many objects / long ranges; one download per file, ever), plus the per-object gp_history
                 files already in data/cache/ (fetched before the 2026-11-24 suspension).
Screening uses a simplified TEME -> topocentric transform (GMST rotation only, no precession/nutation/polar
motion): direction errors of ~0.3 deg (precession since J2000 at 2020-2023), fine for a 6 deg field screen.
Candidates are then refined with the full astropy chain (trailseer.stitch).
"""
from __future__ import annotations

import csv
import io
import time
import urllib.request
import zipfile
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

from . import ztf

ROOT = Path(__file__).resolve().parents[2]
ORB = ROOT / "data/cache/orbits"
R_EARTH = 6378.137       # km


# ---------------------------------------------------------------- catalogue

def fetch_satcat_name(name: str) -> Path:
    """One CelesTrak SATCAT name query, cached forever. Raises (no retry) on any non-200 response."""
    import gzip
    import urllib.error
    ORB.mkdir(parents=True, exist_ok=True)
    out = ORB / f"satcat_{name.upper()}.csv"
    if out.exists():
        return out
    url = f"https://celestrak.org/satcat/records.php?NAME={name.upper()}&FORMAT=CSV"
    req = urllib.request.Request(url, headers={"Accept-Encoding": "gzip", "User-Agent": "trailseer-research/0.1"})
    try:
        r = urllib.request.urlopen(req, timeout=120)
    except urllib.error.HTTPError as e:
        raise RuntimeError(f"CelesTrak returned HTTP {e.code} for {url}: stop all queries and check by hand") from e
    data = r.read()
    if r.headers.get("Content-Encoding") == "gzip":
        data = gzip.decompress(data)
    if not data.startswith(b"OBJECT_NAME"):
        raise RuntimeError(f"unexpected SATCAT response for {name}: {data[:200]!r}")
    tmp = out.with_suffix(".part"); tmp.write_bytes(data); tmp.rename(out)
    return out


@lru_cache(maxsize=1)
def satcat() -> dict[str, dict]:
    """OBJECT_NAME -> row, from all local satcat_*.csv files (never downloads)."""
    files = sorted(ORB.glob("satcat_*.csv"))
    if not files:
        raise FileNotFoundError(f"no {ORB}/satcat_*.csv: run orbits.fetch_satcat_name(<NAME>) once per name, deliberately")
    out = {}
    for f in files:
        for r in csv.DictReader(open(f)):
            out[r["OBJECT_NAME"].strip()] = r
    return out


def norad_ids(prefix: str) -> dict[int, str]:
    """NORAD id -> name for all catalogue objects whose name starts with `prefix` (e.g. 'ONEWEB-')."""
    return {int(r["NORAD_CAT_ID"]): n for n, r in satcat().items() if n.startswith(prefix)}


# ---------------------------------------------------------------- SatChecker (IAU CPS)

SATCHECKER = "https://satchecker.cps.iau.org/tools/get-tle-data/"


def fetch_satchecker(norad: int, jd0: float, jd1: float) -> Path:
    """All element sets of one object between jd0 and jd1 from the IAU CPS SatChecker, cached as
    data/cache/orbits/tle/satchecker_<norad>_<jd0>_<jd1>.tle (an empty file caches 'no data').
    No pacing or retry here: the caller paces requests and must stop on the first exception
    (non-200 responses raise)."""
    import json
    import urllib.error
    out = ORB / "tle" / f"satchecker_{norad}_{jd0:.1f}_{jd1:.1f}.tle"
    if out.exists():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    url = f"{SATCHECKER}?id={norad}&id_type=catalog&start_date_jd={jd0}&end_date_jd={jd1}"
    req = urllib.request.Request(url, headers={"User-Agent": "trailseer-research/0.1"})
    try:
        r = urllib.request.urlopen(req, timeout=120)
    except urllib.error.HTTPError as e:
        raise RuntimeError(f"SatChecker HTTP {e.code} for {url}") from e
    d = json.loads(r.read())
    rows = d.get("data", []) if isinstance(d, dict) else []
    lines = [f"{x['tle_line1']}\n{x['tle_line2']}\n" for x in rows if x.get("tle_line1") and x.get("tle_line2")]
    tmp = out.with_suffix(".part"); tmp.write_text("".join(lines)); tmp.rename(out)
    return out


# ---------------------------------------------------------------- element sets

def epoch_jd(l1: str) -> float:
    yy, doy = int(l1[18:20]), float(l1[20:32])
    year = 2000 + yy if yy < 57 else 1900 + yy
    # JD of Jan 0.0 of `year` (proleptic Gregorian), then + day-of-year
    a = (14 - 1) // 12; y = year + 4800 - a; m = 1 + 12 * a - 3
    jdn = 1 + (153 * m + 2) // 5 + 365 * y + y // 4 - y // 100 + y // 400 - 32045
    return jdn - 0.5 - 1 + doy


def _iter_lines(path: Path):
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as z:
            for name in z.namelist():
                with z.open(name) as fh:
                    for line in io.TextIOWrapper(fh, errors="replace"):
                        yield line.rstrip("\n")
    else:
        with open(path, errors="replace") as fh:
            for line in fh:
                yield line.rstrip("\n")


class TLEStore:
    """Historical two-line element sets, indexed by NORAD id and epoch."""

    def __init__(self, files: list[Path], keep: set[int] | None = None):
        self.sets: dict[int, list[tuple[float, str, str]]] = defaultdict(list)
        for p in files:
            prev = None
            for line in _iter_lines(p):
                if line.startswith("1 ") and len(line) >= 69:
                    prev = line
                elif line.startswith("2 ") and prev is not None and len(line) >= 69:
                    n = int(prev[2:7])
                    if keep is None or n in keep:
                        self.sets[n].append((epoch_jd(prev), prev, line))
                    prev = None
        for n in self.sets:
            self.sets[n].sort()

    @classmethod
    def default(cls, keep: set[int] | None = None) -> "TLEStore":
        files = sorted((ORB / "tle").glob("*")) if (ORB / "tle").exists() else []
        files += sorted((ROOT / "data/cache").glob("gp_*.tle"))
        return cls(files, keep)

    def near(self, norad: int, jd: float, max_age_d: float = 3.0) -> tuple[str, str] | None:
        s = self.sets.get(norad)
        if not s:
            return None
        ep = np.array([x[0] for x in s])
        i = int(np.argmin(np.abs(ep - jd)))
        return (s[i][1], s[i][2]) if abs(ep[i] - jd) <= max_age_d else None


# ---------------------------------------------------------------- screening

def _gmst(jd: np.ndarray) -> np.ndarray:
    """Greenwich mean sidereal time [rad] (IAU 1982; sub-arcsecond is irrelevant here)."""
    t = (jd - 2451545.0) / 36525.0
    g = 280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * t ** 2
    return np.radians(g % 360.0)


def _site_teme(jd: np.ndarray) -> np.ndarray:
    lat, lon, h = np.radians(ztf.ZTF_LAT), np.radians(ztf.ZTF_LON), ztf.ZTF_ALT / 1e3
    f = 1 / 298.257223563; e2 = f * (2 - f)
    N = R_EARTH / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    x, z = (N + h) * np.cos(lat), (N * (1 - e2) + h) * np.sin(lat)
    th = _gmst(jd) + lon
    return np.stack([x * np.cos(th), x * np.sin(th), np.full_like(th, z)], -1)


def _sun_teme(jd: np.ndarray) -> np.ndarray:
    """Unit vector to the Sun (low-precision almanac, ~0.01 deg)."""
    n = jd - 2451545.0
    L = np.radians((280.460 + 0.9856474 * n) % 360); g = np.radians((357.528 + 0.9856003 * n) % 360)
    lam = L + np.radians(1.915) * np.sin(g) + np.radians(0.020) * np.sin(2 * g)
    eps = np.radians(23.439 - 4e-7 * n)
    return np.stack([np.cos(lam), np.cos(eps) * np.sin(lam), np.sin(eps) * np.sin(lam)], -1)


def screen(tles: dict[int, tuple[str, str]], jd: np.ndarray, ra_c: np.ndarray, dec_c: np.ndarray,
           radius_deg: float = 6.0, min_el_deg: float = 25.0) -> list[tuple[int, int, float, float]]:
    """Which satellites pass within `radius_deg` of each field centre while the exposure is open.

    jd: (E, T) sample times per exposure; ra_c, dec_c: (E,) field centres [deg, J2000].
    Returns (norad, exposure index, min separation [deg], elevation there [deg]) for sunlit passes above
    `min_el_deg`. Sunlit: outside Earth's cylindrical shadow (penumbra ignored; ~1 s at these altitudes)."""
    from sgp4.api import SatrecArray, Satrec
    ids = list(tles)
    sats = SatrecArray([Satrec.twoline2rv(*tles[i]) for i in ids])
    E, T = jd.shape
    jf = jd.ravel()
    e, r, _ = sats.sgp4(np.floor(jf - 0.5) + 0.5, jf - (np.floor(jf - 0.5) + 0.5))     # (S, E*T, 3) km TEME
    site = _site_teme(jf)                                                                # (E*T, 3)
    rho = r - site[None]
    dist = np.linalg.norm(rho, axis=-1)
    u = rho / dist[..., None]
    up = site / np.linalg.norm(site, axis=-1, keepdims=True)
    el = np.degrees(np.arcsin(np.sum(u * up[None], -1)))
    sun = _sun_teme(jf)
    along = np.sum(r * sun[None], -1)
    perp = np.linalg.norm(r - along[..., None] * sun[None], axis=-1)
    lit = (along > 0) | (perp > R_EARTH)
    c = np.stack([np.cos(np.radians(dec_c)) * np.cos(np.radians(ra_c)),
                  np.cos(np.radians(dec_c)) * np.sin(np.radians(ra_c)), np.sin(np.radians(dec_c))], -1)
    cT = np.repeat(c, T, axis=0)                                                          # (E*T, 3)
    sep = np.degrees(np.arccos(np.clip(np.sum(u * cT[None], -1), -1, 1)))
    ok = (e == 0) & lit & (el > min_el_deg)
    sep = np.where(ok, sep, 999.0).reshape(len(ids), E, T)
    elr = el.reshape(len(ids), E, T)
    out = []
    for s, x in zip(*np.nonzero(sep.min(-1) < radius_deg)):
        t = int(np.argmin(sep[s, x]))
        out.append((ids[s], int(x), float(sep[s, x, t]), float(elr[s, x, t])))
    return out


@lru_cache(maxsize=1)
def field_centres() -> dict[int, tuple[float, float]]:
    """ZTF primary/secondary field grid (data/catalogs/ZTF_Fields.txt, from the ZTF GitHub)."""
    out = {}
    for line in open(ROOT / "data/catalogs/ZTF_Fields.txt"):
        if line.startswith("%") or not line.strip():
            continue
        p = line.split()
        out[int(p[0])] = (float(p[1]), float(p[2]))
    return out
