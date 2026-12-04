"""ZTF archive access (IRSA IBE, anonymous) and the Mróz et al. 2022 Starlink streak table.

Mróz et al. 2022, ApJL 924, L30 (arXiv:2201.05343), ancillary table1.txt: 5301 Starlink streaks in
ZTF science exposures, 2019-11 to 2021-09. It gives time, magnitude, mean angular rate, range and the
alt/az of the trail centre, but no exposure/CCD/quadrant; `find_quadrants` recovers those.
"""
from __future__ import annotations

import csv
import io
import time
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import numpy as np

IBE = "https://irsa.ipac.caltech.edu/ibe"
# Site from ZTF headers (OBSLAT/OBSLON/OBSALT); astropy's "Palomar" has a different altitude.
ZTF_LAT, ZTF_LON, ZTF_ALT = 33.3573, -116.8598, 1668.0
ZTF_PIXSCALE = 1.012       # arcsec/px (header PIXSCALE)
ZTF_APERTURE = 1.2446      # m, entrance pupil diameter (Dekany et al. 2020, Table 2)
# Dekany Table 2: "optical obscuration 22.4% on-axis, up to ~46% at field maximum". Read as an AREA
# fraction -> linear eps = sqrt(0.224) = 0.47 (assumption; off-axis the pupil is also vignetted).
ZTF_EPS = 0.47


@dataclass(frozen=True)
class MrozRow:
    row: int
    name: str
    jd: float          # JD of exposure start (UTC)
    filt: str
    mag: float
    ang_vel: float     # mean angular rate [deg/s]
    range_km: float
    sun_el: float
    alt: float         # trail-centre elevation [deg]
    az: float
    sat_alt_km: float  # orbit altitude [km]

    @property
    def omega_airmass(self) -> float:
        """Angular rate x plane-parallel airmass [deg/s]; pseudo-wind V_ps(h) = omega * h * airmass."""
        return self.ang_vel / np.sin(np.radians(self.alt))


def read_mroz_table(path: str | Path) -> list[MrozRow]:
    rows = []
    for i, l in enumerate(x for x in open(path) if x.startswith("STARLINK")):
        rows.append(MrozRow(i, l[0:13].strip(), float(l[14:27]), l[28], float(l[30:35]), float(l[42:47]),
                            float(l[48:56]), float(l[57:63]), float(l[71:77]), float(l[78:84]), float(l[102:109])))
    return rows


def altaz_to_radec(jd: float, alt: float, az: float) -> tuple[float, float]:
    from astropy import units as u
    from astropy.coordinates import AltAz, EarthLocation, SkyCoord
    from astropy.time import Time
    loc = EarthLocation(lat=ZTF_LAT * u.deg, lon=ZTF_LON * u.deg, height=ZTF_ALT * u.m)
    # Mróz alt/az are geometric (no refraction); at > 30 deg elevation refraction is < 2' anyway.
    c = SkyCoord(alt=alt * u.deg, az=az * u.deg, frame=AltAz(obstime=Time(jd, format="jd"), location=loc)).icrs
    return float(c.ra.deg), float(c.dec.deg)


class ServerBusy(RuntimeError):
    """IRSA answered 429/503: the caller must stop the whole run, not move on to the next item."""


def _get(url: str, retries: int = 3, timeout: float = 120.0) -> bytes:
    # 429/503 mean "back off": raise at once (no quick retries, which only add load). Only transient
    # network errors (timeouts, dropped connections) are retried, with a long backoff.
    # 2026-11-26: four parallel streams plus 3 quick retries per error sent ~360 requests into IRSA 503s.
    import urllib.error
    for k in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                body = r.read()
            # IBE reports backend failures as a VOTable with QUERY_STATUS=ERROR under HTTP 200
            # (2026-11-28: "remaining connection slots are reserved ..."): treat as busy, not as data
            if body[:200].lstrip().startswith(b"<?xml") and b'QUERY_STATUS" value="ERROR' in body[:4000]:
                raise ServerBusy(f"IRSA backend error for {url}: {body[:4000].decode(errors='replace')[-300:].strip()}")
            return body
        except ServerBusy:
            raise
        except urllib.error.HTTPError as e:
            # 2026-12-04: IRSA returned isolated 503s on files that load fine a minute later; stopping the whole
            # run on each one stalled the fetch for hours. A single stream may retry the same file after 60 s
            # (at most 2 times, i.e. <= 3 requests per minute-scale window); a persistent 5xx still means busy.
            if e.code >= 500 and k < retries - 1:
                time.sleep(60)
                continue
            if e.code == 429 or e.code >= 500:
                raise ServerBusy(f"IRSA HTTP {e.code} for {url}") from e
            raise
        except Exception:
            if k == retries - 1:
                raise
            time.sleep(30 * (k + 1))
    raise RuntimeError("unreachable")


def find_quadrants(row: MrozRow, window_d: float = 5e-5) -> list[dict]:
    """IBE position+time query for science quadrants containing the trail centre."""
    ra, dec = altaz_to_radec(row.jd, row.alt, row.az)
    q = urllib.parse.urlencode({
        "POS": f"{ra:.5f},{dec:.5f}",
        "WHERE": f"obsjd BETWEEN {row.jd - window_d} AND {row.jd + window_d}",
        "COLUMNS": "obsjd,field,ccdid,qid,filtercode,filefracday,imgtypecode,ipac_gid,seeing,airmass,infobits",
        "ct": "csv"})
    txt = _get(f"{IBE}/search/ztf/products/sci?{q}").decode()
    return list(csv.DictReader(io.StringIO(txt)))


def product_url(rec: dict, suffix: str) -> str:
    ff = rec["filefracday"]
    return (f"{IBE}/data/ztf/products/sci/{ff[:4]}/{ff[4:8]}/{ff[8:]}/"
            f"ztf_{ff}_{int(rec['field']):06d}_{rec['filtercode']}_c{int(rec['ccdid']):02d}_"
            f"{rec['imgtypecode']}_q{rec['qid']}_{suffix}")


def download(rec: dict, suffix: str, outdir: str | Path) -> Path:
    """Download (cached) one product, e.g. suffix='sciimg.fits' or 'mskimg.fits'."""
    url = product_url(rec, suffix)
    out = Path(outdir) / url.rsplit("/", 1)[-1]
    if not out.exists() or out.stat().st_size == 0:
        out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_suffix(out.suffix + ".part")
        tmp.write_bytes(_get(url, timeout=600))
        tmp.rename(out)
    return out
