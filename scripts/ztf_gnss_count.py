"""Count navigation-satellite trails in ZTF exposures (metadata and public orbits only; no image is fetched).

Run from the repo root:  python -u scripts/ztf_gnss_count.py fetch | count
fetch: ESA final multi-GNSS orbits (SP3, one file per day, 5 min steps, cm accuracy) and one IRSA metadata query per night
       (corners of ccd 1 quadrant 1 of every exposure), one at a time; plus one query for the 64 quadrants of one exposure.
count: exact star-frame track (light time, aberration, refraction parallax as in trailseer.satpos) through the focal-plane layout.
Writes data/ztf/gnss_trails.csv.
"""
import csv
import gzip
import io
import sys
import time
import urllib.parse
import urllib.request
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import GCRS, ICRS, ITRS, CartesianRepresentation, SkyCoord
from astropy.time import Time
from scipy.interpolate import BarycentricInterpolator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import orbits, satpos as P, stitch, ztf  # noqa: E402

GN, EXPO = ROOT / "data/cache_gnss", ROOT / "data/ztf/exposures"
NIGHTS = sorted({r["night"] for r in csv.DictReader(open(ROOT / "data/ztf/satpos_quadrants.csv"))})
ESA = "http://navigation-office.esa.int/products/gnss-products"
SYS = "GEC"              # GPS, Galileo, BeiDou; GLONASS (R) is written but counted separately
EL_MIN = 25.0


def sp3_name(jd: float) -> tuple[int, str]:
    t = Time(jd, format="jd")
    return int((jd - 2444244.5) // 7), f"ESA0MGNFIN_{t.datetime:%Y%j}0000_01D_05M_ORB.SP3.gz"


def fetch() -> None:
    GN.mkdir(parents=True, exist_ok=True); EXPO.mkdir(parents=True, exist_ok=True)
    for n in NIGHTS:
        jd0 = Time(f"{n[:4]}-{n[4:6]}-{n[6:]}").jd
        wk, f = sp3_name(jd0)
        if not (GN / f).exists():
            b = urllib.request.urlopen(urllib.request.Request(f"{ESA}/{wk}/{f}", headers={"User-Agent": "generic-research-client/0.1"}), timeout=60).read()
            gzip.decompress(b); (GN / f).write_bytes(b); time.sleep(0.5)
        o = EXPO / f"{n}_c01q1.csv"
        if not o.exists():
            q = urllib.parse.urlencode({"WHERE": f"obsjd BETWEEN {jd0} AND {jd0 + 1} AND ccdid=1 AND qid=1", "ct": "csv",
                                        "COLUMNS": "obsjd,field,filtercode,filefracday,exptime,infobits,ra,dec"})
            b = ztf._get(f"{ztf.IBE}/search/ztf/products/sci?{q}")
            assert b.startswith(b"obsjd"), b[:200]
            o.write_bytes(b); time.sleep(1)
        print(n, len(o.read_text().splitlines()) - 1, "exposures", flush=True)
    o = EXPO / "layout.csv"
    if not o.exists():
        r = next(csv.DictReader(open(EXPO / f"{NIGHTS[0]}_c01q1.csv")))
        v = stitch.exposure_quadrants(r["filefracday"], int(r["field"]))
        with open(o, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(v[0])); w.writeheader(); w.writerows(v)
        print("layout", len(v))


def read_sp3(f: Path) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Epochs [GPS seconds of the day] and ITRF positions [m] per satellite."""
    ep, pos = [], {}
    for l in gzip.open(f, "rt", errors="replace"):
        if l.startswith("*"):
            y, mo, d, h, mi = (int(x) for x in l.split()[1:6]); ep.append(h * 3600 + mi * 60 + float(l.split()[6]))
        elif l.startswith("P"):
            x = [float(l[4 + 14 * i:18 + 14 * i]) for i in range(3)]
            if any(x):
                pos.setdefault(l[1:4], {})[len(ep) - 1] = x
    return np.array(ep), {k: np.array([v.get(i, [np.nan] * 3) for i in range(len(ep))]) * 1e3 for k, v in pos.items()}


def sat_itrf(ep: np.ndarray, X: np.ndarray, t: np.ndarray) -> np.ndarray:
    """10-point polynomial interpolation (error ~cm away from the ends of the day)."""
    k = int(np.clip(np.searchsorted(ep, np.mean(t)) - 5, 0, len(ep) - 10))
    s = (ep[k:k + 10] - np.mean(t)) / 1500
    return BarycentricInterpolator(s, X[k:k + 10])((t - np.mean(t)) / 1500)


def gnss_track(ep, X, day0_jd: float, t0: Time, ts: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Star-frame unit vectors, range [m], zenith distance [deg], sunlit flag. GPS time = UTC + 18 s (2017 on)."""
    t = t0 + ts * u.s
    sod = (t.utc.jd1 - day0_jd + t.utc.jd2) * 86400 + 18.0
    def geo(sec, tt):
        return ITRS(CartesianRepresentation(sat_itrf(ep, X, sec).T * u.m), obstime=tt).transform_to(GCRS(obstime=tt)).cartesian.xyz.to_value(u.m).T
    r = geo(sod, t)
    s = P.SITE.get_gcrs_posvel(t)[0].xyz.to_value(u.m).T
    up = P.SITE_UP.get_gcrs_posvel(t)[0].xyz.to_value(u.m).T - s; up /= np.linalg.norm(up, axis=1)[:, None]
    tau = np.linalg.norm(r - s, axis=1) / (P.C_KM_S * 1e3)
    r = geo(sod - tau, t - tau * u.s)
    d = r - s; rho = np.linalg.norm(d, axis=1); w = d / rho[:, None]
    cz = np.sum(w * up, 1); sz = np.sqrt(1 - cz ** 2)
    w = w + (w * cz[:, None] - up) / sz[:, None] * (P.N_REFR_M / rho * sz / cz ** 2)[:, None]
    c = SkyCoord(GCRS(CartesianRepresentation((w / np.linalg.norm(w, axis=1)[:, None]).T), obstime=t)).transform_to(ICRS())
    sun = orbits._sun_teme(np.atleast_1d(t.jd)); al = np.sum(r * sun, 1) / 1e3
    lit = (al > 0) | (np.linalg.norm(r / 1e3 - al[:, None] * sun, axis=1) > orbits.R_EARTH + 100)
    return c.cartesian.xyz.value.T, rho, np.degrees(np.arccos(cz)), lit


def gnomonic(v: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Tangent-plane (east, north) coordinates [deg] of unit vectors v about direction c."""
    e = np.cross([0, 0, 1.0], c); e /= np.linalg.norm(e); n = np.cross(c, e)
    q = v @ c
    return np.degrees(np.stack([v @ e, v @ n], -1) / np.where(q > 0.1, q, np.nan)[..., None])


def layout() -> tuple[dict, np.ndarray]:
    """Quadrant corners [deg] in the tangent plane about the mean of the 64 quadrant centres; position of c1q1."""
    L = list(csv.DictReader(open(EXPO / "layout.csv")))
    cen = P.unit(np.array([float(r["ra"]) for r in L]), np.array([float(r["dec"]) for r in L]))
    c = cen.mean(0); c /= np.linalg.norm(c)
    return ({(int(r["ccdid"]), int(r["qid"])): gnomonic(P.unit(np.array([float(r[f"ra{i}"]) for i in range(1, 5)]), np.array([float(r[f"dec{i}"]) for i in range(1, 5)])), c)
             for r in L}, next(gnomonic(P.unit(np.array([float(r["ra"])]), np.array([float(r["dec"])])), c)[0] for r in L if r["ccdid"] == "1" and r["qid"] == "1"))


def centre(ra: float, dec: float, off: np.ndarray) -> np.ndarray:
    """Field centre whose tangent plane shows c1q1 at `off` when c1q1 lies at (ra, dec)."""
    q = P.unit(np.array([ra]), np.array([dec])); c = q[0].copy()
    for _ in range(30):
        d = np.radians(gnomonic(q, c)[0] - off)
        e = np.cross([0, 0, 1.0], c); e /= np.linalg.norm(e); n = np.cross(c, e)
        c = c + d[0] * e + d[1] * n; c /= np.linalg.norm(c)
    return c


def night(n: str) -> list[dict]:
    from matplotlib.path import Path as MPath
    warnings.simplefilter("ignore")
    jd0 = Time(f"{n[:4]}-{n[4:6]}-{n[6:]}").jd; ep, pos = read_sp3(GN / sp3_name(jd0)[1])
    corners, off = layout(); polys = {k: MPath(v[np.argsort(np.arctan2(*(v - v.mean(0)).T))]) for k, v in corners.items()}
    out = []
    ex = [e for e in csv.DictReader(open(EXPO / f"{n}_c01q1.csv"))]
    site = np.array([a.to_value(u.m) for a in P.SITE.geocentric])
    for e in ex:
        T = float(e["exptime"]); t0 = Time(float(e["obsjd"]), format="jd", scale="utc") + 1.0 * u.s   # shutter ~1 s after OBSJD
        c = centre(float(e["ra"]), float(e["dec"]), off)
        # coarse screen: apparent direction from ITRF at mid-exposure
        sec = np.array([(t0.jd1 - jd0 + t0.jd2) * 86400 + 18 + T / 2])
        ci = SkyCoord(ICRS(CartesianRepresentation(c))).transform_to(ITRS(obstime=t0 + T / 2 * u.s)).cartesian.xyz.value
        ci = ci / np.linalg.norm(ci)
        for s, X in pos.items():
            d = sat_itrf(ep, X, sec)[0] - site
            if not np.isfinite(d).all() or d @ ci < 0.99 * np.linalg.norm(d):      # 8 deg
                continue
            ts = np.linspace(-1, T + 1, 33 if T < 60 else 101)
            v, rho, z, lit = gnss_track(ep, X, jd0, t0, ts)
            if z[0] > 90 - EL_MIN:
                continue
            xy = gnomonic(v, c); on = {k: p.contains_points(xy) for k, p in polys.items()}
            hit = [k for k, m in on.items() if m.any()]
            if not hit:
                continue
            whole = [k for k in hit if on[k].all()]; k = whole[0] if whole else max(hit, key=lambda k: on[k].sum())
            rate = np.degrees(np.linalg.norm(v[-1] - v[0])) * 3600 / (ts[-1] - ts[0])
            out.append(dict(night=n, filefracday=e["filefracday"], field=e["field"], filt=e["filtercode"], exptime=T, infobits=e["infobits"], obsjd=e["obsjd"],
                            sat=s, whole=int(bool(whole)), n_quad=len(hit), ccd=k[0], qid=k[1], quads=" ".join(f"{a}q{b}" for a, b in hit),
                            rate=round(rate, 2), length_px=round(rate * T / 1.012), rho_km=round(rho[0] / 1e3), el=round(90 - z[0], 1), lit=int(lit.all()),
                            start=int(any(on[q][1] for q in hit)), stop=int(any(on[q][-2] for q in hit))))
    return out


def main() -> None:
    if sys.argv[1] == "fetch":
        return fetch()
    with ProcessPoolExecutor(12) as ex_:
        rows = [r for v in ex_.map(night, NIGHTS) for r in v]
    with open(ROOT / "data/ztf/gnss_trails.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} trails on {len(NIGHTS)} nights")


if __name__ == "__main__":
    main()
