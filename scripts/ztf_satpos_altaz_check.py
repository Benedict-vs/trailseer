"""Effect of the kinematics.altaz_track fault on earlier results: direction, rate, footprint velocity, on every 12th pass.
Old = astropy TEME -> AltAz (aberration applied about the Earth's centre); new = topocentric vector (trailseer.satpos)."""
import csv, sys, warnings
from pathlib import Path
import numpy as np
from astropy import units as u
from astropy.time import Time
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from trailseer import kinematics as K, satpos as P  # noqa: E402
warnings.simplefilter("ignore")
rows, seen = [], set()
for r in csv.DictReader(open("/export/data/bschuber/trailseer/data/ztf/manifest_windsign.csv")):
    if r["pass_id"] not in seen:
        seen.add(r["pass_id"]); rows.append(r)
out = []
for r in rows[::12]:
    t0 = Time(float(r["jd"]), format="jd", scale="utc") + (float(r["t_in_s"]) + 0.5) * u.s
    ts = np.arange(-2, 3) * 0.25; tle = (r["tle1"], r["tle2"])
    az, el, rg = K.altaz_track(*tle, (t0 + ts * u.s).jd)
    t = t0 + ts * u.s
    T = P.track(tle, t0, ts, light_time=False, refraction=False)
    s = P.SITE.get_gcrs_posvel(t)[0].xyz.to_value(u.m).T; w = (T.r - s) / T.rho[:, None]
    # local axes in inertial coordinates: up, north (towards the pole), east
    up = P.SITE_UP.get_gcrs_posvel(t)[0].xyz.to_value(u.m).T - s; up /= np.linalg.norm(up, axis=1)[:, None]
    ea = P.SITE.get_gcrs_posvel(t)[1].xyz.to_value(u.m / u.s).T; ea /= np.linalg.norm(ea, axis=1)[:, None]
    no = np.cross(up, ea)
    az2, el2 = np.degrees(np.arctan2((w * ea).sum(1), (w * no).sum(1))) % 360, np.degrees(np.arcsin((w * up).sum(1)))
    f = lambda a, e: np.stack([np.sin(np.radians(a)) * np.cos(np.radians(e)), np.cos(np.radians(a)) * np.cos(np.radians(e)), np.sin(np.radians(e))], -1)
    A, B = f(az, el), f(az2, el2)
    rate = lambda x: np.linalg.norm(x[-1] - x[0])
    va, vb = K.footprint_velocity(az, el, .25, 1e4), K.footprint_velocity(az2, el2, .25, 1e4)
    out.append((np.linalg.norm(A[2] - B[2]) * P.ASEC, rate(A) / rate(B) - 1, np.linalg.norm(va - vb) / np.linalg.norm(vb), np.degrees(np.arctan2(va[0]*vb[1]-va[1]*vb[0], va @ vb)), rg[2] * 1e3 - T.rho[2]))
o = np.array(out)
print(f"{len(o)} passes: direction error {np.median(o[:, 0]):.0f}\" (range {o[:, 0].min():.0f} to {o[:, 0].max():.0f})")
print(f"angular rate, relative error: median |.| {np.median(abs(o[:, 1])):.1e}, largest {abs(o[:, 1]).max():.1e}")
print(f"footprint velocity at 10 km, relative error: median {np.median(o[:, 2]):.1e}, largest {o[:, 2].max():.1e}; direction largest {abs(o[:, 3]).max():.3f} deg")
print(f"range error: largest {abs(o[:, 4]).max():.0f} m")
