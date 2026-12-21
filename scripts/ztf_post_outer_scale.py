"""[Independent review 3, 2026-12-21 (fresh-context Fable), post hoc; promoted from data/reviews/review3_2026-12-21/ with only paths changed.]
Review (post hoc): sensitivity of the swept prediction to the outer scale L0 (LayerShape assumes 25 m at all heights;
free-atmosphere outer scales of a few metres are commonly reported). Confirmation geometry, pre-registered regression."""
import csv, sys, warnings
from pathlib import Path
import numpy as np
from astropy.utils import iers
iers.conf.auto_download = False; iers.conf.auto_max_age = None
warnings.simplefilter("ignore")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import kinematics as K, spectra, ztf
from astropy.time import Time
D = ROOT / "data/ztf"
J_REF = 0.1 ** (-5 / 3) / (0.423 * (2 * np.pi / 480e-9) ** 2)
BANDS = {"15-45": np.arange(15.0, 45.1, 5.0), "45-90": np.arange(45.0, 90.1, 5.0)}

def prof_cached(jd):
    t = Time(round(jd * 24) / 24, format="jd").datetime
    d = np.load(K.CACHE / "era5" / f"era5_{t:%Y%m%d_%H}.npz"); return {k: d[k] for k in d.files}
def hv57_free(h):
    return 0.00594 * (21 / 27) ** 2 * (1e-5 * h) ** 10 * np.exp(-h / 1000) + 2.7e-16 * np.exp(-h / 1500)
def speeds(g, h, sweep=1.0):
    z = ztf.ZTF_ALT + h
    w = np.stack([np.interp(z, g["prof"]["z_m"], g["prof"]["u"]), np.interp(z, g["prof"]["z_m"], g["prof"]["v"])], -1)
    rel = w - sweep * g["vfp"][None] * (h / 1e4)[:, None]
    a = np.radians(g["az"])
    along = rel[:, 0] * np.sin(a) + rel[:, 1] * np.cos(a); cross = rel[:, 0] * np.cos(a) - rel[:, 1] * np.sin(a)
    return np.maximum(np.hypot(cross, along * np.sin(np.radians(g["el"]))), 0.3)

P = list(csv.DictReader(open(D / "confirmation_passes.csv")))
rows = [r for f in sorted(D.glob("manifest_starlink2022c*.csv")) for r in csv.DictReader(open(f))]
M = {}
for r in rows:
    if r["pass_id"] not in M or float(r["track_px"]) > float(M[r["pass_id"]]["track_px"]): M[r["pass_id"]] = r
Qd = {q["pass_id"]: q for q in csv.DictReader(open(D / "v2_quadrants_starlink2022c.csv"))}
for p in P:
    for k in ("logA", "lam", "lrate", "lwind", "lsig"): p[k] = float(p[k])
    q, m = Qd[p["pass_id"]], M[p["pass_id"]]; jd = float(q["jd_mid"])
    az, el, _ = K.altaz_track(m["tle1"], m["tle2"], jd + np.arange(-2, 3) * 0.25 / 86400)
    p["g"] = dict(az=float(az[2]), el=float(el[2]), vfp=K.footprint_velocity(az, el, 0.25, 1e4), prof=prof_cached(jd))

def fe(L, key, cols):
    g = np.array([p["night"] for p in L])
    def dm(c):
        c = np.array(c, float).copy()
        for n in set(g): c[g == n] -= c[g == n].mean()
        return c
    X = [dm([p[c] for p in L]) for c in cols]
    cl = sorted({p["cls"] for p in L})[1:]
    X += [d for d in (dm([float(p["cls"] == c) for p in L]) for c in cl) if np.any(d != 0)]
    return np.linalg.lstsq(np.column_stack(X), dm([p[key] for p in L]), rcond=None)[0][:len(cols)]

hh = np.arange(1025, 20000, 100.0); Jf = np.sum(hv57_free(hh) * 100)
PROF = {"HV free": (hh, hv57_free(hh) * 100), "12 km": (np.array([12e3]), np.array([Jf])), "slab 13-16": (hh[(hh >= 13000) & (hh <= 16000)], None)}
PROF["slab 13-16"] = (PROF["slab 13-16"][0], np.full(len(PROF["slab 13-16"][0]), Jf / len(PROF["slab 13-16"][0])))
see = lambda sc: 0.98 * 500e-9 / (0.423 * (2 * np.pi / 500e-9) ** 2 * Jf * sc) ** (-3 / 5) * 206265
fgrid = np.array([10.0, 25.0, 60.0, 150.0])
print("data: kernel exponent 15-45 Hz +0.36±0.22, 45-90 Hz +0.30±0.29; airmass(prereg) +1.39±0.30; wind +0.41±0.26; stack slopes 10-25 / 25-60 / 60-150: -1.6 / -2.0..-2.3 / -2.1")
for L0 in (2.0, 4.0, 8.0, 25.0):
    S = spectra.LayerShape(ztf.ZTF_APERTURE, L0=L0, eps=ztf.ZTF_EPS)
    for lab, (h, c) in PROF.items():
        out = {}
        for bn, fb in BANDS.items():
            fr = np.sqrt(fb[0] * fb[-1])
            for p in P:
                V = speeds(p["g"], h)
                Pf = np.sum((c / J_REF)[:, None] * np.array([S(fb, v) for v in V]), 0) / np.sin(np.radians(p["g"]["el"]))
                p["m"] = float(np.log10(np.mean(Pf * (fb / fr) ** 2)))
            out[bn] = fe(P, "m", ["lrate", "lam", "lwind"])
            if bn == "15-45":
                lvl = np.median([p["logA"] - p["m"] for p in P])
        # composite spectral slopes for a typical pass (median geometry: use all passes' mean spectrum)
        Pm = np.zeros(len(fgrid))
        for p in P[::10]:
            V = speeds(p["g"], h)
            Pm += np.sum(c[:, None] * np.array([S(fgrid, v) for v in V]), 0)
        sl = np.diff(np.log10(Pm)) / np.diff(np.log10(fgrid))
        print(f"L0 {L0:4.0f} m [{lab:10s}]: 15-45 Hz (rate, am, wind) = ({out['15-45'][0]:+.2f}, {out['15-45'][1]:+.2f}, {out['15-45'][2]:+.2f}); 45-90 Hz rate {out['45-90'][0]:+.2f}; "
              f"level data-model {lvl:+.2f} dex (free seeing {see(10**lvl):.2f}\"); slopes 10-25/25-60/60-150: {sl[0]:+.2f}/{sl[1]:+.2f}/{sl[2]:+.2f}")
