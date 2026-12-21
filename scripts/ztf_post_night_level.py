"""[Independent review 3, 2026-12-21 (fresh-context Fable), post hoc; promoted from data/reviews/review3_2026-12-21/ with only paths changed.]
Review: night-level and absolute-amplitude test. With a FIXED Cn2 profile, compare measured log A(25 Hz) with the
forward model swept vs not swept, per pass; look at night medians (the information night fixed effects discard)."""
import csv, sys, warnings
from pathlib import Path
import numpy as np
from astropy.utils import iers
iers.conf.auto_download = False; iers.conf.auto_max_age = None
warnings.simplefilter("ignore")
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/ztf"
sys.path.insert(0, str(ROOT / "src"))
from trailseer import kinematics as K, spectra, ztf
from astropy.time import Time
from scipy import stats
D = ROOT / "data/ztf"
SHAPE = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
FB = np.arange(15.0, 45.1, 5.0)
J_REF = 0.1 ** (-5 / 3) / (0.423 * (2 * np.pi / 480e-9) ** 2)   # Cn2 dh giving r0 = 0.1 m at 480 nm

def prof_cached(jd):
    t = Time(round(jd * 24) / 24, format="jd").datetime
    f = K.CACHE / "era5" / f"era5_{t:%Y%m%d_%H}.npz"
    if not f.exists():
        return None
    d = np.load(f); return {k: d[k] for k in d.files}

def hv57_free(h):
    return 0.00594 * (21 / 27) ** 2 * (1e-5 * h) ** 10 * np.exp(-h / 1000) + 2.7e-16 * np.exp(-h / 1500)

def speeds(g, h, sweep):
    z = ztf.ZTF_ALT + h
    w = np.stack([np.interp(z, g["prof"]["z_m"], g["prof"]["u"]), np.interp(z, g["prof"]["z_m"], g["prof"]["v"])], -1)
    rel = w - sweep * g["vfp"][None] * (h / 1e4)[:, None]
    a = np.radians(g["az"])
    along = rel[:, 0] * np.sin(a) + rel[:, 1] * np.cos(a); cross = rel[:, 0] * np.cos(a) - rel[:, 1] * np.sin(a)
    return np.maximum(np.hypot(cross, along * np.sin(np.radians(g["el"]))), 0.3)

def model_logA(g, h, cn2dh, sweep):
    V = speeds(g, h, sweep)
    Pf = np.sum((cn2dh / J_REF)[:, None] * np.array([SHAPE(FB, v) for v in V]), 0) / np.sin(np.radians(g["el"]))
    return float(np.log10(np.mean(Pf * (FB / 25.0) ** 2)))

def sample(pass_csv, quad_csv, manifests, cons=None):
    P = [p for p in csv.DictReader(open(pass_csv)) if cons is None or p.get("cons") == cons]
    M = {}
    for f in manifests:
        for r in csv.DictReader(open(f)):
            M[(r["pass_id"], r["ccd"], r["qid"])] = r
    Qd = {}
    for q in csv.DictReader(open(quad_csv)):
        if not q["error"] and q["usable"] == "True" and q["pass_id"] not in Qd:
            Qd[q["pass_id"]] = q
    out = []
    for p in P:
        q = Qd.get(p["pass_id"])
        if q is None:
            continue
        m = M[(q["pass_id"], q["ccd"], q["qid"])]
        if not m.get("tle1"):
            continue
        jd = float(q["jd_mid"]); prof = prof_cached(jd)
        if prof is None:
            continue
        az, el, _ = K.altaz_track(m["tle1"], m["tle2"], jd + np.arange(-2, 3) * 0.25 / 86400)
        vfp = K.footprint_velocity(az, el, 0.25, 1e4)
        z250 = ztf.ZTF_ALT + 9000.0
        out.append(dict(pass_id=p["pass_id"], night=p["night"], logA=float(p["logA"]), lam=float(p["lam"]), az=float(az[2]),
                        el=float(el[2]), vfp=vfp, prof=prof,
                        jet=float(np.max(np.hypot(prof["u"], prof["v"])[(prof["z_m"] > 6000) & (prof["z_m"] < 16000)])),
                        w10=float(np.hypot(np.interp(1e4 + ztf.ZTF_ALT, prof["z_m"], prof["u"]), np.interp(1e4 + ztf.ZTF_ALT, prof["z_m"], prof["v"])))))
    return out

S = {"confirmation": sample(D / "confirmation_passes.csv", D / "v2_quadrants_starlink2022c.csv", sorted(D.glob("manifest_starlink2022c*.csv"))),
     "exploratory SL2022": sample(D / "amplitude_passes.csv", D / "v2_quadrants_starlink2022.csv",
                                  [p for p in sorted(D.glob("manifest_starlink2022*.csv")) if "2022c" not in p.name], cons="SL")}
hh = np.arange(1025, 20000, 50.0)
profs = {"HV5/7 free atm. (r0_free(500nm)=11.6 cm, 0.87\")": (hh, hv57_free(hh) * 50),
         "single 12 km, same integral": (np.array([12e3]), np.array([np.sum(hv57_free(hh) * 50)])),
         "single 8 km, same integral": (np.array([8e3]), np.array([np.sum(hv57_free(hh) * 50)]))}
Jfree = np.sum(hv57_free(hh) * 50)
r0f = (0.423 * (2 * np.pi / 500e-9) ** 2 * Jfree) ** (-3 / 5)
print(f"free-atmosphere integral J = {Jfree:.2e} m^1/3 -> r0(500 nm) = {r0f*100:.1f} cm, seeing {0.98*500e-9/r0f*206265:.2f} arcsec")
allp = [dict(p, sample=k) for k, v in S.items() for p in v]
print({k: (len(v), len({p['night'] for p in v})) for k, v in S.items()})
for lab, (h, c) in profs.items():
    for p in allp:
        p["ms"], p["mu"] = model_logA(p, h, c, 1.0), model_logA(p, h, c, 0.0)
    rs = np.array([p["logA"] - p["ms"] for p in allp]); ru = np.array([p["logA"] - p["mu"] for p in allp])
    print(f"\n[{lab}]  pass-level: data - swept model median {np.median(rs):+.2f} dex (Cn2 scale x{10**np.median(rs):.2f} -> free seeing "
          f"{0.98*500e-9/r0f*206265*10**(0.6*np.median(rs)):.2f}\");  data - unswept median {np.median(ru):+.2f} dex (x{10**np.median(ru):.1f} -> "
          f"{0.98*500e-9/r0f*206265*10**(0.6*np.median(ru)):.2f}\")")
    nights = sorted({p["night"] for p in allp})
    N = []
    for n in nights:
        L = [p for p in allp if p["night"] == n]
        if len(L) < 5:
            continue
        N.append(dict(night=n, n=len(L), A=np.median([p["logA"] - p["lam"] for p in L]), rs=np.median([p["logA"] - p["ms"] for p in L]),
                      ru=np.median([p["logA"] - p["mu"] for p in L]), ms=np.median([p["ms"] for p in L]), mu=np.median([p["mu"] for p in L]),
                      jet=np.median([p["jet"] for p in L]), w10=np.median([p["w10"] for p in L]), sample=L[0]["sample"][:4]))
    if lab.startswith("HV"):
        for x in N:
            print(f"   {x['night']} {x['sample']} n={x['n']:3d} jet {x['jet']:5.1f} m/s w10 {x['w10']:5.1f}  logA-lam {x['A']:+.2f}  swept model {x['ms']:+.2f} (res {x['rs']:+.2f})  unswept model {x['mu']:+.2f} (res {x['ru']:+.2f})")
    a = lambda k: np.array([x[k] for x in N])
    print(f"   {len(N)} nights (>=5 passes): SD of night medians: logA-lam {a('A').std(ddof=1):.2f}; residual vs swept {a('rs').std(ddof=1):.2f}; vs unswept {a('ru').std(ddof=1):.2f} dex")
    print(f"   SD of model night medians: swept {a('ms').std(ddof=1):.2f}, unswept {a('mu').std(ddof=1):.2f} dex")
    for k, nm in (("jet", "log jet speed"), ("w10", "log 10-km wind")):
        r, pv = stats.spearmanr(np.log10(a(k)), a("A")); sl = np.polyfit(np.log10(a(k)), a("A"), 1)
        print(f"   night median (logA - lam) vs {nm}: Spearman r {r:+.2f} (p {pv:.2f}), slope {sl[0]:+.2f};   unswept model predicts slope "
              f"{np.polyfit(np.log10(a(k)), a('mu') , 1)[0]:+.2f}, swept {np.polyfit(np.log10(a(k)), a('ms'), 1)[0]:+.2f}  (models incl. airmass; data lam-corrected)")
    r1, p1 = stats.spearmanr(a("mu"), a("A")); r2, p2 = stats.spearmanr(a("ms"), a("A"))
    print(f"   night-level Spearman(data, unswept model) {r1:+.2f} (p {p1:.2f}); (data, swept model) {r2:+.2f} (p {p2:.2f})")
