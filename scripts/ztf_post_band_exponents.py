"""[Independent review 3, 2026-12-21 (fresh-context Fable), post hoc; promoted from data/reviews/review3_2026-12-21/ with only paths changed.]
Review (post hoc, exploratory): frequency dependence of the kernel exponent. Frozen flow predicts
d ln P / d ln V = alpha_local(f/V) - 1 per layer, i.e. the sweep dependence must grow with frequency; an additive
component fixed in Hz does not. Band amplitudes from cached v2 spectra, same estimator as ztf_amplitude_test.amplitude."""
import csv, sys, warnings, pickle
from pathlib import Path
import numpy as np
from astropy.utils import iers
iers.conf.auto_download = False; iers.conf.auto_max_age = None
warnings.simplefilter("ignore")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import kinematics as K, spectra, ztf, quality as Q
from astropy.time import Time
D = ROOT / "data/ztf"
BANDS = [(5, 15), (15, 45), (45, 90), (90, 150)]
SHAPE = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)

def band_amp(fs, W, band):
    m = fs.keep & Q.lattice_mask(fs.f, fs.dt, fs.angle_deg) & (fs.f >= band[0]) & (fs.f <= band[1])
    if m.sum() < 3:
        return np.nan
    fc = np.sqrt(band[0] * band[1])
    H = spectra.transfer_along_track(fs.f[m], fs.dt, fs.sigma_px)
    x = np.mean((fs.P[m] - W) / H * (fs.f[m] / fc) ** 2)
    return float(np.log10(x)) if x > 0 else np.nan

def prof_cached(jd):
    t = Time(round(jd * 24) / 24, format="jd").datetime
    d = np.load(K.CACHE / "era5" / f"era5_{t:%Y%m%d_%H}.npz"); return {k: d[k] for k in d.files}

def hv57_free(h):
    return 0.00594 * (21 / 27) ** 2 * (1e-5 * h) ** 10 * np.exp(-h / 1000) + 2.7e-16 * np.exp(-h / 1500)

def speeds(g, h):
    z = ztf.ZTF_ALT + h
    w = np.stack([np.interp(z, g["prof"]["z_m"], g["prof"]["u"]), np.interp(z, g["prof"]["z_m"], g["prof"]["v"])], -1)
    rel = w - g["vfp"][None] * (h / 1e4)[:, None]
    a = np.radians(g["az"])
    along = rel[:, 0] * np.sin(a) + rel[:, 1] * np.cos(a); cross = rel[:, 0] * np.cos(a) - rel[:, 1] * np.sin(a)
    return np.maximum(np.hypot(cross, along * np.sin(np.radians(g["el"]))), 0.3)

def model_band(g, h, c, band):
    fb = np.arange(band[0], band[1] + 0.1, 5.0); fc = np.sqrt(band[0] * band[1])
    Pf = np.sum(c[:, None] * np.array([SHAPE(fb, v) for v in speeds(g, h)]), 0) / np.sin(np.radians(g["el"]))
    return float(np.log10(np.mean(Pf * (fb / fc) ** 2)))

CP = list(csv.DictReader(open(D / "confirmation_passes.csv")))
rows = [r for f in sorted(D.glob("manifest_starlink2022c*.csv")) for r in csv.DictReader(open(f))]
M = {}
for r in rows:
    if r["pass_id"] not in M or float(r["track_px"]) > float(M[r["pass_id"]]["track_px"]):
        M[r["pass_id"]] = r
Qd = {q["pass_id"]: q for q in csv.DictReader(open(D / "v2_quadrants_starlink2022c.csv"))}
hh = np.arange(1025, 20000, 50.0)
PROF = {"HV free": (hh, hv57_free(hh) * 50), "12 km": (np.array([12e3]), np.array([1.0])), "15 km": (np.array([15e3]), np.array([1.0]))}
for p in CP:
    q, m = Qd[p["pass_id"]], M[p["pass_id"]]
    fs = pickle.load(open(ROOT / m["dir"] / f"framespectrum_v2_{q['name']}.pkl", "rb"))
    jd = float(q["jd_mid"])
    az, el, _ = K.altaz_track(m["tle1"], m["tle2"], jd + np.arange(-2, 3) * 0.25 / 86400)
    g = dict(az=float(az[2]), el=float(el[2]), vfp=K.footprint_velocity(az, el, 0.25, 1e4), prof=prof_cached(jd))
    for i, b in enumerate(BANDS):
        p[f"A{i}"] = band_amp(fs, float(q["white"]), b)
        for k, (h, c) in PROF.items():
            p[f"m_{k}_{i}"] = model_band(g, h, c, b)
    p["snr"] = float(q["snr_v2"])
    for k in ("lrate", "lam", "lwind", "lsig", "logA"):
        p[k] = float(p[k])
print("check band 15-45 vs stored logA: max diff", np.nanmax(np.abs([p["A1"] - p["logA"] for p in CP])))

def fit(L, key, cols):
    L = [p for p in L if np.isfinite(p[key])]
    g = np.array([p["night"] for p in L])
    def dm(c):
        c = np.array(c, float).copy()
        for n in set(g): c[g == n] -= c[g == n].mean()
        return c
    X = [dm([p[c] for p in L]) for c in cols]
    cl = sorted({p["cls"] for p in L})[1:]
    X += [d for d in (dm([float(p["cls"] == c) for p in L]) for c in cl) if np.any(d != 0)]
    X = np.column_stack(X); y = dm([p[key] for p in L])
    return np.linalg.lstsq(X, y, rcond=None)[0][:len(cols)]

def boot(L, key, cols, n=1000, seed=11):
    rng = np.random.default_rng(seed); N = sorted({p["night"] for p in L}); byn = {k: [p for p in L if p["night"] == k] for k in N}
    out = []
    for _ in range(n):
        S = []
        for j, k in enumerate(rng.integers(0, len(N), len(N))):
            S += [dict(p, night=f"{p['night']}_{j}") for p in byn[N[k]]]
        out.append(fit(S, key, cols))
    return np.array(out)

COLS = ["lrate", "lam", "lwind", "lsig"]
print("\nconfirmation sample, per band: kernel exponent (= b_rate), pure-airmass exponent (= b_am - b_rate), wind exponent; data vs noise-free swept models")
for i, b in enumerate(BANDS):
    n = sum(np.isfinite(p[f"A{i}"]) for p in CP)
    e = fit(CP, f"A{i}", COLS); B = boot(CP, f"A{i}", COLS)
    s = f"band {b[0]:3d}-{b[1]:3d} Hz (n={n}): DATA kernel {e[0]:+.2f}±{B[:, 0].std():.2f}, airmass {e[1] - e[0]:+.2f}±{(B[:, 1] - B[:, 0]).std():.2f}, wind {e[2]:+.2f}±{B[:, 2].std():.2f}"
    for k in PROF:
        m = fit(CP, f"m_{k}_{i}", COLS)
        s += f" | {k}: {m[0]:+.2f}, {m[1] - m[0]:+.2f}, {m[2]:+.2f}"
    print(s)
print("\nband ratio tests (floor/Cn2 scale cancel): log A(45-90) - log A(5-15) and log A(15-45) - log A(5-15) on the same regressors")
for hi, lo in ((2, 0), (1, 0), (2, 1), (3, 1)):
    for p in CP:
        p["r"] = p[f"A{hi}"] - p[f"A{lo}"]
        for k in PROF:
            p[f"rm_{k}"] = p[f"m_{k}_{hi}"] - p[f"m_{k}_{lo}"]
    e = fit(CP, "r", COLS); B = boot(CP, "r", COLS)
    s = f"   bands {BANDS[hi]} - {BANDS[lo]}: DATA kernel {e[0]:+.2f}±{B[:, 0].std():.2f}, airmass {e[1] - e[0]:+.2f}±{(B[:, 1] - B[:, 0]).std():.2f}, wind {e[2]:+.2f}±{B[:, 2].std():.2f}"
    for k in PROF:
        m = fit(CP, f"rm_{k}", COLS)
        s += f" | {k}: {m[0]:+.2f}, {m[1] - m[0]:+.2f}, {m[2]:+.2f}"
    print(s)
    # direct: data ratio on model ratio
    for k in PROF:
        L = [p for p in CP if np.isfinite(p["r"])]
        e1 = fit(L, "r", [f"rm_{k}"]); B1 = boot(L, "r", [f"rm_{k}"], n=600)
        print(f"        data colour regressed on {k} model colour: slope {e1[0]:+.2f} ± {B1[:, 0].std():.2f}")
