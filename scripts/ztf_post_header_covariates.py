"""[Independent review 3, 2026-12-21 (fresh-context Fable), post hoc; promoted from data/reviews/review3_2026-12-21/ with only paths changed.]
Review (post hoc, exploratory): unused FITS-header covariates of the cached quadrants -- stellar SEEING, outside wind speed/direction,
dome azimuth -- against the 25 Hz amplitude. Tests instrument wind shake vs atmosphere with data already on disk."""
import csv, sys, warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy import stats
warnings.simplefilter("ignore")
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/ztf"
D = ROOT / "data/ztf"

def collect(pass_csv, quad_csv, manifests, cons=None, tag=""):
    P = [p for p in csv.DictReader(open(pass_csv)) if cons is None or p.get("cons") == cons]
    M = {(r["pass_id"], r["ccd"], r["qid"]): r for f in manifests for r in csv.DictReader(open(f))}
    Qd = {}
    for q in csv.DictReader(open(quad_csv)):
        if not q["error"] and q["usable"] == "True" and q["pass_id"] not in Qd:
            Qd[q["pass_id"]] = q
    out = []
    for p in P:
        q = Qd.get(p["pass_id"])
        if q is None: continue
        m = M[(q["pass_id"], q["ccd"], q["qid"])]
        h = fits.getheader(ROOT / m["dir"] / m["sci"])
        d = dict(pass_id=p["pass_id"], night=p["night"], logA=float(p["logA"]), lam=float(p["lam"]), lsig=float(p["lsig"]), sample=tag,
                 seeing=float(h.get("SEEING", np.nan)), wind=float(h.get("WINDSPD", np.nan)), wdir=float(h.get("WINDDIR", np.nan)),
                 az=float(h.get("AZIMUTH", np.nan)), dome=float(h.get("DOME_AZ", np.nan)), elv=float(h.get("ELVATION", np.nan)),
                 ha=float(h.get("HOURANGD", np.nan)), temp=float(h.get("TEMPTURE", np.nan)), snr=float(q["snr_v2"]), dt=float(q["dt"]),
                 filt=str(h.get("FILTER", "")), wscr=float(h.get("WINDSCAL", np.nan)))
        if "lrate" in p:
            d.update(lrate=float(p["lrate"]), lwind=float(p["lwind"]), cls=p["cls"])
        out.append(d)
    return out

C = collect(D / "confirmation_passes.csv", D / "v2_quadrants_starlink2022c.csv", sorted(D.glob("manifest_starlink2022c*.csv")), tag="conf")
E = collect(D / "amplitude_passes.csv", D / "v2_quadrants_starlink2022.csv", [p for p in sorted(D.glob("manifest_starlink2022*.csv")) if "2022c" not in p.name], cons="SL", tag="expl")
KP = {p["pass_id"]: p for p in csv.DictReader(open(D / "kernelfix_passes.csv"))}
for p in E:
    k = KP[p["pass_id"]]; p["lrate"] = float(k["lrate"]); p["lwind"] = float(k["lpred_t"]) - float(k["lx_t"]); p["cls"] = "x"
A = C + E
for p in A:
    p["lsee"] = np.log10(p["seeing"]) if p["seeing"] > 0 else np.nan
    p["lws"] = np.log10(max(p["wind"], 0.5)) if np.isfinite(p["wind"]) and p["wind"] >= 0 else np.nan
    p["into"] = np.cos(np.radians(p["az"] - p["wdir"])) if np.isfinite(p["wdir"]) else np.nan    # +1: pointing into the wind
print(f"passes: conf {len(C)}, expl {len(E)}; SEEING px median {np.nanmedian([p['seeing'] for p in A]):.2f} [{np.nanpercentile([p['seeing'] for p in A], 5):.2f}, {np.nanpercentile([p['seeing'] for p in A], 95):.2f}]; "
      f"WINDSPD median {np.nanmedian([p['wind'] for p in A]):.1f} [{np.nanmin([p['wind'] for p in A]):.1f}, {np.nanmax([p['wind'] for p in A]):.1f}] (units as header); filters {sorted({p['filt'] for p in A})}; windscreen values {sorted({p['wscr'] for p in A})[:6]}")
print("header ELVATION vs satellite el: field-centre elevation; corr(lam_hdr, lam) =", np.corrcoef([-np.log10(np.sin(np.radians(p['elv']))) for p in A], [p['lam'] for p in A])[0, 1])

def fe(L, key, cols, cls=True):
    L = [p for p in L if all(np.isfinite(p[c]) for c in cols + [key])]
    g = np.array([p["night"] for p in L])
    def dm(c):
        c = np.array(c, float).copy()
        for n in set(g): c[g == n] -= c[g == n].mean()
        return c
    X = [dm([p[c] for p in L]) for c in cols]
    if cls:
        cl = sorted({p["cls"] for p in L})[1:]
        X += [d for d in (dm([float(p["cls"] == c) for p in L]) for c in cl) if np.any(d != 0)]
    X = np.column_stack(X); y = dm([p[key] for p in L])
    return np.linalg.lstsq(X, y, rcond=None)[0][:len(cols)], len(L)

def boot(L, key, cols, cls=True, n=1000, seed=7):
    rng = np.random.default_rng(seed); N = sorted({p["night"] for p in L}); byn = {k: [p for p in L if p["night"] == k] for k in N}
    out = []
    for _ in range(n):
        S = []
        for j, k in enumerate(rng.integers(0, len(N), len(N))):
            S += [dict(p, night=f"{p['night']}_{j}") for p in byn[N[k]]]
        out.append(fe(S, key, cols, cls)[0])
    return np.array(out)

def show(lab, L, key, cols, cls=True):
    b, n = fe(L, key, cols, cls); B = boot(L, key, cols, cls)
    print(f"   {lab} (n={n}): " + ", ".join(f"{c} {v:+.2f}±{s:.2f}" for c, v, s in zip(cols, b, B.std(0))))

print("\n1. within night (night FE; class FE for conf): is the stellar SEEING a seeing proxy, and does A follow it?")
for lab, L, cls in (("conf", C, True), ("expl", E, False), ("pooled", A, False)):
    show(f"{lab}: lsee ~ lam", L, "lsee", ["lam"], cls)
    show(f"{lab}: logA ~ lam + lsee", L, "logA", ["lam", "lsee"], cls)
    show(f"{lab}: logA ~ lrate + lam + lwind + lsee", L, "logA", ["lrate", "lam", "lwind", "lsee"], cls)
    show(f"{lab}: logA ~ lrate + lam + lwind + lsee + lsig", L, "logA", ["lrate", "lam", "lwind", "lsee", "lsig"], cls)
print("\n2. within night: outside wind (wind shake?)")
for lab, L, cls in (("conf", C, True), ("expl", E, False), ("pooled", A, False)):
    show(f"{lab}: logA ~ lam + log WINDSPD + cos(az - winddir)", L, "logA", ["lam", "lws", "into"], cls)
    show(f"{lab}: lsee ~ lam + log WINDSPD + cos(az - winddir)", L, "lsee", ["lam", "lws", "into"], cls)

print("\n3. night level (nights with >= 5 passes): medians")
N = []
for n in sorted({p["night"] for p in A}):
    L = [p for p in A if p["night"] == n]
    if len(L) < 5: continue
    md = lambda k: float(np.nanmedian([p[k] for p in L]))
    N.append(dict(night=n, n=len(L), A=float(np.median([p["logA"] - p["lam"] for p in L])), lsee=float(np.nanmedian([p["lsee"] - 0.6 * p["lam"] for p in L])),
                  wind=md("wind"), temp=md("temp"), s=L[0]["sample"]))
for x in N:
    print(f"   {x['night']} {x['s']} n={x['n']:3d}: logA-lam {x['A']:+.2f}; zenith-corrected stellar FWHM {10**x['lsee']*1.012:.2f} arcsec; outside wind {x['wind']:.1f}; T {x['temp']:.1f} C")
a = lambda k: np.array([x[k] for x in N])
for k, nm in (("lsee", "log zenith seeing"), ("wind", "outside wind speed")):
    xx = a(k) if k == "lsee" else np.log10(np.maximum(a(k), 0.5))
    r, pv = stats.spearmanr(xx, a("A")); sl, ic = np.polyfit(xx, a("A"), 1)
    print(f"   night-level: (logA - lam) vs {nm}: Spearman r {r:+.2f} (p {pv:.3f}), slope {sl:+.2f}  ({len(N)} nights)")
# pooled without night FE: pass-level, logA - lam vs lsee
ok = [p for p in A if np.isfinite(p["lsee"])]
y = np.array([p["logA"] - p["lam"] for p in ok]); x = np.array([p["lsee"] - 0.6 * p["lam"] for p in ok])
print(f"   pass level, no night FE: slope of (logA - lam) on (lsee - 0.6 lam): {np.polyfit(x, y, 1)[0]:+.2f}, r = {np.corrcoef(x, y)[0, 1]:+.2f} (n = {len(ok)})")
with open(OUT / "post_header_table.csv", "w", newline="") as fh:
    keys = [k for k in A[0] if k not in ()]
    w = csv.DictWriter(fh, fieldnames=sorted({k for p in A for k in p})); w.writeheader(); w.writerows(A)
