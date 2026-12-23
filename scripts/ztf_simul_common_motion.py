"""Common motion of two satellites crossing at the same time in one exposure (all choices fixed before any correlation was seen).
num(lag) = sum w <y1 y2>, w = n1.n2 (isotropic common motion projected on both cross-track axes); Z = num / sqrt(sum w^2 n);
F = num / sum w^2 n: fraction of the 5-45 Hz wobble power that moves the whole field together (telescope, dome).
One unknown lag per pair (TLE along-track error, up to ~0.5 s per satellite) -> maximum of Z over +-1.5 s, compared with
(i) the same geometry filled with series from other exposures and (ii) the same with injected common motion."""
import argparse, pickle, warnings, numpy as np
from pathlib import Path
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor
from scipy.signal import butter, sosfiltfilt, correlate
from scipy.stats import combine_pvalues
warnings.simplefilter("ignore")
H = Path(__file__).resolve().parents[1]/"data/ztf"
_a = argparse.ArgumentParser(); _a.add_argument("--band", type=float, nargs=2, default=(5., 45.)); _a.add_argument("--lag", type=float, default=1.5)
_a.add_argument("--axis", choices=("iso", "E", "N"), default="iso"); _a.add_argument("--drop", default=""); _a.add_argument("--nreal", type=int, default=0)
ARG = _a.parse_args()
D = [d for d in pickle.load(open(H/"simul_series.pkl", "rb")) if d["chk"] > 0.99]
BAND, LAG, G, MIN_OV, NN, NI = tuple(ARG.band), ARG.lag, 0.002, 0.8, ARG.nreal or 400, ARG.nreal or 200
FS = (0.1, 0.15, 0.2, 0.25, 0.3, 0.5, 0.7)
AX = dict(iso=lambda a, b: float(a@b), E=lambda a, b: float(a[0]*b[0]), N=lambda a, b: float(a[1]*b[1]))[ARG.axis]
K = int(LAG/G); KS = np.arange(-K, K+1)
for d in D:
    dt = np.median(np.diff(d["t"])); z = sosfiltfilt(butter(4, BAND, "bandpass", fs=1/dt, output="sos"), d["y"]); z = np.gradient(z, dt)
    tt = np.arange(d["t"][0], d["t"][-1], G); z = np.interp(tt, d["t"], z); d["tt"], d["z"] = tt, z/z.std()
def curve(A, B, wf=None):
    wf = wf or AX
    num = np.zeros(len(KS)); den = np.zeros(len(KS))
    for ta, za, na in A:
        for tb, zb, nb in B:
            w = wf(na, nb); off = int(round((tb-ta)/G)); o = off+KS                   # za[i] with zb[i-o]
            c = correlate(za, zb, "full", "fft"); j = o+len(zb)-1; ok = (j >= 0) & (j < len(c))
            n = np.minimum(len(za), len(zb)+o)-np.maximum(0, o); ok &= n >= MIN_OV/G
            num[ok] += w*c[j[ok]]; den[ok] += w*w*n[ok]
    with np.errstate(all="ignore"): return np.where(den > 0, num/np.sqrt(den), -9), np.where(den > 0, num/den, 0), den
def surrogate(L, ex, rng):
    out = []
    for t0, z, n in L:
        c = [d["z"] for d in D if d["exp"] != ex]; long = [x for x in c if len(x) >= len(z)]
        if long: s = long[rng.integers(len(long))]
        else:                                   # longer than any other streak (OneWeb): join unrelated series
            s = np.zeros(0)
            while len(s) < len(z): s = np.concatenate([s, c[rng.integers(len(c))]])
        i = rng.integers(0, len(s)-len(z)+1); s = s[i:i+len(z)]
        s = s[::-1] if rng.random() < .5 else s; out.append((t0, s*rng.choice([-1, 1]), n))
    return out
def injected(A, B, F, ex, rng):
    X, Y = surrogate(A, ex, rng), surrogate(B, ex, rng); sh = rng.uniform(-min(1., LAG-.1), min(1., LAG-.1))
    lo = min(t for t, _, _ in X+Y)-2; hi = max(t+len(z)*G for t, z, _ in X+Y)+2; n = int((hi-lo)/G); f = np.fft.rfftfreq(n, G); ok = (f >= BAND[0]) & (f <= BAND[1])
    c = np.array([np.fft.irfft(ok*(rng.standard_normal(len(f))+1j*rng.standard_normal(len(f))), n) for _ in range(2)]); c /= c.std(axis=1, keepdims=True)
    if ARG.axis != "iso": c[1 if ARG.axis == "E" else 0] = 0.       # shake along one sky axis only
    def add(L, s): return [(t0, np.sqrt(1-F)*z+np.sqrt(F)*(nv@c[:, int((t0+s-lo)/G):][:, :len(z)]), nv) for t0, z, nv in L]
    return curve(add(X, 0.), add(Y, sh))
def pair(a):
    i, e, p, q = a; rng = np.random.default_rng([20261224, i])
    A, B = [[(d["tt"][0], d["z"], d["n"]) for d in D if d["p"] == s] for s in (p, q)]
    Z, F, den = curve(A, B)
    if den[np.abs(KS*G) < .05].max() == 0: return None
    k = int(np.argmax(Z)); null = np.array([curve(surrogate(A, e, rng), surrogate(B, e, rng))[0].max() for _ in range(NN)])
    inj = {f: np.array([(lambda r: (r[0].max(), r[1][np.argmax(r[0])]))(injected(A, B, f, e, rng)) for _ in range(NI)]) for f in FS}
    ov = den[K]/np.mean([float(x[2]@y[2])**2 for x in A for y in B])*G
    return dict(e=e, p=p, q=q, Z=Z, F=F, k=k, null=null, inj=inj, ov=ov, dot=np.mean([x[2]@y[2] for x in A for y in B]))
if __name__ == "__main__":
    J = [(e, p, q) for e in sorted({d["exp"] for d in D}) for p, q in combinations(sorted({d["p"] for d in D if d["exp"] == e}), 2)]
    with ProcessPoolExecutor(8) as ex: R = [r for r in ex.map(pair, [(i, *j) for i, j in enumerate(J)]) if r and r["e"] != ARG.drop]
    print(f"band {BAND} Hz, lag +-{LAG} s, axis {ARG.axis}, dropped {ARG.drop or None}")
    print(f"{len(D)} series, {len({r['e'] for r in R})} exposures, {len(R)} simultaneous satellite pairs")
    for r in R:
        n95 = np.percentile(r["null"], 95); r["pv"] = (1+np.sum(r["null"] >= r["Z"][r["k"]]))/(NN+1)
        print(f"{r['p'][:14]} {r['p'][15:]:13s} x {r['q'][15:]:13s} overlap {r['ov']:.1f} s, n1.n2 {r['dot']:+.2f}: best F {r['F'][r['k']]:+.2f} at lag {KS[r['k']]*G:+.2f} s, p = {r['pv']:.3f} | "
              "found if F = " + ", ".join(f"{f}: {100*np.mean(r['inj'][f][:, 0] > n95):.0f}%" for f in FS))
    print("Fisher combined p = %.3f" % combine_pvalues([r["pv"] for r in R])[1])
    obs = sum(r["Z"][r["k"]] for r in R); n0 = sum(r["null"] for r in R)
    print(f"\nsum of best Z over pairs: observed {obs:.1f}; no common motion {n0.mean():.1f} +- {n0.std():.1f} (p = {(1+np.sum(n0 >= obs))/(NN+1):.3f})")
    for f in FS:
        s = sum(r["inj"][f][:, 0] for r in R); print(f"   same F = {f} in all: {s.mean():.1f} +- {s.std():.1f}; P(as low as observed) = {np.mean(s <= obs):.3f}")
    
