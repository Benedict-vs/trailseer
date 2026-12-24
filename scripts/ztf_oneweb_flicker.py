"""OneWeb flicker test (docs/prereg_oneweb_flicker.md): does the flicker spectrum follow the satellite's sweep?

Model for the net flicker spectrum of a OneWeb pass on night n:   P(f) = a E_n(f) R(f)^m
    E_n   measured mean shape of the Starlink flicker on the same night,
    R     theory: swept OneWeb / swept Starlink shape for these passes and winds (scintillation.streak_flux_psd),
    m = 0 the spectrum ignores the satellite's speed, m = 1 it follows the swept theory; a is free per quadrant.
m is fitted jointly over all quadrants with a Whittle likelihood; star light and white floor enter as known additive terms,
so nothing is dropped for being faint or negative.

--simulate   synthetic flicker added to real star strips (blind file), power and bias of the estimator
--starlink   the same estimator on Starlink passes, each against the others of its night (data already seen)
The pre-registered result is computed by ztf_oneweb_flicker_result.py.
"""
import argparse, csv, pickle, sys, warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_consistency_scan as CS, ztf_flicker_check as FC, ztf_flicker_vs_wobble2 as FW, ztf_shape_gate as SG  # noqa: E402
from ztf_flicker_extract import psd  # noqa: E402
from trailseer import pipeline, quality as Q, spectra, ztf  # noqa: E402
from trailseer.scintillation import LayerFlux, streak_flux_psd  # noqa: E402

warnings.simplefilter("ignore")
GRID = np.arange(5., 90.1, 5.); FIT = (GRID < 74) | (GRID > 86)           # 75-85 Hz: fixed-frequency bump seen in Starlink
FINE = np.r_[1., 2.5, np.arange(5., 100., 5.), 120., 150., 200., 300., 500.]
PROFILES = (("single 8 km", 8.), ("single 8 km", 25.), ("single 10 km", 8.), ("single 10 km", 25.), ("single 12 km", 25.), ("HV-5/7 free", 8.), ("HV-5/7 free", 25.))
MIN_SL = 5                     # Starlink passes needed on a night
STAR_MAX = 1.2e-5              # /Hz, mean star power beside the streak above which a quadrant is dropped
MG = np.arange(-3., 5.01, 0.1)
TAU = np.arange(-1., 1.01, 0.1); SIG_TAU = 0.2      # pass-to-pass scatter of the spectral slope (power-law index), measured on Starlink (--starlink)
SEED, NB = 20261225, 2000


# ------------------------------------------------------------------ theory
def model(p: dict) -> np.ndarray:
    """log10 of the swept streak-flicker spectrum on FINE for each entry of PROFILES, then wind-only air (HV-5/7, unswept)."""
    PR = CS.profiles(); X = p["X"]; out = []
    for pn, L0 in PROFILES:
        h, c = PR[pn]; V, _, beam, ca = FW.geometry(p, h)
        out.append(np.log10(streak_flux_psd(FINE, V, beam, ca, h * X, c * X, ztf.ZTF_APERTURE, ztf.ZTF_EPS, L0)))
    h, c = PR["HV-5/7 free"]; V = CS.layer_motion(dict(p, vfp=p["vfp"] * 1e-3), h)[0]; ref = LayerFlux(1e4, ztf.ZTF_APERTURE, ztf.ZTF_EPS)
    out.append(np.log10(sum(ci * X * (hi * X / 1e4) ** 2 * ref(FINE, v) for ci, hi, v in zip(c, h, V))))
    return np.array(out)


def oneweb_passes() -> list[dict]:
    qp, mp, _ = SG.SAMPLES["OneWeb 2022"]; M = {(r["pass_id"], r["ccd"], r["qid"]): r for m in mp for r in csv.DictReader(open(ROOT / m))}; P = {}
    for q, _ in SG.load(qp, mp):
        m = M[(q["pass_id"], q["ccd"], q["qid"])]
        P.setdefault(q["pass_id"], dict(pass_id=q["pass_id"], night=q["pass_id"][:8], jd=float(q["jd_mid"]), tle=(m["tle1"], m["tle2"])))
    return CS.add_geometry(list(P.values()))


def starlink() -> list[dict]:
    """Starlink passes with their net flicker (transfer-corrected, on GRID), as measured in the frozen flicker check."""
    by = defaultdict(list)
    for r in pickle.load(open(D / "flicker_spectra.pkl", "rb")):
        q = FC.bands(r)
        if q["ctrl_abs"] <= FC.CTRL_MAX: by[r["pass_id"]].append(np.interp(GRID, q["f"], np.where(q["lat"], q["net"], np.nan)))
    P = [p for p in CS.add_geometry(CS.load_passes()) if p["pass_id"] in by]
    for p in P: p["net"] = np.nanmean(by[p["pass_id"]], axis=0)
    return P


def shape(P: list[dict]) -> np.ndarray:
    """Mean Starlink shape on GRID: each pass normalised at 15-45 Hz, then the median over passes. log10."""
    b = (GRID >= 15) & (GRID <= 45); return np.log10(np.nanmedian([p["net"] / np.nanmean(p["net"][b]) for p in P], axis=0))


# ------------------------------------------------------------------ measurement
def star_template(R0: list[dict]) -> np.ndarray:
    """Shape of the star-light spectrum on GRID (mean 1), from all strips of all quadrants. Uses no streak light. The outlier
    threshold on the real streak also contains flicker; here it is the photon noise plus 1% (the shape is insensitive to it)."""
    num = []
    for r in R0:
        thr = 5 * np.sqrt(np.median(r["var"]) + (0.01 * np.median(r["trend"])) ** 2); num.append(np.nanmean(strip_power(r, r["strips"], thr), 0))
    num = np.array(num); m = np.nanmean(num, 1); g = (m > 0) & (m < STAR_MAX); t = np.nanmean(num[g], 0); t = np.convolve(np.pad(t, 1, mode="edge"), [.25, .5, .25], "valid"); return t / t.mean()


def strip_power(r: dict, strips: np.ndarray, thr: float) -> np.ndarray:
    """Floor-subtracted power spectrum of each strip on GRID, relative to the streak's trend, lattice bins NaN."""
    dt = r["dt"]; fn = 0.5 / dt; out = []
    sh = psd(r["noise_on"], dt, pipeline.SEG_S)[1]
    for s in strips:
        m = median_filter(s, 31, mode="nearest"); f, q, _ = psd(np.where(np.abs(s - m) > thr, m, s) / r["trend"], dt, pipeline.SEG_S)
        lat = Q.lattice_mask(f, dt, r["angle"]); w = lat & (f >= Q.WHITE_BAND[0] * fn) & (f <= Q.WHITE_BAND[1] * fn)
        v = median_filter(sh / np.median(sh[w]), 21, mode="nearest"); out.append(np.where(lat, q - np.median(q[w]) * v / np.median(v[w]), np.nan)[np.flatnonzero(f < 91)[:len(GRID)]])
    return np.array(out)


def measure(F: np.ndarray, r: dict, strips: np.ndarray, tmpl: np.ndarray) -> dict:
    """Streak spectrum with its additive terms: white floor W sh(f) and star light (template times the strips' mean level)."""
    dt, tr = r["dt"], r["trend"]; md = median_filter(F, 31, mode="nearest"); d = F - md; thr = 5 * 1.4826 * np.median(np.abs(d))
    y = np.where(np.abs(d) > thr, md, F); f, P, _ = psd(y / tr - 1, dt, pipeline.SEG_S); fn = 0.5 / dt
    lat = Q.lattice_mask(f, dt, r["angle"]); w = lat & (f >= Q.WHITE_BAND[0] * fn) & (f <= Q.WHITE_BAND[1] * fn)
    sh = psd(r["noise_on"], dt, pipeline.SEG_S)[1]; sh = median_filter(sh / np.median(sh[w]), 21, mode="nearest"); sh /= np.median(sh[w])
    H = spectra.transfer_along_track(f, dt, r["sigma_px"])
    c = np.nanmean(strip_power(r, strips, thr), 0); g = np.isfinite(c); star = float(np.sum(c[g] * tmpl[g]) / np.sum(tmpl[g] ** 2))   # same outlier threshold as on the streak
    k = np.flatnonzero(f < 91)[:len(GRID)]; n = int(round(pipeline.SEG_S / dt))
    return dict(P=P[k], add=np.median(P[w]) * sh[k] + star * tmpl, H=H[k], ok=lat[k] & FIT & (np.abs(f[k] - GRID) < 1), star=star, W=float(np.median(P[w])),
                K=0.7 * (2 * len(F) / n - 1), clipped=int((np.abs(d) > thr).sum()))


def profile(q: dict, E: np.ndarray, R: np.ndarray) -> np.ndarray:
    """-2 log L on the grid (m, tau) for one quadrant, amplitude profiled out; tau = extra spectral slope of this pass."""
    k = q["ok"] & np.isfinite(E); a = np.arange(-8., -4., 0.1); lf = np.log10(GRID[k] / 25)
    mu = 10 ** (a[None, None, :, None] + E[k] + MG[:, None, None, None] * R[k] + TAU[None, :, None, None] * lf) * q["H"][k] + np.maximum(q["add"][k], 0.2 * q["W"])
    return 2 * q["K"] * (np.log(mu) + q["P"][k] / mu).sum(-1).min(2)


def by_pass(L: np.ndarray, pid: np.ndarray, sig: float = SIG_TAU) -> tuple[np.ndarray, np.ndarray]:
    """Sum quadrants (n, m, tau) per pass and marginalise the pass's own slope tau ~ N(0, sig). Returns (passes, -2 log L(m))."""
    U = np.unique(pid); X = np.array([L[pid == u].sum(0) for u in U]); w = np.exp(-0.5 * (TAU / max(sig, 1e-3)) ** 2); w /= w.sum(); mn = X.min(2, keepdims=True)
    return U, mn[..., 0] - 2 * np.log((w * np.exp(-0.5 * (X - mn))).sum(-1))


def estimate(L: np.ndarray) -> float:
    return float(MG[np.argmin(L.sum(0))])


# ------------------------------------------------------------------ simulation
def synth(S: np.ndarray, n: int, dt: float, rng: np.random.Generator) -> np.ndarray:
    m = 4 * n; fk = np.fft.rfftfreq(m, dt); A = np.zeros(len(fk)); A[1:] = 10 ** np.interp(np.log(fk[1:]), np.log(FINE), S) ; A = np.sqrt(A / (4 * m * dt)) * m
    return np.fft.irfft(A * (rng.standard_normal(len(fk)) + 1j * rng.standard_normal(len(fk))), m)[n:2 * n]


def simulate(a: tuple) -> np.ndarray:
    r, E, R, truth, lev, seed, tmpl, tau, Rtrue = a; rng = np.random.default_rng(seed); j = rng.integers(len(r["strips"])); n = r["n"]
    S = np.interp(FINE, GRID, E + truth * (R if Rtrue is None else Rtrue) + tau * np.log10(GRID / 25)); S[FINE <= 5] += 0.13; S[FINE > 90] += -3.5 * np.log10(FINE[FINE > 90] / 90)
    x = synth(lev + S + np.log10(spectra.transfer_along_track(FINE, r["dt"], r["sigma_px"])), n, r["dt"], rng)
    N = r["noise"][rng.integers(len(r["noise"]))]
    F = r["trend"] * (1 + x) + r["strips"][j] + N * np.sqrt(r["var_streak"] / 13)
    q = measure(F, dict(r, noise_on=r["noise_on"]), np.delete(r["strips"], j, 0), tmpl); return (np.nan if q["star"] > STAR_MAX else 1.) * profile(q, E, R)


def setup(verbose: bool = True):
    O, S = oneweb_passes(), starlink()
    with ProcessPoolExecutor(8) as ex: MO = list(ex.map(model, O)); MS = list(ex.map(model, S, chunksize=8))
    for p, m in zip(O + S, MO + MS): p["model"] = m
    g = lambda m: np.interp(GRID, FINE, m); b = (GRID >= 15) & (GRID <= 45); by = defaultdict(list)
    for p in S: by[p["night"]].append(p)
    T = {}
    for p in O:
        s = by[p["night"]]
        if len(s) < MIN_SL: continue
        E = shape(s); R = np.array([g(p["model"][i]) - np.mean([g(q["model"][i]) for q in s], axis=0) for i in range(len(PROFILES) + 1)]); R -= R[:, b].mean(1, keepdims=True)
        lev = np.mean([np.log10(np.nanmean(q["net"][b])) - np.log10(np.mean(10 ** g(q["model"][3])[b])) for q in s]) + np.log10(np.mean(10 ** g(p["model"][3])[b]))
        T[p["pass_id"]] = dict(p=p, E=E, R=R, Rm=R[:-1].mean(0), lev=lev, nsl=len(s))
    if verbose: print(f"{len(O)} OneWeb passes; {len(T)} on nights with >= {MIN_SL} Starlink passes; nights {sorted({t['p']['night'] for t in T.values()})}")
    return T, S


def starlink_quadrants(S: list[dict]) -> tuple[list[dict], np.ndarray, np.ndarray, list]:
    """Every Starlink pass against the other Starlink passes of its night: quadrant spectra, E and R as for OneWeb."""
    P = {p["pass_id"]: p for p in S}; by = defaultdict(list); g = lambda m: np.interp(GRID, FINE, m); b = (GRID >= 15) & (GRID <= 45); ref, out = {}, []
    for p in S: by[p["night"]].append(p)
    for i, p in P.items():
        o = [q for q in by[p["night"]] if q is not p]
        if len(o) >= MIN_SL:
            R = np.array([g(p["model"][j]) - np.mean([g(q["model"][j]) for q in o], axis=0) for j in range(len(PROFILES) + 1)]); ref[i] = (shape(o), R - R[:, b].mean(1, keepdims=True))
    for r in pickle.load(open(D / "flicker_spectra.pkl", "rb")):
        if r["pass_id"] not in ref: continue
        q = FC.bands(r)
        if q["ctrl_abs"] > FC.CTRL_MAX: continue
        k = np.flatnonzero(r["f"] < 91)[:len(GRID)]; H = spectra.transfer_along_track(r["f"], r["dt"], r["sigma_px"])[k]; n = int(round(pipeline.SEG_S / r["dt"]))
        out.append(dict(P=r["P"][k], add=r["P"][k] - q["net"][k] * H, H=H, ok=q["lat"][k] & FIT & (np.abs(r["f"][k] - GRID) < 1), W=q["W"], K=0.7 * (2 * r["n"] / n - 1), pid=r["pass_id"]))
    return out, ref


def boot(X: np.ndarray, nu: np.ndarray, rng) -> tuple[np.ndarray, np.ndarray]:
    """Bootstrap of the estimate over passes and over nights; X = -2 log L(m) per pass, nu = its night."""
    V = np.unique(nu); Y = np.array([X[nu == v].sum(0) for v in V])
    ps = np.array([estimate(X[rng.integers(0, len(X), len(X))]) for _ in range(NB)]); ns = np.array([estimate(Y[rng.integers(0, len(Y), len(Y))]) for _ in range(NB)]); return ps, ns


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); [ap.add_argument(f"--{k}", action="store_true") for k in ("simulate", "starlink")]; ap.add_argument("--nsim", type=int, default=60); a = ap.parse_args()
    rng = np.random.default_rng(SEED); T, S = setup(); ci = lambda x: np.percentile(x, [2.5, 97.5])
    if a.simulate:
        w = synth(np.zeros(len(FINE)), 4000, 1e-3, rng); print(f"generator check: white noise of PSD 1 comes back as {np.mean(psd(w, 1e-3, .2)[1]):.2f} (median-Welch)")
        R0 = [r for r in pickle.load(open(D / "oneweb_flicker_blind.pkl", "rb")) if r["pass_id"] in T]
        print(f"{len(R0)} quadrants, {len({r['pass_id'] for r in R0})} passes; median theory slope of R (90 against 5 Hz) {np.median([t['Rm'][-1] - t['Rm'][0] for t in T.values()]):+.2f} dex")
        tmpl = star_template(R0); print("star-light spectrum on the grid (mean 1):", tmpl.round(2))
        pid = np.array([r["pass_id"] for r in R0]); ni = np.array([p[:8] for p in pid]); U = np.unique(pid)
        with ProcessPoolExecutor(8) as ex:
            for lab, truth, prof in (("m = 0", 0., None), ("m = 1", 1., None), ("m = 1, true air = single 8 km L0 25", 1., 1), ("m = 1, true air = HV-5/7 L0 8", 1., 5), ("wind only", 1., 7)):
                est, bs, kept = [], [], []
                for k in range(a.nsim):
                    dl, ds = dict(zip(U, rng.normal(0, .15, len(U)))), dict(zip(U, rng.normal(0, SIG_TAU, len(U)))); J = []
                    for i, r in enumerate(R0):
                        t = T[r["pass_id"]]; J.append((r, t["E"], t["Rm"], truth, t["lev"] + dl[r["pass_id"]], 1000 * k + i, tmpl, ds[r["pass_id"]], None if prof is None else t["R"][prof]))
                    L = np.array(list(ex.map(simulate, J, chunksize=2))); g = np.isfinite(L[:, 0, 0]); u, X = by_pass(L[g], pid[g]); est.append(estimate(X)); kept.append(g.sum())
                    if k < 15: q = boot(X, np.array([x[:8] for x in u]), rng); bs.append([q[0].std(), q[1].std()])
                print(f"truth {lab}: mean estimate {np.mean(est):+.2f}, SD {np.std(est):.2f}; quadrants kept {np.mean(kept):.0f} ({len(u)} passes); bootstrap SD (passes, nights) {np.mean(bs, 0).round(2)}", flush=True)
    if a.starlink:
        Qs, ref = starlink_quadrants(S); pid = np.array([q["pid"] for q in Qs]); nd = {p["pass_id"]: p["night"] for p in S}
        print(f"Starlink against Starlink of the same night: {len(Qs)} quadrants, {len(set(pid))} passes; |R(90) - R(5)| median {np.median([abs(R[:-1].mean(0)[-1] - R[:-1].mean(0)[0]) for _, R in ref.values()]):.2f} dex")
        L0 = np.array([profile(q, ref[q["pid"]][0], ref[q["pid"]][1][:-1].mean(0)) for q in Qs]); g = np.arange(0.05, 0.61, 0.05)
        ll = [min(by_pass(L0, pid, x)[1].sum(0)) for x in g]; print("   pass-to-pass scatter of the slope: best", round(g[np.argmin(ll)], 2), " -2 log L:", dict(zip(g.round(2).tolist(), np.round(np.array(ll) - min(ll), 1).tolist())))
        for i, lab in [(None, "mean of the profiles")] + list(enumerate([f"{x} L0 {y:.0f}" for x, y in PROFILES] + ["wind only, HV-5/7"])):
            L = L0 if i is None else np.array([profile(q, ref[q["pid"]][0], ref[q["pid"]][1][i]) for q in Qs]); U, X = by_pass(L, pid); m = estimate(X)
            if i is None: ps, ns = boot(X, np.array([nd[u] for u in U]), rng); print(f"   {lab}: m = {m:+.2f}, 95% passes [{ci(ps)[0]:+.2f}, {ci(ps)[1]:+.2f}], nights [{ci(ns)[0]:+.2f}, {ci(ns)[1]:+.2f}]")
            else: print(f"   {lab}: m = {m:+.2f}, -2 log L relative to m = 0: {X.sum(0).min() - X.sum(0)[np.argmin(np.abs(MG))]:+.1f}")
