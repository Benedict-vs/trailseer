"""Forward-model consistency scan (post hoc; specification docs/spec_consistency_scan.md, committed before this ran).

Data: Starlink 2022 passes with an amplitude (exploratory same-night 174 + confirmation 261), one quadrant per pass,
all quantities recomputed from the cached v2 spectra with the frozen `amplitude()`.
Models: swept frozen-flow G-tilt (annular ZTF pupil, ERA5 winds per pass, longitudinal/transverse mix from the angle
between screen motion and streak, airmass on C_n^2; single layers 4-16 km, HV-5/7 free atmosphere, full HV-5/7;
L0 2-32 m) plus a non-kernel-scaling term N(f) = A X^gamma (f/25)^-alpha, mixed at fraction F_N of the 25 Hz power.
Every model spectrum is pushed through the real estimator as an expected periodogram: per pass, the exact response of
cubic detrend + Welch (0.2 s Hann, 50%, linear segment detrend) to phase-averaged unit sinusoids on a fine grid.
Writes data/ztf/consistency_scan.log (stdout), data/ztf/consistency_scan_models.csv, figures/ztf_consistency_scan.png.
"""
import argparse
import csv
import sys
import warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.utils import iers
from scipy.signal import welch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import forward_model as FM, kinematics as K, pipeline, spectra, ztf  # noqa: E402
import ztf_amplitude_test as AT  # noqa: E402
import ztf_shape_gate as G  # noqa: E402

iers.conf.auto_download = False
iers.conf.auto_max_age = None
D = ROOT / "data/ztf"
SEED = 20261221
N_BOOT = 2000
BANDS = {"lo": (15.0, 45.0), "hi": (45.0, 90.0)}
STACK_GRID = np.arange(10.0, 60.1, 5.0)
SLOPE_WIN = ((10.0, 25.0), (25.0, 60.0))
L0S = (2.0, 4.0, 8.0, 16.0, 32.0)
SINGLE_H = (4e3, 6e3, 8e3, 10e3, 12e3, 14e3, 16e3)          # m above the site
GAMMAS = (0.0, 1.0, 2.0)
ALPHAS = (1.5, 2.0, 2.5)
FRACS = np.round(np.arange(0.0, 0.951, 0.05), 2)
CHI2_OK = 15.51                                            # 95th percentile, 8 dof
SEE_FREE_MAX, SEE_TOTAL_MAX = 1.0, 2.0                     # arcsec, 500 nm, zenith
F_MAX_OUT = 155.0                                          # Hz: output bins kept
NU = np.concatenate([np.geomspace(0.02, 5.0, 60, endpoint=False), np.arange(5.0, 300.001, 0.25)])
DNU = np.gradient(NU)
LAM_NORM = 480e-9
J_REF = 0.1 ** (-5 / 3) / (0.423 * (2 * np.pi / LAM_NORM) ** 2)     # C_n^2 dh giving r0 = 0.1 m at 480 nm
STAT_NAMES = ["b_rate 15-45", "b_am 15-45", "b_wind 15-45", "b_rate 45-90", "b_am 45-90",
              "index 10-25", "index 25-60", "night jet slope"]


# ---------------------------------------------------------------- estimator response
def response(n: int, dt: float, nu: np.ndarray = NU, dnu: np.ndarray = DNU, chunk: int = 400) -> tuple[np.ndarray, np.ndarray]:
    """M[j, k] such that E[P_hat(f_k)] = sum_j S(nu_j) M[j, k] for a stationary input with one-sided PSD S.
    A band of width dnu carries the power of a sinusoid with amplitude^2 = 2 S dnu; the estimator is quadratic, so its
    mean output is the phase average (cos + sin)/2 of the unit-sinusoid outputs (exact for Gaussian processes)."""
    t = np.arange(n) * dt
    V = np.vander((t - t.mean()) / (t.max() - t.min() + dt), pipeline.DETREND_DEG + 1)
    pinv = np.linalg.pinv(V)
    nseg = min(int(round(pipeline.SEG_S / dt)), n)
    f = None
    out = []
    for i in range(0, len(nu), chunk):
        w = 2 * np.pi * nu[i:i + chunk]
        Y = np.concatenate([np.cos(np.outer(t, w)), np.sin(np.outer(t, w))], axis=1)
        Y -= V @ (pinv @ Y)
        f, P = welch(Y, fs=1.0 / dt, nperseg=nseg, detrend="linear", axis=0)
        f, P = f[1:], P[1:]
        keep = f <= F_MAX_OUT
        m = len(w)
        out.append((0.5 * (P[keep, :m] + P[keep, m:])).T)
    R = np.concatenate(out, axis=0)
    return f[f <= F_MAX_OUT], 2.0 * dnu[:, None] * R


def _resp_job(args):
    n, dt = args
    return response(n, dt)


# ---------------------------------------------------------------- tilt tables
class Shape2:
    """Transverse (theta = 0) and longitudinal (theta = 90 deg) G-tilt PSD tables, F(f/V)/V scaling, r0 = 0.1 m at 480 nm."""

    def __init__(self, L0: float):
        self.kap = np.logspace(-4, 2.5, 500)
        kw = dict(lam=LAM_NORM, L0=L0, ns=80001, eps=ztf.ZTF_EPS)
        self.T = FM.tilt_psd(self.kap, 0.1, 1.0, 0.0, ztf.ZTF_APERTURE, **kw) * FM.ARCSEC ** 2
        self.L = FM.tilt_psd(self.kap, 0.1, 1.0, np.pi / 2, ztf.ZTF_APERTURE, **kw) * FM.ARCSEC ** 2
        self.lk = np.log(self.kap)

    def __call__(self, nu: np.ndarray, V: float, theta: float) -> np.ndarray:
        x = np.log(nu / V)
        t = np.interp(x, self.lk, self.T, left=self.T[0], right=0.0)
        l = np.interp(x, self.lk, self.L, left=self.L[0], right=0.0)
        return (np.cos(theta) ** 2 * t + np.sin(theta) ** 2 * l) / V


def hv57(h: np.ndarray, ground: bool) -> np.ndarray:
    """Hufnagel-Valley 5/7 C_n^2 [m^-2/3], h above the site [m]; ground term optional."""
    c = 0.00594 * (21 / 27) ** 2 * (1e-5 * h) ** 10 * np.exp(-h / 1000) + 2.7e-16 * np.exp(-h / 1500)
    return c + (1.7e-14 * np.exp(-h / 100) if ground else 0.0)


def profiles() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    hf = np.arange(1000.0, 20001.0, 500.0)
    jf = hv57(hf, False) * 500.0
    out = {f"single {h / 1e3:.0f} km": (np.array([h]), np.array([jf.sum()])) for h in SINGLE_H}
    out["HV-5/7 free"] = (hf, jf)
    hg = np.arange(25.0, 1000.0, 50.0)
    out["HV-5/7 full"] = (np.concatenate([hg, hf]), np.concatenate([hv57(hg, True) * 50.0, hv57(hf, True) * 500.0]))
    return out


def seeing(J: float) -> float:
    """Seeing FWHM [arcsec] at 500 nm, zenith, for an integrated C_n^2 dh = J."""
    r0 = (0.423 * (2 * np.pi / 500e-9) ** 2 * J) ** (-3 / 5)
    return 0.98 * 500e-9 / r0 * 206265


# ---------------------------------------------------------------- data
def load_passes() -> list[dict]:
    KP = {p["pass_id"]: p for p in csv.DictReader(open(D / "kernelfix_passes.csv"))}
    AP = {p["pass_id"]: p for p in csv.DictReader(open(D / "amplitude_passes.csv")) if p["cons"] == "SL"}
    CP = {p["pass_id"]: p for p in csv.DictReader(open(D / "confirmation_passes.csv"))}
    out = []
    for tag, qcsv, man, P in (
            ("expl", "data/ztf/v2_quadrants_starlink2022.csv", G.SAMPLES["Starlink 2022"][1], AP),
            ("conf", "data/ztf/v2_quadrants_starlink2022c.csv", [str(p.relative_to(ROOT)) for p in sorted(D.glob("manifest_starlink2022c*.csv"))], CP)):
        M = {(r["pass_id"], r["ccd"], r["qid"]): r for m in man for r in csv.DictReader(open(ROOT / m))}
        by = defaultdict(list)
        for q, fs in G.load(qcsv, man):
            if q["pass_id"] in P:
                by[q["pass_id"]].append((q, fs))
        for pid, L in by.items():
            vn = np.mean([float(q["vfp_n"]) for q, _ in L])
            cand = [(q, fs) for q, fs in L if np.isfinite(AT.amplitude(fs, float(q["white"]), BANDS["lo"], 2.0))]
            if not cand:
                continue
            q, fs = max(cand, key=lambda x: x[1].n_samples)
            m = M[(q["pass_id"], q["ccd"], q["qid"])]
            if tag == "conf":
                p = P[pid]
                lrate, lam, lwind, cls = float(p["lrate"]), float(p["lam"]), float(p["lwind"]), p["cls"]
            else:
                k = KP[pid]
                lrate, lam = float(k["lrate"]), float(P[pid]["lam"])
                lwind = float(k["lpred_t"]) - float(k["lx_t"])
                cls = f"{'polar' if k['polar'] == 'True' else 'incl'}-{'N' if vn > 0 else 'S'}"
            out.append(dict(pass_id=pid, sample=tag, night=P[pid]["night"], lrate=lrate, lam=lam, lwind=lwind, cls=cls,
                            fs=fs, W=float(q["white"]), jd=float(q["jd_mid"]), tle=(m["tle1"], m["tle2"])))
    return out


def add_geometry(P: list[dict]) -> list[dict]:
    keep = []
    for p in P:
        az, el, _ = K.altaz_track(*p["tle"], p["jd"] + np.arange(-2, 3) * 0.25 / 86400)
        from astropy.time import Time
        hr = Time(round(p["jd"] * 24) / 24, format="jd").datetime
        f = K.CACHE / "era5" / f"era5_{hr:%Y%m%d_%H}.npz"
        if not f.exists():
            continue
        d = np.load(f)
        prof = {k: d[k] for k in d.files}
        sp = np.hypot(prof["u"], prof["v"])
        p.update(az=float(az[2]), el=float(el[2]), X=1.0 / np.sin(np.radians(el[2])), vfp=K.footprint_velocity(az, el, 0.25, 1e4),
                 prof=prof, jet=float(sp[(prof["z_m"] > 6000) & (prof["z_m"] < 16000)].max()))
        keep.append(p)
    return keep


def layer_motion(p: dict, h: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Speed [m/s] of each layer's screen across the beam (transverse to the line of sight) and its angle to the streak."""
    z = ztf.ZTF_ALT + h
    w = np.stack([np.interp(z, p["prof"]["z_m"], p["prof"]["u"]), np.interp(z, p["prof"]["z_m"], p["prof"]["v"])], -1)
    rel = w - p["vfp"][None] * (h / 1e4)[:, None]
    a, se = np.radians(p["az"]), np.sin(np.radians(p["el"]))
    perp = lambda v: np.stack([v[..., 0] * np.cos(a) - v[..., 1] * np.sin(a), (v[..., 0] * np.sin(a) + v[..., 1] * np.cos(a)) * se], -1)
    vp, ax = perp(rel), perp(p["vfp"])
    V = np.maximum(np.hypot(vp[:, 0], vp[:, 1]), 0.3)
    th = np.arccos(np.clip(np.abs(vp @ (ax / np.hypot(*ax))) / V, 0.0, 1.0))
    return V, th


# ---------------------------------------------------------------- statistics
def masks(p: dict, f: np.ndarray) -> dict:
    from trailseer import quality as Q
    fs = p["fs"]
    base = fs.keep[:len(f)] & Q.lattice_mask(fs.f, fs.dt, fs.angle_deg)[:len(f)]
    return {b: base & (f >= lo) & (f <= hi) for b, (lo, hi) in BANDS.items()} | {"base": base}


def log_amp(P: np.ndarray, H: np.ndarray, f: np.ndarray, m: np.ndarray) -> float:
    x = np.mean(P[m] / H[m] * (f[m] / AT.F_REF) ** 2)
    return float(np.log10(x)) if x > 0 else np.nan


def stack_norm(P: np.ndarray, H: np.ndarray, f: np.ndarray, base: np.ndarray, logA: float) -> np.ndarray:
    y = np.where(base, P / H, np.nan) / 10 ** logA
    g = np.full(len(STACK_GRID), np.nan)
    ok = base & (y > 0)
    if ok.sum() >= 3:
        g = 10 ** np.interp(np.log10(STACK_GRID), np.log10(f[ok]), np.log10(y[ok]), left=np.nan, right=np.nan)
    return g


def demean(groups: np.ndarray, x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, float).copy()
    for g in np.unique(groups):
        x[groups == g] -= x[groups == g].mean()
    return x


def fe_coefs(y: np.ndarray, X: np.ndarray, nights: np.ndarray, cls: np.ndarray) -> np.ndarray:
    Z = [demean(nights, X[:, j]) for j in range(X.shape[1])]
    for c in sorted(set(cls))[1:]:
        d = demean(nights, (cls == c).astype(float))
        if np.any(d != 0):
            Z.append(d)
    ok = np.isfinite(y)
    Zm = np.column_stack(Z)[ok]
    yd = demean(nights[ok], y[ok])
    Zm = np.column_stack([demean(nights[ok], Zm[:, j]) for j in range(Zm.shape[1])])
    return np.linalg.lstsq(Zm, yd, rcond=None)[0][:X.shape[1]]


def statistics(lo: np.ndarray, hi: np.ndarray, stack: np.ndarray, ctx: dict, idx: np.ndarray | None = None) -> np.ndarray:
    """S1-S8 for per-pass log amplitudes (lo, hi bands) and normalised stack rows; idx = bootstrap pass indices."""
    if idx is None:
        idx = np.arange(len(lo))
    nights, cls, X = ctx["nights"][idx], ctx["cls"][idx], ctx["X"][idx]
    b_lo = fe_coefs(lo[idx], X, nights, cls)
    b_hi = fe_coefs(hi[idx], X, nights, cls)
    st = np.nanmedian(stack[idx], axis=0)
    sl = []
    for a, b in SLOPE_WIN:
        m = (STACK_GRID >= a) & (STACK_GRID <= b) & np.isfinite(st) & (st > 0)
        sl.append(np.polyfit(np.log10(STACK_GRID[m]), np.log10(st[m]), 1)[0])
    y = lo[idx] - ctx["lam"][idx]
    nm, jm = [], []
    for n in np.unique(nights):
        s = nights == n
        if s.sum() >= 5:
            nm.append(np.nanmedian(y[s])); jm.append(np.median(np.log10(ctx["jet"][idx][s])))
    js = np.polyfit(jm, nm, 1)[0]
    return np.array([b_lo[0], b_lo[1], b_lo[2], b_hi[0], b_hi[1], sl[0], sl[1], js])


def night_boot(ctx: dict, n_boot: int, rng) -> list[np.ndarray]:
    N = np.unique(ctx["nights"])
    rows = {n: np.where(ctx["nights"] == n)[0] for n in N}
    out = []
    for _ in range(n_boot):
        pick = rng.choice(N, len(N))
        out.append(np.concatenate([rows[n] for n in pick]))
    return out


# ---------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=8); ap.add_argument("--validate-only", action="store_true"); ap.add_argument("--plot-only", action="store_true")
    a = ap.parse_args()
    warnings.simplefilter("ignore")
    rng = np.random.default_rng(SEED)
    if a.plot_only:                     # redraw from the saved scan (consistency_scan_models.csv, consistency_scan_data.npz)
        R = [{k: (v if k == "profile" else float(v)) for k, v in r.items()} for r in csv.DictReader(open(D / "consistency_scan_models.csv"))]
        z = np.load(D / "consistency_scan_data.npz")
        ok = [r for r in R if r["see_free"] <= SEE_FREE_MAX and r["see_total"] <= SEE_TOTAL_MAX]
        plot(R, z["S"], z["C"], min(ok, key=lambda r: r["chi2"]), sorted([r for r in ok if r["F_N"] == 0], key=lambda r: r["chi2"]))
        return

    P = add_geometry(load_passes())
    print(f"passes: {len(P)} ({sum(p['sample'] == 'expl' for p in P)} exploratory, {sum(p['sample'] == 'conf' for p in P)} confirmation), "
          f"{len({p['night'] for p in P})} nights; classes {dict(sorted(defaultdict(int, {c: sum(p['cls'] == c for p in P) for c in {p['cls'] for p in P}}).items()))}", flush=True)

    with ProcessPoolExecutor(a.workers) as ex:
        resp = list(ex.map(_resp_job, [(p["fs"].n_samples if hasattr(p["fs"], "n_samples") else len(p["fs"].y), p["fs"].dt) for p in P], chunksize=4))
    for p, (f, M) in zip(P, resp):
        nf = min(len(f), int(np.sum(p["fs"].f <= F_MAX_OUT)))
        assert np.allclose(f[:nf], p["fs"].f[:nf], rtol=1e-6), "response bins differ from the data bins"
        p["f"], p["M"] = f[:nf], M[:, :nf]
        p["H"] = spectra.transfer_along_track(p["f"], p["fs"].dt, p["fs"].sigma_px)
        p["Hnu"] = spectra.transfer_along_track(NU, p["fs"].dt, p["fs"].sigma_px)
        p["mask"] = masks(p, p["f"])
    print("estimator responses computed", flush=True)

    # validation 1: white input returns its level; validation 2: f^-2 through the response vs Monte Carlo (synth on 8n grid)
    print("\nVALIDATION")
    for p in P[::87][:5]:
        fs = p["fs"]; n, dt = fs.n_samples, fs.dt
        Ew = np.ones(len(NU)) @ p["M"]
        mid = (p["f"] >= 20) & (p["f"] <= 150)
        m8 = 8 * n
        fk = np.fft.rfftfreq(m8, dt)
        S = np.zeros_like(fk); S[1:] = fk[1:] ** -2.0 * spectra.transfer_along_track(fk[1:], dt, fs.sigma_px)
        amp = np.sqrt(S / (4 * m8 * dt)) * m8          # complex Gaussian: |z|^2 has mean 2 amp^2 (synth_P/sim_psd use /2: PSD 2x nominal)
        Ps = []
        for _ in range(300):
            z = amp * (rng.standard_normal(len(fk)) + 1j * rng.standard_normal(len(fk)))
            y = np.fft.irfft(z, m8)[3 * n:4 * n]
            _, Pq, _ = spectra.psd(spectra.detrend_poly(np.arange(n) * dt, y, pipeline.DETREND_DEG), dt, pipeline.SEG_S)
            Ps.append(Pq[:len(p["f"])])
        mc = np.mean(Ps, axis=0)
        Sd = np.where(NU >= fk[1], NU ** -2.0, 0.0) * p["Hnu"]
        de = Sd @ p["M"]
        r = np.log10(de / mc)
        rr = r[(p["f"] >= 10) & (p["f"] <= 150)]
        print(f"   pass {p['pass_id']}: n {n}, dt {dt * 1e3:.3f} ms | white: E/S over 20-150 Hz {Ew[mid].min():.3f}-{Ew[mid].max():.3f} | "
              f"f^-2: log10(exact/MC) 10-150 Hz mean {rr.mean():+.4f}, max |.| {np.abs(rr).max():.4f} (MC 300 real.)")
    if a.validate_only:
        return

    # data statistics
    ctx = dict(nights=np.array([p["night"] for p in P]), cls=np.array([p["cls"] for p in P]),
               X=np.array([[p["lrate"], p["lam"], p["lwind"]] for p in P]), lam=np.array([p["lam"] for p in P]),
               jet=np.array([p["jet"] for p in P]))
    lo_d, hi_d, st_d = [], [], []
    for p in P:
        fs, nf = p["fs"], len(p["f"])
        Pw = fs.P[:nf] - p["W"]
        lo_d.append(log_amp(Pw, p["H"], p["f"], p["mask"]["lo"])); hi_d.append(log_amp(Pw, p["H"], p["f"], p["mask"]["hi"]))
        st_d.append(stack_norm(Pw, p["H"], p["f"], p["mask"]["base"], lo_d[-1]))
    lo_d, hi_d, st_d = np.array(lo_d), np.array(hi_d), np.array(st_d)
    S_data = statistics(lo_d, hi_d, st_d, ctx)
    boots = night_boot(ctx, N_BOOT, rng)
    B = []
    for idx in boots:
        c = dict(ctx); lab = []
        cnt = defaultdict(int); prev = None
        for j in idx:
            n = ctx["nights"][j]
            if n != prev:
                cnt[n] += 1; prev = n
            lab.append(f"{n}_{cnt[n]}")
        c["nights"] = np.array(lab)
        sub = {k: (v[idx] if isinstance(v, np.ndarray) and k != "nights" else v) for k, v in c.items()}
        sub["nights"] = c["nights"]
        B.append(statistics(lo_d[idx], hi_d[idx], st_d[idx], sub))
    B = np.array(B)
    C = np.cov(B.T)
    Ci = np.linalg.inv(C)
    print(f"\nDATA ({len(P)} passes; night bootstrap {N_BOOT}):")
    for nm, v, s in zip(STAT_NAMES, S_data, np.sqrt(np.diag(C))):
        print(f"   {nm:16s} {v:+.3f} ± {s:.3f}")
    print(f"   lo-band amplitudes finite: {np.isfinite(lo_d).sum()}, hi-band: {np.isfinite(hi_d).sum()}")

    # model bases per pass
    shapes = {L0: Shape2(L0) for L0 in L0S}
    PROF = profiles()
    variants = [(pn, L0) for pn in PROF for L0 in L0S]
    print(f"\nbuilding {len(variants)} swept variants x {len(P)} passes ...", flush=True)
    for p in P:
        E_sw, S25 = [], []
        geo = {pn: layer_motion(p, h) for pn, (h, c) in PROF.items()}
        for pn, L0 in variants:
            h, c = PROF[pn]
            V, th = geo[pn]
            S = np.zeros(len(NU)); s25 = 0.0
            for ci, vi, ti in zip(c, V, th):
                w = ci / J_REF * p["X"]
                S += w * shapes[L0](NU, vi, ti)
                s25 += w * shapes[L0](np.array([25.0]), vi, ti)[0]
            E_sw.append((S * p["Hnu"]) @ p["M"]); S25.append(s25)
        p["E_sw"], p["S25"] = np.array(E_sw), np.array(S25)
        p["E_N"] = np.array([(np.where(NU >= 1.0, (NU / 25.0) ** -al, 25.0 ** al) * p["Hnu"]) @ p["M"] for al in ALPHAS])
    print("bases built", flush=True)

    # scan
    rows = []
    Xa = np.array([p["X"] for p in P])
    for vi, (pn, L0) in enumerate(variants):
        Esw = np.array([p["E_sw"][vi] for p in P], dtype=object)
        s25 = np.array([p["S25"][vi] for p in P])
        h, c = PROF[pn]
        for gi, gam in enumerate(GAMMAS):
            for ai, al in enumerate(ALPHAS):
                r25 = Xa ** gam / s25
                for F in FRACS:
                    nN = 0.0 if F == 0 else F / (1 - F) / np.median(r25)
                    lo_m, hi_m, st_m = [], [], []
                    for k, p in enumerate(P):
                        Pm = p["E_sw"][vi] + nN * p["X"] ** gam * p["E_N"][ai]
                        lo_m.append(log_amp(Pm, p["H"], p["f"], p["mask"]["lo"])); hi_m.append(log_amp(Pm, p["H"], p["f"], p["mask"]["hi"]))
                        st_m.append(stack_norm(Pm, p["H"], p["f"], p["mask"]["base"], lo_m[-1]))
                    lo_m, hi_m, st_m = np.array(lo_m), np.array(hi_m), np.array(st_m)
                    okp = np.isfinite(lo_d) & np.isfinite(lo_m)
                    level = float(np.median(lo_d[okp] - lo_m[okp]))
                    S_m = statistics(lo_m, hi_m, st_m, ctx)
                    d = S_data - S_m
                    chi2 = float(d @ Ci @ d)
                    J = 10 ** level * c.sum()
                    Jfree = 10 ** level * c[h >= 1000].sum()
                    rows.append(dict(profile=pn, L0=L0, gamma=gam, alpha=al, F_N=F, chi2=round(chi2, 2), level=round(level, 3),
                                     see_free=round(seeing(Jfree), 3), see_total=round(seeing(J), 3),
                                     **{nm: round(float(v), 3) for nm, v in zip(STAT_NAMES, S_m)}))
                    if F == 0 and gi + ai > 0:
                        rows[-1]["dup"] = True          # F_N = 0 is identical for every (gamma, alpha)
        print(f"   {vi + 1}/{len(variants)} {pn} L0 {L0:.0f} m: best chi2 so far {min(r['chi2'] for r in rows):.1f}", flush=True)

    with open(D / "consistency_scan_models.csv", "w", newline="") as fh:
        keys = [k for k in rows[0] if k != "dup"]
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore"); w.writeheader(); w.writerows(r for r in rows if not r.get("dup"))
    R = [r for r in rows if not r.get("dup")]
    plaus = lambda r: r["see_free"] <= SEE_FREE_MAX and r["see_total"] <= SEE_TOTAL_MAX
    acc = [r for r in R if r["chi2"] <= CHI2_OK and plaus(r)]
    print(f"\nRESULT: {len(R)} distinct models; plausible {sum(plaus(r) for r in R)}; acceptable (chi2 <= {CHI2_OK}) and plausible: {len(acc)}")
    sw0 = sorted([r for r in R if r["F_N"] == 0], key=lambda r: r["chi2"])
    print("   best swept-only (F_N = 0) models:")
    for r in sw0[:5]:
        print(f"      {r['profile']:13s} L0 {r['L0']:4.0f} m: chi2 {r['chi2']:7.1f}, seeing free {r['see_free']:.2f}\" total {r['see_total']:.2f}\"; "
              + ", ".join(f"{nm} {r[nm]:+.2f}" for nm in STAT_NAMES))
    print("   minimum chi2 against F_N (any profile, L0, gamma, alpha; plausible only):")
    for F in FRACS:
        sub = [r for r in R if r["F_N"] == F and plaus(r)]
        if sub:
            b = min(sub, key=lambda r: r["chi2"])
            print(f"      F_N {F:.2f}: chi2 {b['chi2']:7.1f}  ({b['profile']}, L0 {b['L0']:.0f} m, gamma {b['gamma']:.0f}, alpha {b['alpha']}, see_free {b['see_free']:.2f}\")")
    if acc:
        Fs = sorted({r["F_N"] for r in acc})
        print(f"   acceptable F_N values: {Fs[0]:.2f}-{Fs[-1]:.2f}; gamma {sorted({r['gamma'] for r in acc})}; alpha {sorted({r['alpha'] for r in acc})}; "
              f"profiles {sorted({r['profile'] for r in acc})}; L0 {sorted({r['L0'] for r in acc})}")
        best = sorted(acc, key=lambda r: r["chi2"])[:8]
        print("   best acceptable models:")
        for r in best:
            print(f"      {r['profile']:13s} L0 {r['L0']:4.0f} m, gamma {r['gamma']:.0f}, alpha {r['alpha']}, F_N {r['F_N']:.2f}: chi2 {r['chi2']:.1f}, "
                  f"seeing free {r['see_free']:.2f}\"; " + ", ".join(f"{nm} {r[nm]:+.2f}" for nm in STAT_NAMES))
    np.savez(D / "consistency_scan_data.npz", S=S_data, C=C)
    sw0p = [r for r in sw0 if plaus(r)]
    print(f"   best PLAUSIBLE swept-only: {sw0p[0]['profile']}, L0 {sw0p[0]['L0']:.0f} m, chi2 {sw0p[0]['chi2']:.1f}")
    best_any = min([r for r in R if plaus(r)], key=lambda r: r['chi2'])
    plot(R, S_data, C, best_any, sw0p)


def plot(R: list[dict], S_data: np.ndarray, C: np.ndarray, best_any: dict, sw0: list[dict]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    for gam, col in zip(GAMMAS, ("#1f77b4", "#ff7f0e", "#2ca02c")):
        y = [min([r["chi2"] for r in R if r["F_N"] == F and r["gamma"] == gam and r["see_free"] <= SEE_FREE_MAX
                  and r["see_total"] <= SEE_TOTAL_MAX] or [np.nan]) for F in FRACS]
        ax[0].plot(FRACS, y, "o-", color=col, label=f"non-scaling term ∝ airmass^{gam:.0f}")
    ax[0].axhline(CHI2_OK, color="k", ls="--", lw=1, label="acceptance (95%, 8 dof)")
    ax[0].set_yscale("log"); ax[0].set_xlabel("fraction F_N of the 25 Hz power in the non-kernel-scaling term")
    ax[0].set_ylabel("minimum χ² over profile, L0, α (plausible seeing)")
    ax[0].set_yticks([15, 20, 30, 50, 100, 200, 400]); ax[0].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    ax[0].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax[0].set_title("How much non-scaling power the ZTF statistics need"); ax[0].legend(fontsize=8, loc="upper center"); ax[0].grid(alpha=0.3)
    x = np.arange(len(STAT_NAMES)); s = np.sqrt(np.diag(C))
    ax[1].errorbar(x, S_data, yerr=1.96 * s, fmt="ks", capsize=3, label="data (95%, night bootstrap)", zorder=5)
    if sw0:
        ax[1].plot(x - 0.15, [sw0[0][n] for n in STAT_NAMES], "v", color="#d62728",
                   label=f"best plausible swept-only: {sw0[0]['profile']}, L0 {sw0[0]['L0']:.0f} m (χ² {sw0[0]['chi2']:.0f})")
    b = best_any
    ax[1].plot(x + 0.15, [b[n] for n in STAT_NAMES], "o", color="#2ca02c",
               label=f"best plausible overall: {b['profile']}, L0 {b['L0']:.0f} m, F_N {b['F_N']:.2f}, γ {b['gamma']:.0f}, α {b['alpha']} (χ² {b['chi2']:.1f})")
    ax[1].set_xticks(x); ax[1].set_xticklabels(STAT_NAMES, rotation=30, ha="right", fontsize=8)
    ax[1].set_ylabel("statistic value"); ax[1].set_title("Statistics: data vs models"); ax[1].grid(alpha=0.3)
    ax[1].set_ylim(-3.8, 3.0); ax[1].legend(fontsize=7, loc="lower left")
    fig.suptitle("Forward-model consistency scan (post hoc), Starlink 2022, 435 passes, models through the real estimator", fontsize=10)
    fig.tight_layout()
    fig.savefig(ROOT / "figures/ztf_consistency_scan.png", dpi=150)
    print("figure written")


if __name__ == "__main__":
    main()
