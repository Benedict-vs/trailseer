"""Wobble amplitude at fixed frequency: sweep vs fixed in Hz. Implements docs/spec_amplitude_test.md (frozen
exploratory specification, committed before this script). Cached v2 spectra only; writes
data/ztf/amplitude_passes.csv and figures/ztf_amplitude_test.png.
"""
import csv
import sys
import warnings
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import quality as Q, spectra  # noqa: E402
import ztf_kernel_fix as KF  # noqa: E402
import ztf_shape_gate as G  # noqa: E402

F_REF = 25.0
N_BOOT = 4000
SEED = 20261211


def amplitude(fs, W: float, band: tuple[float, float], alpha: float) -> float:
    """log10 of the floor-subtracted, transfer-corrected PSD scaled to F_REF with the local f^-alpha law."""
    m = fs.keep & Q.lattice_mask(fs.f, fs.dt, fs.angle_deg) & (fs.f >= band[0]) & (fs.f <= band[1])
    if m.sum() < 3:
        return np.nan
    H = spectra.transfer_along_track(fs.f[m], fs.dt, fs.sigma_px)
    x = np.mean((fs.P[m] - W) / H * (fs.f[m] / F_REF) ** alpha)
    return float(np.log10(x)) if x > 0 else np.nan


def passes(band: tuple[float, float] = (15.0, 45.0), alpha: float = 2.0) -> list[dict]:
    KP = {p["pass_id"]: p for p in csv.DictReader(open(ROOT / "data/ztf/kernelfix_passes.csv")) if p["cons"] in ("SL", "OW")}
    by = defaultdict(list)
    for lab in ("Starlink 2022", "OneWeb 2022"):
        qp, mp, _ = G.SAMPLES[lab]
        for q, fs in G.load(qp, mp):
            if q["pass_id"] in KP:
                by[q["pass_id"]].append((amplitude(fs, float(q["white"]), band, alpha), np.log10(fs.sigma_px),
                                         np.log10(float(q["snr_v2"]))))
    out = []
    for pid, v in by.items():
        a = np.array([x[0] for x in v])
        if not np.isfinite(a).any():
            continue
        p = KP[pid]
        out.append(dict(pass_id=pid, night=p["night"], name=p["name"], cons=p["cons"], n_quad=len(v),
                        logA=float(np.nanmean(a)), lsig=float(np.mean([x[1] for x in v])),
                        lsnr=float(np.mean([x[2] for x in v])), lam=float(-np.log10(np.sin(np.radians(float(p["el"]))))),
                        lpred=float(p["lpred_t"]), el=float(p["el"])))
    return out


def per_night(P: list[dict]) -> list[dict]:
    out = []
    for n in sorted({p["night"] for p in P}):
        o = [p for p in P if p["night"] == n and p["cons"] == "OW"]
        s = [p for p in P if p["night"] == n and p["cons"] == "SL"]
        if len(o) >= 1 and len(s) >= 2:
            d = lambda k: float(np.median([p[k] for p in o]) - np.median([p[k] for p in s]))
            out.append(dict(night=n, n_ow=len(o), n_sl=len(s), d_amp=d("logA"), d_am=d("lam"), d_pred=d("lpred")))
    return out


def primary(N: list[dict], alpha: float, rng) -> dict:
    d = np.array([x["d_amp"] - x["d_am"] - (alpha - 1) * x["d_pred"] for x in N])
    se = d.std(ddof=1) / np.sqrt(len(d)); tq = stats.t.ppf(0.975, len(d) - 1) * se
    fixed = -np.mean([x["d_am"] + (alpha - 1) * x["d_pred"] for x in N])
    unswept = -np.mean([(alpha - 1) * x["d_pred"] for x in N])
    bd = np.array([np.mean(d[rng.integers(0, len(d), len(d))]) for _ in range(N_BOOT)])
    p = lambda v: float(2 * stats.t.sf(abs(d.mean() - v) / se, len(d) - 1))
    return dict(delta=float(d.mean()), t_lo=d.mean() - tq, t_hi=d.mean() + tq, b_lo=np.percentile(bd, 2.5),
                b_hi=np.percentile(bd, 97.5), fixed=fixed, unswept=unswept, p_swept=p(0.0), p_fixed=p(fixed),
                p_unswept=p(unswept), per=d)


def fe_reg(L: list[dict], cols: list[str]) -> np.ndarray:
    y, *X = KF.demean(L, [[p["logA"] for p in L]] + [[p[c] for p in L] for c in cols])
    return np.linalg.lstsq(np.column_stack(X), y, rcond=None)[0]


def cluster_boot(L: list[dict], cols: list[str], rng) -> tuple[np.ndarray, np.ndarray]:
    cl = defaultdict(list)
    for p in L:
        cl[(p["night"], p["name"])].append(p)
    C = list(cl.values())
    br = np.array([fe_reg([p for k in rng.integers(0, len(C), len(C)) for p in C[k]], cols) for _ in range(2000)])
    return fe_reg(L, cols), br.std(axis=0)


def main() -> None:
    warnings.simplefilter("ignore")
    rng = np.random.default_rng(SEED)
    P = passes()
    with open(ROOT / "data/ztf/amplitude_passes.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(P[0])); w.writeheader(); w.writerows(P)
    sl = [p for p in P if p["cons"] == "SL"]; ow = [p for p in P if p["cons"] == "OW"]
    print(f"passes with an amplitude: Starlink 2022 {len(sl)}, OneWeb {len(ow)}")
    print(f"median log A(25 Hz) [arcsec^2/Hz]: Starlink {np.median([p['logA'] for p in sl]):+.3f}, "
          f"OneWeb {np.median([p['logA'] for p in ow]):+.3f}")

    N = per_night(P)
    r = primary(N, 2.0, rng)
    print(f"\nPRIMARY: {len(N)} nights")
    for x, d in zip(N, r["per"]):
        print(f"   {x['night']}: OW {x['n_ow']}, SL {x['n_sl']:2d}  D_amp {x['d_amp']:+.3f}  D_am {x['d_am']:+.3f}  "
              f"D_pred {x['d_pred']:+.3f}  -> D_amp - D_am - D_pred {d:+.3f}")
    print(f"Delta_amp = {r['delta']:+.3f} dex; t 95% [{r['t_lo']:+.3f}, {r['t_hi']:+.3f}]; night bootstrap 95% "
          f"[{r['b_lo']:+.3f}, {r['b_hi']:+.3f}]")
    print(f"   hypotheses: swept 0 (p = {r['p_swept']:.3f}); unswept atmosphere {r['unswept']:+.3f} (p = {r['p_unswept']:.3f}); "
          f"fixed in Hz {r['fixed']:+.3f} (p = {r['p_fixed']:.3f})")

    print("\nSECONDARY: within-night log A = bV lpred_t + bam log airmass + bsig log sigma_px + night "
          "((night, satellite) cluster bootstrap SD; swept (1, 1, 5/3), unswept (0, 1, 5/3), fixed (0, 0, 0))")
    cols = ["lpred", "lam", "lsig"]
    for lab, L in (("all same-night", P), ("Starlink 2022 only", sl)):
        e, s = cluster_boot(L, cols, rng)
        print(f"   {lab:19s}: bV {e[0]:+.2f} +/- {s[0]:.2f}, bam {e[1]:+.2f} +/- {s[1]:.2f}, bsig {e[2]:+.2f} +/- {s[2]:.2f}")

    print("\nSENSITIVITY:")
    e, s = cluster_boot(sl, ["lsnr"], rng)
    print(f"   Starlink 2022 within-night slope of log A on log SNR_v2: {e[0]:+.2f} +/- {s[0]:.2f} (physically 0)")
    r10 = primary(per_night(passes(band=(10.0, 45.0))), 2.0, rng)
    print(f"   band 10-45 Hz: Delta_amp {r10['delta']:+.3f}, t 95% [{r10['t_lo']:+.3f}, {r10['t_hi']:+.3f}]; "
          f"fixed {r10['fixed']:+.3f}, unswept {r10['unswept']:+.3f}")
    a53 = 5 / 3
    r53 = primary(per_night(passes(alpha=a53)), a53, rng)
    print(f"   alpha 5/3: Delta_amp {r53['delta']:+.3f}, t 95% [{r53['t_lo']:+.3f}, {r53['t_hi']:+.3f}]; "
          f"fixed {r53['fixed']:+.3f}, unswept {r53['unswept']:+.3f}")

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.9))
    a = ax[0]
    x = np.arange(len(N))
    a.plot(x, [n["d_amp"] for n in N], "ko", ms=7, label="measured D_amp (OneWeb − Starlink)")
    a.plot(x, [n["d_am"] + n["d_pred"] for n in N], "s", color="C3", mfc="none", ms=8, label="swept (10 km, wind-aware)")
    a.plot(x, [n["d_am"] for n in N], "^", color="C2", mfc="none", ms=8, label="atmosphere, not swept")
    a.axhline(0, color="C0", lw=1.2, label="fixed in Hz")
    a.set_xticks(x); a.set_xticklabels([f"{n['night'][4:6]}-{n['night'][6:]}\n{n['n_ow']} OW" for n in N], fontsize=8)
    a.set_ylabel("OneWeb − Starlink log10 amplitude at 25 Hz [dex]"); a.grid(alpha=0.3)
    a.set_ylim(-0.75, 0.4); a.legend(fontsize=7.5, loc="lower center", ncol=2)   # upper-right legend hid the 10-19 point
    a.set_title(f"Per night: Δ_amp = {r['delta']:+.3f}, t 95% [{r['t_lo']:+.2f}, {r['t_hi']:+.2f}]", fontsize=9.5)
    for k, (col, lab, j) in enumerate((("lpred", "log10 V_pred(10 km), transverse", 1), ("lam", "log10 airmass", 2))):
        a = ax[j]
        others = [c for c in cols if c != col]
        y, xx, *Z = KF.demean(P, [[p["logA"] for p in P], [p[col] for p in P]] + [[p[c] for p in P] for c in others])
        Zm = np.column_stack(Z)
        y = y - Zm @ np.linalg.lstsq(Zm, y, rcond=None)[0]
        xx = xx - Zm @ np.linalg.lstsq(Zm, xx, rcond=None)[0]
        cons = np.array([p["cons"] for p in P])
        for cc, c in (("SL", "C4"), ("OW", "C1")):
            a.scatter(xx[cons == cc], y[cons == cc], s=12, color=c, alpha=0.7, label="Starlink 2022" if cc == "SL" else "OneWeb")
        xs = np.array([xx.min(), xx.max()])
        b = float(np.sum(xx * y) / np.sum(xx * xx))
        a.plot(xs, b * xs, "k-", lw=1.2, label=f"partial slope {b:+.2f}")
        a.plot(xs, xs, "r--", lw=1, label="slope 1 (swept / airmass)")
        a.set_xlabel(f"{lab}, partial (night FE, other covariates removed) [dex]")
        a.set_ylabel("log10 A, partial [dex]"); a.grid(alpha=0.3); a.legend(fontsize=7.5)
        a.set_title(f"Within-night amplitude vs {'sweep prediction' if j == 1 else 'airmass'}", fontsize=9.5)
    fig.suptitle("Wobble amplitude at 25 Hz: swept vs fixed in Hz (exploratory, spec frozen 2026-12-11)", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_amplitude_test.png", dpi=150)
    print("figure written")


if __name__ == "__main__":
    main()
