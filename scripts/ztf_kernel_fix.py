"""Re-run the kernel-dependent statistics with the line-of-sight-transverse kernel (bug fix of 2026-12-10).

Bug: x10 and the ERA5 prediction V_pred(10 km) used the HORIZONTAL piercing-point velocity |w - v_fp|; frozen flow
needs its component transverse to the line of sight (`kinematics.los_transverse`; along-azimuth part x sin el).
Nothing else changes: same v2 quadrants and passes (data/ztf/v2_quadrants_*.csv), same estimators. Az/el are
recomputed from the same TLEs at each quadrant's mid time (they were not stored).

Reported side by side (old horizontal | new transverse):
  1. headline b, v2 OneWeb vs Starlink 2019-21 (pass bootstrap)
  2. same-night primary Delta (night bootstrap as pre-specified, plus a t-interval: 7 nights are too few for a
     percentile bootstrap), same-night kernel-only b, polar shell
  3. within-night slope of log V on log V_pred(10 km) (night fixed effects, night bootstrap)
  4. log V on log kernel + log pixel rate ((night, satellite) cluster bootstrap)
Post hoc (labelled in the output): 3 with log SNR_v2 as covariate; log V on log pixel rate + log sin(el)
(swept: (+b, -b); pixel-fixed: (+1, 0); fixed in Hz: (0, 0)).
Writes data/ztf/kernelfix_passes.csv and figures/ztf_kernel_fix.png.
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
from trailseer import kinematics as K, ztf  # noqa: E402
import ztf_samenight_analysis as SN  # noqa: E402

H10 = 10e3
N_BOOT = 4000
SEED = 20261210
SAMPLES = {  # tag: (quadrant csv, manifests, constellation label, min usable quadrants per pass)
    "starlink": ("data/ztf/v2_quadrants_starlink.csv", ["data/ztf/manifest_stitched.csv"], "SL19", 1),
    "oneweb": ("data/ztf/v2_quadrants_oneweb.csv", ["data/ztf/manifest_oneweb.csv"], "OW", 2),
    "starlink2022": ("data/ztf/v2_quadrants_starlink2022.csv",
                     sorted(str(p.relative_to(ROOT)) for p in (ROOT / "data/ztf").glob("manifest_starlink2022*.csv")),
                     "SL", 1),
}


def quadrant_geometry(q: dict, m: dict) -> dict:
    """Az/el, piercing-point velocity and both kernels at the quadrant's mid time (same TLE as the v2 run)."""
    jd = float(q["jd_mid"])
    tle = (m["tle1"], m["tle2"]) if m.get("tle1") else K.tle_near(K.norad_id(q["name"]), jd)
    az, el, _ = K.altaz_track(*tle, jd + np.arange(-2, 3) * 0.25 / 86400)
    vfp = K.footprint_velocity(az, el, 0.25, H10)
    omega = float(m["rate_px_s"]) * ztf.ZTF_PIXSCALE / 206265.0           # rad/s, from the streak itself
    return dict(az=float(az[2]), el=float(el[2]), vfp=vfp, x_h=float(np.hypot(*vfp)),
                x_t=K.los_transverse(vfp, float(az[2]), float(el[2])),
                x_omega=omega * H10 / np.sin(np.radians(float(el[2]))))   # independent check of x_t


def build(tag: str) -> list[dict]:
    qpath, mpaths, cons, min_q = SAMPLES[tag]
    M = {(r["pass_id"], r["ccd"], r["qid"]): r for p in mpaths for r in csv.DictReader(open(ROOT / p))}
    by = defaultdict(list)
    for q in csv.DictReader(open(ROOT / qpath)):
        if q["error"] or not SN.to_bool(q["usable"]):
            continue
        by[q["pass_id"]].append((q, quadrant_geometry(q, M[(q["pass_id"], q["ccd"], q["qid"])])))
    incl = {r["name"]: float(r["tle2"][8:16]) for p in mpaths for r in csv.DictReader(open(ROOT / p)) if r.get("tle2")}
    out = []
    for pid, v in by.items():
        if len(v) < min_q:
            continue
        Q, G = zip(*v)
        jd = float(np.mean([float(q["jd_mid"]) for q in Q]))
        vfp = np.mean([g["vfp"] for g in G], axis=0)
        az = float(np.degrees(np.angle(np.mean(np.exp(1j * np.radians([g["az"] for g in G]))))) % 360)
        el = float(np.mean([g["el"] for g in G]))
        prof = K.era5_profile(jd)
        out.append(dict(pass_id=pid, night=pid[:8], name=Q[0]["name"], cons=cons, n_quad=len(Q), jd=jd, az=az, el=el,
                        logV=float(np.mean([float(q["logV"]) for q in Q])),
                        lsnr=float(np.mean(np.log10([float(q["snr_v2"]) for q in Q]))),
                        lrate=float(np.log10(np.mean([1 / float(q["dt"]) for q in Q]))),
                        x_h=float(np.mean([g["x_h"] for g in G])), x_t=float(np.mean([g["x_t"] for g in G])),
                        x_omega=float(np.mean([g["x_omega"] for g in G])),
                        lpred_h=float(np.log10(K.effective_speed(H10, vfp, prof))),
                        lpred_t=float(np.log10(K.effective_speed(H10, vfp, prof, los=(az, el)))),
                        polar=incl.get(Q[0]["name"], 0.0) > 90))
    return out


def with_kernel(P: list[dict], k: str) -> list[dict]:
    """Copy with the keys the same-night functions read (x10, lpred) set to kernel variant k ('h' or 't')."""
    return [dict(p, x10=p[f"x_{k}"], lpred=p[f"lpred_{k}"]) for p in P]


def b_headline(S: list[dict], O: list[dict], k: str, rng) -> tuple[float, float, float]:
    f = lambda s, o: ((np.median([p["logV"] for p in o]) - np.median([p["logV"] for p in s]))
                      / (np.median(np.log10([p[f"x_{k}"] for p in o])) - np.median(np.log10([p[f"x_{k}"] for p in s]))))
    bs = [f([S[i] for i in rng.integers(0, len(S), len(S))], [O[i] for i in rng.integers(0, len(O), len(O))])
          for _ in range(N_BOOT)]
    return f(S, O), *np.percentile(bs, [2.5, 97.5])


def demean(P: list[dict], cols: list[np.ndarray]) -> list[np.ndarray]:
    g = np.array([p["night"] for p in P]); out = []
    for c in cols:
        c = np.array(c, float).copy()
        for n in set(g):
            c[g == n] -= c[g == n].mean()
        out.append(c)
    return out


def within_night(P: list[dict], xkey: str, covars: tuple[str, ...] = ()) -> float:
    """Slope of log V on xkey with night fixed effects (and optional covariates)."""
    y, *X = demean(P, [[p["logV"] for p in P], [p[xkey] for p in P]] + [[p[c] for p in P] for c in covars])
    return float(np.linalg.lstsq(np.column_stack(X), y, rcond=None)[0][0])


def night_boot_passes(P: list[dict], f, rng) -> np.ndarray:
    nights = sorted({p["night"] for p in P}); byn = {n: [p for p in P if p["night"] == n] for n in nights}
    return np.array([f([p for k in rng.integers(0, len(nights), len(nights)) for p in byn[nights[k]]])
                     for _ in range(N_BOOT)])


def cluster_reg(P: list[dict], cols: list[str], rng) -> tuple[np.ndarray, np.ndarray]:
    def reg(L):
        X = np.column_stack([np.ones(len(L))] + [[p[c] for p in L] for c in cols])
        return np.linalg.lstsq(X, np.array([p["logV"] for p in L]), rcond=None)[0][1:]
    cl = defaultdict(list)
    for p in P:
        cl[(p["night"], p["name"])].append(p)
    C = list(cl.values())
    br = np.array([reg([p for k in rng.integers(0, len(C), len(C)) for p in C[k]]) for _ in range(2000)])
    return reg(P), br.std(axis=0)


def main() -> None:
    warnings.simplefilter("ignore")
    P = {tag: build(tag) for tag in SAMPLES}
    allp = [p for v in P.values() for p in v]
    for p in allp:
        p["lx_h"], p["lx_t"] = np.log10(p["x_h"]), np.log10(p["x_t"])
        p["lsin"] = np.log10(np.sin(np.radians(p["el"])))
    keys = list(allp[0])
    with open(ROOT / "data/ztf/kernelfix_passes.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(allp)

    r = np.array([p["x_t"] / p["x_omega"] for p in allp])
    print(f"passes: " + ", ".join(f"{t} {len(v)}" for t, v in P.items()))
    print(f"check: transverse kernel / (omega h / sin el) median {np.median(r):.3f}, 5-95% "
          f"[{np.percentile(r, 5):.3f}, {np.percentile(r, 95):.3f}]  (should be ~1)")
    for t, v in P.items():
        q = np.array([p["x_h"] / p["x_t"] for p in v])
        print(f"   {t}: horizontal / transverse kernel median {np.median(q):.2f} [{np.percentile(q, 10):.2f}, "
              f"{np.percentile(q, 90):.2f}]; corr(log x_h, log x_t) = "
              f"{np.corrcoef([p['lx_h'] for p in v], [p['lx_t'] for p in v])[0, 1]:+.2f}")

    rng = np.random.default_rng(SEED)
    print("\n1. headline b, v2 OneWeb vs Starlink 2019-21 (pass bootstrap 95%):")
    for k, lab in (("h", "old horizontal"), ("t", "new transverse")):
        b, lo, hi = b_headline(P["starlink"], P["oneweb"], k, rng)
        kr = 10 ** (np.median([p[f"lx_{k}"] for p in P["starlink"]]) - np.median([p[f"lx_{k}"] for p in P["oneweb"]]))
        print(f"   {lab:15s}: b = {b:.2f} [{lo:.2f}, {hi:.2f}]; kernel ratio SL/OW {kr:.2f}")

    SNP = P["starlink2022"] + P["oneweb"]
    print("\n2. same-night (Starlink 2022 + OneWeb), primary Delta = mean over nights of (D_obs - D_pred):")
    for k, lab in (("h", "old horizontal"), ("t", "new transverse")):
        N = SN.per_night(with_kernel(SNP, k))
        d = np.array([x["d_obs"] - x["d_pred"] for x in N])
        bd = np.array([np.mean(d[rng.integers(0, len(d), len(d))]) for _ in range(N_BOOT)])
        tq = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
        fixed = -np.mean([x["d_pred"] for x in N])
        p_fixed = 2 * stats.t.sf(abs(d.mean() - fixed) / (d.std(ddof=1) / np.sqrt(len(d))), len(d) - 1)
        b_same = np.sum([x["d_obs"] for x in N]) / np.sum([x["d_ker"] for x in N])
        b_pred = np.sum([x["d_pred"] for x in N]) / np.sum([x["d_ker"] for x in N])
        print(f"   {lab:15s}: {len(N)} nights; Delta {d.mean():+.3f}; bootstrap 95% [{np.percentile(bd, 2.5):+.3f}, "
              f"{np.percentile(bd, 97.5):+.3f}]; t 95% [{d.mean() - tq:+.3f}, {d.mean() + tq:+.3f}]; fixed in Hz "
              f"{fixed:+.3f} (t-test p = {p_fixed:.3f}); kernel-only b {b_same:.2f} (wind-aware atmosphere {b_pred:.2f})")
        for x in N:
            print(f"      {x['night']}: OW {x['n_ow']}, SL {x['n_sl']:2d}  D_obs {x['d_obs']:+.3f}  D_pred {x['d_pred']:+.3f}"
                  f"  D_ker {x['d_ker']:+.3f}")
        NPo = SN.per_night(with_kernel(SNP, k), lambda p: p["polar"], min_sl=1)
        dp = np.array([x["d_obs"] - x["d_pred"] for x in NPo])
        bp = np.array([np.mean(dp[rng.integers(0, len(dp), len(dp))]) for _ in range(N_BOOT)])
        print(f"      polar shell ({len(NPo)} nights): Delta {dp.mean():+.3f}, bootstrap 95% "
              f"[{np.percentile(bp, 2.5):+.3f}, {np.percentile(bp, 97.5):+.3f}]")

    print("\n3. within-night slope of log V on log V_pred(10 km) (night FE, night bootstrap 95%; atmosphere 1, fixed 0):")
    for k, lab in (("h", "old horizontal"), ("t", "new transverse")):
        for cov, tagc in (((), ""), (("lsnr",), "  [post hoc: + log SNR]")):
            f = lambda L: within_night(L, f"lpred_{k}", cov)
            bs = night_boot_passes(SNP, f, rng)
            print(f"   {lab:15s}: {f(SNP):+.2f} [{np.percentile(bs, 2.5):+.2f}, {np.percentile(bs, 97.5):+.2f}]{tagc}")
        sl = [p for p in SNP if p["cons"] == "SL"]
        f = lambda L: within_night(L, f"lpred_{k}")
        bs = night_boot_passes(sl, f, rng)
        print(f"   {'':15s}  Starlink 2022 only: {f(sl):+.2f} [{np.percentile(bs, 2.5):+.2f}, {np.percentile(bs, 97.5):+.2f}]")

    print("\n4. regressions on the same-night sample ((night, satellite) cluster bootstrap SD):")
    for k, lab in (("h", "old horizontal"), ("t", "new transverse")):
        e, s = cluster_reg(SNP, [f"lx_{k}", "lrate"], rng)
        print(f"   {lab:15s}: log V = a + b log kernel + c log rate: b = {e[0]:+.2f} +/- {s[0]:.2f}, c = {e[1]:+.2f} +/- "
              f"{s[1]:.2f}; corr(kernel, rate) = {np.corrcoef([p[f'lx_{k}'] for p in SNP], [p['lrate'] for p in SNP])[0, 1]:+.2f}")
    e, s = cluster_reg(SNP, ["lrate", "lsin"], rng)
    print(f"   [post hoc] log V = a + p log rate + q log sin(el): p = {e[0]:+.2f} +/- {s[0]:.2f}, q = {e[1]:+.2f} +/- "
          f"{s[1]:.2f}   (swept: (+b, -b); pixel-fixed: (+1, 0); fixed in Hz: (0, 0))")
    e, s = cluster_reg(SNP, ["lrate", "lsin", "lsnr"], rng)
    print(f"   [post hoc] + log SNR: p = {e[0]:+.2f} +/- {s[0]:.2f}, q = {e[1]:+.2f} +/- {s[1]:.2f}, "
          f"SNR {e[2]:+.2f} +/- {s[2]:.2f}")

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    for t, c in (("starlink", "C0"), ("starlink2022", "C4"), ("oneweb", "C1")):
        v = P[t]
        ax[0].scatter([p["x_t"] for p in v], [p["x_h"] for p in v], s=12, color=c, alpha=0.7, label=t)
    xx = np.array([30, 400]); ax[0].plot(xx, xx, "k--", lw=1, label="equal")
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].legend(fontsize=8)
    for axis in (ax[0].xaxis, ax[0].yaxis):   # default minor labels (3x10^1, 4x10^1) overlap on short log axes
        axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax[0].set_xlabel("transverse kernel |v_fp(10 km)|⊥LOS [m/s]"); ax[0].set_ylabel("old horizontal kernel [m/s]")
    ax[0].set_title("Kernel: old (horizontal) vs corrected (transverse)", fontsize=9.5)
    for i, (k, lab) in enumerate((("h", "old horizontal V_pred"), ("t", "transverse V_pred"))):
        a = ax[i + 1]
        y, x = demean(SNP, [[p["logV"] for p in SNP], [p[f"lpred_{k}"] for p in SNP]])
        cons = np.array([p["cons"] for p in SNP])
        for cc, col in (("SL", "C4"), ("OW", "C1")):
            a.scatter(x[cons == cc], y[cons == cc], s=12, color=col, alpha=0.7, label="Starlink 2022" if cc == "SL" else "OneWeb")
        xs = np.array([x.min(), x.max()]); a.plot(xs, xs, "r--", lw=1, label="slope 1 (atmosphere)")
        a.plot(xs, within_night(SNP, f"lpred_{k}") * xs, "k-", lw=1.2, label=f"fit {within_night(SNP, f'lpred_{k}'):+.2f}")
        a.set_xlabel(f"log10 {lab}, night mean removed [dex]"); a.set_ylabel("log10 V, night mean removed [dex]")
        a.set_title(f"Same nights, within-night: {lab}", fontsize=9.5); a.grid(alpha=0.3); a.legend(fontsize=8)
    fig.suptitle("Kernel bug fix (2026-12-10): line-of-sight-transverse sweep speed", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_kernel_fix.png", dpi=150)
    print("figure written")


if __name__ == "__main__":
    main()
