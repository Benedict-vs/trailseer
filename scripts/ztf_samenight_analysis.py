"""Same-night Starlink control on the OneWeb nights: analysis exactly as pre-specified in
docs/prereg_samenight_starlink.md (pipeline v2 frozen; committed before the first run).

Run from the repo root:  python -u scripts/ztf_samenight_analysis.py [--workers 10]
Starlink 2022 quadrants (manifest_starlink2022.csv) go through the v2 quadrant function of ztf_v2_rerun.py (spectra
cached as framespectrum_v2_<name>.pkl); OneWeb uses data/ztf/v2_quadrants_oneweb.csv (already computed).
ERA5 profiles come from the cache, or from the public ARCO-ERA5 copy for hours not yet cached (kinematics.era5_profile).
Writes data/ztf/v2_quadrants_starlink2022.csv, v2_passes_starlink2022.csv and figures/ztf_samenight.png.
"""
import argparse
import csv
import sys
import warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import kinematics as K  # noqa: E402
import ztf_v2_rerun as V  # noqa: E402

H10 = 10e3
N_BOOT = 4000
SEED = 20261207


def to_bool(x) -> bool:
    return x is True or x == "True"


def load_quadrants(path: Path) -> list[dict]:
    out = []
    for r in csv.DictReader(open(path)):
        if r["error"] or not to_bool(r["usable"]):
            continue
        for k in ("logV", "x10", "jd_mid", "vfp_e", "vfp_n", "el", "dt", "angle"):
            r[k] = float(r[k])
        out.append(r)
    return out


def passes(Q: list[dict], min_q: int, label: str, incl: dict[str, float]) -> list[dict]:
    by = defaultdict(list)
    for r in Q:
        by[r["pass_id"]].append(r)
    out = []
    for pid, v in by.items():
        if len(v) < min_q:
            continue
        jd = float(np.mean([r["jd_mid"] for r in v]))
        vfp = np.array([np.mean([r["vfp_e"] for r in v]), np.mean([r["vfp_n"] for r in v])])
        prof = K.era5_profile(jd)
        vpred = K.effective_speed(H10, vfp, prof)                  # |w(10 km) - v_fp(10 km)|, as ztf_oneweb_wind
        out.append(dict(pass_id=pid, night=pid[:8], name=v[0]["name"], cons=label, n_quad=len(v),
                        logV=float(np.mean([r["logV"] for r in v])), x10=float(np.mean([r["x10"] for r in v])),
                        lpred=float(np.log10(vpred)), lrate=float(np.log10(np.mean([1 / r["dt"] for r in v]))),
                        el=float(np.mean([r["el"] for r in v])), polar=incl.get(v[0]["name"], 0.0) > 90, jd=jd))
    return out


def per_night(P: list[dict], sl_filter=lambda p: True, min_sl: int = 2) -> list[dict]:
    """Nights with >= 1 OneWeb and >= min_sl Starlink passes: D_obs, D_pred, D_ker (OneWeb minus Starlink, dex)."""
    out = []
    for n in sorted({p["night"] for p in P}):
        o = [p for p in P if p["night"] == n and p["cons"] == "OW"]
        s = [p for p in P if p["night"] == n and p["cons"] == "SL" and sl_filter(p)]
        if len(o) >= 1 and len(s) >= min_sl:
            m = lambda L, k: np.median([p[k] for p in L])
            out.append(dict(night=n, n_ow=len(o), n_sl=len(s), d_obs=m(o, "logV") - m(s, "logV"),
                            d_pred=m(o, "lpred") - m(s, "lpred"),
                            d_ker=np.median(np.log10([p["x10"] for p in o])) - np.median(np.log10([p["x10"] for p in s]))))
    return out


def night_boot(N: list[dict], f) -> np.ndarray:
    rng = np.random.default_rng(SEED)
    return np.array([f([N[k] for k in rng.integers(0, len(N), len(N))]) for _ in range(N_BOOT)])


def delta(N):
    return float(np.mean([x["d_obs"] - x["d_pred"] for x in N]))


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=10); a = ap.parse_args()
    warnings.simplefilter("ignore")
    # the main manifest plus the shards written during the brief parallel attempt (night-disjoint, no overlap)
    rows = [r for f in sorted((ROOT / "data/ztf").glob("manifest_starlink2022*.csv")) for r in csv.DictReader(open(f))]
    assert len({(r["pass_id"], r["ccd"], r["qid"]) for r in rows}) == len(rows), "duplicate quadrants across manifests"
    out_q = ROOT / "data/ztf/v2_quadrants_starlink2022.csv"
    if not out_q.exists():
        with ProcessPoolExecutor(a.workers) as ex:
            res = list(ex.map(V.quadrant, rows, chunksize=2))
        V.write(res, out_q)
    res = list(csv.DictReader(open(out_q)))
    ok = [r for r in res if not r["error"]]
    print(f"Starlink 2022: {len(res)} quadrants, {len(res) - len(ok)} errors, usable {sum(to_bool(r['usable']) for r in ok)}; "
          "removed by " + ", ".join(f"{c} {sum(to_bool(r[c]) for r in ok)}" for c in ("cut_lit", "cut_snr", "cut_shape", "cut_edge")))
    incl = {r["name"]: float(r["tle2"][8:16]) for r in rows if r.get("tle2")}
    SL = passes(load_quadrants(out_q), 1, "SL", incl)
    OW = passes(load_quadrants(ROOT / "data/ztf/v2_quadrants_oneweb.csv"), 2, "OW", {})
    V.write(SL, ROOT / "data/ztf/v2_passes_starlink2022.csv")
    P = SL + OW
    print(f"passes: Starlink 2022 {len(SL)} ({sum(p['polar'] for p in SL)} polar), OneWeb {len(OW)}")
    print(f"epoch check: Starlink 2022 median V {10 ** np.median([p['logV'] for p in SL]):.0f} m/s "
          f"(2019-21 sample, v2: 160 m/s); OneWeb {10 ** np.median([p['logV'] for p in OW]):.0f} m/s")

    N = per_night(P)
    q = lambda x: np.percentile(x, [2.5, 16, 84, 97.5])
    print(f"\nPRIMARY (pre-specified): {len(N)} nights with >= 1 OneWeb and >= 2 Starlink passes")
    for x in N:
        print(f"   {x['night']}: OW {x['n_ow']:2d}, SL {x['n_sl']:2d}  D_obs {x['d_obs']:+.3f}  D_pred {x['d_pred']:+.3f}  D_ker {x['d_ker']:+.3f}")
    bd = night_boot(N, delta)
    print(f"Delta = mean(D_obs - D_pred) = {delta(N):+.3f} dex; 68% [{q(bd)[1]:+.3f}, {q(bd)[2]:+.3f}], "
          f"95% [{q(bd)[0]:+.3f}, {q(bd)[3]:+.3f}]   (atmosphere at 10 km: 0; fixed in Hz: {-np.mean([x['d_pred'] for x in N]):+.3f})")
    b_same = lambda L: np.sum([x["d_obs"] for x in L]) / np.sum([x["d_ker"] for x in L])
    bb = night_boot(N, b_same)
    b_pred = np.sum([x["d_pred"] for x in N]) / np.sum([x["d_ker"] for x in N])
    print(f"same-night kernel-only b = {b_same(N):.2f}, 95% [{q(bb)[0]:.2f}, {q(bb)[3]:.2f}]; wind-aware atmospheric "
          f"expectation in b units {b_pred:.2f}; fixed in Hz 0")

    NP = per_night(P, lambda p: p["polar"], min_sl=1)
    if NP:
        bp = night_boot(NP, delta)
        print(f"polar-shell Starlink only ({len(NP)} nights, {sum(x['n_sl'] for x in NP)} passes): Delta {delta(NP):+.3f} dex, "
              f"95% [{q(bp)[0]:+.3f}, {q(bp)[3]:+.3f}]; mean D_obs {np.mean([x['d_obs'] for x in NP]):+.3f}, "
              f"D_pred {np.mean([x['d_pred'] for x in NP]):+.3f}")

    # within-night pass-level slope of log V on log V_pred (night fixed effects), night bootstrap
    nights = sorted({p["night"] for p in P})
    def slope(L):
        y = np.array([p["logV"] for p in L]); x = np.array([p["lpred"] for p in L])
        g = np.array([p["night"] for p in L])
        for n in set(g):
            m = g == n; y[m] -= y[m].mean(); x[m] -= x[m].mean()
        return float(np.sum(x * y) / np.sum(x * x))
    byn = {n: [p for p in P if p["night"] == n] for n in nights}
    rng = np.random.default_rng(SEED)
    bs = [slope([p for k in rng.integers(0, len(nights), len(nights)) for p in byn[nights[k]]]) for _ in range(N_BOOT)]
    print(f"within-night pass-level slope log V on log V_pred(10 km): {slope(P):+.2f}, 95% [{q(bs)[0]:+.2f}, {q(bs)[3]:+.2f}] "
          f"(atmosphere 1, fixed in Hz 0; N = {len(P)} passes)")

    # pixel-rate vs kernel regression, (night, satellite) cluster bootstrap
    def reg(L):
        X = np.column_stack([np.ones(len(L)), [np.log10(p["x10"]) for p in L], [p["lrate"] for p in L]])
        return np.linalg.lstsq(X, np.array([p["logV"] for p in L]), rcond=None)[0][1:]
    cl = defaultdict(list)
    for p in P:
        cl[(p["night"], p["name"])].append(p)
    C = list(cl.values())
    br = np.array([reg([p for k in rng.integers(0, len(C), len(C)) for p in C[k]]) for _ in range(2000)])
    e = reg(P)
    print(f"log V = a + b log kernel + c log pixel rate: b = {e[0]:+.2f} +/- {br[:, 0].std():.2f}, "
          f"c = {e[1]:+.2f} +/- {br[:, 1].std():.2f}   (swept: b 1, c 0; pixel-fixed: b 0, c 1); "
          f"corr(kernel, rate) = {np.corrcoef([np.log10(p['x10']) for p in P], [p['lrate'] for p in P])[0, 1]:.2f}")

    # ---------------------------------------------------------------- figure
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.8))
    a = ax[0]
    for p in P:
        c = "C1" if p["cons"] == "OW" else ("C4" if p["polar"] else "C0")
        a.scatter(10 ** p["lpred"], 10 ** p["logV"], s=10 + 5 * p["n_quad"], color=c, alpha=0.7)
    for c, l in [("C0", "Starlink 2022, 53°/70° shells"), ("C4", "Starlink 2022, polar shell"), ("C1", "OneWeb")]:
        a.scatter([], [], color=c, label=l)
    xx = np.array([20, 400]); a.plot(xx, xx * 10 ** np.median([p["logV"] - p["lpred"] for p in SL]), "k--", lw=1,
                                     label="V ∝ prediction (through Starlink median)")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=7.5)
    a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())  # minor labels (3x10^1, 4x10^1) overlapped
    a.set_xlabel("predicted |w(10 km) − v_fp(10 km)| [m/s]"); a.set_ylabel("measured V_pass [m/s]")
    a.set_title("Same nights: every pass, both constellations", fontsize=9.5)
    a = ax[1]
    for x in N:
        a.plot(x["d_pred"], x["d_obs"], "o", color="k", ms=4 + 1.5 * np.sqrt(x["n_sl"] + x["n_ow"]))
        a.annotate(x["night"][4:], (x["d_pred"], x["d_obs"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    lim = np.array([-0.6, 0.2]); a.plot(lim, lim, "C3--", lw=1.2, label="atmosphere (10 km): D_obs = D_pred")
    a.axhline(0, color="C0", lw=1.2, label="fixed in Hz: D_obs = 0")
    a.set_xlabel("D_pred(night): predicted OneWeb − Starlink [dex]"); a.set_ylabel("D_obs(night): measured [dex]")
    a.grid(alpha=0.25); a.legend(fontsize=7.5)
    a.set_title("Per night: measured vs predicted constellation difference", fontsize=9.5)
    a = ax[2]
    a.hist(bd, 60, color="0.6")
    a.axvline(delta(N), color="k", lw=1.6, label=f"Δ = {delta(N):+.3f} dex")
    a.axvline(0, color="C3", ls="--", label="atmosphere (10 km)")
    a.axvline(-np.mean([x["d_pred"] for x in N]), color="C0", ls="--", label="fixed in Hz")
    a.set_xlabel("Δ = mean over nights of (D_obs − D_pred) [dex], night bootstrap"); a.set_ylabel("count")
    a.legend(fontsize=7.5); a.set_title(f"Pre-specified primary: Δ 95% [{q(bd)[0]:+.3f}, {q(bd)[3]:+.3f}]", fontsize=9.5)
    fig.suptitle("Same-night Starlink control on the OneWeb nights (pipeline v2)", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_samenight.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
