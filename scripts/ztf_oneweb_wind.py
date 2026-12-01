"""POST HOC (not pre-registered): does the OneWeb/Starlink speed difference match the ERA5 wind-aware prediction?

Motivation: the frozen OneWeb test (ztf_oneweb_test.py) compares fitted V against the sweep kernel
x10 = |v_fp(10 km)| only. OneWeb passes come from Oct 2022 nights, Starlink from 2019-2021, so a different
jet-level wind could move the comparison either way. Here the atmospheric expectation includes the wind:
    V_pred(h) = |w(h) - v_fp(h)|,  v_fp(h) = v_fp(10 km) * h / 10 km
(pierce-point velocity is linear in layer height for a fixed line-of-sight rate; valid for h << range).

Fixed BEFORE the first run (this file is committed before it is executed):
  - selection identical to the frozen test: Starlink passes with >= 1 usable quadrant, OneWeb with >= 2;
    reads whatever is in the pass tables, so it reruns unchanged once W2 is added;
  - headline height h = 10 km above the site (the existing kernel reference); other heights are a
    sensitivity curve only, never a chosen result;
  - statistic in log differences (no quotient, which blows up if the wind-aware contrast is small):
        D_obs  = med log V(OW)      - med log V(SL)
        D_pred = med log V_pred(OW) - med log V_pred(SL)
        atmosphere at 10 km: D_obs - D_pred = 0;  fixed in Hz: D_obs = 0;
  - night-block bootstrap (OneWeb has only ~6 nights, so intervals are coarse);
  - within-sample slopes of log V on log V_pred(10 km) are reported separately per constellation, never
    pooled (a pooled fit would mostly measure the between-constellation offset).
ERA5 profiles are read from data/cache/era5 (filled by ztf_stitched_test.py); nothing is downloaded.
Writes figures/ztf_oneweb_wind.png.
"""
import csv
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import kinematics as K, ztf  # noqa: E402

H10 = 10e3                                    # m above site: headline layer (fixed before running)
H_GRID = np.array([1, 2, 3, 5, 7, 10, 12, 14, 16]) * 1e3   # m above site: sensitivity only
N_BOOT = 4000
SEED = 20261201


def load(path: Path, min_quads: int) -> list[dict]:
    out = []
    for p in csv.DictReader(open(path)):
        if int(p["n_quad"]) < min_quads:
            continue
        prof = K.era5_profile(float(p["jd"]))
        vfp10 = np.array([float(p["vfp_e"]), float(p["vfp_n"])])
        vpred = np.array([K.effective_speed(h, vfp10 * h / H10, prof) for h in H_GRID])
        z = ztf.ZTF_ALT + H_GRID
        wind = np.hypot(np.interp(z, prof["z_m"], prof["u"]), np.interp(z, prof["z_m"], prof["v"]))
        out.append(dict(pid=p["pass_id"], night=p["night"], y=float(p["logV"]), x10=float(p["x10"]),
                        lpred=np.log10(vpred), wind=wind, n=int(p["n_quad"])))
    return out


def stats(S: list[dict], O: list[dict]) -> tuple[float, np.ndarray, float]:
    """D_obs, D_pred(h) over H_GRID, D_kernel (all in dex, OneWeb minus Starlink)."""
    med = lambda L, k: np.median([p[k] for p in L], axis=0)
    d_obs = med(O, "y") - med(S, "y")
    d_pred = med(O, "lpred") - med(S, "lpred")
    d_ker = np.median(np.log10([p["x10"] for p in O])) - np.median(np.log10([p["x10"] for p in S]))
    return d_obs, d_pred, d_ker


def by_night(L: list[dict]) -> list[list[dict]]:
    d: dict[str, list[dict]] = {}
    for p in L:
        d.setdefault(p["night"], []).append(p)
    return list(d.values())


def within_slope(L: list[dict], i10: int) -> tuple[float, float, float]:
    """OLS slope of log V on log V_pred(10 km) with its standard error, and Pearson r."""
    x = np.array([p["lpred"][i10] for p in L]); y = np.array([p["y"] for p in L])
    A = np.vstack([np.ones_like(x), x]).T
    beta, res, *_ = np.linalg.lstsq(A, y, rcond=None)
    s = np.sqrt(res[0] / (len(y) - 2)) if len(res) else np.nan
    return beta[1], s * np.sqrt(np.linalg.inv(A.T @ A)[1, 1]), np.corrcoef(x, y)[0, 1]


def main() -> None:
    warnings.simplefilter("ignore")
    S = load(ROOT / "data/ztf/stitched_passes.csv", 1)
    O = load(ROOT / "data/ztf/stitched_passes_oneweb.csv", 2)
    i10 = int(np.argmin(np.abs(H_GRID - H10)))
    print(f"POST HOC. Starlink {len(S)} passes / {len(by_night(S))} nights; OneWeb {len(O)} passes / {len(by_night(O))} nights")

    # the lever: how much does the wind change the predicted contrast?
    w10 = lambda L: np.median([p["wind"][i10] for p in L])
    print(f"ERA5 |w(10 km)| median: Starlink {w10(S):.0f} m/s, OneWeb {w10(O):.0f} m/s")
    d_obs, d_pred, d_ker = stats(S, O)
    print(f"kernel-only predicted ratio OW/SL: {10 ** d_ker:.2f};  wind-aware (10 km): {10 ** d_pred[i10]:.2f};  "
          f"observed: {10 ** d_obs:.2f}")

    rng = np.random.default_rng(SEED)
    NS, NO = by_night(S), by_night(O)
    B = []
    for _ in range(N_BOOT):
        s = [p for k in rng.integers(0, len(NS), len(NS)) for p in NS[k]]
        o = [p for k in rng.integers(0, len(NO), len(NO)) for p in NO[k]]
        B.append(stats(s, o))
    bo = np.array([b[0] for b in B]); bp = np.array([b[1] for b in B]); bk = np.array([b[2] for b in B])
    diff = bo - bp[:, i10]
    q = lambda a: np.percentile(a, [2.5, 16, 84, 97.5])
    print(f"D_obs = {d_obs:+.3f} dex; 95% [{q(bo)[0]:+.3f}, {q(bo)[3]:+.3f}]   (fixed in Hz: 0)")
    print(f"D_pred(10 km) = {d_pred[i10]:+.3f} dex; 95% [{q(bp[:, i10])[0]:+.3f}, {q(bp[:, i10])[3]:+.3f}]")
    print(f"HEADLINE D_obs - D_pred(10 km) = {d_obs - d_pred[i10]:+.3f} dex; 68% [{q(diff)[1]:+.3f}, {q(diff)[2]:+.3f}]; "
          f"95% [{q(diff)[0]:+.3f}, {q(diff)[3]:+.3f}]   (atmosphere at 10 km: 0)")
    print(f"descriptive fraction D_obs/D_pred(10 km) = {d_obs / d_pred[i10]:.2f} (kernel-only analogue: {d_obs / d_ker:.2f})")
    print("sensitivity (not a result): D_pred(h) by height above site [dex]:  " +
          "  ".join(f"{h / 1e3:.0f} km {v:+.2f}" for h, v in zip(H_GRID, d_pred)))
    for name, L in [("Starlink", S), ("OneWeb", O)]:
        b, se, r = within_slope(L, i10)
        print(f"within {name}: slope log V on log V_pred(10 km) = {b:+.2f} +/- {se:.2f}, r = {r:+.2f} (N = {len(L)})")

    # ---------------------------------------------------------------- figure
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.4))
    a = ax[0]
    hk = H_GRID / 1e3
    for L, c, lab in [(S, "C0", "Starlink nights"), (O, "C1", "OneWeb nights")]:
        W = np.array([p["wind"] for p in L])
        a.fill_betweenx(hk, *np.percentile(W, [16, 84], 0), color=c, alpha=0.2)
        a.plot(np.median(W, 0), hk, color=c, lw=1.8, label=f"{lab}: ERA5 |w| (median, 16-84%)")
        a.plot(np.median([p["x10"] for p in L]) * hk / 10, hk, color=c, ls="--", lw=1.2,
               label=f"{lab}: median |v_fp(h)|")
    a.set_xlabel("speed [m/s]"); a.set_ylabel("height above site [km]"); a.grid(alpha=0.25); a.legend(fontsize=7.5)
    a.set_title("The lever: wind vs sweep speed by height", fontsize=9)

    a = ax[1]
    a.fill_between(hk, *np.percentile(bp, [16, 84], 0), color="C3", alpha=0.18)
    a.plot(hk, d_pred, "C3", lw=1.8, label="atmosphere: wind-aware D_pred(h) (night bootstrap 68%)")
    a.axhspan(*q(bo)[1:3], color="k", alpha=0.15, label=f"observed D_obs (68%)")
    a.axhline(d_obs, color="k", lw=1.6)
    a.axhline(d_ker, color="C3", ls=":", lw=1.2, label="atmosphere, kernel only (no wind)")
    a.axhline(0, color="C0", lw=1.2, label="fixed in Hz")
    a.axvline(H10 / 1e3, color="0.4", ls="--", lw=0.8, label="headline height (fixed in advance)")
    a.set_xlabel("layer height above site [km]"); a.set_ylabel("log10 median V ratio OneWeb / Starlink [dex]")
    a.grid(alpha=0.25); a.legend(fontsize=7.5)
    a.set_title("Observed vs predicted speed contrast (post hoc)", fontsize=9)

    a = ax[2]
    for L, c, lab in [(S, "C0", "Starlink"), (O, "C1", "OneWeb")]:
        a.scatter([10 ** p["lpred"][i10] for p in L], [10 ** p["y"] for p in L], s=14 + 8 * np.array([p["n"] for p in L]),
                  color=c, label=f"{lab} ({len(L)})")
    xx = np.geomspace(10, 400, 10)
    V0 = 10 ** np.median([p["y"] for p in S]); P0 = 10 ** np.median([p["lpred"][i10] for p in S])
    a.plot(xx, V0 * xx / P0, "k--", lw=1, label="V proportional to V_pred (through Starlink medians)")
    a.axhline(V0, color="0.5", lw=1, label="fixed in Hz")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=7.5)
    a.set_xlabel("ERA5 + SGP4 prediction |w(10 km) - v_fp(10 km)| [m/s]"); a.set_ylabel("fitted V_pass [m/s]")
    a.set_title("Per pass: fitted speed vs ERA5 + SGP4 prediction", fontsize=9)
    fig.suptitle("POST HOC: OneWeb vs Starlink knee speed with the ERA5 wind included (ZTF)", fontsize=10)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_oneweb_wind.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
