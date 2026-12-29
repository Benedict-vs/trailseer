"""ZTF header clock against navigation satellites: the pre-registered test (docs/prereg_gnss_clock.md).

Run from the repo root:  python -u scripts/ztf_gnss_clock_test.py new --workers 12     (once, after the download is complete)
                         python -u scripts/ztf_gnss_clock_test.py seen                 (rehearsal: the three images measured before)
"""
import argparse
import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ztf_gnss_measure as M  # noqa: E402

SEEN = [("trailseer_check/data/ztf/20220405142269_f455_c13_q1", "E02"), ("trailseer/data/ztf/20220610460463_f696_c10_q4", "C36"),
        ("trailseer/data/ztf/20220610460463_f696_c10_q1", "C36")]
SEEN_NIGHTS = {d.split('/')[-1][:8] for d, _ in SEEN}
DETECT, ACROSS_MAX, INJ_SD_MAX, INJ_MED_MAX, FLOOR = 5.0, 2.0, 0.100, 0.030, 0.015
N_BOOT, SEED = 10000, 20261230


def one(a: tuple[Path, str]) -> dict:
    try:
        return dict(M.analyse(*a), error="")
    except Exception as e:
        return dict(dir=a[0].name, night=a[0].name[:8], sat=a[1], error=f"{type(e).__name__}: {e}")


def usable(R: list[dict]) -> list[dict]:
    """One entry per usable end: value corrected for nothing, error = injection scatter with a floor."""
    out = []
    for r in R:
        if r["error"] or not r["peak"] > DETECT * r["noise"] or abs(r["across"]) > ACROSS_MAX:
            continue
        for e in ("start", "stop"):
            if np.isfinite(r[e]) and r[f"{e}_injsd"] <= INJ_SD_MAX and abs(r[f"{e}_injmed"]) <= INJ_MED_MAX:
                out.append(dict(night=r["night"], sat=r["sat"], dir=r["dir"], end=e, v=r[e], s=float(np.hypot(r[f"{e}_injsd"], FLOOR))))
    return out


def night_values(U: list[dict]) -> list[tuple[str, float, float, int]]:
    out = []
    for n in sorted({u["night"] for u in U}):
        v = [u for u in U if u["night"] == n]; w = np.array([1 / u["s"] ** 2 for u in v])
        out.append((n, float(np.sum(w * [u["v"] for u in v]) / w.sum()), float(w.sum() ** -0.5), len(v)))
    return out


def extra_scatter(v: np.ndarray, s: np.ndarray) -> tuple[float, float, float, float]:
    """Weighted mean, its chi2 p-value for no extra scatter, ML extra scatter and the mean with that scatter."""
    w = 1 / s ** 2; m0 = np.sum(w * v) / w.sum(); p = float(chi2.sf(np.sum(w * (v - m0) ** 2), len(v) - 1))
    def nll(t):
        w = 1 / (s ** 2 + t ** 2); m = np.sum(w * v) / w.sum(); return 0.5 * np.sum(w * (v - m) ** 2) - 0.5 * np.sum(np.log(w)) + 0.5 * np.log(w.sum())
    t = float(minimize_scalar(nll, bounds=(0, 1), method="bounded", options=dict(xatol=1e-5)).x); w = 1 / (s ** 2 + t ** 2)
    return float(m0), p, t, float(np.sum(w * v) / w.sum())


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("sample", choices=("new", "seen")); ap.add_argument("--workers", type=int, default=12); a = ap.parse_args()
    if a.sample == "seen":
        items = [(M.BASE / d, s) for d, s in SEEN]
    else:
        items = [(ROOT / r["dir"], r["sat"]) for r in csv.DictReader(open(ROOT / "data/ztf/manifest_gnss.csv"))]
    with ProcessPoolExecutor(a.workers) as ex:
        R = list(ex.map(one, items))
    keys = sorted({k for r in R for k in r})
    with open(ROOT / f"data/ztf/gnss_clock_{a.sample}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(R)
    for r in R:
        print(f"{r['dir']} {r['sat']}: " + (r["error"] or f"peak/noise {r['peak'] / r['noise']:.0f}, across {r['across']:+.2f}\", start {r['start']:+.3f} (inj {r['start_injmed']:+.3f}, {r['start_injsd']:.3f}), "
              f"stop {r['stop']:+.3f} (inj {r['stop_injmed']:+.3f}, {r['stop_injsd']:.3f})"))
    U = usable(R)
    if a.sample == "new":        # nights whose clock value was already seen: shown, but not part of the test
        for n, v, s, k in night_values([u for u in U if u["night"] in SEEN_NIGHTS]):
            print(f"\nnight seen before, not in the test: {n}: {v:+.3f} +- {s:.3f} s ({k} ends)", end="")
        U = [u for u in U if u["night"] not in SEEN_NIGHTS]
    N = night_values(U)
    print(f"\n\n{len(R)} images, {len({u['dir'] for u in U})} with a usable end, {len(U)} usable ends, {len(N)} nights")
    for n, v, s, k in N:
        print(f"   {n}: {v:+.3f} +- {s:.3f} s ({k} ends)")
    if len(N) < 2:
        print("VOID: fewer than 2 nights"); return
    v, s = np.array([x[1] for x in N]), np.array([x[2] for x in N])
    m0, p, t, m = extra_scatter(v, s)
    rng = np.random.default_rng(SEED); b = []
    for _ in range(N_BOOT):
        i = rng.integers(0, len(v), len(v)); w = 1 / (s[i] ** 2 + t ** 2); b.append(np.sum(w * v[i]) / w.sum())
    lo, hi = np.percentile(b, [2.5, 97.5])
    print(f"mean header offset (trail minus header) {m:+.3f} s, 95% [{lo:+.3f}, {hi:+.3f}] (night bootstrap)")
    print(f"night-to-night: chi2 p = {p:.3g}, extra scatter {t * 1e3:.0f} ms")
    d = []
    for e in ("start", "stop"):
        k = [u for u in U if u["end"] == e]; w = np.array([1 / (u["s"] ** 2 + t ** 2) for u in k]); d.append((np.sum(w * [u["v"] for u in k]) / w.sum(), w.sum() ** -0.5))
    print(f"opening {d[0][0]:+.3f} +- {d[0][1]:.3f}, closing {d[1][0]:+.3f} +- {d[1][1]:.3f} s")
    ac = [r["across"] for r in R if not r["error"] and r["peak"] > DETECT * r["noise"]]
    print(f"across the motion: {len(ac)} trails, median {np.median(ac):+.2f}\", robust scatter {1.4826 * np.median(np.abs(ac - np.median(ac))):.2f}\", |offset| > 0.5\" in {np.sum(np.abs(ac) > 0.5)}")
    if len(N) < 8:
        print("VOID: fewer than 8 nights with a usable end")
    else:
        print("VERDICT 1:", "HEADER TIMES ARE LATE" if hi < 0 else "HEADER TIMES ARE EARLY" if lo > 0 else "NO OFFSET SHOWN")
        print("VERDICT 2:", "THE OFFSET VARIES FROM NIGHT TO NIGHT" if p < 0.01 else "NO NIGHT-TO-NIGHT VARIATION SHOWN")
    fig, ax = plt.subplots(figsize=(11, 4.8), constrained_layout=True)
    for e, c, x in (("start", "#2a6f97", -0.12), ("stop", "#c8553d", 0.12)):
        k = [u for u in U if u["end"] == e]; ns = [n[0] for n in N]
        ax.errorbar([ns.index(u["night"]) + x for u in k], [u["v"] for u in k], [u["s"] for u in k], fmt="o", ms=4, color=c, label="shutter opens" if e == "start" else "shutter closes")
    ax.axhspan(lo, hi, color="0.85", zorder=0); ax.axhline(0, color="k", lw=0.8); ax.set_xticks(range(len(N)), [f"{n[0][4:6]}-{n[0][6:]}" for n in N], rotation=60)
    ax.set(xlabel="night of 2022", ylabel="satellite time minus header time [s]"); ax.legend(frameon=False, ncol=2, loc="upper right")
    ax.set_title(f"ZTF header times against navigation satellites: {m:+.3f} s, 95% [{lo:+.3f}, {hi:+.3f}]", loc="left")
    fig.savefig(ROOT / f"data/ztf/gnss_clock_{a.sample}.png", dpi=150)


if __name__ == "__main__":
    main()
