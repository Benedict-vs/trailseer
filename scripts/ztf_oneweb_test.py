"""Pre-registered OneWeb vs Starlink knee test (docs/prereg_oneweb_test.md). Written before any OneWeb spectrum.

Run from the repo root, after
  ztf_fetch_crossings.py --tag oneweb  and  ztf_stitched_test.py --manifest data/ztf/manifest_oneweb.csv --tag _oneweb
  python -u scripts/ztf_oneweb_test.py
Inputs: data/ztf/stitched_passes.csv (41 Starlink passes, unchanged), data/ztf/stitched_passes_oneweb.csv and the
per-quadrant tables/spectra. OneWeb passes need >= 2 usable quadrants (SNR_5_50 >= 10 is applied upstream).
Primary: b = [med log V(OW) - med log V(SL)] / [med log x10(OW) - med log x10(SL)], pass bootstrap (4000).
Verdict: 'knee follows the sweep (atmospheric)' if 95% lower bound > 0.5; 'knee fixed in Hz (instrument)' if
95% upper bound < 0.5; else 'inconclusive'.
Secondary: (1) normalised floor-subtracted PSD ratio OW/SL (8-150 Hz) vs the LayerShape prediction for the
measured kernel ratio and vs 1; (2) median frequency of the spectrum (weak: single-layer slope 0.47).
Writes figures/ztf_oneweb_test.png.
"""
import csv
import pickle
import sys
import warnings
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import spectra, ztf  # noqa: E402

SHAPE = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
F = np.geomspace(8, 150, 40)          # Hz; above ~150 Hz Starlink spectra are floor-limited, OneWeb sooner
N_BOOT = 4000


def passes(path: Path, min_quads: int) -> list[dict]:
    out = []
    for p in csv.DictReader(open(path)):
        if int(p["n_quad"]) >= min_quads:
            out.append(dict(pid=p["pass_id"], y=float(p["logV"]), x=np.log10(float(p["x10"])), n=int(p["n_quad"])))
    return out


def pass_spectra(quad_csv: Path, keep: set) -> np.ndarray:
    by = defaultdict(list)
    for r in csv.DictReader(open(quad_csv)):
        if r["error"] or float(r["snr_5_50"]) < 10 or r["pass_id"] not in keep:
            continue
        fs = pickle.load(open(ROOT / r["dir"] / f"framespectrum_{r['name']}.pkl", "rb"))
        p = np.interp(F, fs.f[fs.keep], (fs.P - fs.P_ctrl_t)[fs.keep])
        by[r["pass_id"]].append(p / np.trapezoid(p[F < 50], F[F < 50]))
    return np.array([np.median(v, 0) for v in by.values()])


def main() -> None:
    warnings.simplefilter("ignore")
    SL = passes(ROOT / "data/ztf/stitched_passes.csv", 1)
    OW = passes(ROOT / "data/ztf/stitched_passes_oneweb.csv", 2)
    print(f"Starlink passes: {len(SL)}; OneWeb passes (>= 2 quadrants): {len(OW)}")
    ys, xs = np.array([p["y"] for p in SL]), np.array([p["x"] for p in SL])
    yo, xo = np.array([p["y"] for p in OW]), np.array([p["x"] for p in OW])
    b = (np.median(yo) - np.median(ys)) / (np.median(xo) - np.median(xs))
    rng = np.random.default_rng(20261125)
    bs = []
    for _ in range(N_BOOT):
        i, j = rng.integers(0, len(SL), len(SL)), rng.integers(0, len(OW), len(OW))
        dx = np.median(xo[j]) - np.median(xs[i])
        bs.append((np.median(yo[j]) - np.median(ys[i])) / dx)
    bs = np.array(bs)
    lo95, lo68, hi68, hi95 = np.percentile(bs, [2.5, 16, 84, 97.5])
    print(f"kernel: median x10 Starlink {10 ** np.median(xs):.0f} m/s, OneWeb {10 ** np.median(xo):.0f} m/s "
          f"(ratio {10 ** (np.median(xs) - np.median(xo)):.2f})")
    print(f"V: median Starlink {10 ** np.median(ys):.0f} m/s, OneWeb {10 ** np.median(yo):.0f} m/s")
    print(f"PRIMARY b = {b:.2f}; 68% [{lo68:.2f}, {hi68:.2f}]; 95% [{lo95:.2f}, {hi95:.2f}]")
    verdict = ("knee follows the sweep (atmospheric)" if lo95 > 0.5 else
               "knee fixed in Hz (instrument)" if hi95 < 0.5 else "inconclusive")
    print(f"VERDICT (pre-registered): {verdict}")

    # secondary 1: model-free spectral ratio
    S_sl = pass_spectra(ROOT / "data/ztf/stitched_quadrants.csv", {p["pid"] for p in SL})
    S_ow = pass_spectra(ROOT / "data/ztf/stitched_quadrants_oneweb.csv", {p["pid"] for p in OW})
    ratio = np.median(S_ow, 0) / np.median(S_sl, 0)
    rb = np.array([np.median(S_ow[rng.integers(0, len(S_ow), len(S_ow))], 0) /
                   np.median(S_sl[rng.integers(0, len(S_sl), len(S_sl))], 0) for _ in range(2000)])
    k = 10 ** (np.median(xo) - np.median(xs))
    V0 = 10 ** np.median(ys)
    norm = lambda P: P / np.trapezoid(P[F < 50], F[F < 50])
    pred = norm(SHAPE(F, V0 * k)) / norm(SHAPE(F, V0))
    hi = (F >= 20) & (F < 60)
    print(f"secondary 1: OW/SL normalised PSD at 20-60 Hz: data {np.median(ratio[hi]):.2f}, single swept layer "
          f"{np.median(pred[hi]):.2f}, fixed in Hz 1.00")
    cum = lambda S: np.array([np.interp(0.5, c / c[-1], F) for c in np.cumsum(S * np.gradient(F), 1)])
    print(f"secondary 2: median frequency Starlink {np.median(cum(S_sl)):.1f} Hz, OneWeb {np.median(cum(S_ow)):.1f} Hz")

    fig, ax = plt.subplots(1, 3, figsize=(18, 5.4))
    a = ax[0]
    a.scatter(10 ** xs, 10 ** ys, s=14 + 8 * np.array([p["n"] for p in SL]), color="C0", label=f"Starlink ({len(SL)})")
    a.scatter(10 ** xo, 10 ** yo, s=14 + 8 * np.array([p["n"] for p in OW]), color="C1", label=f"OneWeb ({len(OW)})")
    xx = np.geomspace(min(10 ** xo.min(), 10 ** xs.min()) * 0.9, max(10 ** xo.max(), 10 ** xs.max()) * 1.1, 10)
    a.plot(xx, V0 * xx / 10 ** np.median(xs), "k--", lw=1, label="knee follows sweep (b = 1)")
    a.plot(xx, np.full_like(xx, V0), color="0.5", lw=1, label="knee fixed in Hz (b = 0)")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=8)
    a.set_xlabel("pseudo-wind kernel |v_fp(10 km)| [m/s]"); a.set_ylabel("V_pass [m/s]")
    a.set_title("Per-pass fitted speed vs sweep speed", fontsize=9)
    a = ax[1]
    a.fill_between(F, *np.percentile(rb, [16, 84], axis=0), color="k", alpha=0.15, label="bootstrap 68%")
    a.plot(F, ratio, "k", lw=1.6, label="data: median OneWeb / median Starlink")
    a.plot(F, pred, "C3", lw=1.4, label=f"single swept layer (kernel ratio {k:.2f})")
    a.axhline(1, color="C0", lw=1.2, label="fixed in Hz")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=8)
    a.set_xlabel("frequency [Hz]"); a.set_ylabel("normalised PSD ratio")
    a.set_title("Model-free: does the spectrum shift down for the slower sweep?", fontsize=9)
    a = ax[2]
    a.hist(bs, bins=60, color="0.6")
    for v, c, l in [(b, "k", f"b = {b:.2f}"), (1, "C3", "atmosphere"), (0, "C0", "instrument"), (0.5, "0.3", "decision line")]:
        a.axvline(v, color=c, lw=1.4 if v == b else 1, ls="-" if v == b else "--", label=l)
    a.axvspan(lo95, hi95, color="k", alpha=0.08, label="95% interval")
    a.set_xlabel("b (pass bootstrap)"); a.set_ylabel("count"); a.legend(fontsize=8)
    a.set_title(f"Pre-registered verdict: {verdict}", fontsize=9)
    fig.suptitle("ZTF: does the wobble knee follow the satellite's sweep speed? (OneWeb ~1200 km vs Starlink ~550 km)", fontsize=10)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_oneweb_test.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
