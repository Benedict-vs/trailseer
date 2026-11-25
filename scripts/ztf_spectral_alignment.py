"""Model-free check: do stitched-pass wobble spectra align in Hz (time-fixed source) or in f / x10 (pseudo-wind)?

Run from the repo root:  python -u scripts/ztf_spectral_alignment.py   (after ztf_stitched_test.py)
Per pass: median over quadrants of the floor-subtracted PSD (P - P_control), normalised to unit power in
5-50 Hz, on a common log-frequency grid. A frozen high layer predicts P_L(f) = P_H(f/k)/k with
k = x10_L / x10_H (LOW shell sweeps faster); a source fixed in time frequency (vibration, or a layer
moving with its own wind rather than the sweep) predicts P_L(f) = P_H(f).
Calibration (scripts/ztf_injection_scaling.py and mixed injections, 2026-11-25): the median frequency is a weak
discriminator. Its slope against log x10 is 0.47 for a single swept layer, 0.16 when a 25 m/s ground layer
carries 50% of the 20 Hz power, and 0.04 at 80%. Do not compare it with 1.
Writes figures/ztf_spectral_alignment.png.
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
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
F = np.geomspace(5, 400, 40)      # Hz
LOW_KM = 450.0                    # LOW shell (orbit raising, ~350-420 km) vs operational 550 km


def pass_spectra() -> dict:
    rows = [r for r in csv.DictReader(open(ROOT / "data/ztf/stitched_quadrants.csv")) if not r["error"]]
    by = defaultdict(list)
    for r in rows:
        by[r["pass_id"]].append(r)
    out = {}
    for pid, v in by.items():
        S = []
        for r in v:
            fs = pickle.load(open(ROOT / r["dir"] / f"framespectrum_{r['name']}.pkl", "rb"))
            p = np.interp(F, fs.f[fs.keep], (fs.P - fs.P_ctrl_t)[fs.keep])
            S.append(p / np.trapezoid(p[F < 50], F[F < 50]))
        out[pid] = dict(S=np.median(S, axis=0), x10=np.mean([float(r["x10"]) for r in v]),
                        low=float(v[0]["sat_alt_km"]) < LOW_KM, n=len(v))
    return out


def main() -> None:
    warnings.simplefilter("ignore")
    P = pass_spectra()
    x = np.array([p["x10"] for p in P.values()]); low = np.array([p["low"] for p in P.values()])
    S = np.array([p["S"] for p in P.values()])
    cum = np.cumsum(S * np.gradient(F), axis=1)
    fmed = np.array([np.interp(0.5, c / c[-1], F) for c in cum])
    A = np.vstack([np.ones(len(x)), np.log10(x)]).T
    beta, res, *_ = np.linalg.lstsq(A, np.log10(fmed), rcond=None)
    se = float(np.sqrt(res[0] / (len(x) - 2) * np.linalg.inv(A.T @ A)[1, 1]))
    band = lambda a, b: np.trapezoid(S[:, (F >= a) & (F < b)], F[(F >= a) & (F < b)], axis=1)
    R = band(50, 150) / band(5, 50)
    rho, pr = spearmanr(x, R)
    SL, SH = np.median(S[low], 0), np.median(S[~low], 0)
    k = float(np.median(x[low]) / np.median(x[~low]))
    SHs = np.interp(F / k, F, SH) / k
    SHs /= np.trapezoid(SHs[F < 50], F[F < 50])
    m = (F > 8) & (F < 250)
    d_hz = float(np.sqrt(np.mean(np.log10(SL[m] / SH[m]) ** 2)))
    d_sc = float(np.sqrt(np.mean(np.log10(SL[m] / SHs[m]) ** 2)))
    print(f"{low.sum()} LOW / {(~low).sum()} HIGH passes; kernel ratio k = {k:.2f}")
    print(f"median frequency: LOW {np.median(fmed[low]):.1f} Hz, HIGH {np.median(fmed[~low]):.1f} Hz; "
          f"slope of log f_med on log x10 = {beta[1]:.2f} +/- {se:.2f} (single swept layer 0.47 by injection, time-fixed 0)")
    print(f"band ratio (50-150)/(5-50 Hz) vs x10: Spearman rho = {rho:+.2f} (p = {pr:.2f})")
    print(f"rms log mismatch LOW vs HIGH (8-250 Hz): in Hz {d_hz:.3f} dex; after pseudo-wind stretch {d_sc:.3f} dex")

    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
    for a_, ref, lab in [(ax[0], SH, "HIGH, unscaled (time-fixed source)"), (ax[1], SHs, f"HIGH stretched by k = {k:.2f} (pseudo-wind)")]:
        for s in S[~low]:
            a_.plot(F, s, color="C0", alpha=0.12, lw=0.7)
        for s in S[low]:
            a_.plot(F, s, color="C3", alpha=0.18, lw=0.7)
        a_.plot(F, SL, color="C3", lw=2.2, label=f"LOW shell median (N={low.sum()})")
        a_.plot(F, ref, "--", color="C0", lw=2.2, label=lab)
        a_.set_xscale("log"); a_.set_yscale("log"); a_.grid(True, which="both", alpha=0.25)
        a_.set_xlabel("frequency [Hz]"); a_.set_ylabel("floor-subtracted PSD, normalised to 5–50 Hz [1/Hz]")
        a_.legend(fontsize=8)
    ax[0].set_title(f"Comparison in Hz: rms mismatch {d_hz:.3f} dex", fontsize=9)
    ax[1].set_title(f"Comparison after pseudo-wind stretch: rms mismatch {d_sc:.3f} dex", fontsize=9)
    a_ = ax[2]
    a_.plot(x[~low], fmed[~low], "o", color="C0", label="HIGH shell"); a_.plot(x[low], fmed[low], "o", color="C3", label="LOW shell")
    xx = np.geomspace(x.min() * 0.95, x.max() * 1.05, 20)
    a_.plot(xx, 10 ** (beta[0] + beta[1] * np.log10(xx)), "k", lw=1.2, label=f"fit: slope {beta[1]:.2f} ± {se:.2f}")
    a_.plot(xx, np.median(fmed[~low]) * (xx / np.median(x[~low])) ** 0.47, "k--", lw=1,
            label="single swept layer: slope 0.47 (injection)")
    a_.set_xscale("log"); a_.set_yscale("log"); a_.grid(True, which="both", alpha=0.25)
    a_.xaxis.set_minor_formatter(matplotlib.ticker.FormatStrFormatter("%.0f"))
    a_.set_xlabel("pseudo-wind kernel |v_fp(10 km)| [m/s]"); a_.set_ylabel("median frequency of the wobble spectrum [Hz]")
    a_.legend(fontsize=8); a_.set_title("Spectral centroid vs sweep speed (per pass)", fontsize=9)
    fig.suptitle("ZTF stitched passes: LOW and HIGH wobble spectra compared in Hz and after the pseudo-wind stretch", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_spectral_alignment.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
