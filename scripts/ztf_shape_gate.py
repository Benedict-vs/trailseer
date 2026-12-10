"""Gate for step 3 (2026-12-10): do the real wobble spectra show curvature (a knee) beyond what a featureless power law
looks like after OUR estimator? Exploratory; decides whether spectral-shape statistics can carry sweep information.

For every usable v2 quadrant (Starlink 2019-21, OneWeb, Starlink 2022) a synthetic series with the quadrant's own
dt, length, along-track transfer H(f) (sigma_px) and white level W is generated as

    S(f) = A f^-alpha H(f)  (+ white W),

passed through the same cubic detrend and Welch PSD (0.2 s Hann segments, per-segment linear detrend) as the
pipeline, with A matched to the real floor-subtracted PSD at 15-40 Hz. The ratio real / simulated is stacked per
sample. A featureless power law gives a flat ratio; a knee gives a ratio that rises then falls (or vice versa).
alpha is scanned; the best alpha per sample and the residual curvature are reported.
Writes figures/ztf_shape_gate.png and data/ztf/shape_gate.log (via stdout).
"""
import csv
import pickle
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import pipeline, spectra  # noqa: E402

SAMPLES = {
    "Starlink 2019-21": ("data/ztf/v2_quadrants_starlink.csv", ["data/ztf/manifest_stitched.csv"], "C0"),
    "Starlink 2022": ("data/ztf/v2_quadrants_starlink2022.csv",
                      sorted(str(p.relative_to(ROOT)) for p in (ROOT / "data/ztf").glob("manifest_starlink2022*.csv")), "C4"),
    "OneWeb 2022": ("data/ztf/v2_quadrants_oneweb.csv", ["data/ztf/manifest_oneweb.csv"], "C1"),
}
ALPHAS = (1.5, 5 / 3, 2.0, 2.25, 2.5, 8 / 3)
GRID = np.arange(5.0, 400.1, 5.0)          # Hz, common grid (Welch resolution ~5 Hz)
NORM = (15.0, 40.0)                        # Hz, amplitude matching band
N_REAL = 3
SEED = 20261210


def sim_psd(n: int, dt: float, alpha: float, sigma_px: float, rng) -> tuple[np.ndarray, np.ndarray]:
    """Mean Welch PSD of N_REAL detrended power-law series (unit amplitude at 1 Hz), through the pipeline estimator.
    Generated on an 8x longer grid and cut, so the FFT synthesis is not periodic over the analysed span."""
    m = 8 * n
    fk = np.fft.rfftfreq(m, dt)
    amp = np.zeros_like(fk)
    amp[1:] = np.sqrt(fk[1:] ** (-alpha) * spectra.transfer_along_track(fk[1:], dt, sigma_px) / (2 * m * dt)) * m
    Ps = []
    for _ in range(N_REAL):
        z = amp * (rng.standard_normal(len(fk)) + 1j * rng.standard_normal(len(fk)))
        y = np.fft.irfft(z, m)[3 * n:4 * n]
        t = np.arange(n) * dt
        f, P, _ = spectra.psd(spectra.detrend_poly(t, y, pipeline.DETREND_DEG), dt, pipeline.SEG_S)
        Ps.append(P)
    return f, np.mean(Ps, axis=0)


def load(qpath: str, mpaths: list[str]) -> list[tuple[dict, object]]:
    M = {(r["pass_id"], r["ccd"], r["qid"]): r for p in mpaths for r in csv.DictReader(open(ROOT / p))}
    out = []
    for q in csv.DictReader(open(ROOT / qpath)):
        if q["error"] or q["usable"] != "True":
            continue
        m = M[(q["pass_id"], q["ccd"], q["qid"])]
        fs = pickle.load(open(ROOT / m["dir"] / f"framespectrum_v2_{q['name']}.pkl", "rb"))
        out.append((q, fs))
    return out


def main() -> None:
    warnings.simplefilter("ignore")
    rng = np.random.default_rng(SEED)
    res = {}
    for lab, (qp, mp, col) in SAMPLES.items():
        Q = load(qp, mp)
        R = {a: [] for a in ALPHAS}
        real_stack = []
        for q, fs in Q:
            W = float(q["white"])
            nyq = 0.5 / fs.dt
            ok = GRID < 0.9 * nyq
            Pr = np.interp(GRID, fs.f, fs.P, right=np.nan)
            Pr[~ok] = np.nan
            nb = (GRID >= NORM[0]) & (GRID <= NORM[1])
            real_stack.append((Pr - W) / np.nanmedian((Pr - W)[nb]))
            for a in ALPHAS:
                f, Ps = sim_psd(fs.n_samples, fs.dt, a, fs.sigma_px, rng)
                Ps = np.interp(GRID, f, Ps, right=np.nan)
                A = np.nanmedian(((Pr - W) / Ps)[nb])
                R[a].append(Pr / (A * Ps + W))
        med = {a: np.nanmedian(np.array(R[a]), axis=0) for a in ALPHAS}
        n_q = {a: np.sum(np.isfinite(np.array(R[a])), axis=0) for a in ALPHAS}
        res[lab] = dict(med=med, n=n_q, col=col, nq=len(Q), stack=np.nanmedian(np.array(real_stack), axis=0))
        band = (GRID >= 10) & (GRID <= 150) & (n_q[2.0] >= 0.5 * len(Q))
        print(f"{lab}: {len(Q)} usable quadrants")
        for a in ALPHAS:
            lr = np.log10(med[a][band])
            print(f"   alpha {a:.2f}: median log10(real/sim) over 10-150 Hz: rms {np.sqrt(np.mean(lr ** 2)):.3f} dex, "
                  f"range [{lr.min():+.3f}, {lr.max():+.3f}]")
        best = min(ALPHAS, key=lambda a: np.mean(np.log10(med[a][band]) ** 2))
        lr = np.log10(med[best])
        print(f"   best alpha {best:.2f}; ratio at 10/20/40/80/150 Hz: " + ", ".join(
            f"{lr[np.argmin(np.abs(GRID - g))]:+.3f}" for g in (10, 20, 40, 80, 150)))
        st = res[lab]["stack"]
        sl = np.gradient(np.log10(np.clip(st, 1e-6, None)), np.log10(GRID))
        print("   real floor-subtracted stack, local log-log slope at 10/20/40/80/150 Hz: " + ", ".join(
            f"{sl[np.argmin(np.abs(GRID - g))]:+.2f}" for g in (10, 20, 40, 80, 150)))

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    for lab, r in res.items():
        ax[0].loglog(GRID, r["stack"], color=r["col"], lw=1.5, label=f"{lab} ({r['nq']} quadrants)")
        for a, ls in ((2.0, "-"), (5 / 3, "--"), (8 / 3, ":")):
            ax[1 if a == 2.0 else 2].semilogx(GRID, np.log10(r["med"][a]), color=r["col"], ls=ls, lw=1.4,
                                               label=f"{lab}, α = {a:.2f}")
    g = GRID[(GRID >= 10) & (GRID <= 150)]
    ax[0].loglog(g, 3 * (g / 20) ** -2.0, "k--", lw=1, label="f$^{-2}$")
    ax[0].set_xlabel("frequency [Hz]"); ax[0].set_ylabel("(P − W) / median over 15–40 Hz")
    ax[0].set_title("Real stacks, floor-subtracted (median per sample)", fontsize=9.5); ax[0].legend(fontsize=7.5)
    for a in ax[1:]:
        a.axhline(0, color="k", lw=0.8); a.axvspan(10, 150, color="0.9", zorder=0)
        a.set_xlabel("frequency [Hz]"); a.set_ylabel("log10 (real / simulated power law) [dex]")
        a.set_ylim(-0.6, 0.6); a.grid(alpha=0.3); a.legend(fontsize=7)
    ax[1].set_title("Real / featureless f$^{-2}$ through the same estimator", fontsize=9.5)
    ax[2].set_title("Real / f$^{-5/3}$ (dashed) and f$^{-8/3}$ (dotted)", fontsize=9.5)
    for a in ax:
        a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    fig.suptitle("Gate: is there a knee beyond a power law seen through the pipeline estimator? (exploratory)", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_shape_gate.png", dpi=150)
    print("figure written")


if __name__ == "__main__":
    main()
