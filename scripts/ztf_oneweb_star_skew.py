"""Post hoc: is there as much star light behind the OneWeb streaks as beside them? Two measures, streak against the mean strip:
(a) rows removed as outliers (> 5 sigma, bright stars); (b) fainter stars: rows between 2.5 and 5 sigma above the running median
minus rows as far below it (stars only add light, noise and flicker are symmetric). Calibrated with synthetic streaks whose
background is a real strip thinned in density (a fraction s of the time axis carries stars, the rest pure sky noise).
A third-cumulant measure was tried first and is too noisy (kept below as rho)."""
import pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter, uniform_filter1d

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_oneweb_flicker as Z  # noqa: E402
from trailseer import spectra  # noqa: E402

warnings.simplefilter("ignore")


def k3(F: np.ndarray, r: dict, strips: np.ndarray) -> tuple:
    """Third cumulant on the streak and mean over the strips (relative flux, same outlier threshold), and the clipped-row ratio."""
    md = median_filter(F, 31, mode="nearest"); thr = 5 * 1.4826 * np.median(np.abs(F - md)); n, faint = [], []

    def one(x: np.ndarray) -> float:
        m = median_filter(x, 31, mode="nearest"); b = np.abs(x - m) > thr; n.append(b.sum()); e = (x - m) / thr * 5; e = np.convolve(np.where(b, 0, e), [.25, .5, .25], "same") * 1.63; faint.append(float(((e > 2.5)).sum() - ((e < -2.5)).sum())); y = np.where(b, m, x) / r["trend"]
        y = np.convolve(y, [.25, .5, .25], "same"); y = (y - uniform_filter1d(y, 31))[20:-20]; return float(np.mean((y - y.mean()) ** 3))
    on = one(F); off = [one(s) for s in strips]; return on, float(np.mean(off)), n[0], float(np.mean(n[1:])), faint[0], float(np.mean(faint[1:]))


def job(a: tuple):
    r, t, s, seed = a; rng = np.random.default_rng(seed); j = rng.integers(len(r["strips"])); S = np.interp(Z.FINE, Z.GRID, t["E"] + t["Rm"]); S[Z.FINE > 90] += -3.5 * np.log10(Z.FINE[Z.FINE > 90] / 90)
    x = Z.synth(t["lev"] + S + np.log10(spectra.transfer_along_track(Z.FINE, r["dt"], r["sigma_px"])), r["n"], r["dt"], rng); N = lambda: r["noise"][rng.integers(len(r["noise"]))]
    blk = np.repeat(rng.random(r["n"] // 60 + 1) < s, 60)[:r["n"]]; bg = np.where(blk, r["strips"][j], N() * np.sqrt((r["var"] - r["var_streak"]) / 13))
    return k3(r["trend"] * (1 + x) + bg + N() * np.sqrt(r["var_streak"] / 13), r, np.delete(r["strips"], j, 0))


if __name__ == "__main__":
    T, _ = Z.setup(False); R = [r for r in pickle.load(open(ROOT / "data/ztf/oneweb_flicker.pkl", "rb")) if r["pass_id"] in T]; tmpl = Z.star_template(R)
    R = [r for r in R if Z.measure(r["flux"], r, r["strips"], tmpl)["star"] <= Z.STAR_MAX]; rng = np.random.default_rng(5); rob = lambda A: np.sum(A[:, 0]) / np.sum(A[:, 1])
    w = np.array([1 / np.median(r["var"] / r["trend"] ** 2) ** 1.5 for r in R]); ww = lambda A: np.sum(w * A[:, 0]) / np.sum(w * A[:, 1]); cl = lambda A: np.sum(A[:, 2]) / np.sum(A[:, 3]); fa = lambda A: np.sum(A[:, 4]) / np.sum(A[:, 5])
    A = np.array([k3(r["flux"], r, r["strips"]) for r in R]); B = [A[rng.integers(0, len(A), len(A))] for _ in range(2000)]
    print(f"{len(R)} quadrants. Observed rho = {rob(A):.2f} (bootstrap SD {np.std([rob(b) for b in B]):.2f}); noise-weighted {ww(A):.2f}; (a) outlier rows {cl(A):.2f} (bootstrap SD {np.std([cl(b) for b in B]):.2f}); (b) faint-star excess {fa(A):.2f} (bootstrap SD {np.std([fa(b) for b in B]):.2f})")
    with ProcessPoolExecutor(8) as ex:
        for s in (0., .5, 1.):
            X = [np.array(list(ex.map(job, [(r, T[r["pass_id"]], s, 1000 * k + i) for i, r in enumerate(R)], chunksize=4))) for k in range(60)]; f = lambda g: (np.mean([g(x) for x in X]), np.std([g(x) for x in X]))
            print(f"synthetic, star density behind the streak x {s}: rho {f(rob)[0]:.2f} +- {f(rob)[1]:.2f}; noise-weighted {f(ww)[0]:.2f} +- {f(ww)[1]:.2f}; (a) {f(cl)[0]:.2f} +- {f(cl)[1]:.2f}; (b) {f(fa)[0]:.2f} +- {f(fa)[1]:.2f}", flush=True)
