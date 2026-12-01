"""POST HOC control: is OneWeb's lower fitted V an SNR artefact? Degrade Starlink to OneWeb SNR and refit.

OneWeb streaks are ~20x fainter (median SNR_5_50 35 vs 792), so a knee fit could slide when the centroid-noise
floor rises. Control: for each usable Starlink quadrant, add synthetic centroid noise with the shape of its own
noise control spectrum P_ctrl_t (template extraction of a synthetic straight streak, same pipeline), scaled so
the expected SNR_5_50 equals a value drawn from the OneWeb quadrant SNR distribution; recompute the Welch PSD
of the same series and refit the frozen one-layer profile on the same grid and fit mask.

Fixed before the first run (file committed before execution):
  - Starlink set: stitched_quadrants.csv rows without error and SNR_5_50 >= 10 (as in the frozen test);
  - target SNR: drawn per quadrant from OneWeb usable quadrants (stitched_quadrants_oneweb.csv, SNR >= 10);
  - noise scale c from E[SNR_new] = (SNR_old + c) / (1 + c) = T  ->  c = (SNR_old - T) / (T - 1)
    (adding noise c*P_ctrl to signal+noise P: floor becomes (1+c)*P_ctrl; valid in expectation);
  - 3 realisations (seed 20261202); after degrading, the SNR >= 10 cut and the >= 1 quadrant per pass rule
    are re-applied with the re-measured SNR;
  - headline: shift = median log V_pass(degraded) - median log V_pass(original), pass bootstrap, averaged
    over realisations; then the OneWeb contrast D_obs recomputed against degraded Starlink.
  - sanity: c = 0 must reproduce the stored logV (same series, same estimator).
Writes figures/ztf_snr_control.png and data/ztf/snr_control.csv.
"""
import csv
import dataclasses
import pickle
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
from trailseer import pipeline, spectra, ztf  # noqa: E402
from ztf_stitched_test import GRID  # noqa: E402

SEED = 20261202
N_REAL = 3
N_BOOT = 4000
SHAPE = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)


def shaped_noise(n: int, dt: float, f_ref: np.ndarray, S_ref: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Gaussian series whose one-sided PSD follows S_ref(f) [arcsec^2/Hz] (log-interpolated, flat beyond ends)."""
    w = rng.standard_normal(n)                       # unit variance: one-sided PSD 2*dt
    W = np.fft.rfft(w)
    fk = np.fft.rfftfreq(n, dt)
    S = np.exp(np.interp(fk, f_ref, np.log(S_ref)))
    return np.fft.irfft(W * np.sqrt(S / (2 * dt)), n)


def snr_of(fs) -> float:
    band = (fs.f >= 5) & (fs.f < 50)
    return float(np.median(fs.P[band] / fs.P_ctrl_t[band]))


def job(args: tuple) -> dict:
    """One quadrant, one realisation: returns re-measured SNR and refitted log V (c < 0 means: no noise added)."""
    path, target, seed = args
    warnings.simplefilter("ignore")
    fs = pickle.load(open(path, "rb"))
    snr0 = snr_of(fs)
    if target is None:
        fs2, c = fs, 0.0
    else:
        c = max(0.0, (snr0 - target) / (target - 1))
        rng = np.random.default_rng(seed)
        y = fs.y + shaped_noise(len(fs.y), fs.dt, fs.f, c * fs.P_ctrl_t, rng)
        f, P, K = spectra.psd(y, fs.dt, pipeline.SEG_S)
        fs2 = dataclasses.replace(fs, P=P, P_ctrl_t=(1 + c) * fs.P_ctrl_t)   # floor reference scales with the added noise
    nll, _ = pipeline.one_layer_profile(fs2, SHAPE, GRID)
    lv, _, _ = pipeline.logV_interval(GRID, nll)
    return dict(snr0=snr0, snr=snr_of(fs2), c=c, logV=lv)


def pass_values(rows: list[dict], key: str = "logV") -> dict[str, float]:
    by = defaultdict(list)
    for r in rows:
        if r["snr"] >= 10:
            by[r["pass_id"]].append(r[key])
    return {k: float(np.mean(v)) for k, v in by.items()}


def main() -> None:
    warnings.simplefilter("ignore")
    SL = [r for r in csv.DictReader(open(ROOT / "data/ztf/stitched_quadrants.csv"))
          if not r["error"] and float(r["snr_5_50"]) >= 10]
    OWq = [r for r in csv.DictReader(open(ROOT / "data/ztf/stitched_quadrants_oneweb.csv"))
           if not r["error"] and float(r["snr_5_50"]) >= 10]
    T_ow = np.array([float(r["snr_5_50"]) for r in OWq])
    path = lambda r: ROOT / r["dir"] / f"framespectrum_{r['name']}.pkl"
    rng = np.random.default_rng(SEED)
    jobs, meta = [], []
    for r in SL:                                      # sanity run (no noise)
        jobs.append((path(r), None, 0)); meta.append((r, -1))
    for k in range(N_REAL):
        T = rng.choice(T_ow, len(SL))
        for r, t in zip(SL, T):
            jobs.append((path(r), float(t), int(rng.integers(2 ** 31)))); meta.append((r, k))
    print(f"POST HOC SNR control: {len(SL)} Starlink quadrants x ({N_REAL} realisations + sanity); "
          f"target SNR median {np.median(T_ow):.0f} (OneWeb, {len(T_ow)} quadrants)", flush=True)
    with ProcessPoolExecutor(6) as ex:
        res = list(ex.map(job, jobs, chunksize=4))
    rows = [dict(pass_id=m[0]["pass_id"], real=m[1], stored=float(m[0]["logV"]), **x) for m, x in zip(meta, res)]
    with open(ROOT / "data/ztf/snr_control.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    san = [r for r in rows if r["real"] == -1]
    dev = np.array([r["logV"] - r["stored"] for r in san])
    print(f"sanity (no noise added): |logV - stored| max {np.abs(dev).max():.3f} dex over {len(san)} quadrants")
    base = pass_values(san)
    shifts, keep_frac, degraded = [], [], []
    for k in range(N_REAL):
        rk = [r for r in rows if r["real"] == k]
        pv = pass_values(rk)
        common = sorted(set(pv) & set(base))
        shifts.append(np.median([pv[p] for p in common]) - np.median([base[p] for p in common]))
        keep_frac.append(len(pv) / len(base))
        degraded.append(pv)
        print(f"realisation {k}: re-measured SNR median {np.median([r['snr'] for r in rk]):.0f}; "
              f"{len(pv)}/{len(base)} passes keep >= 1 usable quadrant; median log V shift {shifts[-1]:+.3f} dex")
    # pass bootstrap of the realisation-averaged per-pass shift
    common = sorted(set.intersection(*[set(d) for d in degraded]) & set(base))
    dpp = np.array([np.mean([d[p] for d in degraded]) - base[p] for p in common])
    bs = [np.median(dpp[np.random.default_rng(SEED + i).integers(0, len(dpp), len(dpp))]) for i in range(N_BOOT)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"HEADLINE: median per-pass shift from SNR degradation = {np.median(dpp):+.3f} dex, 95% [{lo:+.3f}, {hi:+.3f}] "
          f"({len(common)} passes); OneWeb - Starlink observed D_obs = -0.193 dex for comparison")

    ow = [float(p["logV"]) for p in csv.DictReader(open(ROOT / "data/ztf/stitched_passes_oneweb.csv")) if int(p["n_quad"]) >= 2]
    d_deg = [np.median(ow) - np.median(list(d.values())) for d in degraded]
    print(f"D_obs against SNR-matched Starlink: {np.mean(d_deg):+.3f} dex (realisations {', '.join(f'{x:+.3f}' for x in d_deg)})")

    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    a = ax[0]
    sn0 = np.array([r["snr0"] for r in rows if r["real"] == 0]); sn1 = np.array([r["snr"] for r in rows if r["real"] == 0])
    bins = np.geomspace(5, 5e3, 40)
    a.hist(sn0, bins, alpha=0.5, label="Starlink, original"); a.hist(sn1, bins, alpha=0.5, label="Starlink, degraded (realisation 0)")
    a.hist(T_ow, bins, histtype="step", color="C1", lw=1.8, label="OneWeb (target)")
    a.axvline(10, color="k", ls="--", lw=0.8, label="usable cut")
    a.set_xscale("log"); a.set_xlabel("SNR_5_50 per quadrant"); a.set_ylabel("quadrants"); a.legend(fontsize=8)
    a.set_title("SNR matching", fontsize=9)
    a = ax[1]
    a.scatter([10 ** base[p] for p in common], [10 ** (base[p] + x) for p, x in zip(common, dpp)], s=18, color="C0",
              label="Starlink pass: degraded vs original (mean of realisations)")
    xx = np.array([40, 400]); a.plot(xx, xx, "k-", lw=1, label="no shift")
    a.plot(xx, xx * 10 ** -0.193, "C1--", lw=1.2, label="shift seen in OneWeb vs Starlink (-0.19 dex)")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=8)
    a.set_xlabel("fitted V_pass, original [m/s]"); a.set_ylabel("fitted V_pass, at OneWeb SNR [m/s]")
    a.set_title(f"Shift from SNR alone: {np.median(dpp):+.3f} dex, 95% [{lo:+.3f}, {hi:+.3f}]", fontsize=9)
    fig.suptitle("POST HOC control: Starlink spectra degraded to OneWeb SNR and refitted (ZTF)", fontsize=10)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_snr_control.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
