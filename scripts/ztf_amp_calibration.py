"""Expected amplitude-regression coefficients for each hypothesis, from synthetic series pushed through the real
amplitude estimator (`ztf_amplitude_test.amplitude`) at the real geometry of the same-night sample: each quadrant's
dt, length, cross-track sigma, white level, artefact/lattice masks; passes keep their night, class and covariates.

Truth (log10 A at 25 Hz, plus a constant and a per-pass seeing scatter matched to the data's residual scatter):
  swept          lpred + lam + 5/3 lsig    -> (rate 1, airmass 2, wind 1, sigma 5/3)
  pixel-locked   lrate + lam + 5/3 lsig    -> (1, 1, 0, 5/3)    pattern fixed along the streak, scaled by seeing
  unswept        lam + 5/3 lsig            -> (0, 1, 0, 5/3)    star-like atmosphere
  fixed in Hz    0                         -> (0, 0, 0, 0)      instrument
Regression as in the confirmation spec: log A on [lrate, lam, lwind, lsig] with night and satellite-class fixed effects.
Reports the mean and SD of each coefficient over N_REAL realisations (the SD is the expected sampling error for a
sample of this size and geometry). Also the confirmation primary T = b_airmass + b_wind (swept 3, pixel-locked 1, unswept 1, fixed 0).
Writes data/ztf/amp_calibration.log via stdout.
"""
import csv
import sys
import types
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import pipeline, spectra  # noqa: E402
import ztf_amplitude_test as AT  # noqa: E402
import ztf_kernel_fix as KF  # noqa: E402
import ztf_shape_gate as G  # noqa: E402

N_REAL = 20
SEED = 20261212
COLS = ["lrate", "lam", "lwind", "lsig"]
HYP = {"swept": (1, 2, 1, 5 / 3), "pixel-locked": (1, 1, 0, 5 / 3), "unswept": (0, 1, 0, 5 / 3), "fixed in Hz": (0, 0, 0, 0)}


def synth_P(fs, W: float, logA: float, rng) -> np.ndarray:
    """Welch PSD of one synthetic series: A (f/25)^-2 H(f) + white W, through detrend + psd at the quadrant's dt, n."""
    n, dt = fs.n_samples, fs.dt
    m = 8 * n
    fk = np.fft.rfftfreq(m, dt)
    S = np.zeros_like(fk)
    S[1:] = 10 ** logA * (fk[1:] / AT.F_REF) ** -2 * spectra.transfer_along_track(fk[1:], dt, fs.sigma_px)
    z = np.sqrt(S / (2 * m * dt)) * m * (rng.standard_normal(len(fk)) + 1j * rng.standard_normal(len(fk)))
    y = np.fft.irfft(z, m)[3 * n:4 * n] + rng.standard_normal(n) * np.sqrt(W / (2 * dt))
    t = np.arange(n) * dt
    _, P, _ = spectra.psd(spectra.detrend_poly(t, y, pipeline.DETREND_DEG), dt, pipeline.SEG_S)
    return P


def fit(L: list[dict], key: str = "logA") -> np.ndarray:
    y, *X = KF.demean(L, [[p[key] for p in L]] + [[p[c] for p in L] for c in COLS])
    cl = sorted({p["cls"] for p in L})[1:]
    X += [d for d in KF.demean(L, [[float(p["cls"] == c) for p in L] for c in cl]) if np.any(d != 0)]
    X = np.column_stack(X)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    return b[:len(COLS)], y - X @ b


def main() -> None:
    warnings.simplefilter("ignore")
    rng = np.random.default_rng(SEED)
    KP = {p["pass_id"]: p for p in csv.DictReader(open(ROOT / "data/ztf/kernelfix_passes.csv"))}
    AP = {p["pass_id"]: p for p in csv.DictReader(open(ROOT / "data/ztf/amplitude_passes.csv"))}
    vn = defaultdict(list); quads = defaultdict(list)
    for lab in ("Starlink 2022", "OneWeb 2022"):
        qp, mp, _ = G.SAMPLES[lab]
        for q, fs in G.load(qp, mp):
            if q["pass_id"] in AP:
                quads[q["pass_id"]].append((fs, float(q["white"])))
                vn[q["pass_id"]].append(float(q["vfp_n"]))
    P = []
    for pid, a in AP.items():
        k = KP[pid]
        p = dict(pass_id=pid, night=a["night"], name=a["name"], logA=float(a["logA"]), lam=float(a["lam"]),
                 lsig=float(a["lsig"]), lrate=float(k["lrate"]), lpred=float(k["lpred_t"]))
        p["lwind"] = p["lpred"] - float(k["lx_t"])
        p["cls"] = f"{a['cons']}-{'polar' if k['polar'] == 'True' else 'incl'}-{'N' if np.mean(vn[pid]) > 0 else 'S'}"
        P.append(p)
    b_data, res = fit(P)
    s_res = float(res.std())
    print(f"{len(P)} passes, {len({p['night'] for p in P})} nights; data fit (rate, airmass, wind, sigma) = "
          + ", ".join(f"{v:+.2f}" for v in b_data) + f"; residual sd {s_res:.3f} dex")

    for h, truth in HYP.items():
        B = []
        for _ in range(N_REAL):
            S = []
            for p in P:
                lt = -4.0 + sum(c * p[k] for c, k in zip(truth, COLS)) + rng.normal(0, s_res)
                la = []
                for fs, W in quads[p["pass_id"]]:
                    Psyn = synth_P(fs, W, lt, rng)
                    fake = types.SimpleNamespace(f=fs.f, P=Psyn, keep=fs.keep, dt=fs.dt, angle_deg=fs.angle_deg,
                                                 sigma_px=fs.sigma_px)
                    la.append(AT.amplitude(fake, W, (15.0, 45.0), 2.0))
                if np.isfinite(la).any():
                    S.append(dict(p, logA=float(np.nanmean(la)), logA_true=lt))
            B.append(fit(S)[0])
        B = np.array(B)
        print(f"{h:13s} truth " + ", ".join(f"{t:+.2f}" for t in truth) + "  -> recovered "
              + ", ".join(f"{m:+.2f} ± {s:.2f}" for m, s in zip(B.mean(0), B.std(0))))
        T = B[:, 1] + B[:, 2]          # confirmation primary: airmass + wind exponents (swept 3, pixel-locked 1)
        print(f"{'':13s} T = b_airmass + b_wind: {T.mean():+.2f} ± {T.std():.2f}")
    print(f"data: T = {b_data[1] + b_data[2]:+.2f}")


if __name__ == "__main__":
    main()
