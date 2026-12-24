"""Wave-optics check of the tilt and flicker theory for a streak: one frozen layer, static air, source swept across it.
A plane wave crosses a von Karman phase strip and is Fresnel-propagated to the ground. For every source direction beta the
aperture at zbeta along the strip forms its true speckle image (FFT of the complex pupil field; no placement rule, no tilt
formula). The images are summed into one streak, which is then measured like the data: light per unit length and centre of
light across the streak. Compared with (a) the light entering the aperture, (b) LayerFlux, (c) tilt_psd.
Sign convention: exp(+i k theta r) travels towards +theta, so the source appears at beta - theta; tested with a lens."""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.signal import welch

ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
from trailseer import forward_model as FM  # noqa: E402
from trailseer.scintillation import LayerFlux  # noqa: E402

LAM, Z, D, EPS, L0, R0 = 600e-9, 1e4, 1.2446, .47, 8.0, .20
DX, NX, NY, NP = .02, 6400, 1600, 256             # strip 128 m x 32 m; image grid lam/(NP DX) = 0.024"
AS = 206265.0; PA = LAM / (NP * DX) * AS          # arcsec per image pixel
STEP = 1                                          # aperture step [strip px]: 2 cm = 0.41" of sky
BIN = .02 / Z * AS                                # streak bin [arcsec] = one step


def strip(rng) -> np.ndarray:
    kx, ky = np.fft.fftfreq(NX, DX), np.fft.fftfreq(NY, DX); k2 = kx[:, None] ** 2 + ky[None] ** 2
    S = .0229 * R0 ** (-5 / 3) * (k2 + L0 ** -2) ** (-11 / 6); S[0, 0] = 0
    w = rng.standard_normal((NX, NY)) + 1j * rng.standard_normal((NX, NY))
    return np.fft.fft2(w * np.sqrt(S / (NX * NY * DX ** 2))).real


def field(phi: np.ndarray) -> np.ndarray:
    kx, ky = np.fft.fftfreq(NX, DX), np.fft.fftfreq(NY, DX)
    return np.fft.ifft2(np.fft.fft2(np.exp(1j * phi)) * np.exp(-1j * np.pi * LAM * Z * (kx[:, None] ** 2 + ky[None] ** 2)))


def streak(E: np.ndarray, i0: int, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Light into the aperture, light per unit streak length, cross-track centre of light [arcsec]; n source directions."""
    m = int(np.ceil(D / DX)) + 2; r = (np.arange(m) - (m - 1) / 2) * DX; q = np.hypot(r[:, None], r[None]); P = (q <= D / 2) & (q >= EPS * D / 2)
    y0 = NY // 2 - m // 2; F = np.zeros(n); pad = int(20 / BIN); L = np.zeros(n + 2 * pad); M = np.zeros_like(L)
    v = np.fft.fftfreq(NP) * NP * PA                                   # travel direction of each image pixel [arcsec]
    for j in range(n):
        c = i0 + j * STEP; pup = np.zeros((NP, NP), complex); pup[:m, :m] = P * E[c - m // 2:c - m // 2 + m, y0:y0 + m]
        I = np.abs(np.fft.fft2(pup)) ** 2; row, mom = I.sum(1), (I * -v[None]).sum(1); F[j] = row.sum()
        X = j - v / BIN + pad; a = np.floor(X).astype(int); w = X - a; ok = (a >= 0) & (a < len(L) - 1)      # apparent place = beta - theta
        for t, u in ((L, row), (M, mom)): np.add.at(t, a[ok], (u * (1 - w))[ok]); np.add.at(t, a[ok] + 1, (u * w)[ok])
    s = slice(pad, pad + n); return F / F.mean(), L[s] / L[s].mean(), M[s] / L[s]


def run(seed: int):
    E = field(strip(np.random.default_rng(seed))); e = 100; n = NX - 2 * e; F, S, y = streak(E, e, n); g = slice(150, n - 150); o = []
    for x in (F[g] - 1, S[g] - 1, y[g]): k, p = welch(x, 1 / DX, nperseg=2048, detrend="linear"); o.append(p)
    return k, o


if __name__ == "__main__":
    # weak cylinder lenses (phase -+ k x^2 / 2f over the middle of the strip): along-track focusing must change the light entering
    # the aperture by 1 + z/f but not the light per unit streak length; cross-track focusing must change both
    f = 50 * Z; x = (np.arange(NX) - NX / 2) * DX; y = (np.arange(NY) - NY / 2) * DX; bump = np.exp(-(x / 25) ** 4)
    for lab, ph in (("along-track", np.cumsum(-2 * np.pi / LAM / f * x * bump)[:, None] * DX * np.ones(NY)[None]), ("cross-track", -np.pi / LAM / f * bump[:, None] * y[None] ** 2)):
        F, S, _ = streak(field(ph), 200, 6000); c, e = slice(2900, 3100), np.r_[200:400, 5600:5800]
        print(f"{lab} lens, z/f = {Z / f:.3f}: aperture light {np.mean(F[c]) / np.mean(F[e]) - 1:+.4f}, light per streak length {np.mean(S[c]) / np.mean(S[e]) - 1:+.4f}")
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(run, range(16)))
    k = R[0][0]; A = np.mean([r[1] for r in R], 0); sd = np.std([r[1] for r in R], 0) / 4
    np.savez(ROOT / "data/ztf/sim_streak.npz", k=k, A=A, sd=sd)
    J = R0 ** (-5 / 3) / (.423 * (2 * np.pi / LAM) ** 2); LF = J * LayerFlux(Z, D, EPS, LAM)(k[1:], 1.0); T = FM.tilt_psd(k[1:], R0, 1.0, 0.0, D, lam=LAM, L0=L0, ns=80001, eps=EPS) * AS ** 2
    print("  k [1/m] (f at 100 m/s) | aperture light / LayerFlux | streak light / aperture light | streak wobble / tilt_psd")
    for lo, hi in ((.05, .15), (.15, .45), (.45, .9), (.9, 1.5)):
        m = (k >= lo) & (k < hi); b = m[1:]; e = lambda i: np.sqrt((sd[i][m] ** 2).sum()) / A[i][m].sum()
        print(f"  {lo:.2f}-{hi:.2f} ({100 * lo:.0f}-{100 * hi:.0f} Hz) | {A[0][m].sum() / LF[b].sum():.2f} ± {e(0):.2f} | {A[1][m].sum() / A[0][m].sum():.2f} ± {e(1):.2f} | {A[2][m].sum() / T[b].sum():.2f} ± {e(2):.2f}")
