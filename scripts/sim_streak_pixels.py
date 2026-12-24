"""Simulated speckle streaks on the ZTF pixel grid (exploratory; docs/noise_floor.md): does turbulence produce the changing image
shape and the extra noise floor of the real streaks, and does the floor grow with the angle to the pixel rows as observed?
Wave optics of sim_streak_ground.py (10 km layer swept at 100 m/s plus a ground layer), images summed into a finely sampled 2-D
streak, blurred to the ZTF image size, integrated over 1.01" pixels at several angles, photon and read noise added, and measured
with the same code as the data (ztf_shape_fit.analyse). Output data/ztf/sim_streak_pixels.log, .pkl"""
import pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import sim_streak_ground as SG, sim_streak_waveoptics as W, ztf_shape_fit as SF  # noqa: E402
from trailseer import quality as Q, spectra, streak  # noqa: E402

PX, FINE, SUB = 1.01, 4 * SG.PA, 5                 # ZTF pixel ["], fine grid ["] (4 speckle-image pixels), sub-samples per pixel side
ANGLES = (3.0, 15.0, 45.0); AMP, SKY, GAIN, RN = 800., 300., 6.0, 9.0; EXTRA = 0.45       # extra Gaussian sigma ["] (optics, charge spread): image size as observed


def fine_streak(E, G, ang: int, i0: int, n: int) -> np.ndarray:
    """Streak image [along, across] on the fine grid."""
    m = int(np.ceil(W.D / W.DX)) + 2; mf = 2 * m; r = (np.arange(mf) - (mf - 1) / 2) * W.DX / 2; q = np.hypot(r[:, None], r[None]); P = (q <= W.D / 2) & (q >= W.EPS * W.D / 2); y0 = W.NY // 2 - m // 2; NP = SG.NPF; pad = int(12 / FINE)
    out = np.zeros((int(n * W.BIN / FINE) + 2 * pad, NP // 4)); pup = np.zeros((NP, NP), complex); dt = W.DX / SG.V
    for j in range(n):
        e = E[i0 + j - m // 2:i0 + j - m // 2 + m, y0:y0 + m]; e = np.repeat(np.repeat(e, 2, 0), 2, 1); e = (e + np.roll(e, 1, 0)) / 2; A = (e + np.roll(e, 1, 1)) / 2; s = SG.WG * j * dt / (W.DX / 2); i = int(s); w = s - i; g = (1 - w) * G[i:i + mf, :mf] + w * G[i + 1:i + 1 + mf, :mf]
        pup[:mf, :mf] = P * A * np.exp(1j * (g if ang == 0 else g.T)); I = np.fft.fftshift(np.abs(np.fft.fft2(pup)) ** 2)[::-1, ::-1]; I = I.reshape(NP // 4, 4, NP // 4, 4).sum((1, 3)); x = j * W.BIN / FINE + pad - NP // 8; a = int(np.floor(x)); w = x - a; out[a:a + NP // 4] += (1 - w) * I; out[a + 1:a + 1 + NP // 4] += w * I
    return out


def pixelate(S: np.ndarray, angle: float, rng) -> tuple[np.ndarray, streak.StreakGeometry, float, float]:
    """The fine streak seen by square pixels; the streak runs at `angle` to the detector rows."""
    L = S.shape[0] * FINE / PX; th = np.radians(angle); u = np.array([np.cos(th), np.sin(th)]); n = np.array([-u[1], u[0]]); N = np.ceil(np.abs(L * u) + 40).astype(int); c = N / 2 - .5 + np.array([.13, .29]); img = np.zeros((N[1], N[0])); Y, X = np.mgrid[0:N[1], 0:N[0]]; off = (np.arange(SUB) + .5) / SUB - .5
    near = np.abs((X - c[0]) * n[0] + (Y - c[1]) * n[1]) < 14; xn, yn = X[near], Y[near]; v = np.zeros(len(xn))
    for dx in off:
        for dy in off:
            s, p = (xn + dx - c[0]) * u[0] + (yn + dy - c[1]) * u[1], (xn + dx - c[0]) * n[0] + (yn + dy - c[1]) * n[1]; v += map_coordinates(S, [s * PX / FINE + S.shape[0] / 2 - .5, p * PX / FINE + S.shape[1] / 2 - .5], order=1, mode="constant")
    img[near] = v / SUB ** 2; img = (rng.poisson((img + SKY) * GAIN) + rng.normal(0, RN, img.shape)) / GAIN; return img, streak.StreakGeometry(c, u, n), -L / 2 + 25, L / 2 - 25


def run(seed: int) -> list[dict]:
    warnings.simplefilter("ignore"); rng = np.random.default_rng(seed); E = W.field(W.strip(rng)); S = fine_streak(E, SG.ground(np.random.default_rng(1000 + seed)), seed % 2, 200, 6000); S = gaussian_filter(S, EXTRA / FINE); S *= AMP / np.median(S.max(1)[200:-200]); dt = PX / W.BIN * W.DX / SG.V; o = []
    for a in ANGLES:
        img, g, w0, w1 = pixelate(S, a, rng); r = SF.analyse(img, g, w0, w1, dt, GAIN, RN, rng); f = r["f"]; r.update(angle=a, seed=seed, H=spectra.transfer_along_track(f, dt, r["sig"]), L=Q.lattice_mask(f, dt, a)); o.append(r)
    return o


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    with ProcessPoolExecutor(8) as ex: R = [r for x in ex.map(run, range(N)) for r in x]
    pickle.dump(R, open(ROOT / "data/ztf/sim_streak_pixels.pkl", "wb")); D = pickle.load(open(ROOT / "data/ztf/shape_fit.pkl", "rb")); nme = list(SF.FITS)[0]; f0 = [10, 20, 35, 60, 90, 130, 200, 300, 400, 500]; fl = lambda S, l: np.array([SF.powers(r, r["P"][l, nme])[0] for r in S]); sp = lambda S, l, k: [f"{np.nanmedian([np.interp(x, r['f'], r['sec'][l, k], right=np.nan) for r in S]):.1e}" for x in f0]
    print(f"{N} simulated streaks per angle, brightness {AMP:.0f} DN, blur sigma {np.median([r['sig'] for r in R]):.2f} px, {np.median([r['dt'] for r in R]) * 1e3:.2f} ms per px (data: {np.median([r['amp'] for r in D]):.0f} DN, {np.median([r['sig'] for r in D]):.2f} px, {np.median([r['dt'] for r in D]) * 1e3:.2f} ms)")
    for a, (lo, hi) in zip(ANGLES, ((0, 7), (10, 22), (35, 46))):
        A, B = [r for r in R if r["angle"] == a], [r for r in D if lo <= r["angle"] < hi]; e = lambda S: f"extra floor {np.median(fl(S, 'real') - fl(S, 'fake')):.2e}, ratio {np.median(fl(S, 'real') / fl(S, 'fake')):.2f}"; print(f"angle {a:.0f}: simulated {e(A)} | data at {lo}-{hi} deg ({len(B)}): {e(B)}")
    for k in ("lean", "size"): print(f"{k} spectrum at {f0} Hz\n   simulated", sp(R, "real", k), "\n   data     ", sp(D, "real", k), "\n   noise    ", sp(D, "fake", k))
