"""Does turbulence near the ground make a streak wobble faster than the sum of the layers' tilts? Wave optics as in
sim_streak_waveoptics.py (true speckle images summed into a streak), plus a ground layer in the pupil that blurs the image to a
realistic 2" and drifts with the wind. The satellite does not sweep the ground layer. Linear theory: the wobble is tilt(high layer,
swept) + tilt(ground layer, wind). Any excess comes from the changing shape of the image (each streak column collects light from
different parts of the speckle pattern at different times).
Cases: high layer only; ground layer only; both. Output data/ztf/sim_streak_ground.log, .npz"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.signal import welch

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import sim_streak_waveoptics as W  # noqa: E402
from trailseer import forward_model as FM  # noqa: E402

V, WG = 100.0, 8.0                                 # sweep at the high layer, wind at the ground [m/s]
R0H, R0G = .20, .0635                              # r0 at 600 nm: high layer as before; both together 2.0" seeing
NPF = 512                                          # pupil resampled to DX/2: image field +-6.2"
PA = W.LAM / (NPF * W.DX / 2) * W.AS


def ground(rng) -> np.ndarray:
    """Ground phase on DX/2, 40.96 m along the drift."""
    n, m, d = 4096, 256, W.DX / 2; kx, ky = np.fft.fftfreq(n, d), np.fft.fftfreq(m * 4, d); k2 = kx[:, None] ** 2 + ky[None] ** 2
    S = .0229 * R0G ** (-5 / 3) * (k2 + W.L0 ** -2) ** (-11 / 6); S[0, 0] = 0
    w = rng.standard_normal(k2.shape) + 1j * rng.standard_normal(k2.shape); return np.fft.fft2(w * np.sqrt(S / (n * m * 4 * d * d))).real[:, :m]


def streak(E: np.ndarray | None, G: np.ndarray | None, ang: float, i0: int, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Light per unit length and centre of light across the streak (within +-6")."""
    m = int(np.ceil(W.D / W.DX)) + 2; mf = 2 * m; r = (np.arange(mf) - (mf - 1) / 2) * W.DX / 2; q = np.hypot(r[:, None], r[None]); P = (q <= W.D / 2) & (q >= W.EPS * W.D / 2)
    y0 = W.NY // 2 - m // 2; pad = int(20 / W.BIN); L = np.zeros(n + 2 * pad); M = np.zeros_like(L); v = np.fft.fftfreq(NPF) * NPF * PA; keep = np.abs(v) <= 6.0
    dt = W.DX / V; pup = np.zeros((NPF, NPF), complex)
    for j in range(n):
        A = np.ones((mf, mf), complex)
        if E is not None:
            e = E[i0 + j - m // 2:i0 + j - m // 2 + m, y0:y0 + m]; e = np.repeat(np.repeat(e, 2, 0), 2, 1); e = (e + np.roll(e, 1, 0)) / 2; A = (e + np.roll(e, 1, 1)) / 2      # linear resampling
        if G is not None:
            s = WG * j * dt / (W.DX / 2); i = int(s); w = s - i; g = (1 - w) * G[i:i + mf, :mf] + w * G[i + 1:i + 1 + mf, :mf]; A = A * np.exp(1j * (g if ang == 0 else g.T))
        pup[:mf, :mf] = P * A; I = np.abs(np.fft.fft2(pup)) ** 2; row, mom = I[:, keep].sum(1), (I * -v[None])[:, keep].sum(1)
        X = j - v / W.BIN + pad; a = np.floor(X).astype(int); w = X - a; ok = (a >= 0) & (a < len(L) - 1)
        for t, u in ((L, row), (M, mom)): t += np.bincount(a[ok], (u * (1 - w))[ok], len(L)) + np.bincount(a[ok] + 1, (u * w)[ok], len(L))
    s = slice(pad, pad + n); return L[s] / L[s].mean(), M[s] / L[s]


def run(a: tuple[int, str]):
    seed, case = a; rng = np.random.default_rng(seed); E = W.field(W.strip(rng)) if case != "ground" else None; G = ground(np.random.default_rng(1000 + seed)) if case != "high" else None
    n = 6000; L, y = streak(E, G, seed % 2, 200, n); g = slice(100, n - 100); o = [welch(x, V / W.DX, nperseg=1000, detrend="linear")[1] for x in (L[g] - 1, y[g])]; return case, seed % 2, o


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 24; J = [(s, c) for c in ("high", "ground", "both") for s in range(N)]
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(run, J))
    f = np.fft.rfftfreq(1000, W.DX / V)[1:]; kw = dict(lam=W.LAM, L0=W.L0, ns=80001, eps=W.EPS); T = lambda r0, v, th: FM.tilt_psd(f, r0, v, th, W.D, **kw) * W.AS ** 2
    # ground wind along the streak (even seeds): cross-track tilt is transverse to the motion; odd seeds: longitudinal
    th = {"high": T(R0H, V, 0.0), "ground": .5 * (T(R0G, WG, 0.0) + T(R0G, WG, np.pi / 2))}; th["both"] = th["high"] + th["ground"]; print(f"{N} realisations per case; sweep {V:.0f} m/s, ground wind {WG:.0f} m/s, r0 {R0H} m (high) and {R0G} m (ground)")
    A = {c: np.array([r[2] for r in R if r[0] == c])[:, :, 1:] for c in th}; np.savez(ROOT / "data/ztf/sim_streak_ground.npz", f=f, **A, **{f"th_{c}": t for c, t in th.items()})
    for lo, hi in ((5, 15), (15, 45), (45, 90), (90, 150)):
        m = (f >= lo) & (f <= hi); q = {c: A[c][:, 1][:, m].mean(1) for c in A}; fl = {c: A[c][:, 0][:, m].mean(1) for c in A}; e = lambda x: x.std(ddof=1) / np.sqrt(len(x))
        print(f"{lo:3d}-{hi:3d} Hz wobble / tilt theory: " + "; ".join(f"{c} {q[c].mean() / th[c][m].mean():.2f} ± {e(q[c]) / th[c][m].mean():.2f}" for c in A) + f" | (both - high) / high {(q['both'] - q['high']).mean() / q['high'].mean():+.2f} ± {e(q['both'] - q['high']) / q['high'].mean():.2f} | flicker both / high {fl['both'].mean() / fl['high'].mean():.2f}, ground alone / high {fl['ground'].mean() / fl['high'].mean():.2f}")
