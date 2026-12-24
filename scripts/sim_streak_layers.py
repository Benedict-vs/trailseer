"""Do layers between the ground and the jet make the image change shape faster, and does that add fast wobble? (exploratory;
docs/noise_floor.md) Wave optics as in sim_streak_ground.py, same total seeing (2.0") and same 10 km layer in both cases:
  two   10 km + ground
  four  10 km + 5 km + 2 km + ground (free atmosphere 0.95" along the line of sight)
Each layer at height z is swept at omega z (100 m/s at 10 km); the ground layer drifts at 8 m/s. Layers below 10 km act as pure
phase in the pupil (their own diffraction is irrelevant for position and shape). Prediction to beat: sum of the layers' tilts.
Output data/ztf/sim_streak_layers.log, .npz"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.signal import welch

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import sim_streak_ground as SG, sim_streak_waveoptics as W  # noqa: E402
from trailseer import forward_model as FM  # noqa: E402

JH = W.R0 ** (-5 / 3); JT = JH + SG.R0G ** (-5 / 3); r0 = lambda J: J ** (-3 / 5)                    # strengths in r0^(-5/3)
CASES = {"two": ((0., JT - JH),), "four": ((0., JT - JH - 16.), (2e3, 10.), (5e3, 6.))}             # (height, strength) besides the 10 km layer
N = 6000


def screen(J: float, length: float, rng) -> np.ndarray:
    d = W.DX / 2; n = 2 ** int(np.ceil(np.log2(length / d + 512))); m = 512; kx, ky = np.fft.fftfreq(n, d), np.fft.fftfreq(m * 2, d); k2 = kx[:, None] ** 2 + ky[None] ** 2; S = .0229 * J * (k2 + W.L0 ** -2) ** (-11 / 6); S[0, 0] = 0
    w = rng.standard_normal(k2.shape) + 1j * rng.standard_normal(k2.shape); return np.fft.fft2(w * np.sqrt(S / (n * m * 2 * d * d))).real[:, :256].astype(np.float32)


def run(a: tuple[int, str]):
    seed, case = a; E = W.field(W.strip(np.random.default_rng(seed))); rng = np.random.default_rng([seed, 77]); ang = seed % 2; dt = W.DX / SG.V; L_ = []
    for h, J in CASES[case]: v = SG.WG if h == 0 else SG.V * h / W.Z; L_.append((screen(J, v * N * dt, rng), v, h == 0 and ang == 1))
    m = int(np.ceil(W.D / W.DX)) + 2; mf = 2 * m; r = (np.arange(mf) - (mf - 1) / 2) * W.DX / 2; q = np.hypot(r[:, None], r[None]); P = (q <= W.D / 2) & (q >= W.EPS * W.D / 2); y0 = W.NY // 2 - m // 2; NP = SG.NPF; pad = int(20 / W.BIN); v_ = np.fft.fftfreq(NP) * NP * SG.PA; keep = np.abs(v_) <= 6.0; yy = -v_[keep]
    M = np.zeros((4, N + 2 * pad)); pup = np.zeros((NP, NP), complex)
    for j in range(N):
        i0 = 200 + j; e = E[i0 - m // 2:i0 - m // 2 + m, y0:y0 + m]; e = np.repeat(np.repeat(e, 2, 0), 2, 1); e = (e + np.roll(e, 1, 0)) / 2; A = (e + np.roll(e, 1, 1)) / 2; ph = 0.0
        for G, v, tr in L_: s = v * j * dt / (W.DX / 2); i = int(s); w = s - i; g = (1 - w) * G[i:i + mf, :mf] + w * G[i + 1:i + 1 + mf, :mf]; ph = ph + (g.T if tr else g)
        pup[:mf, :mf] = P * A * np.exp(1j * ph); I = (np.abs(np.fft.fft2(pup)) ** 2)[:, keep]; X = j - v_ / W.BIN + pad; k = np.floor(X).astype(int); w = X - k; ok = (k >= 0) & (k < M.shape[1] - 1)
        for n in range(4): u = I @ yy ** n; M[n] += np.bincount(k[ok], (u * (1 - w))[ok], M.shape[1]) + np.bincount(k[ok] + 1, (u * w)[ok], M.shape[1])
    s = slice(pad + 100, pad + N - 100); m0, m1, m2, m3 = M[:, s]; c = m1 / m0; third = m3 / m0 - 3 * c * m2 / m0 + 2 * c ** 3; pp = lambda x: welch(x, 1 / dt, nperseg=1000, detrend="linear")[1][1:]; return case, [pp(c), pp(third), pp(m0 / m0.mean())]


if __name__ == "__main__":
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(run, [(s, c) for s in range(K) for c in CASES]))
    f = np.fft.rfftfreq(1000, W.DX / SG.V)[1:]; kw = dict(lam=W.LAM, L0=W.L0, ns=80001, eps=W.EPS); T = lambda J, v, th: FM.tilt_psd(f, r0(J), v, th, W.D, **kw) * W.AS ** 2; th = {}
    for c, L_ in CASES.items(): th[c] = T(JH, SG.V, 0.0) + sum(.5 * (T(J, SG.WG, 0.0) + T(J, SG.WG, np.pi / 2)) if h == 0 else T(J, SG.V * h / W.Z, 0.0) for h, J in L_)
    A = {c: np.array([r[1] for r in R if r[0] == c]) for c in CASES}; np.savez(ROOT / "data/ztf/sim_streak_layers.npz", f=f, **A, **{f"th_{c}": t for c, t in th.items()}); print(f"{K} realisations per case")
    for lo, hi in ((5, 15), (15, 45), (45, 90), (90, 150)):
        m = (f >= lo) & (f <= hi); q = {c: A[c][:, :, m].mean(2) for c in A}; e = lambda x: x.std(ddof=1) / np.sqrt(len(x)); d = q["four"][:, 0] - q["two"][:, 0]; t = (th["four"] - th["two"])[m].mean()
        print(f"{lo:3d}-{hi:3d} Hz wobble / sum of tilts: " + ", ".join(f"{c} {q[c][:, 0].mean() / th[c][m].mean():.2f} ± {e(q[c][:, 0]) / th[c][m].mean():.2f}" for c in A) + f" | four - two, over the 10 km level: simulated {d.mean() / th['two'][m].mean():+.2f} ± {e(d) / th['two'][m].mean():.2f}, tilt theory {t / th['two'][m].mean():+.2f} | lean power four / two {q['four'][:, 1].mean() / q['two'][:, 1].mean():.2f} | flicker four / two {q['four'][:, 2].mean() / q['two'][:, 2].mean():.2f}")
