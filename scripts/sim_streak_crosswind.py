"""Wave-optics check of the wind-signed cross-spectrum between a streak's wobble and its brightness
(trailseer.scintillation.streak_cross_psd). As sim_streak_waveoptics.py, but the layer drifts across the streak: in the screen's
frame the aperture then moves along a line tilted against the streak, here by one cell sideways every SLOPE cells along.
Predicted: no cross-spectrum without drift; with it a quadrature term Im <W* F> whose sign follows the drift direction.

usage: sim_streak_crosswind.py [N=8] [z km=19]     (one frozen layer, r0 0.2 m, static source direction rate as before)"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.signal import csd, welch

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import sim_streak_waveoptics as W  # noqa: E402
from trailseer.scintillation import streak_cross_psd  # noqa: E402

SLOPE = 5                                          # sideways drift: 1 cell per SLOPE cells along the streak (tan a = 0.2)
BANDS = ((.05, .15), (.15, .45), (.45, .9), (.9, 1.5))          # cycles/m along the beam's path (x 100 m/s = Hz)


def streak(E: np.ndarray, i0: int, n: int, sgn: int) -> tuple[np.ndarray, np.ndarray]:
    """Light per unit streak length and cross-track centre of light [arcsec]; the aperture drifts by sgn cells in y every SLOPE steps."""
    m = int(np.ceil(W.D / W.DX)) + 2; r = (np.arange(m) - (m - 1) / 2) * W.DX; q = np.hypot(r[:, None], r[None]); P = (q <= W.D / 2) & (q >= W.EPS * W.D / 2)
    y0 = W.NY // 2 - m // 2; pad = int(20 / W.BIN); L = np.zeros(n + 2 * pad); M = np.zeros_like(L); v = np.fft.fftfreq(W.NP) * W.NP * W.PA; pup = np.zeros((W.NP, W.NP), complex)
    for j in range(n):
        c = i0 + j; cols = (y0 + sgn * (j // SLOPE) + np.arange(m)) % W.NY                 # the screen is periodic in y
        pup[:m, :m] = P * E[c - m // 2:c - m // 2 + m][:, cols]; I = np.abs(np.fft.fft2(pup)) ** 2; row, mom = I.sum(1), (I * -v[None]).sum(1)
        X = j - v / W.BIN + pad; a = np.floor(X).astype(int); w = X - a; ok = (a >= 0) & (a < len(L) - 1)
        for t, u in ((L, row), (M, mom)): t += np.bincount(a[ok], (u * (1 - w))[ok], len(L)) + np.bincount(a[ok] + 1, (u * w)[ok], len(L))
    s = slice(pad, pad + n); return L[s] / L[s].mean(), M[s] / L[s]


def run(a: tuple) -> dict:
    seed, z = a; W.Z = z; W.BIN = W.DX / z * W.AS; E = W.field(W.strip(np.random.default_rng(seed))); n = W.NX - 400; g = slice(150, n - 150); out = {}
    for sgn in (0, 1, -1):
        S, y = streak(E, 200, n, sgn); kw = dict(fs=1 / W.DX, nperseg=2048, detrend="linear")
        out[sgn] = (welch(y[g], **kw)[1][1:], welch(S[g] - 1, **kw)[1][1:], csd(y[g], S[g] - 1, **kw)[1][1:])
    out["k"] = welch(np.zeros(4096), 1 / W.DX, nperseg=2048)[0][1:]; return out


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 8; z = float(sys.argv[2]) * 1e3 if len(sys.argv) > 2 else 1.9e4
    with ProcessPoolExecutor(min(N, 4)) as ex: R = list(ex.map(run, [(s, z) for s in range(N)]))
    k = R[0]["k"]; J = W.R0 ** (-5 / 3) / (.423 * (2 * np.pi / W.LAM) ** 2); b = 1.0; e = lambda q: q.std(0, ddof=1) / np.sqrt(len(q))
    print(f"{N} realisations, layer at {z / 1e3:.0f} km, r0 {W.R0} m, L0 {W.L0} m; sideways drift 1 in {SLOPE} (11.3 deg); frequencies as cycles/m along the beam's path")
    for sgn in (0, 1, -1):
        v = np.hypot(b, sgn * b / SLOPE); c, s = b / v, sgn * b / SLOPE / v; a = lambda *x: [np.array([q]) for q in x]
        PW, PF, QI = streak_cross_psd(k, *a(v, b, c, s, z, J), W.D, W.EPS, W.L0); PW, QI = PW * W.AS ** 2, QI * W.AS
        A = [np.array([r[sgn][i] for r in R]) for i in range(3)]; print(f"drift {sgn:+d}: band | wobble sim / theory | brightness sim / theory | Im cross sim [arcsec/(1/m)] | theory | sim / theory | Re cross / sqrt(PW PF) | coherency Im: sim, theory")
        for lo, hi in BANDS:
            m = (k >= lo) & (k < hi); im = A[2][:, m].imag.mean(1); re = A[2][:, m].real.mean(1); nw, nf = A[0][:, m].mean(1), A[1][:, m].mean(1); nrm = np.sqrt(nw.mean() * nf.mean())
            rat = f"{im.mean() / QI[m].mean():+.2f} ± {abs(e(im) / QI[m].mean()):.2f}" if sgn else "    -      "
            print(f"   {lo:.2f}-{hi:.2f} | {nw.mean() / PW[m].mean():.2f} ± {e(nw) / PW[m].mean():.2f} | {nf.mean() / PF[m].mean():.2f} ± {e(nf) / PF[m].mean():.2f} | {im.mean():+.3e} ± {e(im):.1e} | {QI[m].mean():+.3e} | {rat} | {re.mean() / nrm:+.3f} ± {e(re) / nrm:.3f} | {im.mean() / nrm:+.3f}, {QI[m].mean() / np.sqrt(PW[m].mean() * PF[m].mean()):+.3f}")
