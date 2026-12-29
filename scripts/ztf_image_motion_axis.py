#!/usr/bin/env python
"""Second quarter-period signal in the wind-sign data: image motion that is larger along the horizontal than along the vertical (exploratory).

For motion shared by the whole image of the satellite the brightness per unit streak length is F = -(1/omega) d(xi)/dt, with xi the motion along the
streak, and the wobble W is the motion y across it. So <W* F> = -(2 pi i f/omega) x.S.y with S the power tensor of the image motion [arcsec^2/Hz].
With axes along the vertical (up) and the horizontal (right), S = diag(V_up, V_right), and x.S.y vanishes for V_up = V_right. x: direction of motion,
y: positive direction of the wobble, both in the image. Fitted next to the own-wind prediction of ztf_wind_sign_test.py (4 km), 10-70 Hz:
    q = m * own wind + a * c,   c = -(2 pi f/omega) (x_up y_up - x_right y_right)/2 * (f/20 Hz)^-2.8 * (airmass - 1) * 1e-5
so a = V_up - V_right at 20 Hz and airmass 2, in 1e-5 arcsec^2/Hz. Errors: bootstrap of passes. Chance: random sign for each pass's residual.

usage: ztf_image_motion_axis.py RESULT.pkl [RESULT.pkl ...]      (result files of ztf_wind_sign_test.py)"""
import pickle
import sys

import numpy as np

F = np.arange(10., 71., 5.); AS = 206265.0


def fit(q: np.ndarray, w: np.ndarray, cols: list, k: np.ndarray) -> tuple[np.ndarray, float]:
    """Weighted least squares over sections k and frequencies: coefficients and chi^2 gain (columns scaled to unit size)."""
    X = np.stack([c[k] for c in cols], -1); s = np.sqrt(np.einsum("sfa,sf,sfa->a", X, w[k], X)); X = X / s
    A, b = np.einsum("sfa,sf,sfb->ab", X, w[k], X), np.einsum("sfa,sf,sf->a", X, w[k], q[k]); c = np.linalg.lstsq(A, b, rcond=1e-9)[0]
    return c / s, float(b @ c)


def main() -> None:
    rng = np.random.default_rng(20261229)
    for path in sys.argv[1:]:
        r = pickle.load(open(path, "rb")); g = r["g"]; arr = lambda n: np.array([x[n] for x in g], float)
        q, w, p = (np.asarray(r[n], float) for n in ("q", "w", "qp")); ok = np.isfinite(q * w * p); q, w, p = (np.where(ok, v, 0) for v in (q, w, p))
        x, y, up, ri, se = arr("xhat"), arr("yhat"), arr("up"), arr("right"), arr("se"); dot = lambda a, b: (a * b).sum(1)
        om = arr("beam10") / (1e4 * arr("X")) * AS                                                      # angular rate [arcsec/s]
        c = (-(dot(x, up) * dot(y, up) - dot(x, ri) * dot(y, ri)) / 2 * (1 / se - 1) / om)[:, None] * 2 * np.pi * F * (F / 20) ** -2.8 * 1e-5
        al = np.arange(len(q)); _, ip = np.unique([k[0] for k in r["keys"]], return_inverse=True); gr = [np.flatnonzero(ip == i) for i in range(ip.max() + 1)]
        (m0,), g0 = fit(q, w, [p], al); (m, a), G = fit(q, w, [p, c], al)
        bs = np.std([fit(q, w, [p, c], np.concatenate([gr[i] for i in rng.integers(0, len(gr), len(gr))]))[0] for _ in range(500)], 0); nul = []
        for _ in range(1000):
            z = m0 * p + (q - m0 * p) * rng.choice([-1, 1], len(gr))[ip][:, None]; nul.append(fit(z, w, [p, c], al)[1] - fit(z, w, [p], al)[1])
        ni = np.asarray(r["nights"]); nn = [fit(q - m * p, w, [c], np.flatnonzero(ni == u))[0][0] for u in np.unique(ni) if (ni == u).sum() >= 8]
        print(f"{path}: {len(q)} sections, {len(gr)} passes\n   own wind alone: m {m0:+.3f}, gain {g0:.0f}\n   with the axis term: V_up - V_right = {a:+.2f} +- {bs[1]:.2f} (1e-5 arcsec^2/Hz, 20 Hz, airmass 2); "
              f"gain added {G - g0:.0f} (random signs: mean {np.mean(nul):.0f}, highest of 1000 {np.max(nul):.0f}); m {m:+.3f} +- {bs[0]:.3f}; negative on {sum(v < 0 for v in nn)} of {len(nn)} nights with at least 8 sections")


if __name__ == "__main__":
    main()
