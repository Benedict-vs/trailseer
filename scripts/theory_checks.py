"""Numerical checks of the formulas in docs/theory.md, and its figure (figures/theory_weights.png).
1. The G-tilt integral in the note equals forward_model.tilt_psd. 2. Limiting power laws in frequency and speed, for wobble and
flicker. 3. Flicker-position cross-spectrum vanishes for a layer without cross-track wind. 4. The flicker/wobble ratio hardly depends on
height. 5. What each height contributes."""
import sys
from pathlib import Path

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import forward_model as FM, ztf  # noqa: E402
from trailseer.scintillation import _jinc, streak_flux_psd  # noqa: E402

D, EPS, LAM = ztf.ZTF_APERTURE, ztf.ZTF_EPS, 600e-9
KY = np.r_[-np.logspace(2, -5, 6000), np.logspace(-5, 2, 6000)]
phase = lambda k2, J, L0: 0.0229 * 0.423 * (2 * np.pi / LAM) ** 2 * J * (k2 + L0 ** -2) ** (-11 / 6)
ap2 = lambda k: ((_jinc(D * k) - EPS ** 2 * _jinc(EPS * D * k)) / (1 - EPS ** 2)) ** 2


def wobble(f: np.ndarray, V: float, J: float, L0: float) -> np.ndarray:
    """P_theta(f) = (2/V) int dk_y (lam k_y)^2 Phi_phi |A|^2, motion along the streak [rad^2/Hz]."""
    kx = np.asarray(f)[:, None] / V; k2 = kx ** 2 + KY[None] ** 2
    return 2 / V * np.trapezoid((LAM * KY) ** 2 * phase(k2, J, L0) * ap2(k2 ** .5), KY, axis=1)


if __name__ == "__main__":
    J = 1e-13; r0 = (0.423 * (2 * np.pi / LAM) ** 2 * J) ** (-3 / 5); f = np.array([5., 15., 25., 45., 90., 150.]); V = 100.
    print("1. note / tilt_psd:", np.round(wobble(f, V, J, 25.) / FM.tilt_psd(f, r0, V, 0.0, D, lam=LAM, L0=25., ns=80001, eps=EPS), 3))
    flux = lambda f, V, z=1e4: streak_flux_psd(np.atleast_1d(f), np.array([V]), np.array([V]), np.array([1.]), np.array([z]), np.array([J]), D, EPS, 1e4, n=6000)
    sl = lambda g, a, b: float(np.log(g(np.array([b]))[0] / g(np.array([a]))[0]) / np.log(b / a)); vs = lambda g, v: float(np.log(g(v * 1.1) / g(v / 1.1)) / np.log(1.21))
    big = 1e4
    print(f"2. wobble, no outer scale: slope in f at f << V/D {sl(lambda x: wobble(x, V, J, big), .3, .6):+.2f} (note -2/3), at f >> V/D {sl(lambda x: wobble(x, V, J, big), 600., 1200.):+.2f} (note -11/3); in V at f << V/D {vs(lambda v: wobble(np.array([.4]), v, J, big)[0], V):+.2f} (-1/3)")
    print(f"   flicker: slope in f at f << V/D {sl(lambda x: flux(x, V), .3, .6):+.2f} (0); in V {vs(lambda v: flux(.4, v)[0], V):+.2f} (-1); in z {np.log2(flux(25., V, 2e4)[0] / flux(25., V)[0]):+.2f} (+2)")
    for L0 in (8., 25.): print(f"   in the bands used, V = 119 m/s, L0 {L0:.0f} m: wobble slope 15-45 Hz {sl(lambda x: wobble(x, 119., J, L0), 15., 45.):+.2f}, 45-90 Hz {sl(lambda x: wobble(x, 119., J, L0), 45., 90.):+.2f}; exponent of V at 25 Hz {vs(lambda v: wobble(np.array([25.]), v, J, L0)[0], 119.):+.2f}, at 64 Hz {vs(lambda v: wobble(np.array([64.]), v, J, L0)[0], 119.):+.2f}")
    kx = 25. / V; k2 = kx ** 2 + KY ** 2; odd = np.trapezoid(KY * phase(k2, J, 25.) * ap2(k2 ** .5) * KY ** 2, KY); ab = np.trapezoid(abs(KY) * phase(k2, J, 25.) * ap2(k2 ** .5) * KY ** 2, KY); print(f"3. cross term flicker x position, over its absolute value: {odd / ab:.1e}")
    # 4. closure: g = P_F / P_theta * (omega / 2 pi f)^2 is dimensionless and, for a layer moved by the sweep only, depends on f / V only
    om = 119. / (1e4 * 1.9); H = (4e3, 6e3, 8e3, 1e4, 1.2e4, 1.4e4, 1.6e4); print(f"4. g = (flicker / wobble) (omega / 2 pi f)^2 for single layers at {[int(x / 1e3) for x in H]} km, sweep only, omega = {om:.2e} rad/s")
    def g(f0: float, x: float, L0: float) -> float:
        z = x * 1.9; v = np.array([om * z]); return streak_flux_psd(np.array([f0]), v, v, np.array([1.]), np.array([z]), np.array([1.]), D, EPS, L0, n=4000)[0] / wobble(np.array([f0]), v[0], 1., L0)[0] * (om / (2 * np.pi * f0)) ** 2
    for L0 in (8., 25.):
        for f0 in (10., 25., 45., 70.): print(f"   L0 {L0:.0f} m, {f0:.0f} Hz: " + " ".join(f"{g(f0, x, L0):.2f}" for x in H))
    # 5. weight of one unit of turbulence at each height, median Starlink geometry (airmass 1.9, 10 km footprint speed -> beam)
    X, B10 = 1.9, 119.; h = np.linspace(500, 18000, 60); w = np.array([wobble(np.array([25.]), B10 * x / 1e4, 1., 25.)[0] for x in h]); fl = np.array([streak_flux_psd(np.array([25.]), np.array([B10 * x / 1e4]), np.array([B10 * x / 1e4]), np.array([1.]), np.array([x * X]), np.array([1.]), D, EPS, 25., n=2000)[0] for x in h])
    i = np.argmin(abs(h - 1e4)); fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.6)); ax[0].plot(w / w[i], h / 1e3, "C0", label="wobble"); ax[0].plot(fl / fl[i], h / 1e3, "C1", ls="--", label="flicker"); ax[0].set(xlabel="Power at 25 Hz per unit of turbulence\n(10 km = 1)", ylabel="Height above the telescope [km]", xlim=(0, None), ylim=(0, 18)); ax[0].legend(frameon=False)
    r = fl / w / (206265. ** 2)
    for f0, c in ((10., "C2"), (25., "k"), (45., "C4")): ax[1].plot(h[h >= 3000] / 1e3, [g(f0, x, 25.) for x in h[h >= 3000]], c, label=f"{f0:.0f} Hz")
    ax[1].set(xlabel="Height of the layer above the telescope [km]", ylabel="Closure factor $g$ (flicker / wobble)", xlim=(3, 18), ylim=(0, None)); ax[1].legend(frameon=False); fig.tight_layout(); fig.savefig(ROOT / "figures/theory_weights.png", dpi=180)
    print("5. at 1, 2, 5, 10, 15 km: wobble", [f"{np.interp(x, h, w) / w[i]:.2f}" for x in (1e3, 2e3, 5e3, 1e4, 1.5e4)], "flicker", [f"{np.interp(x, h, fl) / fl[i]:.2f}" for x in (1e3, 2e3, 5e3, 1e4, 1.5e4)], "ratio [1/arcsec^2]", [f"{np.interp(x, h, r):.3g}" for x in (1e3, 2e3, 5e3, 1e4, 1.5e4)])
