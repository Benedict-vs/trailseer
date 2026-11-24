"""Reproduce figures/streak_feasibility.png and the per-layer numbers in docs/HANDOFF.md.

Run from the repo root:  python scripts/feasibility.py
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from trailseer.forward_model import (  # noqa: E402
    ARCSEC, DEFAULT_LAYERS, Orbit, centroid_noise_psd, layer_kinematics, tilt_psd,
)

D = 0.20
R0_ZEN = 0.10
ORBIT = Orbit()
COLORS = {"ground": "#4C72B0", "2 km": "#55A868", "10 km": "#C44E52"}

nu = np.logspace(-0.5, np.log10(1400), 160)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
for ax, el in zip(axes, [80, 30]):
    omega, R, res = layer_kinematics(DEFAULT_LAYERS, el, ORBIT, R0_ZEN)
    tot = np.zeros_like(nu)
    for L in res:
        p = tilt_psd(nu, L["r0"], L["V"], L["theta"], D) * ARCSEC ** 2
        tot += p
        fc = 0.3 * L["V"] / D
        ax.loglog(nu, p, color=COLORS[L["name"]], lw=1.6,
                  label=f'{L["name"]}: V_eff={L["V"]:.0f} m/s (pseudo {L["Vps"]:.0f})')
        ax.axvline(fc, color=COLORS[L["name"]], ls=":", lw=1)
        print(f'el={el:2d} {L["name"]:>6s}  V_eff={L["V"]:6.1f}  V_ps={L["Vps"]:6.1f}  '
              f'f_c={fc:6.1f} Hz  rms={np.sqrt(np.trapezoid(p, nu)):.3f}"')
    ax.loglog(nu, tot, color="k", lw=2.2, label="total tilt")
    for mag, ls in [(5, "--"), (6, "-"), (7, "-.")]:
        nlev, dt, N, sc = centroid_noise_psd(omega, D, mag=mag)
        ax.hlines(nlev, nu[0], min(0.5 / dt, nu[-1]), colors="0.45", linestyles=ls, lw=1.2,
                  label=f"noise, mag {mag} ({N:.0f} e-/sample)")
    dt = centroid_noise_psd(omega, D)[1]
    ax.set_title(f"Elevation {el}°: ω = {np.degrees(omega):.2f}°/s, range {R/1e3:.0f} km, Δt = {dt*1e3:.2f} ms")
    ax.set_xlabel("frequency [Hz]")
    ax.grid(True, which="both", alpha=0.25)
    ax.set_ylim(1e-9, 1e-1)
    ax.legend(fontsize=7.5, loc="lower left")
axes[0].set_ylabel("streak-perpendicular tilt PSD [arcsec²/Hz]")
fig.suptitle("Streak tomography: per-layer tilt spectra vs centroid noise "
             "(D = 20 cm, 0.78″/px, r₀ = 10 cm @ 550 nm)", fontsize=11)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "streak_feasibility.png"
fig.savefig(out, dpi=160)
print("saved", out)
