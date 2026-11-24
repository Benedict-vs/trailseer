"""Wobble amplitude, corner frequencies and defocus blur vs telescope aperture.

Run from the repo root:  python scripts/aperture_scan.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from trailseer.forward_model import (  # noqa: E402
    ARCSEC, DEFAULT_LAYERS, Orbit, layer_kinematics, tilt_psd,
)

ORBIT = Orbit()
nu = np.logspace(-3, 3.3, 400)
for D in [0.2, 1.2, 8.4]:
    omega, R, res = layer_kinematics(DEFAULT_LAYERS, 80, ORBIT, 0.10)
    tot, parts = 0.0, []
    for L in res:
        p = tilt_psd(nu, L["r0"], L["V"], L["theta"], D) * ARCSEC ** 2
        v = np.trapezoid(p, nu)
        tot += v
        parts.append(f'{L["name"]}: fc={0.3*L["V"]/D:7.2f} Hz rms={np.sqrt(v):.3f}"')
    print(f"D={D}: total rms={np.sqrt(tot):.3f}\"  defocus D/range={D/R*ARCSEC:.2f}\"  | " + " ; ".join(parts))
