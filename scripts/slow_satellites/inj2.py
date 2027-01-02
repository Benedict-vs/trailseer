import sys, warnings; warnings.simplefilter("ignore")
sys.path.insert(0,"scripts/slow_satellites"); import numpy as np; from inj import job; from ref import BANDS
from concurrent.futures import ProcessPoolExecutor
J=[(r,ang,400.,77+13*i+int(ang),"fast") for r in (190.,350.) for ang in (3.,8.7,15.,45.,82.) for i in range(8)]
with ProcessPoolExecutor(20) as ex: O=list(ex.map(job,J))
print(BANDS)
for r in (190.,350.):
    for ang in (3.,8.7,15.,45.,82.): v=np.array([o[0] for j,o in zip(J,O) if j[:2]==(r,ang)]); print(f"rate {r:.0f} angle {ang:4.1f}: "+"  ".join(f"{np.nanmean(x):5.2f}+-{np.nanstd(x)/np.sqrt(8):.2f}" if np.isfinite(x).any() else "  nan (masked)" for x in v.T))
