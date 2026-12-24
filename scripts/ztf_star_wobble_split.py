"""Does the wobble above 45 Hz grow with the star light beside the streak? Starlink 2022 quadrants: wobble band powers from the
cached spectra, star level from the control strips of the flicker extraction. Companion to ztf_star_wobble.py. Also: the white floor of real streaks
against that of the pipeline's synthetic control (photon and read noise only)."""
import csv, pickle, sys, warnings
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_amplitude_test as AT, ztf_shape_gate as SG  # noqa: E402
from trailseer import quality as Q  # noqa: E402

warnings.simplefilter("ignore"); BANDS = {"15-45": (15., 45.), "45-90": (45., 90.), "90-150": (90., 150.)}
if __name__ == "__main__":
    F = {(r["pass_id"], r["ccd"], r["qid"]): r for r in pickle.load(open(ROOT / "data/ztf/flicker_spectra.pkl", "rb"))}; L = []
    for q, man in (("v2_quadrants_starlink2022.csv", SG.SAMPLES["Starlink 2022"][1]), ("v2_quadrants_starlink2022c.csv", ["data/ztf/manifest_starlink2022c.csv", "data/ztf/manifest_starlink2022c_iwr.csv"])):
        for r, fs in SG.load(f"data/ztf/{q}", man):
            x = F.get((r["pass_id"], r["ccd"], r["qid"]))
            if x is None: continue
            f = x["f"]; m = (f > 4) & (f < 60); hi = (f > .6 * f[-1]) & (f < .95 * f[-1]); star = np.mean([p[m].mean() - np.median(p[hi]) * np.median((x["Pn"][m]) / np.median(x["Pn"][hi])) for p in x["Poff2"]])
            L.append([star] + [AT.amplitude(fs, float(r["white"]), b, 2.0) for b in BANDS.values()] + [np.log10(float(r["white"]))])
    A = np.array(L); s, a, b, c = A[:, 0], A[:, 1], A[:, 2] - A[:, 1], A[:, 3] - A[:, 1]; ok = np.isfinite(A).all(1); print(f"{ok.sum()} quadrants with all bands")
    for lab, y in (("15-45 Hz level (log10)", a), ("45-90 / 15-45 Hz (f^2-scaled, log10)", b), ("90-150 / 15-45 Hz (f^2-scaled, log10)", c)):
        g = np.isfinite(y) & np.isfinite(s); e = np.quantile(s[g], [0, .25, .5, .75, 1]); r = stats.spearmanr(s[g], y[g])
        print(f"{lab}: by star level quartile (medians {', '.join(f'{np.median(s[g & (s >= e[i]) & (s <= e[i + 1])]):.1e}' for i in range(4))} /Hz): " + ", ".join(f"{np.median(y[g & (s >= e[i]) & (s <= e[i + 1])]):+.3f}" for i in range(4)) + f"; Spearman {r[0]:+.2f} (p {r[1]:.0e})")
    F = []
    for q, fs in SG.load(*SG.SAMPLES["Starlink 2022"][:2]):
        lat = Q.lattice_mask(fs.f, fs.dt, fs.angle_deg); w = lat & (fs.f > .6 * .5 / fs.dt) & (fs.f < .95 * .5 / fs.dt); W, m = float(q["white"]), lat & (fs.f >= 45) & (fs.f <= 90); F.append([W, np.median(fs.P_ctrl_t[w]), np.median(fs.P[m]) - W])
    F = np.array(F); print(f"white floor, {len(F)} quadrants: real / synthetic control median {np.median(F[:, 0] / F[:, 1]):.2f}; extra floor {np.median(F[:, 0] - F[:, 1]):.1e} arcsec^2/Hz; net wobble at 45-90 Hz {np.median(F[:, 2]):.1e}")
