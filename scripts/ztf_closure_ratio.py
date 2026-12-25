"""Closure test (docs/theory.md): flicker power / wobble power of the same pass. The turbulence strength cancels; for swept air the
ratio is ~3 (2 pi f / omega)^2 for any height between about 6 and 14 km, so it must FALL with the satellite's angular speed.
Exploratory: Starlink 2022 passes already seen. Regression with night and class fixed effects, night bootstrap."""
import csv, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_amplitude_test as AT, ztf_consistency_scan as CS, ztf_flicker_vs_wobble2 as FW, ztf_oneweb_flicker as Z  # noqa: E402
from trailseer import ztf  # noqa: E402
from trailseer.scintillation import LayerFlux  # noqa: E402

warnings.simplefilter("ignore"); G = FW.G
# default: the published flicker table and bands. With another table as argument (flicker_passes_sym.csv, the repaired star control
# of docs/spec_flicker_star_control.md) the upper band ends at 75 Hz, below the 81-82 Hz line.
SRC = sys.argv[1] if len(sys.argv) > 1 else "flicker_passes.csv"
B = {"15-45": (15., 45.), "45-90": (45., 90.)} if SRC == "flicker_passes.csv" else {"15-45": (15., 45.), "45-75": (45., 75.)}


def wind_only(p: dict) -> tuple[np.ndarray, np.ndarray]:
    """HV-5/7 air carried by the wind, not swept: flicker (light into the aperture; the streak term is comparable) and tilt."""
    h, c = CS.profiles()["HV-5/7 free"]; X = p["X"]; V, th = CS.layer_motion(dict(p, vfp=p["vfp"] * 1e-3), h); ref = LayerFlux(1e4, ztf.ZTF_APERTURE, ztf.ZTF_EPS); sh = SH8
    return sum(ci * X * (hi * X / 1e4) ** 2 * ref(G, v) for ci, hi, v in zip(c, h, V)), sum(ci * X / CS.J_REF * sh(G, v, t) for ci, v, t in zip(c, V, th))


SH8 = CS.Shape2(8.0)
if __name__ == "__main__":
    Fl = {r["pass_id"]: r for r in csv.DictReader(open(ROOT / "data/ztf" / SRC))}; P = [p for p in CS.add_geometry(CS.load_passes()) if p["pass_id"] in Fl]; print(f"flicker table {SRC}: {len(P)} passes")
    ni = np.array([p["night"] for p in P]); cls = np.array([p["cls"] for p in P]); X = np.array([[p["lrate"], p["lam"], p["lwind"]] for p in P]); U = np.unique(ni); rng = np.random.default_rng(11)
    with ProcessPoolExecutor(8) as ex: M = {L0: list(ex.map(FW.job, [(p, L0) for p in P], chunksize=8)) for L0 in (8., 25.)}; W = list(ex.map(wind_only, P, chunksize=8))
    ix = {n: np.flatnonzero(ni == n) for n in U}; draws = [rng.choice(U, len(U)) for _ in range(2000)]
    for b, (lo, hi) in B.items():
        m = (G >= lo) & (G <= hi); y = np.array([float(Fl[p["pass_id"]][b]) - AT.amplitude(p["fs"], p["W"], (lo, hi), 2.0) for p in P]); c = CS.fe_coefs(y, X, ni, cls); bs = []
        for d in draws: i = np.concatenate([ix[n] for n in d]); bs.append(CS.fe_coefs(y[i], X[i], np.concatenate([np.full(len(ix[n]), k) for k, n in enumerate(d)]), cls[i]))
        q = np.percentile(bs, [2.5, 97.5], axis=0); print(f"{b} Hz, log10(flicker / wobble), {np.isfinite(y).sum()} passes: measured exponent of rate {c[0]:+.2f} [{q[0][0]:+.2f}, {q[1][0]:+.2f}], airmass {c[1]:+.2f} [{q[0][1]:+.2f}, {q[1][1]:+.2f}], wind part {c[2]:+.2f} [{q[0][2]:+.2f}, {q[1][2]:+.2f}]; residual scatter {np.nanstd(y - y.mean()):.2f} dex")
        s = np.array(bs) @ np.array([1., -1., 0.]) ; print(f"   rate minus airmass exponent {c[0] - c[1]:+.2f} [{np.percentile(s, 2.5):+.2f}, {np.percentile(s, 97.5):+.2f}]")
        lm = lambda F, T: np.log10(F[:, m].mean(1)) - np.log10((T[:, m] * (G[m] / 25) ** 2).mean(1))
        for L0 in M:
            for pn in ("single 6 km", "single 8 km", "single 10 km", "single 14 km", "HV-5/7 free"):
                zf = np.log10(np.array([x[pn][0] for x in M[L0]])[:, m].mean(1)); kf = CS.fe_coefs(zf, X, ni, cls); print(f"   swept, {pn:12s} L0 {L0:2.0f} m: flicker alone rate {kf[0]:+.2f}, airmass {kf[1]:+.2f}; wobble alone rate {kf[0] - CS.fe_coefs(lm(np.array([x[pn][0] for x in M[L0]]), np.array([x[pn][1] for x in M[L0]])), X, ni, cls)[0]:+.2f}, airmass {kf[1] - CS.fe_coefs(lm(np.array([x[pn][0] for x in M[L0]]), np.array([x[pn][1] for x in M[L0]])), X, ni, cls)[1]:+.2f}")
                z = lm(np.array([x[pn][0] for x in M[L0]]), np.array([x[pn][1] for x in M[L0]])); k = CS.fe_coefs(z, X, ni, cls); print(f"   swept, {pn:12s} L0 {L0:2.0f} m: rate {k[0]:+.2f}, airmass {k[1]:+.2f}, wind {k[2]:+.2f}, rate - airmass {k[0] - k[1]:+.2f}; median level measured - predicted {np.nanmedian(y - z):+.2f} dex")
        z = lm(np.array([w[0] for w in W]), np.array([w[1] for w in W])); k = CS.fe_coefs(z, X, ni, cls); print(f"   wind only, HV-5/7 free     : rate {k[0]:+.2f}, airmass {k[1]:+.2f}, wind {k[2]:+.2f}, rate - airmass {k[0] - k[1]:+.2f}; median level measured - predicted {np.nanmedian(y - z):+.2f} dex")
