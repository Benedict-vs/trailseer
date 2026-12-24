"""Flicker against wobble with the corrected streak kernel (`scintillation.streak_flux_psd`), ERA5 winds, one outer scale in both.
Replaces the shares of ztf_flicker_vs_wobble.py, which used the light entering the aperture. Also the corrected predictions for
the exponents of the flicker and its spectral shape."""
import csv, pickle, sys, warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_amplitude_test as AT, ztf_consistency_scan as CS, ztf_flicker_check as FC  # noqa: E402
from trailseer import ztf  # noqa: E402
from trailseer.scintillation import streak_flux_psd  # noqa: E402

warnings.simplefilter("ignore")
G = np.arange(5., 150.1, 5.); B = {"5-15": (5, 15), "15-45": (15, 45), "45-90": (45, 90), "90-150": (90, 150)}; PR = CS.profiles(); L0S = (4., 8., 25.)
Fl = {r["pass_id"]: r for r in csv.DictReader(open(ROOT / "data/ztf/flicker_passes.csv"))}


def geometry(p: dict, h: np.ndarray):
    V, th = CS.layer_motion(p, h); a, se = np.radians(p["az"]), np.sin(np.radians(p["el"]))
    perp = lambda v: np.stack([v[..., 0] * np.cos(a) - v[..., 1] * np.sin(a), (v[..., 0] * np.sin(a) + v[..., 1] * np.cos(a)) * se], -1)
    z = ztf.ZTF_ALT + h; w = np.stack([np.interp(z, p["prof"]["z_m"], p["prof"][c]) for c in "uv"], -1); b = perp(p["vfp"]) ; s = perp(p["vfp"][None] * (h / 1e4)[:, None] - w)
    return V, th, np.hypot(*b) * h / 1e4, np.clip(s @ (b / np.hypot(*b)) / V, -1, 1)


def job(a):
    p, L0 = a; sh = SH[L0]; out = {}
    for pn, (h, c) in PR.items():
        V, th, beam, ca = geometry(p, h); X = p["X"]
        out[pn] = (streak_flux_psd(G, V, beam, ca, h * X, c * X, ztf.ZTF_APERTURE, ztf.ZTF_EPS, L0), sum(ci * X / CS.J_REF * sh(G, v, t) for ci, v, t in zip(c, V, th)))
    return out


SH = {L: CS.Shape2(L) for L in L0S}
if __name__ == "__main__":
    P = [p for p in CS.add_geometry(CS.load_passes()) if p["pass_id"] in Fl]; ni = np.array([p["night"] for p in P]); cls = np.array([p["cls"] for p in P]); U = np.unique(ni); rng = np.random.default_rng(1)
    X = np.array([[p["lrate"], p["lam"], p["lwind"]] for p in P]); fl = np.array([float(Fl[p["pass_id"]]["15-45"]) for p in P])
    wo = {b: np.array([AT.amplitude(p["fs"], p["W"], tuple(map(float, r)), 2.0) for p in P]) for b, r in B.items() if b != "5-15"}
    R = [r for r in pickle.load(open(ROOT / "data/ztf/flicker_spectra.pkl", "rb")) if r["pass_id"] in {p["pass_id"] for p in P}]; by = defaultdict(list)
    for r in R:
        q = FC.bands(r)
        if q["ctrl_abs"] <= FC.CTRL_MAX: by[r["pass_id"]].append(np.interp(G, q["f"], np.where(q["lat"], q["net"], np.nan)))
    Y = np.nanmedian([np.nanmedian(by[p["pass_id"]], axis=0) for p in P], 0); m = lambda b: (G >= B[b][0]) & (G <= B[b][1])
    print(f"{len(P)} passes. Share of the observed wobble power given by swept tilt of the air seen in the flicker, by band; 95% night bootstrap for 15-45 Hz")
    with ProcessPoolExecutor(8) as ex:
        for L0 in L0S:
            M = list(ex.map(job, [(p, L0) for p in P], chunksize=8))
            for pn, (h, c) in PR.items():
                S = np.array([x[pn][0] for x in M]); T = np.array([x[pn][1] for x in M]); k = fl - np.log10(S[:, m("15-45")].mean(1))
                d = {b: k + np.log10((T[:, m(b)] * (G[m(b)] / 25) ** 2).mean(1)) - wo[b] for b in wo}; bs = [np.nanmedian(np.concatenate([d["15-45"][ni == n] for n in rng.choice(U, len(U))])) for _ in range(500)]
                med = np.median(S, 0); i = (G >= 5) & (G <= 100); e = np.log10(Y[i] / med[i]); e -= e.mean()
                co = {b: CS.fe_coefs(np.log10(S[:, m(b)].mean(1)), X, ni, cls) for b in ("5-15", "15-45")}
                print(f"L0 {L0:3.0f} m {pn:13s}: {10 ** np.nanmedian(d['15-45']):.2f} [{10 ** np.percentile(bs, 2.5):.2f}, {10 ** np.percentile(bs, 97.5):.2f}] | 45-90 Hz {10 ** np.nanmedian(d['45-90']):.2f} | 90-150 Hz {10 ** np.nanmedian(d['90-150']):.2f} | "
                      f"free seeing {CS.seeing(c[h >= 1000].sum() * 10 ** np.median(k)):.2f}\" | flicker shape misfit {np.std(e):.2f} dex | flicker (rate, airmass) 5-15 Hz {co['5-15'][0]:+.2f} {co['5-15'][1]:+.2f}, 15-45 Hz {co['15-45'][0]:+.2f} {co['15-45'][1]:+.2f}", flush=True)
