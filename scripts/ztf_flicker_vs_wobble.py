"""Post hoc (2026-12-24): does the high-altitude turbulence seen in the flicker account for the wobble of the same passes?
For each assumed height profile the flicker (15-45 Hz) fixes the C_n^2 scale; the swept-tilt model then predicts the wobble
amplitude (15-45 Hz, f^2-weighted, as ztf_amplitude_test). Also: do passes/nights with more flicker wobble more?
Figure: stacked flicker spectrum against swept and wind-only predictions."""
import csv, pickle, sys, warnings
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_amplitude_test as AT, ztf_consistency_scan as CS, ztf_flicker_check as FC  # noqa: E402
from trailseer import ztf  # noqa: E402
from trailseer.scintillation import LayerFlux  # noqa: E402

warnings.simplefilter("ignore")
Fl = {r["pass_id"]: r for r in csv.DictReader(open(ROOT / "data/ztf/flicker_passes.csv"))}
P = [p for p in CS.add_geometry(CS.load_passes()) if p["pass_id"] in Fl]
fl = np.array([float(Fl[p["pass_id"]]["15-45"]) for p in P]); wo = np.array([AT.amplitude(p["fs"], p["W"], (15., 45.), 2.0) for p in P])
ni = np.array([p["night"] for p in P]); f = np.arange(15., 45.1, 5.)
ref = LayerFlux(1e4, ztf.ZTF_APERTURE, ztf.ZTF_EPS); rng = np.random.default_rng(20261224); U = np.unique(ni)
print(f"{len(P)} passes, {len(U)} nights")
PR = CS.profiles(); out = {}
for L0 in (4., 8., 25.):
    sh = CS.Shape2(L0)
    for pn, (h, c) in PR.items():
        mf, mw = [], []
        for p in P:
            V, th = CS.layer_motion(p, h); X = p["X"]
            mf.append(np.log10(np.mean(sum(ci * X * (hi * X / 1e4) ** 2 * ref(f, v) for ci, hi, v in zip(c, h, V)))))
            mw.append(np.log10(np.mean(sum(ci * X / CS.J_REF * sh(f, v, t) for ci, v, t in zip(c, V, th)) * (f / AT.F_REF) ** 2)))
        d = (np.array(mw) + fl - np.array(mf)) - wo                     # log10 (wobble predicted from flicker / observed)
        b = [np.median(np.concatenate([d[ni == n] for n in rng.choice(U, len(U))])) for _ in range(1000)]
        out[L0, pn] = (np.median(d), np.array(mf), np.array(mw))
        see = CS.seeing(c[h >= 1000].sum() * 10 ** np.median(fl - np.array(mf)))
        print(f"   L0 {L0:4.0f} m {pn:13s}: share of the 25 Hz wobble power explained {10 ** np.median(d):5.2f} [{10 ** np.percentile(b, 2.5):.2f}, {10 ** np.percentile(b, 97.5):.2f}], free seeing {see:.2f}\"")
mf, mw = out[8., "HV-5/7 free"][1:]; rf, rw = fl - mf, wo - mw
dm = lambda x: CS.demean(ni, x)
print("strength after removing geometry (HV free, L0 8 m): within nights r = %.2f (p %.1e, n %d)" % (*spearmanr(dm(rf), dm(rw)), len(P)))
nm = np.array([[np.median(rf[ni == n]), np.median(rw[ni == n])] for n in U if (ni == n).sum() >= 5]); print("   night medians r = %.2f (p %.2g, %d nights); SD flicker %.2f, wobble %.2f dex" % (*spearmanr(*nm.T), len(nm), *nm.std(0)))

# figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = [r for r in pickle.load(open(ROOT / "data/ztf/flicker_spectra.pkl", "rb")) if r["pass_id"] in {p["pass_id"] for p in P}]
g = np.arange(5., 151., 5.); by = defaultdict(list)
for r in R:
    b = FC.bands(r)
    if b["ctrl_abs"] <= FC.CTRL_MAX: by[r["pass_id"]].append(np.interp(g, b["f"], np.where(b["lat"], b["net"], np.nan)))
Y = np.array([np.nanmedian(by[p["pass_id"]], axis=0) for p in P]); med = np.nanmedian(Y, 0)
bs = np.array([np.nanmedian(np.concatenate([Y[ni == n] for n in rng.choice(U, len(U))]), 0) for _ in range(500)])
fig, ax = plt.subplots(figsize=(7.2, 4.8)); ax.fill_between(g, *np.percentile(bs, [2.5, 97.5], axis=0), color="0.75", label="measured, 95% (night bootstrap)"); ax.plot(g, med, "k.-", lw=1)
i = (g >= 15) & (g <= 45)
for lab, sw, col in (("swept by the satellite", 1, "tab:blue"), ("blown by the wind only", 0, "tab:red")):
    for pn, ls in (("HV-5/7 free", "-"), ("single 10 km", "--")):
        h, c = PR[pn]; M = np.array([sum(ci * p["X"] * (hi * p["X"] / 1e4) ** 2 * ref(g, v) for ci, hi, v in zip(c, h, CS.layer_motion(p if sw else dict(p, vfp=p["vfp"] * 1e-6), h)[0])) for p in P])
        m = np.median(M, 0); m *= np.exp(np.mean(np.log(med[i] / m[i]))); ax.plot(g, m, ls, color=col, label=f"{lab}, {pn}"); e = np.log10(med / m)[(g >= 5) & (g <= 100)]; print(f"shape misfit 5-100 Hz, {lab}, {pn}: rms {np.sqrt(np.mean(e ** 2)):.2f} dex")
ax.set(xscale="log", yscale="log", xlabel="Frequency [Hz]", ylabel="Flicker power [1/Hz]", title=f"Brightness flicker of {len(P)} Starlink passes; models scaled to 15–45 Hz"); ax.set_ylim(med[g <= 120].min() / 6, med.max() * 8)
ax.set_xticks([5, 10, 20, 50, 100]); ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g")); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.legend(fontsize=8, loc="lower left"); ax.grid(alpha=.3)
fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_flicker.png", dpi=160)
