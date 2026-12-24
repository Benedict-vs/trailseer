"""Gallery: cross-track profiles of single 1-px (~0.5-0.8 ms) bins with the pipeline's template fit, brightness and position.
`python scripts/ztf_profile_gallery.py K` for example K (0 = brightest) of data/ztf/profile_examples.pkl."""
import pickle, sys
from pathlib import Path

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import median_filter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
k = int(sys.argv[1]) if len(sys.argv) > 1 else 0
o = pickle.load(open(ROOT / "data/ztf/profile_examples.pkl", "rb"))[k]
F, spl = o["fit"], CubicSpline(o["tp"], o["tT"], extrapolate=False); t = (F["s"] - F["s"][0]) * o["dt"]
flux = F["amp"] * F["width"]; ok = np.isfinite(flux); fl = flux / np.polyval(np.polyfit(t[ok], flux[ok], 3), t) - 1; mu = F["mu"] - np.polyval(np.polyfit(t[ok], F["mu"][ok], 3), t)
bins = np.linspace(60, len(t) - 60, 48).astype(int)
fig, ax = plt.subplots(6, 8, figsize=(19, 12.5), sharex=True, sharey=True)
for a, i in zip(ax.ravel(), bins):
    m = np.abs(o["s"] - F["s"][i]) < .5; p, v = o["p"][m], o["v"][m] - F["bkg"][i]; j = np.argsort(p); p, v = p[j], v[j]
    e = np.sqrt(np.maximum(o["v"][m][j], 1) / o["gain"] + (o["rn"] / o["gain"]) ** 2); n = np.nanmedian(F["amp"])
    g = np.linspace(-8, 8, 400); fit = np.nan_to_num(F["amp"][i] * spl((g - F["mu"][i]) / F["width"][i])); w = np.abs(p - F["mu"][i]) <= 6; com = np.sum((p * v)[w]) / np.sum(v[w])
    a.plot(g, fit / n, "-", color="tab:blue", lw=1.3); a.errorbar(p, v / n, e / n, fmt="k.", ms=4, lw=.7); a.axvline(F["mu"][i], color="tab:blue", lw=.8); a.axvline(com, color="tab:red", lw=.8, ls="--")
    a.set_title(f"{t[i]:.2f} s  light {100 * fl[i]:+.0f}%  χ² {F['chi2'][i]:.1f}", fontsize=8); a.set_xlim(-8, 8); a.set_ylim(-.15, 1.75)
fig.supxlabel("Across the streak [px, 1.01″]"); fig.supylabel("Brightness (1 = typical peak)", x=.004)
fig.suptitle(f"{o['pass_id'].split('_')[1]}, {o['counts']:.0f} electrons per {1e3 * o['dt']:.2f} ms: data (black), pipeline fit (blue), centre of light within ±6 px (red dashed)"); fig.tight_layout(rect=(.012, 0, 1, 1)); fig.savefig(ROOT / f"figures/ztf_profiles_{k}.png", dpi=95)
fig, ax = plt.subplots(4, 1, figsize=(15, 9), sharex=True); z = slice(400, 1100)
for a, y, l in zip(ax, (100 * fl, mu * 1.012, F["width"], F["chi2"]), ("Brightness\nflicker [%]", "Position [″]", "Width\n(1 = average)", "χ² per d.o.f.")):
    y = y - np.median(y[z]) if l.startswith(("Bright", "Pos")) else y; q = np.nanpercentile(y[z], [4, 96]); d = q[1] - q[0]      # stars run off the scale
    a.plot(t[z], y[z], "0.65", lw=.6); a.plot(t[z], median_filter(y, 9)[z], "k", lw=1.2); a.set_ylabel(l); a.grid(alpha=.3); a.set_ylim(q[0] - .6 * d, q[1] + .6 * d)
ax[-1].set_xlabel("Time along the streak [s]"); fig.tight_layout(); fig.savefig(ROOT / f"figures/ztf_profiles_{k}_series.png", dpi=95)
c = lambda a, b: np.corrcoef(a[ok] - median_filter(a[ok], 101), b[ok] - median_filter(b[ok], 101))[0, 1]
print(o["pass_id"], "correlations: brightness-width %.2f, brightness-chi2 %.2f, |position|-chi2 %.2f, width-chi2 %.2f" % (c(fl, F["width"]), c(fl, F["chi2"]), c(np.abs(mu - median_filter(mu, 101)), F["chi2"]), c(F["width"], F["chi2"])))
