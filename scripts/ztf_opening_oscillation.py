"""Does the oscillation after shutter opening (seen in the navigation-satellite trails) appear in the Starlink wobble? Exploratory.
Uses the stored frozen fits (framespectrum_v2_*.pkl, read only) and satpos_raw/satpos_ends of this folder. Run from the repo root."""
import csv
import pickle
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
import ztf_satpos_population as A  # noqa: E402

BASE = Path("/export/data/bschuber")
EXP = {(e["pass_id"], e["ccd"], e["qid"]): e["dt"] for e in A.load("satpos_ends.csv") if e["end"] == "open"}
rows = []
for f in ("windsign", "conf"):
    for r in pickle.load(open(ROOT / f"data/ztf/satpos_raw_{f}.pkl", "rb")):
        p = BASE / r["sample"] / r["dir"] / f"framespectrum_v2_{r['name']}.pkl"
        if r["error"] or not p.exists():
            continue
        fs = pickle.load(open(p, "rb")); y, t = np.asarray(fs.y), np.asarray(fs.t)
        fwd = (r["t"][-1] - r["t"][0]) > 0                              # does time run along +s?
        tt = t if fwd else t[-1] - t[::-1]; yy = y if fwd else y[::-1]   # time from the first lit sample
        rows.append(dict(y=yy, t=tt, dt=fs.dt, opened=(r["pass_id"], r["ccd"], r["qid"]) in EXP, z=r["pass_id"], first=min(r["t"])))
print(len(rows), "quadrants with a stored fit;", sum(r["opened"] for r in rows), "begin with the shutter opening")


def power(r: dict, lo: float, hi: float, a: float, b: float) -> float:
    """Mean power of the wobble in lo..hi Hz over the section a..b s after the first sample (Hann window)."""
    k = (r["t"] >= a) & (r["t"] < b)
    if k.sum() * r["dt"] < 0.95 * (b - a):
        return np.nan
    y = r["y"][k]; y = y - np.polyval(np.polyfit(r["t"][k], y, 1), r["t"][k]); w = np.hanning(len(y))
    P = np.abs(np.fft.rfft(y * w)) ** 2 * 2 * r["dt"] / np.sum(w ** 2); f = np.fft.rfftfreq(len(y), r["dt"]); m = (f >= lo) & (f <= hi)
    return float(P[m].mean())


rng = np.random.default_rng(1)
O, N = [r for r in rows if r["opened"]], [r for r in rows if not r["opened"] and r["first"] > 5]
for lo, hi in ((2.5, 6), (5, 15), (15, 45), (45, 75)):
    a = np.log10([x for r in O if np.isfinite(x := power(r, lo, hi, 0, 0.8))]); b = np.log10([x for r in N if np.isfinite(x := power(r, lo, hi, 0, 0.8))])
    d = [np.median(rng.choice(a, len(a))) - np.median(rng.choice(b, len(b))) for _ in range(4000)]
    print(f"{lo:4}-{hi} Hz: first 0.8 s after opening against ordinary sections: {np.median(a) - np.median(b):+.2f} dex, 95% [{np.percentile(d, 2.5):+.2f}, {np.percentile(d, 97.5):+.2f}]  ({len(a)} and {len(b)} sections)")

b = np.nanmedian([np.log10(power(r, 2.5, 6, 0, 0.8)) for r in N])
print("decay of the 2.5-6 Hz excess after opening [dex]:", {f"{x:.1f}-{x + 0.8:.1f} s": (round(float(np.nanmedian(v := [np.log10(power(r, 2.5, 6, x, x + 0.8)) for r in O]) - b), 2), int(np.isfinite(v).sum())) for x in (0, 0.4, 0.8, 1.2)})

# ---------------------------------------------------------------- figure: two navigation-satellite trails and the Starlink bands
import ztf_gnss_measure as M  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
for (d, s), c, off in zip((("20221006444433_f655_c03_q3", "E27"), ("20220610351458_f724_c01_q2", "C36"), ("20220723329502_f542_c13_q3", "E19")), ("#2a6f97", "#c8553d", "#6b8e4e"), (1.6, 0.8, 0)):
    m = M.measure(ROOT / "data/ztf" / d, s); n = 5; k = len(m["ts"]) // n * n
    Sb = np.nanmean(m["S"][:k].reshape(-1, n, len(m["p"])), 1); tb = m["ts"][:k].reshape(-1, n).mean(1); lc = M.light(Sb, m["p"], 0.0, 1.0); lc /= np.nanmedian(lc[(tb > 5) & (tb < 25)])
    ax[0].plot(tb + 0.3, lc + off, color=c, lw=1); ax[0].text(4.35, 1.17 + off, f"{s}, {d[:4]}-{d[4:6]}-{d[6:8]}", color=c, ha="right")
ax[0].set(xlim=(-0.4, 4.4), ylim=(-0.1, 3.5), xlabel="time since the shutter opened [s]", ylabel="brightness along the trail (shifted by 0.8)")
ax[0].set_title("Navigation satellites: about 4 Hz after opening on some images", loc="left")
B = ((2.5, 6), (5, 15), (15, 45), (45, 75)); q = []
for lo, hi in B:
    a, b = (np.log10([x for r in G if np.isfinite(x := power(r, lo, hi, 0, 0.8))]) for G in (O, N)); d = [np.median(rng.choice(a, len(a))) - np.median(rng.choice(b, len(b))) for _ in range(4000)]
    q.append((np.median(a) - np.median(b), *np.percentile(d, [2.5, 97.5])))
q = np.array(q); ax[1].errorbar(range(4), q[:, 0], [q[:, 0] - q[:, 1], q[:, 2] - q[:, 0]], fmt="o", color="#2a6f97", capsize=3); ax[1].axhline(0, color="k", lw=0.8)
ax[1].set_xticks(range(4), [f"{lo:g} to {hi} Hz" for lo, hi in B]); ax[1].set(xlim=(-0.5, 3.5), ylabel="wobble power, first 0.8 s against ordinary [dex]")
ax[1].set_title("Starlink wobble: excess below about 5 Hz only", loc="left"); fig.savefig(ROOT / "figures/ztf_opening_oscillation.png", dpi=150)
