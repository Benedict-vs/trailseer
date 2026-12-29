#!/usr/bin/env python
"""Figure for docs/wobble_nights.md. usage: ztf_wobble_nights_figure.py TABLE.pkl OUT.png"""
import os, sys
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1] / "src")]
import ztf_image_motion_axis as IA, ztf_wobble_nights as WN  # noqa: E402
from trailseer import quality as Q, spectra  # noqa: E402

COL = dict(first="#257de0", conf="#f47230", new="#00b894"); INK, MUT = "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUT, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": 11, "axes.titlelocation": "left", "axes.titleweight": "bold"})


def main() -> None:
    rng = np.random.default_rng(1); T, d = WN.load(sys.argv[1]); ok = np.isfinite(d["A_mid"]) & np.isfinite(d["e_mid"]); X = np.column_stack([d["lX"], d["lr"]]); _, c, _, _ = WN.Mixed(d["A_mid"][ok], X[ok], d["night"][ok], d["pid"][ok], d["e_mid"][ok] ** 2, True).fit(); fv = X @ c
    N = {x["night"]: x for x in WN.night_values(d, c)}; fig, ax = plt.subplots(2, 2, figsize=(11.5, 8.6), constrained_layout=True)
    a = ax[0, 0]; r = d["A_mid"] - fv; k = np.flatnonzero(ok); i, j = np.triu_indices(len(k), 1); i, j = k[i], k[j]; same = d["night"][i] == d["night"][j]; sp = d["pid"][i] == d["pid"][j]; dt = np.abs(d["jd"][i] - d["jd"][j]) * 86400; D = (r[i] - r[j]) ** 2 - d["e_mid"][i] ** 2 - d["e_mid"][j] ** 2; U, ni = np.unique(d["night"], return_inverse=True)
    for lo, hi, s, m in ((0, 2, True, "o"), (2, 10, True, "o"), (10, 40, True, "o"), (60, 300, False, "s"), (300, 900, False, "s"), (900, 2700, False, "s"), (2700, 7200, False, "s"), (14400, 50000, False, "s")):
        q = same & (sp == s) & (dt >= lo) & (dt < hi); n, b = np.bincount(ni[i[q]], D[q], len(U)), np.bincount(ni[i[q]], minlength=len(U)); v = np.sqrt(n.sum() / b.sum()); w = [np.bincount(rng.integers(0, len(U), len(U)), minlength=len(U)) for _ in range(400)]; bs = np.sqrt(np.clip([(x @ n) / max(x @ b, 1) for x in w], 0, None)); a.errorbar(np.exp(np.mean(np.log(dt[q]))), v, bs.std(), fmt=m, color=COL["first"], ms=8, mfc=COL["first"] if s else "white", mew=1.8, capsize=0)
    v = np.sqrt(D[~same].mean()); a.axhline(v, color=MUT, lw=1.2, ls="--"); a.text(1, v + .006, "two different nights", color=INK); a.set_yticks(np.log10([1, 1.2, 1.4, 1.6, 1.8, 2, 2.2]), ["1", "×1.2", "×1.4", "×1.6", "×1.8", "×2", "×2.2"]); a.set_xscale("log"); a.set_ylim(0, .38); a.set_xlabel("time between the two sections [s]"); a.set_ylabel("typical ratio of the wobble power"); a.set_title("How much the strength differs")
    a.plot([], [], "o", color=COL["first"], ms=8, label="same streak"); a.plot([], [], "s", color=COL["first"], mfc="white", mew=1.8, ms=8, label="other streak, same night"); a.legend(frameon=False, loc="lower right"); a.set_xticks([1, 60, 3600, 36000], ["1 s", "1 min", "1 h", "10 h"]); a.set_xlabel("time between the two sections"); a.minorticks_off()
    a = ax[0, 1]; F = np.arange(10., 76., 5.); S = {}
    from scipy.signal import welch
    for t, g in zip(T, fv):
        n = int(round(.2 / t["dt"])); f, P = welch(t["y"], fs=1 / t["dt"], nperseg=n, detrend="linear"); f, P = f[1:], P[1:]; m = Q.lattice_mask(f, t["dt"], t["angle"]); y = np.where(m, (P - t["W"]) / spectra.transfer_along_track(f, t["dt"], t["sig_px"]) * (f / 25) ** 2, np.nan) / 10 ** (g - .15 * c[0]); S.setdefault(t["night"], {}).setdefault(t["pid"], []).append(y[np.round(F / f[0]).astype(int) - 1])
    for n in N:
        M = np.array([np.nanmean(np.array(v), 0) for v in S[n].values()]); y = 1e5 * np.nanmedian(M, 0); a.plot(F, y, color=COL["first"], lw=1.4, alpha=.45)
        if n == "20221124": a.text(75, y[-1] * 1.06, "24 Nov", ha="right", color=INK)
    a.set_yscale("log"); a.set_xlabel("frequency [Hz]"); a.set_ylabel("wobble power × (f / 25 Hz)²\n[10$^{-5}$ arcsec²/Hz, airmass 1.4]"); a.set_title("Mean spectrum of each night (30 nights)"); a.set_yticks([2, 5, 10, 20, 40], ["2", "5", "10", "20", "40"]); a.minorticks_off()
    a = ax[1, 0]
    for g in WN.LAB: L = [x for x in N.values() if x["tag"] == g]; a.errorbar([10 ** x["lsz"] for x in L], [1e5 * 10 ** x["A"] for x in L], np.array([[1e5 * (10 ** x["A"] - 10 ** (x["A"] - x["e"])), 1e5 * (10 ** (x["A"] + x["e"]) - 10 ** x["A"])] for x in L]).T, fmt="o", color=COL[g], ms=8, mec="white", mew=1, lw=1.3, label=WN.LAB[g])
    s = np.array([1.25, 2.7]); xs, ys = np.array([x["lsz"] for x in N.values()]), np.array([x["A"] for x in N.values()]); b, q = np.polyfit(xs, ys, 1); a.plot(s, 1e5 * 10 ** (b * np.log10(s) + q), color=MUT, lw=1.2, ls="--"); a.set_xscale("log"); a.set_yscale("log"); a.set_xticks([1.3, 1.6, 2, 2.5], ["1.3", "1.6", "2.0", "2.5"]); a.set_yticks([3, 5, 10, 20, 30], ["3", "5", "10", "20", "30"]); a.minorticks_off(); a.set_xlabel("image size from the header, at the zenith [pixel]"); a.set_ylabel("night's wobble power at 25 Hz, airmass 1.4\n[10$^{-5}$ arcsec²/Hz]"); a.set_title(f"Nights with blurrier images wobble more"); a.legend(frameon=False, loc="lower right", fontsize=9)
    a = ax[1, 1]; hid = 0
    for g, l in WN.link_data().items():
        for n in np.unique(l["night"]):
            k = np.flatnonzero(l["night"] == n); P = np.unique(l["pid"][k])
            if n not in N or len(k) < 8: continue
            G = [k[l["pid"][k] == u] for u in P]; h = lambda kk: IA.fit(l["q"], l["w"], [l["col"]], kk)[0][0]; e = np.std([h(np.concatenate([G[z] for z in rng.integers(0, len(G), len(G))])) for _ in range(300)])
            if e > 5: hid += 1; continue
            a.errorbar(1e5 * 10 ** N[n]["A"], -h(k), e, fmt="o", color=COL[g], ms=8, mec="white", mew=1, lw=1.3)
    a.axhline(0, color=MUT, lw=.8); a.set_xlabel("night's wobble power at 25 Hz, airmass 1.4 [10$^{-5}$ arcsec²/Hz]"); a.set_ylabel("horizontal minus vertical motion\n[10$^{-5}$ arcsec²/Hz, 20 Hz, airmass 2]"); a.set_title("The horizontal excess grows with the wobble"); a.text(.02, .97, f"{hid} nights with errors above 5 not shown", transform=a.transAxes, va="top", color=MUT, fontsize=9); fig.savefig(sys.argv[2], dpi=170)


if __name__ == "__main__":
    main()
