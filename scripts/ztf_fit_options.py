"""Pictures of how the streak-fit options differ and how they performed (docs/spec_joint_fit.md), on the SEEN quadrant of
the walk-through and from the stored validation results. Nothing is run on new data; the frozen chain is not changed.

Options: frozen fit, smoothed profile, fixed stretch, and the new fit (streakfit.py) with each pixel in its own bin, shared
linearly between two bins, or shared by area.

usage: ztf_fit_options.py --records DIR --k8 DIR --cases DIR --harness FILE --out DIR
   records  laptop.npz, server.npz, truth_laptop.npz, synthetic.npz of ztf_machine_check.py
   k8       k8_laptop.npz, k8_server.npz (new fit on the walk-through quadrant, computed on each machine)
   cases    result_<fit>.pkl of ztf_joint_fit_validation.py
   harness  fitval_variants.pkl (harness of 12-24 with the fixed-stretch variant)"""
from __future__ import annotations

import argparse
import json
import pickle
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from scipy.interpolate import CubicSpline
from scipy.ndimage import median_filter
from scipy.signal import savgol_filter

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
warnings.simplefilter("ignore")
import ztf_fit_walkthrough as WT  # noqa: E402
import ztf_joint_fit_validation as JV  # noqa: E402
import ztf_machine_check as MC  # noqa: E402
from trailseer import streak, streakfit as SF  # noqa: E402

K_COST = WT.OBJECTIVE_BIN        # the bin of the walk-through's cost map
C4 = {"light": "#eda100", "dark": "#c98500"}
BANDS = ("5-15", "15-45", "45-90", "90-150", "150-300", "300-0.9Nyq")
BAND_LABEL = ("5–15", "15–45", "45–90", "90–150", "150–300", "above 300")


def chi2_sigma(pk, vk, sig, prof, mu, w):
    """chi2 of one bin at (mu, w) with given noise per pixel; scale and background solved linearly."""
    t = prof((pk - mu[..., None]) / w[..., None]); wt = 1.0 / sig ** 2
    sw, st, stt, sv, stv = wt.sum(), (wt * t).sum(-1), (wt * t * t).sum(-1), (wt * vk).sum(), (wt * t * vk).sum(-1)
    det = sw * stt - st ** 2; amp, bkg = (sw * stv - st * sv) / det, (stt * sv - st * stv) / det
    return (wt * (amp[..., None] * t + bkg[..., None] - vk) ** 2).sum(-1)


class Options(WT.Painter):
    def __init__(self, d: WT.Data, theme: str, out: Path, X: dict):
        super().__init__(d, theme, out, {}); self.X = X; self.t = dict(self.t, c4=C4[theme])

    def note(self, ax, text, xy, xytext, **kw):
        ax.annotate(text, xy, xytext=xytext, textcoords="offset points", color=self.t["fg"], fontsize=9.5,
                    arrowprops=dict(arrowstyle="-", color=self.t["muted"], lw=0.8), **kw)

    # 1 ----------------------------------------------------------------------------------------------------- profiles
    def profiles(self) -> None:
        d, t, X = self.d, self.t, self.X
        tp, tT = d.L["tpl2_p"], d.L["tpl2_T"]; fine = np.linspace(-8, 8, 16001)
        def centred(f, f1=None):
            y = f(fine); x0 = fine[np.argmax(y)]; h = y.max()
            return (lambda x: f(x + x0) / h), (lambda x: f1(x + x0) / h)
        sf = CubicSpline(tp, tT); ss = CubicSpline(tp, WT.smoothed(tT)); pj = X["prof"]
        F, F1 = centred(sf, sf.derivative()); S, S1 = centred(ss, ss.derivative()); J, J1 = centred(pj.spline, pj.d1)
        fig, (a, b, c) = plt.subplots(1, 3, figsize=(10, 4.3), constrained_layout=True)
        x = np.linspace(-4, 4, 1601)
        for f_, col, lw in ((F, t["c1"], 2.6), (S, t["c2"], 1.6), (J, t["c3"], 1.0)):
            a.plot(x, f_(x), color=col, lw=lw)
        a.set_xlabel("distance from the centre [px]"); a.set_ylabel("profile (peak = 1)"); a.set_title("A  The whole profile")
        x = np.linspace(2.0, 7.0, 3001); m = (tp > 2.0) & (tp < 7.0)
        b.plot(x, F(x), color=t["c1"], lw=0.9); b.plot(x, S(x), color=t["c2"], lw=1.6); b.plot(x, J(x), color=t["c3"], lw=1.8)
        kn = SF.knot_vector(pj.xmax); kn = kn[(kn > 2.0) & (kn < 7.0)]
        b.plot(kn, np.full_like(kn, -0.0085), "|", ms=9, mew=1.4, color=t["c3"])
        b.set_ylim(-0.011, 0.075); b.set_xlim(2.0, 7.0); b.set_xlabel("distance from the centre [px]"); b.set_title("B  The wing, enlarged")
        b.annotate("frozen: median in 0.05-px steps (thin),\nand the same smoothed over 1 px (thick)", (2.72, float(S(2.72))), xytext=(0.20, 0.84), textcoords="axes fraction",
                   color=t["fg"], fontsize=9.5, arrowprops=dict(arrowstyle="-", color=t["muted"], lw=0.8))
        self.note(b, "new fit: spline on fixed\nknots (ticks), fitted with\nthe bins' backgrounds", (4.3, float(J(4.3))), (10, 52))
        x = np.linspace(0.4, 3.2, 2801)
        c.plot(x, F1(x), color=t["c1"], lw=0.9); c.plot(x, S1(x), color=t["c2"], lw=1.6); c.plot(x, J1(x), color=t["c3"], lw=1.8)
        c.set_xlabel("distance from the centre [px]"); c.set_ylabel("slope of the profile [1/px]"); c.set_title("C  Slope, which the fit of the centre uses")
        d.numbers.update(profile=dict(frozen_points=int(len(tp)), frozen_step=0.05, knots=int(len(SF.knot_vector(pj.xmax)) - 8), coefficients=int(len(pj.coef) - 4),
                                      slope_rms_frozen_minus_new=float(np.std(F1(x) - J1(x))), slope_rms_smooth_minus_new=float(np.std(S1(x) - J1(x))), slope_peak=float(np.abs(J1(x)).max()),
                                      wing_rms_frozen_minus_new=float(np.std(F(np.linspace(2, 7, 2001)) - J(np.linspace(2, 7, 2001)))),
                                      at_3px=dict(frozen=float(S(3.0)), new=float(J(3.0))), at_6px=dict(frozen=float(S(6.0)), new=float(J(6.0))),
                                      frozen_below_zero_from=float(np.linspace(2, 9, 1401)[np.argmax(S(np.linspace(2, 9, 1401)) < 0)]),
                                      fwhm=dict(frozen=float(np.ptp(fine[F(fine) > 0.5])), new=float(np.ptp(fine[J(fine) > 0.5])))))
        self.save(fig, "o1_profiles")

    # 2 --------------------------------------------------------------------------------------------------------- cost
    def cost(self) -> None:
        d, t, X, k = self.d, self.t, self.X, K_COST
        pk, vk, err = d.bin_pixels(k); bJ = X["fit"]; pj = X["prof"]
        # frozen fit, round 1 (both machines still use the same profile there), as in the walk-through
        pf = WT.profile_model(d.L["tpl1_p"], d.L["tpl1_T"]); muL, wL, muS, wS = d.L["tpl1_mu"][k], d.L["tpl1_width"][k], d.S["tpl1_mu"][k], d.S["tpl1_width"][k]
        mu = np.linspace(muL - 0.10, muL + 0.10, 321); w = np.linspace(wL - 0.085, wL + 0.14, 361); MU, WW = np.meshgrid(mu, w); Cf = WT.chi2_linear(d, k, pf, MU, WW)
        # new fit: its own profile, its own noise (from the model at the solution)
        A, m0, B, w0 = bJ.amp[k], bJ.mu[k], bJ.bkg[k], bJ.width[k]; sig = np.sqrt(np.maximum(A * pj((pk - m0) / w0) + B, 1.0) / d.gain + (d.read_noise / d.gain) ** 2)
        mu2 = np.linspace(m0 - 0.10, m0 + 0.10, 321); w2 = np.linspace(w0 - 0.085, w0 + 0.14, 361); MU2, WW2 = np.meshgrid(mu2, w2); Cj = chi2_sigma(pk, vk, sig, pj, MU2, WW2)
        fig, (a, b, c) = plt.subplots(1, 3, figsize=(10, 4.4), constrained_layout=True)
        mark = dict(mec=t["c2"], mfc="none", mew=2.0, ls="none"); box = dict(color=t["fg"], fontsize=9.5, bbox=dict(boxstyle="round,pad=0.25", fc=t["bg"], ec="none", alpha=0.85))
        for ax, x_, y_, C in ((a, mu, w, Cf), (b, mu2, w2, Cj)):
            im = ax.pcolormesh(x_, y_, np.clip(C - C.min(), 0, 8), cmap=self.ramp.reversed(), vmin=0, vmax=8, rasterized=True)
            ax.grid(False); ax.set_xlabel("centre μ [px]"); ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
        cb = fig.colorbar(im, ax=[a, b], location="bottom", shrink=0.6, pad=0.03, aspect=40); cb.set_label("χ² above the lowest value (clipped at 8)", color=t["muted"]); cb.outline.set_visible(False)
        a.plot(muL, wL, marker="o", ms=11, **mark); a.plot(muS, wS, marker="s", ms=10, **mark); a.set_ylabel("stretch w")
        a.annotate("laptop", (muL, wL), xytext=(14, -18), textcoords="offset points", **box); a.annotate("server", (muS, wS), xytext=(-14, 14), textcoords="offset points", ha="right", **box)
        a.set_title("A  Frozen fit: cost of one bin")
        kS = float(X["k8s"]["hard_mu"][k]), float(X["k8s"]["hard_width"][k])
        b.plot(m0, w0, marker="o", ms=11, **mark); b.plot(*kS, marker="s", ms=10, **mark)
        b.annotate("laptop and server", (m0, w0), xytext=(14, 16), textcoords="offset points", **box); b.set_title("B  New fit: same bin")
        # cut along the stretch with the centre re-fitted at every stretch, final profiles
        prof = {"frozen": WT.profile_model(d.L["tpl2_p"], d.L["tpl2_T"]), "smoothed": WT.profile_model(d.L["tpl2_p"], WT.smoothed(d.L["tpl2_T"])), "new": pj}
        best = {"frozen": (d.L["tpl2_mu"][k], d.L["tpl2_width"][k]), "smoothed": (d.L["tpl2_mu"][k], d.L["tpl2_width"][k]), "new": (m0, w0)}; dips = {}
        for name, col, lw in (("frozen", t["c1"], 1.0), ("smoothed", t["c2"], 1.5), ("new", t["c3"], 1.9)):
            mc, wc = best[name]; ww = np.linspace(wc - 0.12, wc + 0.16, 1401); mm = np.linspace(mc - 0.12, mc + 0.12, 97); MM, W2 = np.meshgrid(mm, ww)
            C = (chi2_sigma(pk, vk, sig, prof[name], MM, W2) if name == "new" else WT.chi2_linear(d, k, prof[name], MM, W2)).min(1)
            c.plot(ww, C - C.min(), color=col, lw=lw); dips[name] = int(max(len(WT.find_peaks(-C, prominence=0.05)[0]), 1)); best[name] = ww[np.argmin(C)]
        self.note(c, "frozen", (0.921, 5.6), (22, -2)); self.note(c, "smoothed", (0.914, 4.2), (30, -14)); self.note(c, "new fit", (0.835, 3.6), (-44, 12), ha="right")
        c.set_ylim(-0.3, 8); c.set_xlim(0.78, 1.04); c.set_xlabel("stretch w (centre re-fitted at every w)"); c.set_ylabel("χ² above lowest"); c.set_title("C  Along the stretch, three profiles")
        d.numbers.update(cost=dict(bin=k, dips=dips, frozen_laptop=[float(muL), float(wL)], frozen_server=[float(muS), float(wS)], new_laptop=[float(m0), float(w0)], new_server=list(kS),
                                   new_machine_diff=float(abs(m0 - kS[0]))))
        self.save(fig, "o2_cost")

    # 3 --------------------------------------------------------------------------------------------------- assignment
    def assignment(self) -> None:
        d, t, k = self.d, self.t, self.k0
        fig = plt.figure(figsize=(10, 7.6), constrained_layout=True); gs = fig.add_gridspec(2, 2)
        s_mid = 0.5 * (d.edges[k] + d.edges[k + 1]); mid = self.pt(d.geom, s_mid, 0.0); half = 9; x0, y0 = int(round(mid[0])) - half, int(round(mid[1])) - half
        Y, X_ = np.mgrid[y0:y0 + 2 * half + 1, x0:x0 + 2 * half + 1]; xs, ys = X_.ravel(), Y.ravel()
        sp = (xs - d.geom.centre[0]) * d.geom.u[0] + (ys - d.geom.centre[1]) * d.geom.u[1]; pp = (xs - d.geom.centre[0]) * d.geom.n[0] + (ys - d.geom.centre[1]) * d.geom.n[1]
        cut = d.img[y0:y0 + 2 * half + 1, x0:x0 + 2 * half + 1]; sky = float(np.median(d.img)); out = {}
        for i, (mode, title) in enumerate((("hard", "A  Own bin: each pixel whole, by its centre"), ("lin", "B  Linear: shared between two bins"), ("area", "C  Area: shared by overlap with the bin"))):
            ax = fig.add_subplot(gs[i // 2, i % 2])
            ax.imshow(cut, origin="lower", cmap="gray", interpolation="nearest", extent=(x0 - 0.5, x0 + 2 * half + 0.5, y0 - 0.5, y0 + 2 * half + 0.5), vmin=sky - 30, vmax=np.percentile(cut, 99.7), alpha=0.55)
            wgt = np.asarray(SF.bin_weights(sp, d.edges, d.geom.u, mode)[:, k].todense()).ravel() * (np.abs(pp) < WT.HALF_WIDTH)
            for xx, yy, ww in zip(xs, ys, wgt):
                if ww > 0.004:
                    ax.add_patch(Rectangle((xx - 0.5, yy - 0.5), 1, 1, facecolor=WT.ON_IMAGE["bin"], alpha=min(0.92 * ww + 0.04, 0.96), edgecolor="black", lw=0.3))
                    if mode != "hard" and ww > 0.08: ax.text(xx, yy, "1" if ww > 0.95 else f".{int(round(10 * ww))}", ha="center", va="center", fontsize=6.2, color="black")
            for e in (d.edges[k], d.edges[k + 1]):
                ax.plot(*np.array([self.pt(d.geom, e, q) for q in (-14, 14)]).T, color="white", lw=1.2)
            ax.plot(*np.array([self.pt(d.geom, s_mid + q, 0.0) for q in (-20, 20)]).T, color=WT.ON_IMAGE["line"], lw=1.2)
            ax.set_xlim(x0 - 0.5, x0 + 2 * half + 0.5); ax.set_ylim(y0 - 0.5, y0 + 2 * half + 0.5); self.image_axes(ax); ax.set_title(title); ax.set_xlabel("x [px]"); ax.set_ylabel("y [px]")
            ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(5)); ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(5))
            full = np.asarray(SF.bin_weights(d.s, d.edges, d.geom.u, mode)[:, k].todense()).ravel(); out[mode] = dict(pixels=int((full > 0.004).sum()), weight=float(full.sum()))
        ax = fig.add_subplot(gs[1, 1]); off = np.linspace(-1.6, 1.6, 1281); edges = np.arange(0.0, 7.0); s_ = 3.5 + off
        for mode, col, lw, lab, xy in (("hard", t["c1"], 1.8, "own bin", (0.52, 0.93)), ("lin", t["c2"], 1.8, "linear", (0.62, 0.42)), ("area", t["c3"], 1.8, "area", (-0.98, 0.16))):
            ax.plot(off, np.asarray(SF.bin_weights(s_, edges, d.geom.u, mode)[:, 3].todense()).ravel(), color=col, lw=lw); ax.annotate(lab, xy, color=t["fg"], fontsize=9.5)
        ax.set_xlabel("pixel centre, measured along the streak from the bin's centre [px]"); ax.set_ylabel("weight of the pixel in the bin"); ax.set_title("D  The three rules as curves"); ax.set_ylim(-0.03, 1.08)
        d.numbers.update(assignment=out, footprint_px=float(abs(d.geom.u[0]) + abs(d.geom.u[1])))
        self.save(fig, "o3_assignment")

    # 4 ------------------------------------------------------------------------------------------------------ stretch
    def stretch(self) -> None:
        d, t, X = self.d, self.t, self.X; b, bs = X["fit"], X["fit_syn"]
        fig, (a, c) = plt.subplots(1, 2, figsize=(10, 3.9), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.7, 1]))
        ok = np.isfinite(b.width); tms = (b.s[ok] - b.s[ok][0]) / float(d.row["rate_px_s"]); w = b.width[ok]
        a.plot(tms, w, color=t["c1"], lw=0.5, alpha=0.55); a.plot(tms, median_filter(w, 51, mode="nearest"), color=t["c2"], lw=1.8)
        a.set_ylim(0.72, 1.32); a.set_xlim(tms[0], tms[-1]); a.set_xlabel("time along the streak [s]"); a.set_ylabel("stretch w"); a.set_title("A  Stretch of every bin (new fit, own bins)")
        self.note(a, "running median over 51 bins", (tms[len(w) // 3], float(median_filter(w, 51, mode="nearest")[len(w) // 3])), (20, 42))
        bins = np.linspace(0.7, 1.3, 61); ws = bs.width[np.isfinite(bs.width)]
        c.hist(ws, bins, color=t["c3"], alpha=0.9, density=True); c.hist(w, bins, color=t["c1"], alpha=0.75, density=True)
        c.set_xlabel("stretch w"); c.set_ylabel("share of bins (density)"); c.set_title("B  Real streak against a synthetic one"); c.grid(axis="x", visible=False)
        c.annotate("synthetic streak,\nconstant profile:\nnoise only", (1.045, 0.75 * c.get_ylim()[1]), color=t["fg"], fontsize=9.5); c.annotate("real streak", (1.13, 0.16 * c.get_ylim()[1]), color=t["fg"], fontsize=9.5)
        half = lambda x: float(np.diff(np.percentile(x, [16, 84]))[0] / 2)
        d.numbers.update(stretch=dict(real_spread=half(w), synthetic_spread=half(ws), slow_spread=half(median_filter(w, 51, mode="nearest")), real_5_95=[float(q) for q in np.percentile(w, [5, 95])]))
        self.save(fig, "o4_stretch")

    # 5 ------------------------------------------------------------------------------------------------------- solver
    def solver(self) -> None:
        d, t, X, k = self.d, self.t, self.X, self.k0
        fig = plt.figure(figsize=(10, 6.6), constrained_layout=True); gs = fig.add_gridspec(2, 6)
        nb = 6; sel = (d.s >= d.edges[k]) & (d.s < d.edges[k + nb])
        near = (d.s >= d.edges[k] - 1.5) & (d.s < d.edges[k + nb] + 1.5)
        for i, (mode, title) in enumerate((("hard", "own bin"), ("lin", "linear sharing"), ("area", "area sharing"))):
            ax = fig.add_subplot(gs[0, 2 * i:2 * i + 2]); F = SF.bin_weights(d.s[near], d.edges[k:k + nb + 1], d.geom.u, mode)
            pat = np.kron(np.asarray((F.T @ F).todense()) > 1e-9, np.ones((4, 4)))
            ax.imshow(pat, cmap=self.ramp, vmin=0, vmax=1.35, interpolation="nearest"); ax.grid(False)
            for q in range(1, nb): ax.axhline(4 * q - 0.5, color=t["bg"], lw=1.0); ax.axvline(4 * q - 0.5, color=t["bg"], lw=1.0)
            ax.set_xticks(np.arange(nb) * 4 + 1.5, [f"bin {j + 1}" for j in range(nb)], fontsize=8); ax.set_yticks(np.arange(nb) * 4 + 1.5, [f"bin {j + 1}" for j in range(nb)], fontsize=8)
            for side in ax.spines.values(): side.set_visible(False)
            ax.set_title(("A  Which unknowns are coupled: " if i == 0 else "") + title)
        a = fig.add_subplot(gs[1, :3]); names = ["frozen", "smoothed profile", "new fit, own bins", "new fit, area sharing"]; rest = np.array([X["t_frozen"] - X["t_first"], X["t_smooth"] - X["t_first"], X["t_hard"], X["t_area"]]); y = np.arange(4)[::-1]
        a.barh(y, np.full(4, X["t_first"]), height=0.52, color=t["muted"], edgecolor=t["bg"], linewidth=2); a.barh(y, rest, left=X["t_first"], height=0.52, color=t["c1"], edgecolor=t["bg"], linewidth=2)
        for yy, r in zip(y, rest): a.text(X["t_first"] + r + 1.5, yy, f"{X['t_first'] + r:.0f} s", va="center", color=t["fg"], fontsize=10)
        a.set_yticks(y, names); a.set_xlim(0, 128); a.set_xlabel("seconds for one quadrant (laptop, one core)"); a.grid(axis="y", visible=False); a.set_title("B  Time: first pass (grey) and the rest")
        c = fig.add_subplot(gs[1, 3:]); st = d.status(d.L, "tpl2")[d.fitted]; inf = X["info"]
        rows = [("frozen", [int(np.isin(st, (2, 4)).sum()), int((st == 3).sum()), int((st == 0).sum())]), ("new fit,\nown bins", [inf["converged"] - inf["held"], inf["held"], inf["missing"]])]
        labs = [("at a minimum", t["c1"]), ("stopped short\nor held at a limit", t["c3"]), ("gave up", t["c2"])]
        for yy, (name, vals) in zip((1, 0), rows):
            left = 0
            for (lab, col), v in zip(labs, vals):
                c.barh(yy, v, left=left, height=0.46, color=col, edgecolor=t["bg"], linewidth=2)
                if v > 150: c.text(left + v / 2, yy - 0.30, f"{v}", ha="center", va="top", color=t["fg"], fontsize=10)
                left += v
        left = 0
        for (lab, col), v in zip(labs, rows[0][1]):
            c.text(left + v / 2, 1.30, lab, ha="center", va="bottom", color=t["fg"], fontsize=9.5); left += v
        c.text(len(d.fitted), -0.30, f"{rows[1][1][1]} held, {rows[1][1][2]} gave up", ha="right", va="top", color=t["fg"], fontsize=10)
        c.set_yticks((1, 0), [r[0] for r in rows]); c.set_xlim(0, len(d.fitted)); c.set_ylim(-0.75, 2.05); c.grid(False); c.tick_params(labelbottom=False); c.spines["bottom"].set_visible(False); c.spines["left"].set_visible(False)
        c.set_title(f"C  How the {len(d.fitted)} bin fits ended")
        d.numbers.update(solver=dict(frozen=rows[0][1], new=rows[1][1], times=dict(first=X["t_first"], frozen=X["t_frozen"], smooth=X["t_smooth"], hard=X["t_hard"] + X["t_first"], area=X["t_area"] + X["t_first"])))
        self.save(fig, "o5_solver")

    # 6 ------------------------------------------------------------------------------------------------------ results
    def results(self) -> None:
        d, t, X = self.d, self.t, self.X; R = X["R"]; key = lambda r: (r["kind"], r["id"], r["angle"]); ref = {key(r): r for r in R["frozen"]}; out = {}
        fig = plt.figure(figsize=(10, 8.4), constrained_layout=True); gs = fig.add_gridspec(2, 2); a, b, c, e = (fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2))
        rb = lambda n: [r for r in R[n] if r["kind"] == "B"]; x = np.arange(5)
        series = [("smoothed profile", t["c2"], "o", lambda bnd: [r["r"][1]["harness"][bnd][1] / ref[key(r)]["r"][1]["harness"][bnd][1] for r in rb("smooth21")]),
                  ("new fit, own bins", t["c1"], "s", lambda bnd: [r["r"][1]["harness"][bnd][1] / ref[key(r)]["r"][1]["harness"][bnd][1] for r in rb("hard")]),
                  ("new fit, area sharing", t["c3"], "D", lambda bnd: [r["r"][1]["harness"][bnd][1] / ref[key(r)]["r"][1]["harness"][bnd][1] for r in rb("area")]),
                  ("fixed stretch", t["c4"], "^", lambda bnd: [r["res"][("linear2", 1)][bnd][1] / r["res"][("frozen", 1)][bnd][1] for r in X["harness_B"]])]
        a.axhline(1, color=t["muted"], lw=1.0)
        for j, (lab, col, mk, f_) in enumerate(series):
            v = np.array([JV.boot(f_(bnd)) for bnd in BANDS[:5]]); a.errorbar(x + (j - 1.5) * 0.14, v[:, 0], v[:, 1], fmt=mk, ms=6, color=col, ecolor=t["muted"], elinewidth=0.9, mec="none", label=lab); out[lab] = v[:, 0].round(3).tolist()
        a.set_xticks(x, BAND_LABEL[:5]); a.set_xlabel("frequency band [Hz]"); a.set_ylabel("noise relative to the frozen fit"); a.set_title("A  Noise (wave-optics streaks; frozen = 1)"); a.grid(axis="x", visible=False); a.set_ylim(0.72, 1.66)
        a.legend(loc="upper center", ncol=2, fontsize=9.5, labelcolor=t["fg"], handletextpad=0.3, columnspacing=1.2)
        x6 = np.arange(6); b.axhline(1, color=t["muted"], lw=1.0)
        for j, (n, lab, col, mk) in enumerate((("frozen", "frozen", t["c4"], "^"), ("hard", "new fit, own bins", t["c1"], "s"), ("area", "new fit, area sharing", t["c3"], "D"))):
            v = np.array([JV.boot([r["r"][1]["bin"][bnd][0] for r in rb(n)]) for bnd in BANDS]); b.errorbar(x6 + (j - 1) * 0.16, v[:, 0], v[:, 1], fmt=mk, ms=6, color=col, ecolor=t["muted"], elinewidth=0.9, mec="none", label=lab); out["gain " + lab] = v[:, 0].round(3).tolist()
        b.set_xticks(x6, BAND_LABEL); b.set_xlabel("frequency band [Hz]"); b.set_ylabel("response to the true centre (1 is right)"); b.set_title("B  Response (wave-optics streaks)"); b.grid(axis="x", visible=False)
        b.legend(loc="lower left", fontsize=9.5, labelcolor=t["fg"], handletextpad=0.3)
        ra = lambda n: sorted([r for r in R[n] if r["kind"] == "A"], key=lambda r: r["angle"]); rng = np.random.default_rng(3)
        for j, (n, lab, col, mk) in enumerate((("hard", "own bins", t["c1"], "s"), ("lin", "linear sharing", t["c2"], "o"), ("area", "area sharing", t["c3"], "D"))):
            m = np.array([100 * r["r"][1]["bin"]["miss"] for r in ra(n)]); c.plot(j + rng.uniform(-0.16, 0.16, len(m)), np.maximum(m, 0.02), ls="none", marker=mk, ms=6, color=col, mec="none", alpha=0.85)
            c.plot([j - 0.3, j + 0.3], [max(np.median(m), 0.02)] * 2, color=t["fg"], lw=1.4); out["lost " + lab] = dict(median=float(np.median(m)), mean=float(m.mean()), over90=int((m > 90).sum()), over50=int((m > 50).sum()))
        c.axhline(0.5, color=t["muted"], lw=1.0, ls=(0, (4, 3))); c.annotate("limit set\nbeforehand:\n0.5%", (0.36, 0.56), color=t["fg"], fontsize=9.5, va="bottom")
        c.set_yscale("log"); c.set_ylim(0.015, 150); c.set_yticks([0.02, 0.1, 1, 10, 100], ["0", "0.1", "1", "10", "100"]); c.set_xticks(range(3), ["new fit,\nown bins", "new fit,\nlinear sharing", "new fit,\narea sharing"])
        c.set_xlim(-0.5, 2.5); c.set_ylabel("bins returned as missing [%]"); c.set_title("C  Bins lost, one mark per injected section (bar: median)"); c.grid(axis="x", visible=False); c.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        for lab, col, A_, B_, xy in (("frozen fit", t["c2"], d.L["tpl2_mu"], d.S["tpl2_mu"], (1.2e-6, 0.30)), ("new fit, own bins", t["c1"], X["k8l"]["hard_mu"], X["k8s"]["hard_mu"], (1.2e-8, 0.62))):
            dd = np.abs(A_ - B_); dd = np.sort(np.clip(dd[np.isfinite(dd)], 1e-13, None)); e.semilogx(dd, np.arange(1, len(dd) + 1) / len(dd), color=col); e.annotate(lab, xy, color=t["fg"], fontsize=9.5)
            out["machines " + lab] = dict(median=float(np.median(dd)), within_1e6=float(np.mean(dd <= 1e-6)), over_1e2=float(np.mean(dd > 1e-2)), largest=float(dd.max()))
        sig = float(np.nanmedian(d.L["tpl2_sig_mu"])); e.axvline(sig, color=t["muted"], lw=1.0, ls=(0, (4, 3))); e.annotate("noise of\none position", (sig, 0.08), xytext=(-6, 0), textcoords="offset points", ha="right", color=t["fg"], fontsize=9.5)
        e.set_xlim(1e-13, 1); e.set_ylim(0, 1.02); e.set_xlabel("difference of the fitted centre, laptop − server [px]"); e.set_ylabel("share of bins below"); e.set_title("D  Two machines, same image")
        e.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        d.numbers.update(results=out)
        self.save(fig, "o6_results")


def main() -> None:
    ap = argparse.ArgumentParser()
    for k in ("records", "k8", "cases", "harness", "out"): ap.add_argument("--" + k, required=True, type=Path)
    ap.add_argument("--only", default=""); a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
    d = WT.load(a.records); L = d.L
    start = streak.BinFits(*(L[f"gauss_{k}"] for k in MC.FIELDS)); fit, prof, info = SF.fit_bins(d.img, d.geom, mode="hard", gain=d.gain, read_noise_e=d.read_noise, start=start)
    _, _, info_area = SF.fit_bins(d.img, d.geom, mode="area", gain=d.gain, read_noise_e=d.read_noise, start=start)
    TF = np.load(a.records / "truth_laptop.npz"); syn = np.load(a.records / "synthetic.npz")["img"].astype(float)
    fit_syn, _, _ = SF.fit_bins(syn, d.geom, mode="hard", gain=d.gain, read_noise_e=d.read_noise, start=streak.BinFits(*(TF[f"gauss_{k}"] for k in MC.FIELDS)))
    R = {n: [r for r in pickle.load(open(a.cases / f"result_{n}.pkl", "rb")) if "error" not in r] for n in ("frozen", "smooth21", "hard", "lin", "area")}
    X = dict(fit=fit, prof=prof, info=info, fit_syn=fit_syn, R=R, harness_B=pickle.load(open(a.harness, "rb"))[1], k8l=dict(np.load(a.k8 / "k8_laptop.npz")), k8s=dict(np.load(a.k8 / "k8_server.npz")),
             t_first=2.4, t_frozen=110.0, t_smooth=24.0, t_hard=float(info["seconds"]), t_area=float(info_area["seconds"]))       # frozen and smoothed: measured alone on 2026-12-28
    assert np.allclose(X["k8l"]["hard_mu"], fit.mu, atol=1e-6, equal_nan=True), "the new fit differs from the stored laptop result"
    for theme in WT.THEMES:
        o = Options(d, theme, a.out, X)
        for name in (a.only.split(",") if a.only else ("profiles", "cost", "assignment", "stretch", "solver", "results")): getattr(o, name)()
    d.numbers.update(info_hard={k: v for k, v in info.items() if np.isscalar(v)}, info_area={k: v for k, v in info_area.items() if np.isscalar(v)})
    json.dump(d.numbers, open(a.out / "numbers_options.json", "w"), indent=1, default=float); print(json.dumps(d.numbers, indent=1, default=float))


if __name__ == "__main__":
    main()
