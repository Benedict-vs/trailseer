"""The 81-82 Hz line: image motion in declination (north-south), seen as wobble in east-west streaks and as brightness
modulation in north-south streaks. Found by the ideas agent (2026-12-25) and re-measured here with independent code.

Motion theta(t) across a streak moves it; motion along a streak changes the image speed, and so the light per unit length:
    dF / F = -(1 / omega) d(theta_along) / dt        ->  power ratio (2 pi f / omega)^2
For a streak at angle a to east-west (detector x; ZTF science images have x along RA, y along Dec):
    wobble excess     = V_ns cos^2 a + V_ew sin^2 a
    brightness excess = (2 pi f / omega)^2 (V_ns sin^2 a + V_ew cos^2 a)
The second line is a prediction from the first with no free parameter.

Input data/ztf/flicker_spectra.pkl (wobble and brightness series of the Starlink 2022 quadrants). Spectra with 1 s segments
(1 Hz bins), so only sections of at least 1.5 s. Output figures/ztf_line81.png; numbers on stdout (data/ztf/line81.log)."""
import pickle, sys
from pathlib import Path

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import welch
from scipy.signal.windows import hann

ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
from trailseer import quality as Q, ztf  # noqa: E402

F = np.arange(60., 105.); SIDE = ((F >= 66) & (F <= 76)) | ((F >= 88) & (F <= 98)); LINE = (F >= 81) & (F <= 82); F0 = 81.5
C = {"ew": "#2a78d6", "mid": "#eb6834", "ns": "#1baf7a"}; INK, MUTED = "#0b0b0b", "#52514e"      # validated categorical slots 1-3


def spectrum(y: np.ndarray, dt: float) -> np.ndarray:
    t = np.arange(len(y)) * dt; y = y - np.polyval(np.polyfit(t - t.mean(), y, 3), t - t.mean()); n = int(round(1.0 / dt))
    f, P = welch(y, 1 / dt, nperseg=n, noverlap=n // 2, detrend="linear"); return np.interp(F, f, P)


def fit(y: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Clipped least squares (4 robust SD, 6 passes)."""
    k = np.isfinite(y)
    for _ in range(6): b = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; r = y - X @ b; k = np.isfinite(y) & (np.abs(r) < 4 * 1.4826 * np.median(np.abs(r[k])))
    return b


def main() -> None:
    R = [r for r in pickle.load(open(ROOT / "data/ztf/flicker_spectra.pkl", "rb")) if not r.get("error") and r["n"] * r["dt"] >= 1.5]
    PW = np.array([spectrum(np.asarray(r["wob"], float), r["dt"]) for r in R]); PF = np.array([spectrum(np.asarray(r["flux"], float), r["dt"]) for r in R])       # arcsec^2/Hz, 1/Hz
    a = np.array([min(abs(r["angle"]) % 180, 180 - abs(r["angle"]) % 180) for r in R]); dt = np.array([r["dt"] for r in R]); om = ztf.ZTF_PIXSCALE / dt; month = np.array([r["pass_id"][:6] for r in R])
    lat = np.array([bool(np.any((Q.lattice_frequencies(r["dt"], r["angle"]) > 70) & (Q.lattice_frequencies(r["dt"], r["angle"]) < 95))) for r in R])
    cw, cf = np.median(PW[:, SIDE], axis=1), np.median(PF[:, SIDE], axis=1); rw, rf = PW / cw[:, None], PF / cf[:, None]; ew, ef = PW[:, LINE].mean(1) - cw, PF[:, LINE].mean(1) - cf
    cls = {"ew": a < 30, "mid": (a >= 30) & (a < 60), "ns": a >= 60}; name = {"ew": "east-west streaks (< 30 deg)", "mid": "30-60 deg", "ns": "north-south streaks (> 60 deg)"}; k = (F >= 76) & (F <= 88)
    print(f"{len(R)} sections of at least 1.5 s; wobble unit arcsec^2/Hz (pixel scale {ztf.ZTF_PIXSCALE}\")")
    for lab, P in (("wobble", rw), ("brightness", rf)):
        print(f"{lab}: median power / local continuum (66-76 and 88-98 Hz) at 76..88 Hz")
        rows = [(name[c], m) for c, m in cls.items()]
        if lab == "wobble":
            q = np.percentile(dt[a < 45], [33.3, 66.7]); rows += [("< 30 deg, no pixel-grid line in 70-95 Hz", cls["ew"] & ~lat), ("< 30 deg, pixel-grid line in 70-95 Hz", cls["ew"] & lat)]
            rows += [(f"< 45 deg, {n} third of pixel rate ({1e3 * np.median(dt[m]):.2f} ms/px)", m) for n, m in (("fast", (a < 45) & (dt <= q[0])), ("middle", (a < 45) & (dt > q[0]) & (dt <= q[1])), ("slow", (a < 45) & (dt > q[1])))]
            rows += [(f"< 45 deg, month {mo}", (a < 45) & (month == mo)) for mo in np.unique(month)]
        for nm, m in rows:
            s = np.median(P[m], axis=0); print(f"   {nm:52s} n {m.sum():3d} | " + " ".join(f"{v:4.2f}" for v in s[k]) + f" | peak {F[k][np.argmax(s[k])]:.0f} Hz x{s[k].max():.2f}")
    c2, s2 = np.cos(np.radians(a)) ** 2, np.sin(np.radians(a)) ** 2; X = np.c_[c2, s2]; V = fit(ew, X); rng = np.random.default_rng(1)
    Vb = np.array([fit(ew[i], X[i]) for i in (rng.integers(0, len(a), len(a)) for _ in range(400))]); sd = Vb.std(0)
    print(f"wobble line (mean of the 81 and 82 Hz bins above the continuum): north-south {V[0]:.2e} ± {sd[0]:.1e}, east-west {V[1]:.2e} ± {sd[1]:.1e} arcsec^2/Hz (east-west / north-south {V[1] / V[0]:.2f})")
    print(f"   north-south motion in the line: about {1e3 * np.sqrt(V[0] * 2.0):.1f} mas rms (two 1 Hz bins; a Hann window leaves some of the power in the neighbouring bins)")
    pred = (2 * np.pi * F0 / om) ** 2 * (V[0] * s2 + V[1] * c2)
    for c, m in cls.items(): print(f"   brightness excess, {name[c]:30s}: measured {np.median(ef[m]):.2e}, predicted from the wobble line {np.median(pred[m]):.2e} /Hz (median rate {np.median(om[m]):.0f} arcsec/s)")
    w = hann(1000, sym=False); t = np.arange(1000) * 2e-4; lk = np.array([abs(np.sum(w * np.exp(2j * np.pi * (F0 - fb) * t))) ** 2 for fb in (70., 75., 80., 85., 90.)]); lk /= np.sum(w ** 2) * 1000 / 1.0
    print("leakage into the standard 5 Hz bins (0.2 s Hann segments), share of the line's power per bin: " + ", ".join(f"{fb:.0f} Hz {100 * x / lk.sum():.1f}%" for fb, x in zip((70, 75, 80, 85, 90), lk)))

    # ------------------------------------------------------------------ figure
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 3, figsize=(13.2, 4.3), gridspec_kw=dict(width_ratios=(1, 1, 1.12))); sh = (F >= 66) & (F <= 98); mk = {"ew": "o", "mid": "s", "ns": "^"}
    for x, P, ttl in ((ax[0], rw, "Position across the streak (wobble)"), (ax[1], rf, "Brightness along the streak (flicker)")):
        x.axhline(1, color="#d8d7d2", lw=1, zorder=0); x.axvspan(80.5, 82.5, color="#f0efec", zorder=0)
        for c, m in cls.items(): x.plot(F[sh], np.median(P[m], axis=0)[sh], color=C[c], lw=2, marker=mk[c], ms=4.5, mec="#fcfcfb", mew=.6, label=f"{name[c].replace(' deg', '°').replace('-', '–')}  (n = {m.sum()})")
        x.set(xlabel="Frequency [Hz]", ylabel="Power / local continuum", title=ttl, xlim=(66, 98), ylim=(0.6, 4.0)); x.title.set_color(INK); x.title.set_fontsize(10)
        x.text(83.0, 3.80, "81–82 Hz", color=MUTED, fontsize=8, va="center", ha="left")
    h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="upper left", bbox_to_anchor=(.035, .925), ncol=3, frameon=False, fontsize=8.5, handlelength=2.4, columnspacing=2.2, title="Streak direction", title_fontsize=8.5, alignment="left")
    x = ax[2]; edges = np.arange(0, 91, 15); mid = .5 * (edges[1:] + edges[:-1]); g = np.linspace(0, 90, 91); cg, sg = np.cos(np.radians(g)) ** 2, np.sin(np.radians(g)) ** 2
    fl = ef * (om / (2 * np.pi * F0)) ** 2                                            # brightness excess expressed as image motion [arcsec^2/Hz]
    for y, col, lab, m_ in ((ew, C["ew"], "from the wobble", "o"), (fl, C["mid"], "from the brightness, × (ω / 2πf)²", "s")):
        med, err = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            i = np.flatnonzero((a >= lo) & (a < hi)); med.append(np.median(y[i])); err.append(np.std([np.median(y[rng.choice(i, len(i))]) for _ in range(300)]))
        x.errorbar(mid, 1e6 * np.array(med), 1e6 * np.array(err), color=col, marker=m_, ms=6, mec="#fcfcfb", mew=.8, lw=0, elinewidth=1.4, capsize=0, label=lab, zorder=3)
    x.plot(g, 1e6 * (V[0] * cg + V[1] * sg), color=C["ew"], lw=2, zorder=2); x.plot(g, 1e6 * (V[0] * sg + V[1] * cg), color=C["mid"], lw=2, ls=(0, (5, 2)), zorder=2)
    x.text(31, 1e6 * (V[0] * .75 + V[1] * .25) + 2.2, "fit to the wobble:\nnorth–south and\neast–west motion", color=MUTED, fontsize=8, va="bottom", ha="left"); x.text(89, 1e6 * V[0] + 3.4, "prediction from the wobble fit,\nno free parameter", color=MUTED, fontsize=8, va="bottom", ha="right")
    x.axhline(0, color="#d8d7d2", lw=1, zorder=0); x.set(xlabel="Angle of the streak to east–west [deg]", ylabel="Motion power in the line [10⁻⁶ arcsec²/Hz]", title="Line strength against streak direction", xlim=(0, 90), xticks=edges, ylim=(-2, 1e6 * V[0] * 1.75))
    x.title.set_color(INK); x.title.set_fontsize(10); x.legend(frameon=False, loc="upper left", fontsize=8, ncol=1, bbox_to_anchor=(.0, 1.0))
    fig.suptitle(f"A line at 81–82 Hz: north–south image motion of about {1e3 * np.sqrt(V[0] * 2.0):.0f} mas rms (ZTF, Starlink 2022, {len(R)} streak sections)", x=.01, ha="left", fontsize=11, color=INK)
    fig.tight_layout(rect=(0, 0, 1, .86)); fig.savefig(ROOT / "figures/ztf_line81.png", dpi=170, facecolor="#fcfcfb"); print("figure: figures/ztf_line81.png")


if __name__ == "__main__":
    main()
