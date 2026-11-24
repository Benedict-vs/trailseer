"""Controlled pseudo-wind test on same-night streak pairs (data/ztf/manifest_pairs.csv).

Run from the repo root:  python -u scripts/ztf_pairs_test.py

Per frame: frozen pipeline (trailseer.pipeline) -> 1-layer speed V; time axis rescaled to the SGP4
angular rate at the trail-centre crossing; kernel x = |v_fp(10 km)| from SGP4 (pure pseudo-wind speed
of the line of sight at 10 km above the site).

Pre-registered analysis (written before running):
  REPEAT pairs: sigma_rep = std(dlog V)/sqrt(2) is the per-frame measurement scatter.
  ORBIT pairs, ordered LOW - HIGH:  dlog V = b * dlog x   (no intercept; atmosphere b = 1, instrument b = 0),
    weighted with sqrt(2) sigma_rep plus a fitted extra scatter.
  PASS: b > 0 at >= 2 sigma and |b - 1| <= 2 sigma.
  Secondary (reported, not part of PASS): add the streak-orientation term c * d[angle < 0].
Writes data/ztf/pairs_results.csv and figures/ztf_pairs_test.png.
"""
import csv
import importlib.util
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import spectra, ztf  # noqa: E402


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


scaling, wind = _load("ztf_scaling_test"), _load("ztf_wind_check")
I10 = int(np.argmin(np.abs(wind.H_GRID - 10e3)))


def frame(rec: dict, shape) -> dict | None:
    try:
        a = scaling.analyse(rec, shape)
        g = wind.frame_geometry(rec)
    except Exception as e:
        print(f"FAILED {rec['name']} {rec['dir']}: {e}", flush=True)
        return None
    a.pop("_fs", None)
    a["logV_sgp4"] = a["logV"] + np.log10(g["omega_sgp4"] / float(rec["ang_vel"]))
    a["x10"] = float(np.hypot(*g["vfp"][I10]))
    a.update(omega_sgp4=g["omega_sgp4"], sep_deg=g["sep_deg"], t_cross_s=g["t_cross_s"])
    print(f"  {rec['pair_type']:6s} {rec['pair_id']:>3s} {rec['name']:14s} {rec['dir'].split('/')[-1]:34s} angle {a['angle']:6.1f} "
          f"V={10 ** a['logV_sgp4']:6.1f} [{10 ** a['logV_lo']:.0f},{10 ** a['logV_hi']:.0f}] x10={a['x10']:.0f} "
          f"SNR {a['snr_5_50']:.0f} sep {g['sep_deg']:.2f}", flush=True)
    return a


def fit_slope(dy, dx, s0, extra_cols=()):
    """dy = X beta with X = [dx, *extra]; Gaussian errors sqrt(s0^2 + tau^2), tau fitted."""
    X = np.vstack([dx, *extra_cols]).T

    def nll(lt):
        w = 1 / (s0 ** 2 + np.exp(2 * lt))
        beta = np.linalg.lstsq(X * np.sqrt(w)[:, None], dy * np.sqrt(w), rcond=None)[0]
        r = dy - X @ beta
        return 0.5 * np.sum(w * r ** 2 - np.log(w))
    lt = minimize(lambda q: nll(q[0]), [np.log(0.05)], method="Nelder-Mead").x[0]
    w = 1 / (s0 ** 2 + np.exp(2 * lt))
    cov = np.linalg.inv((X * w[:, None]).T @ X)
    beta = cov @ (X * w[:, None]).T @ dy
    return beta, cov, float(np.exp(lt))


def main() -> None:
    recs = list(csv.DictReader(open(ROOT / "data/ztf/manifest_pairs.csv")))
    shape = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
    res = [a for a in (frame(r, shape) for r in recs) if a is not None]
    with open(ROOT / "data/ztf/pairs_results.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res[0].keys()), extrasaction="ignore")
        w.writeheader()
        w.writerows(res)
    good = [a for a in res if a["snr_5_50"] >= 10]
    by = defaultdict(list)
    for a in good:
        by[(a["pair_type"], a["pair_id"])].append(a)
    pairs = {k: v for k, v in by.items() if len(v) == 2}
    print(f"\n{len(good)}/{len(res)} frames pass SNR >= 10; complete pairs: "
          f"{sum(k[0] == 'REPEAT' for k in pairs)} REPEAT, {sum(k[0] == 'ORBIT' for k in pairs)} ORBIT")

    rep = [(p[0], p[1]) for k, p in pairs.items() if k[0] == "REPEAT"]
    d_rep = np.array([a["logV_sgp4"] - b["logV_sgp4"] for a, b in rep])
    same_exp = np.array([abs(float(a["jd"]) - float(b["jd"])) * 86400 < 5 for a, b in rep])
    sig_rep = float(np.std(d_rep) / np.sqrt(2)) if len(d_rep) > 1 else 0.05
    print(f"REPEAT: dlogV = {np.round(d_rep, 3)} -> per-frame scatter sigma_rep = {sig_rep:.3f} dex "
          f"(same exposure: {np.round(d_rep[same_exp], 3)}; 40 s apart: {np.round(d_rep[~same_exp], 3)})")
    for (a, b), d in zip(rep, d_rep):
        print(f"   {a['name']:14s} angles {a['angle']:6.1f} / {b['angle']:6.1f}  quads {a['dir'].split('_')[-2:]} / "
              f"{b['dir'].split('_')[-2:]}  dlogV {d:+.3f}")

    orb = []
    for k, p in pairs.items():
        if k[0] != "ORBIT":
            continue
        lo, hi = sorted(p, key=lambda a: float(a["sat_alt_km"]))
        orb.append((lo, hi))
    dy = np.array([lo["logV_sgp4"] - hi["logV_sgp4"] for lo, hi in orb])
    dx = np.array([np.log10(lo["x10"] / hi["x10"]) for lo, hi in orb])
    ds = np.array([float(lo["angle"] < 0 and lo["angle"] > -89) - float(hi["angle"] < 0 and hi["angle"] > -89) for lo, hi in orb])
    s0 = np.full_like(dy, np.sqrt(2) * sig_rep)
    beta, cov, tau = fit_slope(dy, dx, s0)
    b, sb = beta[0], np.sqrt(cov[0, 0])
    print(f"\nORBIT (N={len(dy)}): slope b = {b:.2f} +/- {sb:.2f}  (atmosphere 1, instrument 0); extra scatter tau = {tau:.3f} dex")
    print(f"PASS (b > 0 at 2 sigma and |b-1| <= 2 sigma): {bool(b / sb >= 2 and abs(b - 1) <= 2 * sb)}")
    if len(dy) > 3:
        beta2, cov2, tau2 = fit_slope(dy, dx, s0, extra_cols=(ds,))
        print(f"secondary: with orientation term: b = {beta2[0]:.2f} +/- {np.sqrt(cov2[0, 0]):.2f}, "
              f"c = {beta2[1]:.2f} +/- {np.sqrt(cov2[1, 1]):.2f} dex, tau = {tau2:.3f}")

    fig, ax = plt.subplots(1, 2, figsize=(13, 5.3))
    a_ = ax[0]
    a_.axhline(0, color="0.6", lw=0.8)
    a_.plot(np.zeros(len(d_rep)) + 0.002 * np.arange(len(d_rep)), d_rep, "s", color="0.4", mfc="none",
            label=f"REPEAT pairs (same satellite): σ_rep = {sig_rep:.3f} dex/frame")
    for (lo, hi), x, y, s in zip(orb, dx, dy, ds):
        c = {0: "k", 1: "C3", -1: "C0"}[int(s)]
        a_.errorbar(x, y, yerr=np.sqrt(2 * sig_rep ** 2 + tau ** 2), fmt="o", color=c, ms=5, capsize=2)
    xx = np.linspace(-0.02, max(0.35, dx.max() * 1.1) if len(dx) else 0.35, 10)
    a_.plot(xx, xx, "k--", lw=1, label="atmosphere: slope 1")
    a_.plot(xx, b * xx, "C2", lw=1.6, label=f"fit: slope {b:.2f} ± {sb:.2f}")
    a_.plot([], [], "ok", label="ORBIT pair, same orientation sign"); a_.plot([], [], "oC3", label="ORBIT, LOW frame angle<0 only")
    a_.plot([], [], "oC0", label="ORBIT, HIGH frame angle<0 only")
    a_.set_xlabel("Δ log10 pseudo-wind kernel |v_fp(10 km)|  (LOW − HIGH)"); a_.set_ylabel("Δ log10 V  (LOW − HIGH)")
    a_.grid(alpha=0.25); a_.legend(fontsize=7.5); a_.set_title("Same-night pairs: atmosphere predicts the diagonal", fontsize=9)
    a_ = ax[1]
    for lo, hi in orb:
        a_.plot([hi["x10"], lo["x10"]], [10 ** hi["logV_sgp4"], 10 ** lo["logV_sgp4"]], "-o", color="0.5", ms=4, lw=0.8)
    a_.set_xscale("log"); a_.set_yscale("log"); a_.set_xlabel("|v_fp(10 km)| [m/s]")
    a_.xaxis.set_minor_formatter(matplotlib.ticker.FormatStrFormatter("%.0f"))   # default 1.4x10^2 labels overlap; a_.set_ylabel("V [m/s]")
    a_.grid(True, which="both", alpha=0.25); a_.set_title("Each line joins the two frames of one night's pair", fontsize=9)
    fig.suptitle(f"ZTF same-night pairs: {len(orb)} ORBIT pairs, {len(rep)} REPEAT pairs", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_pairs_test.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
