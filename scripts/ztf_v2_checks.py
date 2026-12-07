"""Three post-hoc checks of the v2 OneWeb/Starlink result (local, cached v2 spectra only).

Run from the repo root:  python -u scripts/ztf_v2_checks.py [--workers 10]
  1. SNR selection: degrade every 2019-21 Starlink quadrant (that passes the non-SNR v2 cuts) with white noise to an
     SNR_v2 drawn from the OneWeb pre-cut SNR_v2 distribution, re-measure SNR_v2, apply the SNR_v2 >= 10 cut and refit:
     does the selection itself shift V? (3 realisations)
  2. Robustness: refit all usable quadrants with along-track transfer width x0.7 / x1.3 and with the fit band cut at
     200 Hz; report b for each variant (v2 b = 0.54).
  3. Multi-layer prediction: for each pass, a Hufnagel-Valley 5/7 C_n^2 profile with every layer moving at
     |w(h) - v_fp(h)| (ERA5), the summed tilt PSD is fitted with the one-layer model: V_eff. Does V_eff predict the
     observed V better than the 10 km proxy, and is the within-sample r ~ 0 expected?
Writes data/ztf/v2_checks.log (stdout) and figures/ztf_v2_checks.png.
"""
import argparse
import csv
import dataclasses
import pickle
import sys
import warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import kinematics as K, pipeline, quality as Q, spectra, ztf  # noqa: E402

GRID = np.linspace(0.8, 3.4, 131)
SHAPE = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
SEED = 20261207
MAN = {"starlink": "data/ztf/manifest_stitched.csv", "oneweb": "data/ztf/manifest_oneweb.csv"}


def fs_of(r: dict):
    return pickle.load(open(ROOT / r["dir"] / f"framespectrum_v2_{r['name']}.pkl", "rb"))


def keep_of(fs) -> np.ndarray:
    return fs.keep & Q.lattice_mask(fs.f, fs.dt, fs.angle_deg)


def white(fs) -> float:
    clean = spectra.artefact_mask(fs.f, fs.P_ctrl_t) & spectra.artefact_mask(fs.f, fs.P_ctrl_g) & Q.lattice_mask(fs.f, fs.dt, fs.angle_deg)
    return Q.white_level(fs.f, fs.P, fs.dt, clean)


def fit_logV(fs, keep, width_scale: float = 1.0) -> float:
    nll, _ = pipeline.one_layer_profile(dataclasses.replace(fs, keep=keep), SHAPE, GRID, width_scale=width_scale)
    return float(GRID[int(np.argmin(nll))])


def rows_of(tag: str, usable_only: bool = True) -> list[dict]:
    M = {(r["pass_id"], r["ccd"], r["qid"]): r for r in csv.DictReader(open(ROOT / MAN[tag]))}
    out = []
    for q in csv.DictReader(open(ROOT / f"data/ztf/v2_quadrants_{tag}.csv")):
        if q["error"]:
            continue
        if usable_only and q["usable"] != "True":
            continue
        r = dict(M[(q["pass_id"], q["ccd"], q["qid"])]); r.update({f"q_{k}": v for k, v in q.items()}); out.append(r)
    return out


# ---------------------------------------------------------------- 1. SNR selection
def degrade(args) -> dict:
    r, T, seed = args
    warnings.simplefilter("ignore")
    fs = fs_of(r)
    W = white(fs)
    band = (fs.f >= 5) & (fs.f < 50)
    snr0 = float(np.median(fs.P[band] / W))
    c = max(0.0, (snr0 - T) / (T - 1)) if T > 1 else 1e3
    rng = np.random.default_rng(seed)
    y = fs.y + rng.normal(0, np.sqrt(c * W / (2 * fs.dt)), len(fs.y))   # white noise of one-sided PSD level c*W
    f, P, Kk = spectra.psd(y, fs.dt, pipeline.SEG_S)
    fs2 = dataclasses.replace(fs, P=P, y=y)
    snr = float(np.median(fs2.P[band] / white(fs2)))
    return dict(pass_id=r["pass_id"], snr=snr, logV=fit_logV(fs2, keep_of(fs2)))


# ---------------------------------------------------------------- 2. robustness
def refits(r: dict) -> dict:
    warnings.simplefilter("ignore")
    fs = fs_of(r); k = keep_of(fs)
    return dict(pass_id=r["pass_id"], tag=r["_tag"], x10=float(r["q_x10"]), base=fit_logV(fs, k),
                w07=fit_logV(fs, k, 0.7), w13=fit_logV(fs, k, 1.3), f200=fit_logV(fs, k & (fs.f < 200)))


def b_from(Pp: dict, key: str) -> float:
    S = [p for p in Pp.values() if p["tag"] == "starlink"]; O = [p for p in Pp.values() if p["tag"] == "oneweb"]
    m = lambda L, k: np.median([p[k] for p in L])
    return (m(O, key) - m(S, key)) / (np.median(np.log10([p["x10"] for p in O])) - np.median(np.log10([p["x10"] for p in S])))


# ---------------------------------------------------------------- 3. multi-layer prediction
def hv57(h: np.ndarray) -> np.ndarray:
    """Hufnagel-Valley 5/7 C_n^2 [m^-2/3] vs height above ground [m] (standard model; validity: a generic site)."""
    return (0.00594 * (21 / 27) ** 2 * (1e-5 * h) ** 10 * np.exp(-h / 1000) + 2.7e-16 * np.exp(-h / 1500)
            + 1.7e-14 * np.exp(-h / 100))


def v_eff(jd: float, vfp10: np.ndarray, f: np.ndarray) -> float:
    prof = K.era5_profile(jd)
    h = np.arange(25, 20000, 50.0)
    z = ztf.ZTF_ALT + h
    w = np.stack([np.interp(z, prof["z_m"], prof["u"]), np.interp(z, prof["z_m"], prof["v"])], -1)
    Vh = np.maximum(np.hypot(*(w - vfp10[None] * (h / 1e4)[:, None]).T), 0.5)
    P = np.sum(hv57(h)[:, None] * 50.0 * np.array([SHAPE(f, v) for v in Vh]), 0)       # tilt PSD ∝ C_n^2 dh per layer
    # one-layer fit in log space (amplitude analytic), same grid as the data fits
    lp = np.log(P)
    best = min(GRID, key=lambda lv: np.var(lp - np.log(SHAPE(f, 10 ** lv) + 1e-300)))
    return float(best)


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=10); a = ap.parse_args()
    warnings.simplefilter("ignore")
    rng = np.random.default_rng(SEED)
    q = lambda x: np.percentile(x, [2.5, 97.5])
    OWpass = {p["pass_id"]: p for p in csv.DictReader(open(ROOT / "data/ztf/v2_passes_oneweb.csv"))}
    SLpass = {p["pass_id"]: p for p in csv.DictReader(open(ROOT / "data/ztf/v2_passes_starlink.csv"))}
    ow_med = np.median([float(p["logV"]) for p in OWpass.values()])
    lx = lambda D: np.median(np.log10([float(p["x10"]) for p in D.values()]))

    # 1. SNR selection
    allow = rows_of("oneweb", usable_only=False)
    T_ow = np.array([float(r["q_snr_v2"]) for r in allow
                     if r["q_cut_lit"] == "False" and r["q_cut_shape"] == "False" and r["q_cut_edge"] == "False"])
    SL = [r for r in rows_of("starlink", usable_only=False)
          if r["q_cut_lit"] == "False" and r["q_cut_shape"] == "False" and r["q_cut_edge"] == "False"]
    print(f"1. SNR selection: {len(SL)} Starlink quadrants degraded to OneWeb pre-cut SNR_v2 "
          f"(median {np.median(T_ow):.0f}, {np.mean(T_ow < 10):.0%} below 10)", flush=True)
    base = np.median([float(p["logV"]) for p in SLpass.values()])
    bsel = []
    for real in range(3):
        T = rng.choice(T_ow, len(SL))
        with ProcessPoolExecutor(a.workers) as ex:
            res = list(ex.map(degrade, [(r, float(t), SEED + 100 * real + i) for i, (r, t) in enumerate(zip(SL, T))]))
        by = defaultdict(list)
        for x in res:
            if x["snr"] >= Q.SNR_MIN and 2 <= np.searchsorted(GRID, x["logV"]) <= len(GRID) - 3:
                by[x["pass_id"]].append(x["logV"])
        pv = [np.mean(v) for v in by.values()]
        shift = np.median(pv) - base
        b = (ow_med - np.median(pv)) / (lx(OWpass) - lx(SLpass))
        bsel.append(b)
        print(f"   realisation {real}: {len(by)}/{len(SLpass)} Starlink passes survive the SNR cut; median log V shift "
              f"{shift:+.3f} dex; b vs OneWeb {b:.2f}", flush=True)
    print(f"   -> b against SNR-matched-and-selected Starlink: {np.mean(bsel):.2f} (v2: 0.54)")

    # 2. robustness
    R = []
    for tag in ("starlink", "oneweb"):
        for r in rows_of(tag):
            r["_tag"] = tag; R.append(r)
    with ProcessPoolExecutor(a.workers) as ex:
        F = list(ex.map(refits, R))
    Pp = {}
    for x in F:
        Pp.setdefault(x["pass_id"], dict(tag=x["tag"], x10=[], base=[], w07=[], w13=[], f200=[]))
        for k in ("x10", "base", "w07", "w13", "f200"):
            Pp[x["pass_id"]][k].append(x[k])
    Pp = {k: {kk: (np.mean(vv) if kk != "tag" else vv) for kk, vv in v.items()} for k, v in Pp.items()
          if (v["tag"] == "starlink" or len(v["base"]) >= 2)}
    print("\n2. robustness (b, same passes):  " + "  ".join(f"{lab} {b_from(Pp, k):.2f}" for k, lab in
          [("base", "v2"), ("w07", "width x0.7"), ("w13", "width x1.3"), ("f200", "band 5-200 Hz")]), flush=True)

    # 3. multi-layer prediction
    import ztf_oneweb_wind as Wd
    f = np.geomspace(5, 400, 60)
    out = {}
    for tag, path in (("starlink", "data/ztf/v2_passes_starlink_wind.csv"), ("oneweb", "data/ztf/v2_passes_oneweb_wind.csv")):
        L = list(csv.DictReader(open(ROOT / path)))
        out[tag] = [dict(y=float(p["logV"]), ve=v_eff(float(p["jd"]), np.array([float(p["vfp_e"]), float(p["vfp_n"])]), f),
                         p10=np.log10(K.effective_speed(1e4, np.array([float(p["vfp_e"]), float(p["vfp_n"])]),
                                                        K.era5_profile(float(p["jd"])))))
                    for p in L]
    print("\n3. multi-layer (HV 5/7 + ERA5) one-layer-equivalent speed V_eff:")
    for tag, L in out.items():
        y = np.array([p["y"] for p in L]); ve = np.array([p["ve"] for p in L]); p10 = np.array([p["p10"] for p in L])
        print(f"   {tag}: median V_eff {10 ** np.median(ve):.0f} m/s (observed {10 ** np.median(y):.0f}); sd log V_eff "
              f"{np.std(ve):.3f} dex; r(obs, V_eff) = {np.corrcoef(y, ve)[0, 1]:+.2f}; r(obs, 10 km) = {np.corrcoef(y, p10)[0, 1]:+.2f}; "
              f"r(V_eff, 10 km) = {np.corrcoef(ve, p10)[0, 1]:+.2f}")
    d_ml = np.median([p["ve"] for p in out["oneweb"]]) - np.median([p["ve"] for p in out["starlink"]])
    d_obs = np.median([p["y"] for p in out["oneweb"]]) - np.median([p["y"] for p in out["starlink"]])
    print(f"   OneWeb - Starlink: observed {d_obs:+.3f} dex, multi-layer prediction {d_ml:+.3f} dex")

    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))
    for tag, c in (("starlink", "C0"), ("oneweb", "C1")):
        L = out[tag]
        ax[0].scatter([10 ** p["ve"] for p in L], [10 ** p["y"] for p in L], s=16, color=c, label=tag.capitalize())
    xx = np.array([20, 400]); ax[0].plot(xx, xx, "k--", lw=1, label="V = V_eff")
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].grid(True, which="both", alpha=0.2); ax[0].legend(fontsize=8)
    ax[0].set_xlabel("multi-layer prediction V_eff (HV 5/7 + ERA5) [m/s]"); ax[0].set_ylabel("observed V_pass (v2) [m/s]")
    ax[0].set_title("Per pass: observed vs multi-layer prediction", fontsize=9.5)
    labs = ["v2", "width ×0.7", "width ×1.3", "5–200 Hz", "SNR-matched\n+ selected"]
    vals = [b_from(Pp, "base"), b_from(Pp, "w07"), b_from(Pp, "w13"), b_from(Pp, "f200"), np.mean(bsel)]
    ax[1].bar(range(len(vals)), vals, color="0.5"); ax[1].set_xticks(range(len(vals))); ax[1].set_xticklabels(labs, fontsize=8)
    for y_, c, l in [(0, "C0", "fixed in Hz"), (1, "C3", "kernel only"), (0.56, "k", "wind-aware atmosphere (~0.56)")]:
        ax[1].axhline(y_, color=c, ls="--", lw=1, label=l)
    ax[1].set_ylabel("b"); ax[1].legend(fontsize=8); ax[1].set_title("b under analysis variations", fontsize=9.5)
    fig.suptitle("Post-hoc checks of the v2 OneWeb/Starlink result", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_v2_checks.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
