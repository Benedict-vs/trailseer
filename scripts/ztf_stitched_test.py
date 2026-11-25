"""Per-pass layer speed from all quadrants a satellite crosses in one exposure; noise model and scaling test.

Run from the repo root:  python -u scripts/ztf_stitched_test.py [--workers 8]
Input: data/ztf/manifest_stitched.csv (scripts/ztf_fetch_stitched.py).

Per quadrant: frozen pipeline (trailseer.pipeline, unchanged) on the image with the satellite-track mask
restricted to this pass (stitch.select_mask); time axis from the SGP4/WCS pixel rate of this quadrant
(dt = 1 / rate_px_s, no Mróz rate); 1-layer profile NLL of log V; kernel x10 = |v_fp(10 km)| at the
quadrant's crossing time. Cached as <quadrant dir>/framespectrum_<satellite>.pkl.

Frozen before any stitched V was computed:
  Per pass:  log V_pass = mean of quadrant log V (SNR_5_50 >= 10, >= 1 quadrant);
             sigma_pass^2 = sigma_q^2 / n + tau^2, sigma_q = pooled within-pass quadrant scatter,
             tau = between-exposure excess, fitted in T1 (the profile curvature is NOT used: it
             understates the scatter ~3x on single frames).
  T0 noise:  sigma_q (within exposure) vs the REPEAT-pass scatter of log V_pass (same satellite,
             exposures ~40 s apart). If the variance is within-pass and quadrants are independent,
             std(d log V_pass) ~ sigma_q * sqrt(1/n1 + 1/n2); a large excess means between-exposure
             variance that stitching cannot average down.
  T1 primary: log V_pass = a_night + b * log x10_pass over passes on nights with >= 2 passes
             (night intercepts absorb the nightly atmosphere; shared frames now enter once).
             PASS: b > 0 at >= 2 sigma and |b - 1| <= 2 sigma.
  T2 (secondary): pooled slope with one intercept, and correlation of log V_pass with the SGP4 + ERA5
             prediction |w(10 km) - v_fp(10 km)|.
  T3 (reported only): within-exposure residuals by CCD (instrument check; nothing fitted).
Writes data/ztf/stitched_quadrants.csv, data/ztf/stitched_passes.csv, figures/ztf_stitched_test.png.
"""
import argparse
import csv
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
from astropy.io import fits
from astropy.time import Time
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import kinematics as K, pipeline, spectra, stitch, ztf  # noqa: E402

GRID = np.linspace(0.8, 3.4, 131)        # log10 V [m/s], same grid as ztf_scaling_test
H10 = 10e3                               # m above site: reference layer for the kernel


def quadrant(row: dict) -> dict:
    """Analyse one quadrant of one pass (runs in a worker process)."""
    warnings.simplefilter("ignore")
    d = ROOT / row["dir"]
    cache = d / f"framespectrum_{row['name']}.pkl"
    sci, mpath = d / row["sci"], d / row["msk"]
    h = fits.getheader(sci)
    jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
    out = dict(row)
    try:
        # same seed-calibrated track as in the fetch (offset stored in the manifest), so the mask selection matches
        # elements written into the manifest by ztf_fetch_crossings (local store) take precedence: no live lookup
        tle = (row["tle1"], row["tle2"]) if row.get("tle1") else None
        jd, c = stitch.track_icrs(row["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=tle)
        mh, msk = fits.getheader(mpath), fits.getdata(mpath)
        trk = stitch.quadrant_track(mh, jd, stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"])))
        sel, _ = stitch.select_mask(msk, trk, 150.0)
        rate = float(row["rate_px_s"]) * ztf.ZTF_PIXSCALE
        if cache.exists():
            fs = pickle.load(open(cache, "rb"))
        else:
            fs = pipeline.analyse_frame(fits.getdata(sci).astype(float), sel, rate,
                                        gain=float(h.get("GAIN", 6.0)), read_noise_e=float(h.get("READNOI", 8.7)))
            pickle.dump(fs, open(cache, "wb"))
        shape = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
        nll, _ = pipeline.one_layer_profile(fs, shape, GRID)
        lv, lo, hi = pipeline.logV_interval(GRID, nll)
        band = (fs.f >= 5) & (fs.f < 50)
        # kernel at the quadrant's crossing time (along-track timing error of a few s changes el by < 1 deg)
        tm = jd0 + 0.5 * (float(row["t_in_s"]) + float(row["t_out_s"])) / 86400
        l1, l2 = tle if tle is not None else K.tle_near(K.norad_id(row["name"]), jd0)
        tt = tm + np.arange(-2, 3) * 0.25 / 86400
        az, el, _ = K.altaz_track(l1, l2, tt)
        vfp = K.footprint_velocity(az, el, 0.25, H10)
        out.update(logV=lv, logV_lo=lo, logV_hi=hi, snr_5_50=float(np.median(fs.P[band] / fs.P_ctrl_t[band])),
                   angle=fs.angle_deg, n=fs.n_samples, sigma_px=fs.sigma_px, x10=float(np.hypot(*vfp)),
                   vfp_e=float(vfp[0]), vfp_n=float(vfp[1]), el=float(el[2]), az=float(az[2]), jd_mid=tm,
                   _nll=nll, error="")
    except Exception as e:
        out.update(error=f"{type(e).__name__}: {e}")
    return out


def fit_night_slope(y, x, night, s_within, n):
    """log V = a_night + b log x; sigma^2 = s_within^2 / n + tau^2 with tau by profile likelihood."""
    nights = sorted(set(night))
    X = np.column_stack([x] + [(np.array(night) == k).astype(float) for k in nights])

    def solve(tau):
        w = 1 / (s_within ** 2 / n + tau ** 2)
        cov = np.linalg.inv((X * w[:, None]).T @ X)
        beta = cov @ (X * w[:, None]).T @ y
        r = y - X @ beta
        return beta, cov, 0.5 * np.sum(w * r ** 2 - np.log(w))
    tau = minimize_scalar(lambda t: solve(abs(t))[2], bounds=(0, 1), method="bounded").x
    beta, cov, _ = solve(tau)
    return beta[0], float(np.sqrt(cov[0, 0])), float(tau)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--manifest", default="data/ztf/manifest_stitched.csv")
    ap.add_argument("--tag", default="", help="suffix for output files, e.g. '_oneweb'")
    a = ap.parse_args()
    rows = list(csv.DictReader(open(ROOT / a.manifest)))
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(quadrant, rows))
    for r in res:
        if r["error"]:
            print(f"FAILED {r['pass_id']} c{r['ccd']}q{r['qid']}: {r['error']}")
    q = [r for r in res if not r["error"] and r["snr_5_50"] >= 10]
    keys = [k for k in res[0] if not k.startswith("_")]
    with open(ROOT / f"data/ztf/stitched_quadrants{a.tag}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sorted({k for r in res for k in r if not k.startswith("_")}, key=lambda k: (k not in keys, k)),
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(res)
    print(f"{len(q)}/{len(res)} quadrants usable (SNR_5_50 >= 10)")

    by = defaultdict(list)
    for r in q:
        by[r["pass_id"]].append(r)
    # within-pass scatter (pooled, unbiased)
    resid, dof = [], 0
    for v in by.values():
        lv = np.array([r["logV"] for r in v])
        if len(lv) > 1:
            resid += list(lv - lv.mean()); dof += len(lv) - 1
    s_q = float(np.sqrt(np.sum(np.square(resid)) / dof)) if dof else np.nan
    print(f"\nT0 within-pass quadrant scatter sigma_q = {s_q:.3f} dex ({dof} dof, {sum(len(v) > 1 for v in by.values())} passes with >= 2 quadrants)")

    passes = []
    for pid, v in by.items():
        lv = np.array([r["logV"] for r in v])
        r0 = v[0]
        passes.append(dict(pass_id=pid, name=r0["name"], samples=r0["samples"], pair_ids=r0["pair_ids"],
                           night=pid[:8], n_quad=len(v), logV=float(lv.mean()), logV_sd=float(lv.std(ddof=1)) if len(v) > 1 else np.nan,
                           x10=float(np.mean([r["x10"] for r in v])), sat_alt_km=float(r0["sat_alt_km"]),
                           jd=float(np.mean([r["jd_mid"] for r in v])), vfp_e=float(np.mean([r["vfp_e"] for r in v])),
                           vfp_n=float(np.mean([r["vfp_n"] for r in v])), angle=float(np.median([r["angle"] for r in v]))))
    for p in sorted(passes, key=lambda p: p["pass_id"]):
        print(f"  {p['pass_id']:30s} {p['samples']:16s} {p['pair_ids']:16s} n={p['n_quad']}  V={10 ** p['logV']:5.0f}  "
              f"sd {p['logV_sd']:.3f}  x10={p['x10']:.0f}  h_sat={p['sat_alt_km']:.0f} km")

    # T0: REPEAT passes (same satellite, same night, consecutive exposures)
    rep = defaultdict(list)
    for p in passes:
        for pid in p["pair_ids"].split():
            if pid.startswith("REPEAT"):
                rep[pid].append(p)
    d_rep, pred = [], []
    for v in rep.values():
        if len(v) == 2:
            d_rep.append(v[0]["logV"] - v[1]["logV"])
            pred.append(s_q * np.sqrt(1 / v[0]["n_quad"] + 1 / v[1]["n_quad"]))
    if d_rep:
        d_rep, pred = np.array(d_rep), np.array(pred)
        print(f"T0 REPEAT passes: rms d log V_pass = {np.sqrt(np.mean(d_rep ** 2)):.3f} dex over {len(d_rep)} pairs; "
              f"expected from sigma_q alone {np.sqrt(np.mean(pred ** 2)):.3f} dex "
              f"(single-quadrant REPEAT value was 0.216)")

    # T1: night intercepts
    nights = defaultdict(int)
    for p in passes:
        nights[p["night"]] += 1
    P1 = [p for p in passes if nights[p["night"]] >= 2]
    if len(P1) >= 3:
        y = np.array([p["logV"] for p in P1]); x = np.log10([p["x10"] for p in P1])
        b, sb, tau = fit_night_slope(y, x, [p["night"] for p in P1], s_q, np.array([p["n_quad"] for p in P1]))
        print(f"\nT1 (primary): log V_pass = a_night + b log x10 over {len(P1)} passes on {len({p['night'] for p in P1})} nights: "
              f"b = {b:.2f} +/- {sb:.2f}; between-exposure tau = {tau:.3f} dex")
        print(f"   PASS (b > 0 at 2 sigma and |b-1| <= 2 sigma): {bool(b / sb >= 2 and abs(b - 1) <= 2 * sb)}")

    # T2: pooled slope and ERA5
    y = np.array([p["logV"] for p in passes]); x = np.log10([p["x10"] for p in passes])
    if len(passes) >= 4:
        A = np.vstack([np.ones_like(x), x]).T
        beta, res_, *_ = np.linalg.lstsq(A, y, rcond=None)
        s = np.sqrt(res_[0] / (len(y) - 2)); se = s * np.sqrt(np.linalg.inv(A.T @ A)[1, 1])
        print(f"T2 pooled slope (one intercept, {len(y)} passes): {beta[1]:.2f} +/- {se:.2f}; residual {s:.3f} dex")
        vp = []
        for p in passes:
            prof = K.era5_profile(p["jd"])
            vp.append(K.effective_speed(H10, np.array([p["vfp_e"], p["vfp_n"]]), prof))
            p["Vpred_era5"] = vp[-1]
        r = np.corrcoef(y, np.log10(vp))[0, 1]
        print(f"T2 correlation log V_pass vs log |w - v_fp| (10 km, ERA5): r = {r:.2f} (N = {len(y)})")

    # T3: within-exposure residual by CCD
    print("\nT3 within-exposure residual by CCD (reported only):")
    cc = defaultdict(list)
    for v in by.values():
        if len(v) > 1:
            m = np.mean([r["logV"] for r in v])
            for r in v:
                cc[int(r["ccd"])].append(r["logV"] - m)
    for k in sorted(cc):
        print(f"  CCD {k:2d}: N={len(cc[k]):2d} mean {np.mean(cc[k]):+.3f} dex")

    with open(ROOT / f"data/ztf/stitched_passes{a.tag}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sorted({k for p in passes for k in p}))
        w.writeheader()
        w.writerows(passes)

    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
    a_ = ax[0]
    order = sorted(by, key=lambda k: np.mean([r["logV"] for r in by[k]]))
    for i, k in enumerate(order):
        v = by[k]
        a_.plot([i] * len(v), [10 ** r["logV"] for r in v], "o", color="0.55", ms=4)
        a_.plot(i, 10 ** np.mean([r["logV"] for r in v]), "_", color="k", ms=14, mew=2)
    a_.set_yscale("log"); a_.set_xlabel("pass (sorted by mean V)"); a_.set_ylabel("quadrant V [m/s]")
    a_.set_title(f"Within-exposure spread: σ_q = {s_q:.3f} dex", fontsize=9); a_.grid(alpha=0.25)
    a_ = ax[1]
    if len(d_rep):
        a_.bar(np.arange(len(d_rep)), d_rep, color="0.5", label="stitched REPEAT passes")
        a_.plot(np.arange(len(d_rep)), pred, "k_", ms=14, mew=2, label="±σ expected from σ_q")
        a_.plot(np.arange(len(d_rep)), -pred, "k_", ms=14, mew=2)
        a_.axhspan(-0.216, 0.216, color="C3", alpha=0.08, label="single-quadrant ±1σ (0.216 dex)")
    a_.axhline(0, color="0.6", lw=0.8); a_.set_xlabel("REPEAT pair"); a_.set_ylabel("Δ log10 V_pass  (40 s apart)")
    a_.legend(fontsize=8); a_.grid(alpha=0.25); a_.set_title("Between-exposure repeatability", fontsize=9)
    a_ = ax[2]
    for p in passes:
        c = "C3" if p["sat_alt_km"] < 450 else "C0"
        a_.errorbar(p["x10"], 10 ** p["logV"], fmt="o", color=c, ms=4 + p["n_quad"])
    for n_ in {p["night"] for p in passes}:
        v = sorted([p for p in passes if p["night"] == n_], key=lambda p: p["x10"])
        if len(v) > 1:
            a_.plot([p["x10"] for p in v], [10 ** p["logV"] for p in v], "-", color="0.75", lw=0.7, zorder=0)
    a_.set_xscale("log"); a_.set_yscale("log"); a_.grid(True, which="both", alpha=0.25)
    a_.xaxis.set_minor_formatter(matplotlib.ticker.FormatStrFormatter("%.0f"))
    a_.set_xlabel("pseudo-wind kernel |v_fp(10 km)| [m/s]"); a_.set_ylabel("V_pass [m/s]")
    a_.plot([], [], "oC3", label="LOW shell (< 450 km)"); a_.plot([], [], "oC0", label="HIGH shell")
    a_.plot([], [], "-", color="0.75", label="same night"); a_.legend(fontsize=8)
    a_.set_title("Per-pass speed vs pseudo-wind kernel (marker size ∝ quadrants)", fontsize=9)
    fig.suptitle(f"ZTF stitched passes: {len(passes)} passes, {len(q)} quadrants", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / f"figures/ztf_stitched_test{a.tag}.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
