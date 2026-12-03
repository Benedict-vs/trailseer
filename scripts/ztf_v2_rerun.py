"""Pipeline v2 rerun of both samples (pre-specified in docs/prereg_pipeline_v2.md; a sensitivity analysis).

Run from the repo root:  python -u scripts/ztf_v2_rerun.py [--workers 10]
Per quadrant: v2 spectrum (lit-run trim) cached as framespectrum_v2_<name>.pkl next to the v1 cache; analytic
pixel-lattice mask; empirical white level and SNR_v2; series-shape flags; refit on the same grid.
Writes data/ztf/v2_quadrants_{starlink,oneweb}.csv, v2_passes_{starlink,oneweb}.csv and figures/ztf_v2_rerun.png.
Local data only (orbits from the manifest or the local element-set cache; ERA5 from the cache).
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
from astropy.io import fits
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import kinematics as K, pipeline, quality as Q, spectra, stitch, ztf  # noqa: E402

GRID = np.linspace(0.8, 3.4, 131)          # as in ztf_stitched_test
H10 = 10e3
SAMPLES = {"starlink": ("data/ztf/manifest_stitched.csv", 1), "oneweb": ("data/ztf/manifest_oneweb.csv", 2)}
N_BOOT = 4000
SEED = 20261203


def quadrant(row: dict) -> dict:
    """v2 analysis of one quadrant (worker process). Never raises: errors go into 'error'."""
    warnings.simplefilter("ignore")
    d = ROOT / row["dir"]
    cache = d / f"framespectrum_v2_{row['name']}.pkl"
    out = dict(pass_id=row["pass_id"], name=row["name"], ccd=row["ccd"], qid=row["qid"], error="")
    try:
        h = fits.getheader(d / row["sci"])
        jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
        tle = (row["tle1"], row["tle2"]) if row.get("tle1") else K.tle_near(K.norad_id(row["name"]), jd0)
        if cache.exists():
            fs = pickle.load(open(cache, "rb"))
        else:
            jd, c = stitch.track_icrs(row["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=tle)
            trk = stitch.quadrant_track(fits.getheader(d / row["msk"]), jd,
                                        stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"])))
            sel, _ = stitch.select_mask(fits.getdata(d / row["msk"]), trk, 150.0)
            fs = pipeline.analyse_frame(fits.getdata(d / row["sci"]).astype(float), sel,
                                        float(row["rate_px_s"]) * ztf.ZTF_PIXSCALE, gain=float(h.get("GAIN", 6.0)),
                                        read_noise_e=float(h.get("READNOI", 8.7)), trim_dark=True)
            pickle.dump(fs, open(cache, "wb"))
        lat = Q.lattice_mask(fs.f, fs.dt, fs.angle_deg)
        keep = fs.keep & lat
        # white level from all artefact-free bins, not only the 5-400 Hz fit band (amendment 2: for Starlink the
        # 0.6-0.95 Nyquist range lies above 400 Hz, so the fit-band keep mask left no bins)
        clean = spectra.artefact_mask(fs.f, fs.P_ctrl_t) & spectra.artefact_mask(fs.f, fs.P_ctrl_g) & lat
        W = Q.white_level(fs.f, fs.P, fs.dt, clean)
        band = (fs.f >= 5) & (fs.f < 50)
        snr = float(np.median(fs.P[band] / W))
        fl = Q.series_flags(fs.y)
        nll, _ = pipeline.one_layer_profile(dataclasses.replace(fs, keep=keep), spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS), GRID)
        i = int(np.argmin(nll))
        tm = jd0 + 0.5 * (float(row["t_in_s"]) + float(row["t_out_s"])) / 86400
        tt = tm + np.arange(-2, 3) * 0.25 / 86400
        az, el, _ = K.altaz_track(*tle, tt)
        vfp = K.footprint_velocity(az, el, 0.25, H10)
        cuts = dict(cut_lit=fs.n_samples < Q.MIN_LIT_BINS, cut_snr=not snr >= Q.SNR_MIN,
                    cut_shape=fl["rms_mad"] > Q.RMS_MAD_MAX or fl["excursion"] > Q.EXCURSION_MAX,
                    cut_edge=i < 2 or i > len(GRID) - 3)
        out.update(logV=float(GRID[i]), n=fs.n_samples, snr_v2=snr, white=W, rms_mad=fl["rms_mad"],
                   excursion=fl["excursion"], n_lattice_masked=int((fs.keep & ~keep).sum()), angle=fs.angle_deg,
                   dt=fs.dt, x10=float(np.hypot(*vfp)), vfp_e=float(vfp[0]), vfp_n=float(vfp[1]), el=float(el[2]),
                   jd_mid=tm, usable=not any(cuts.values()), **cuts)
    except Exception as e:
        out["error"] = f"{type(e).__name__}: {e}"
    return out


def passes(Qs: list[dict], min_q: int) -> list[dict]:
    by = defaultdict(list)
    for r in Qs:
        if not r["error"] and r["usable"]:
            by[r["pass_id"]].append(r)
    out = []
    for pid, v in by.items():
        if len(v) < min_q:
            continue
        out.append(dict(pass_id=pid, name=v[0]["name"], night=pid[:8], n_quad=len(v),
                        logV=float(np.mean([r["logV"] for r in v])), x10=float(np.mean([r["x10"] for r in v])),
                        jd=float(np.mean([r["jd_mid"] for r in v])), vfp_e=float(np.mean([r["vfp_e"] for r in v])),
                        vfp_n=float(np.mean([r["vfp_n"] for r in v])), el=float(np.mean([r["el"] for r in v]))))
    return out


def b_stat(S: list[dict], O: list[dict]) -> float:
    m = lambda L, k: np.median([p[k] for p in L])
    return (m(O, "logV") - m(S, "logV")) / (np.median(np.log10([p["x10"] for p in O])) - np.median(np.log10([p["x10"] for p in S])))


def boot(S: list[dict], O: list[dict], key) -> np.ndarray:
    """Cluster bootstrap of b; key(p) defines the resampling unit."""
    rng = np.random.default_rng(SEED)
    cl = lambda L: list({key(p): [q for q in L if key(q) == key(p)] for p in L}.values())
    CS, CO = cl(S), cl(O)
    out = []
    for _ in range(N_BOOT):
        s = [p for k in rng.integers(0, len(CS), len(CS)) for p in CS[k]]
        o = [p for k in rng.integers(0, len(CO), len(CO)) for p in CO[k]]
        out.append(b_stat(s, o))
    return np.array(out)


def write(rows: list[dict], path: Path) -> None:
    keys = sorted({k for r in rows for k in r})
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=10); a = ap.parse_args()
    warnings.simplefilter("ignore")
    res, P = {}, {}
    for tag, (man, min_q) in SAMPLES.items():
        rows = list(csv.DictReader(open(ROOT / man)))
        with ProcessPoolExecutor(a.workers) as ex:
            res[tag] = list(ex.map(quadrant, rows, chunksize=2))
        write(res[tag], ROOT / f"data/ztf/v2_quadrants_{tag}.csv")
        ok = [r for r in res[tag] if not r["error"]]
        err = len(res[tag]) - len(ok)
        print(f"{tag}: {len(res[tag])} quadrants, {err} errors; usable {sum(r['usable'] for r in ok)}; removed by "
              + ", ".join(f"{c} {sum(r[c] for r in ok)}" for c in ("cut_lit", "cut_snr", "cut_shape", "cut_edge"))
              + f"; lattice bins masked per quadrant (median) {np.median([r['n_lattice_masked'] for r in ok]):.0f}", flush=True)
        for r in res[tag]:
            if r["error"]:
                print(f"   ERROR {r['pass_id']} c{r['ccd']}q{r['qid']}: {r['error'][:120]}")
        P[tag] = passes(res[tag], min_q)
        write(P[tag], ROOT / f"data/ztf/v2_passes_{tag}.csv")
    S, O = P["starlink"], P["oneweb"]
    print(f"\npasses: Starlink {len(S)} (v1 41), OneWeb {len(O)} with >= 2 quadrants (v1 37)")
    b = b_stat(S, O)
    bp = boot(S, O, lambda p: p["pass_id"])
    bc = boot(S, O, lambda p: (p["night"], p["name"]))
    q = lambda x: np.percentile(x, [2.5, 16, 84, 97.5])
    print(f"kernel ratio {10 ** (np.median(np.log10([p['x10'] for p in S])) - np.median(np.log10([p['x10'] for p in O]))):.2f}; "
          f"V median Starlink {10 ** np.median([p['logV'] for p in S]):.0f}, OneWeb {10 ** np.median([p['logV'] for p in O]):.0f} m/s")
    print(f"v2 b = {b:.2f}; pass bootstrap 95% [{q(bp)[0]:.2f}, {q(bp)[3]:.2f}]; (night, satellite) cluster bootstrap "
          f"68% [{q(bc)[1]:.2f}, {q(bc)[2]:.2f}], 95% [{q(bc)[0]:.2f}, {q(bc)[3]:.2f}]   (v1: 0.60 [0.44, 0.98])")

    import ztf_oneweb_wind as Wd
    for tag in P:
        write([dict(pass_id=p["pass_id"], night=p["night"], logV=p["logV"], x10=p["x10"], n_quad=p["n_quad"], jd=p["jd"],
                    vfp_e=p["vfp_e"], vfp_n=p["vfp_n"]) for p in P[tag]], ROOT / f"data/ztf/v2_passes_{tag}_wind.csv")
    SW = Wd.load(ROOT / "data/ztf/v2_passes_starlink_wind.csv", 1)
    OW = Wd.load(ROOT / "data/ztf/v2_passes_oneweb_wind.csv", 1)
    i10 = int(np.argmin(np.abs(Wd.H_GRID - H10)))
    d_obs, d_pred, _ = Wd.stats(SW, OW)
    rng = np.random.default_rng(SEED)
    NS, NO = Wd.by_night(SW), Wd.by_night(OW)
    diff = []
    for _ in range(N_BOOT):
        s = [p for k in rng.integers(0, len(NS), len(NS)) for p in NS[k]]
        o = [p for k in rng.integers(0, len(NO), len(NO)) for p in NO[k]]
        x = Wd.stats(s, o); diff.append(x[0] - x[1][i10])
    print(f"ERA5 (post hoc estimator): D_obs = {d_obs:+.3f} dex, D_pred(10 km) = {d_pred[i10]:+.3f}; difference "
          f"{d_obs - d_pred[i10]:+.3f}, night-bootstrap 95% [{q(diff)[0]:+.3f}, {q(diff)[3]:+.3f}]   (v1: +0.012 [-0.105, +0.071])")
    for lab, L in [("Starlink", SW), ("OneWeb", OW)]:
        if len(L) < 3:
            print(f"within {lab}: too few passes"); continue
        sl, se, r = Wd.within_slope(L, i10)
        print(f"within {lab}: slope on log V_pred(10 km) {sl:+.2f} +/- {se:.2f}, r = {r:+.2f} (N = {len(L)})")

    # ---------------------------------------------------------------- figure
    v1 = {}
    for f_ in ("data/ztf/stitched_passes.csv", "data/ztf/stitched_passes_oneweb.csv"):
        for p in csv.DictReader(open(ROOT / f_)):
            v1[p["pass_id"]] = float(p["logV"])
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.6))
    a = ax[0]
    for L, c, lab in [(S, "C0", "Starlink"), (O, "C1", "OneWeb")]:
        xy = np.array([(10 ** v1[p["pass_id"]], 10 ** p["logV"]) for p in L if p["pass_id"] in v1])
        a.scatter(*xy.T, s=18, color=c, label=f"{lab} ({len(xy)} passes in both)")
    xx = np.array([25, 400]); a.plot(xx, xx, "k-", lw=1, label="no change")
    a.set_xscale("log"); a.set_yscale("log"); a.grid(True, which="both", alpha=0.2); a.legend(fontsize=8)
    a.set_xlabel("V_pass, v1 pipeline [m/s]"); a.set_ylabel("V_pass, v2 pipeline [m/s]")
    a.set_title("Per-pass speed before and after the v2 fixes", fontsize=9.5)
    a = ax[1]
    labels = ["lit run < 600", "SNR_v2 < 10", "heavy-tailed series", "grid edge"]
    keys = ["cut_lit", "cut_snr", "cut_shape", "cut_edge"]
    x = np.arange(len(keys))
    for j, (tag, c) in enumerate([("starlink", "C0"), ("oneweb", "C1")]):
        ok = [r for r in res[tag] if not r["error"]]
        a.bar(x + (j - 0.5) * 0.38, [100 * np.mean([r[k] for r in ok]) for k in keys], 0.38, color=c,
              label=f"{tag.capitalize()}: {sum(r['usable'] for r in ok)}/{len(ok)} quadrants usable")
    a.set_xticks(x); a.set_xticklabels(labels, fontsize=8); a.set_ylabel("quadrants failing the cut [%]")
    a.legend(fontsize=8); a.grid(axis="y", alpha=0.25)
    a.set_title("What the pre-specified cuts remove (a quadrant can fail several)", fontsize=9.5)
    a = ax[2]
    bins = np.linspace(-0.5, 2.0, 80)
    a.hist(bp, bins, histtype="step", color="k", lw=1.4, label="v2, pass bootstrap")
    a.hist(bc, bins, histtype="stepfilled", color="0.6", alpha=0.6, label="v2, (night, satellite) cluster bootstrap")
    for v, c, l in [(b, "k", f"v2 b = {b:.2f}"), (0.60, "C2", "v1 b = 0.60"), (1, "C3", "atmosphere"), (0, "C0", "fixed in Hz"),
                    (0.5, "0.3", "pre-registered decision line")]:
        a.axvline(v, color=c, lw=1.6 if l.startswith("v") else 1, ls="-" if l.startswith("v") else "--", label=l)
    a.set_xlabel("b"); a.set_ylabel("bootstrap count"); a.legend(fontsize=7.5)
    a.set_title(f"v2 sensitivity result: b = {b:.2f}, cluster 95% [{q(bc)[0]:.2f}, {q(bc)[3]:.2f}]", fontsize=9.5)
    fig.suptitle("Pipeline v2 (pre-specified fixes, same data): how much of the OneWeb result survives?", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_v2_rerun.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
