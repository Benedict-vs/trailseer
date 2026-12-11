"""Amplitude confirmation test, exactly as pre-registered in docs/prereg_amplitude_confirmation.md (committed before any
test-night data existed). Steps:
  1. v2 quadrant analysis (frozen `ztf_v2_rerun.quadrant`) of data/ztf/manifest_starlink2022c.csv -> v2_quadrants_starlink2022c.csv
  2. ERA5 profiles for every pass hour from ONE Copernicus CDS request (small area, the 18 levels of
     `kinematics._era5_cds`), written into the era5 cache in the format `kinematics.era5_profile` reads
     (the 0.25 deg ARCO copy costs ~300 MB per hour and is not used here)
  3. passes and covariates (`ztf_kernel_fix.build`: line-of-sight-transverse kernel and V_pred), amplitude per
     quadrant (`ztf_amplitude_test.amplitude`, unchanged), class = polar/inclined x northward/southward
  4. regression log A ~ lrate + lam + lwind + lsig + night FE + class FE; night bootstrap; T = b_am + b_wind; decision
Writes data/ztf/confirmation_passes.csv, figures/ztf_amplitude_confirmation.png; prints the result.
"""
import argparse
import csv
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
from trailseer import kinematics as K, ztf  # noqa: E402
import ztf_amplitude_test as AT  # noqa: E402
import ztf_kernel_fix as KF  # noqa: E402
import ztf_v2_rerun as V  # noqa: E402

TAG = "starlink2022c"          # --tag starlink2022: dry run on the exploratory Starlink sample (code check only)
COLS = ["lrate", "lam", "lwind", "lsig"]
N_BOOT = 4000
SEED = 20261211
T_SPLIT, T_NONSWEPT, T_SWEPT = 1.9, 0.9, 3.0
MIN_NIGHTS, MIN_PASSES = 15, 250
LEVELS = ["1000", "925", "850", "700", "600", "500", "400", "350", "300", "250", "225", "200",
          "175", "150", "125", "100", "70", "50"]


def manifests() -> list[Path]:
    return sorted((ROOT / "data/ztf").glob(f"manifest_{TAG}*.csv"))


def qcsv() -> Path:
    return ROOT / f"data/ztf/v2_quadrants_{TAG}.csv"


def era5_batch(jds: list[float]) -> None:
    """Fill the era5 cache for every needed hour with one CDS request (dates x hours, all needed combinations)."""
    import cdsapi
    import xarray as xr
    from astropy.time import Time
    need = sorted({Time(round(j * 24) / 24, format="jd").datetime for j in jds})
    need = [t for t in need if not (K.CACHE / "era5" / f"era5_{t:%Y%m%d_%H}.npz").exists()]
    if not need:
        return
    f = K.CACHE / "era5" / f"cds_batch_{TAG}.grib"
    if not f.exists():
        cdsapi.Client(quiet=False, progress=False).retrieve("reanalysis-era5-pressure-levels", {
            "product_type": ["reanalysis"], "variable": ["u_component_of_wind", "v_component_of_wind", "geopotential"],
            "pressure_level": LEVELS, "year": sorted({f"{t:%Y}" for t in need}), "month": sorted({f"{t:%m}" for t in need}),
            "day": sorted({f"{t:%d}" for t in need}), "time": sorted({f"{t:%H}:00" for t in need}),
            "area": [33.75, -117.25, 33.0, -116.5], "data_format": "grib"}, str(f))
    ds = xr.open_dataset(f, engine="cfgrib", indexpath="")
    pt = dict(latitude=ztf.ZTF_LAT, longitude=ztf.ZTF_LON)
    for t in need:
        d = ds.sel(time=np.datetime64(t.replace(tzinfo=None), "h"))
        u = d.u.interp(**pt).values; v = d.v.interp(**pt).values
        z = d.z.interp(**pt).values / 9.80665          # geopotential height ~ geometric (<0.3% at 15 km)
        o = np.argsort(z)
        np.savez(K.CACHE / "era5" / f"era5_{t:%Y%m%d_%H}.npz", p_hpa=d.isobaricInhPa.values[o].astype(float),
                 z_m=z[o], u=u[o], v=v[o])
    print(f"ERA5: {len(need)} hours from one CDS request")


def fit(L: list[dict]) -> np.ndarray:
    y, *X = KF.demean(L, [[p["logA"] for p in L]] + [[p[c] for p in L] for c in COLS])
    cl = sorted({p["cls"] for p in L})[1:]
    X += [d for d in KF.demean(L, [[float(p["cls"] == c) for p in L] for c in cl]) if np.any(d != 0)]
    return np.linalg.lstsq(np.column_stack(X), y, rcond=None)[0][:len(COLS)]


def night_boot(L: list[dict], rng) -> np.ndarray:
    nights = sorted({p["night"] for p in L}); byn = {n: [p for p in L if p["night"] == n] for n in nights}
    out = []
    for _ in range(N_BOOT):
        S = []
        for j, k in enumerate(rng.integers(0, len(nights), len(nights))):
            S += [dict(p, night=f"{p['night']}_{j}") for p in byn[nights[k]]]   # duplicated nights stay separate FE groups
        out.append(fit(S))
    return np.array(out)


def main() -> None:
    global TAG
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=10); ap.add_argument("--tag", default=TAG)
    a = ap.parse_args(); TAG = a.tag
    QCSV = qcsv(); out = "" if TAG == "starlink2022c" else f"_dryrun_{TAG}"
    warnings.simplefilter("ignore")
    rows = [r for f in manifests() for r in csv.DictReader(open(f))]
    if TAG == "starlink2022c":       # amendment 1: one quadrant per pass (the fetch keeps the longest chord; guard here)
        best = {}
        for r in rows:
            if r["pass_id"] not in best or float(r["track_px"]) > float(best[r["pass_id"]]["track_px"]):
                best[r["pass_id"]] = r
        rows = list(best.values())
    if not QCSV.exists():
        with ProcessPoolExecutor(a.workers) as ex:
            res = list(ex.map(V.quadrant, rows, chunksize=2))
        V.write(res, QCSV)
    res = list(csv.DictReader(open(QCSV)))
    ok = [r for r in res if not r["error"]]
    print(f"{len(rows)} quadrants fetched, {len(res) - len(ok)} errors, usable {sum(r['usable'] == 'True' for r in ok)}; removed by "
          + ", ".join(f"{c} {sum(r[c] == 'True' for r in ok)}" for c in ("cut_lit", "cut_snr", "cut_shape", "cut_edge")))
    era5_batch([float(r["jd_mid"]) for r in ok if r["usable"] == "True"])

    KF.SAMPLES[TAG] = (str(QCSV.relative_to(ROOT)), [str(p.relative_to(ROOT)) for p in manifests()], "SL", 1)
    KP = {p["pass_id"]: p for p in KF.build(TAG)}
    M = {(r["pass_id"], r["ccd"], r["qid"]): r for r in rows}
    import pickle
    amp, sig, vn = defaultdict(list), defaultdict(list), defaultdict(list)
    lost_lattice = 0
    for q in ok:
        if q["usable"] != "True" or q["pass_id"] not in KP:
            continue
        m = M[(q["pass_id"], q["ccd"], q["qid"])]
        fs = pickle.load(open(ROOT / m["dir"] / f"framespectrum_v2_{q['name']}.pkl", "rb"))
        A = AT.amplitude(fs, float(q["white"]), (15.0, 45.0), 2.0)
        lost_lattice += not np.isfinite(A)
        amp[q["pass_id"]].append(A); sig[q["pass_id"]].append(np.log10(fs.sigma_px)); vn[q["pass_id"]].append(float(q["vfp_n"]))
    P = []
    for pid, k in KP.items():
        A = np.array(amp[pid])
        if not np.isfinite(A).any():
            continue
        p = dict(pass_id=pid, night=k["night"], name=k["name"], logA=float(np.nanmean(A)), lsig=float(np.mean(sig[pid])),
                 lam=float(-np.log10(np.sin(np.radians(k["el"])))), lrate=k["lrate"], lpred=k["lpred_t"],
                 lwind=k["lpred_t"] - float(np.log10(k["x_t"])), el=k["el"],
                 cls=f"{'polar' if k['polar'] else 'incl'}-{'N' if np.mean(vn[pid]) > 0 else 'S'}")
        P.append(p)
    with open(ROOT / f"data/ztf/confirmation_passes{out}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(P[0])); w.writeheader(); w.writerows(P)
    nights = sorted({p["night"] for p in P})
    print(f"passes with an amplitude: {len(P)} on {len(nights)} nights (quadrants without amplitude, lattice/mask: {lost_lattice}); "
          f"classes {dict(sorted(defaultdict(int, {c: sum(p['cls'] == c for p in P) for c in {p['cls'] for p in P}}).items()))}")
    if len(nights) < MIN_NIGHTS or len(P) < MIN_PASSES:
        print(f"BELOW PRE-REGISTERED MINIMUM ({MIN_NIGHTS} nights, {MIN_PASSES} passes): result reported but not decisive")

    rng = np.random.default_rng(SEED)
    b = fit(P); B = night_boot(P, rng)
    T = b[1] + b[2]; TB = B[:, 1] + B[:, 2]
    lo, hi = np.percentile(TB, [2.5, 97.5])
    print("\nCoefficients (night + class FE; night bootstrap 95%):")
    for c, v, l, h in zip(COLS, b, *np.percentile(B, [2.5, 97.5], axis=0)):
        print(f"   {c:6s} {v:+.2f} [{l:+.2f}, {h:+.2f}]")
    print(f"\nPRIMARY T = b_am + b_wind = {T:+.2f}, 95% [{lo:+.2f}, {hi:+.2f}]   "
          f"(swept {T_SWEPT}, pixel-locked 0.85, unswept 0.97, fixed -0.07)")
    if T >= T_SPLIT and lo > T_NONSWEPT:
        verdict = "CONFIRMED: the amplitude follows the frozen-flow sweep"
    elif T < T_SPLIT and hi < T_SWEPT:
        verdict = "NOT CONFIRMED"
    else:
        verdict = "INCONCLUSIVE"
    print(f"VERDICT{' (DRY RUN on seen data, not a test result)' if out else ''}: {verdict}")
    F = (T - 0.9) / 2.1; FB = (TB - 0.9) / 2.1
    print(f"swept fraction F = {F:.2f}, 95% [{np.percentile(FB, 2.5):.2f}, {np.percentile(FB, 97.5):.2f}]")

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.9))
    ax[0].hist(TB, 60, color="0.6"); ax[0].axvline(T, color="k", lw=1.5, label=f"T = {T:.2f}")
    for v, c, lab in ((T_SWEPT, "C3", "swept"), (0.85, "C1", "pixel-locked"), (0.97, "C2", "unswept"), (-0.07, "C0", "fixed in Hz")):
        ax[0].axvline(v, color=c, ls="--", label=lab)
    ax[0].axvline(T_SPLIT, color="0.3", ls=":", label="decision split 1.9")
    ax[0].set_xlabel("T = β_airmass + β_wind (night bootstrap)"); ax[0].set_ylabel("count"); ax[0].legend(fontsize=7.5)
    ax[0].set_title(f"Primary: {verdict.split(':')[0]}", fontsize=9.5)
    for j, col, lab in ((1, "lwind", "wind part w of the sweep speed"), (2, "lam", "log10 airmass")):
        others = [c for c in COLS if c != col]
        L = P
        y, xx, *Z = KF.demean(L, [[p["logA"] for p in L], [p[col] for p in L]] + [[p[c] for p in L] for c in others])
        cl = sorted({p["cls"] for p in L})[1:]
        Z += [d for d in KF.demean(L, [[float(p["cls"] == c) for p in L] for c in cl]) if np.any(d != 0)]
        Zm = np.column_stack(Z)
        y = y - Zm @ np.linalg.lstsq(Zm, y, rcond=None)[0]; xx = xx - Zm @ np.linalg.lstsq(Zm, xx, rcond=None)[0]
        ax[j].scatter(xx, y, s=10, color="C4", alpha=0.6)
        xs = np.array([xx.min(), xx.max()]); s_ = float(np.sum(xx * y) / np.sum(xx * xx))
        ax[j].plot(xs, s_ * xs, "k-", lw=1.2, label=f"partial slope {s_:+.2f}")
        ax[j].plot(xs, (1 if col == "lwind" else 2) * xs, "r--", lw=1, label=f"swept ({1 if col == 'lwind' else 2})")
        ax[j].set_xlabel(f"{lab}, partial [dex]"); ax[j].set_ylabel("log10 A, partial [dex]"); ax[j].grid(alpha=0.3)
        ax[j].legend(fontsize=7.5); ax[j].set_title(f"Partial residuals: {lab}", fontsize=9.5)
    fig.suptitle(f"Amplitude confirmation test (pre-registered 2026-12-11): {len(P)} passes, {len(nights)} nights", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / f"figures/ztf_amplitude_confirmation{out}.png" if not out else ROOT / f"data/ztf/ztf_amplitude_confirmation{out}.png", dpi=150)
    print("figure written")


if __name__ == "__main__":
    main()
