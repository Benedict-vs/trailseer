"""Injection-recovery at real geometry (pipeline v2): what b does each hypothesis produce through the full pipeline?

Run from the repo root:  python -u scripts/ztf_v2_injection.py [--workers 10]
For one usable quadrant per pass (median SNR_v2; v2 Starlink 2019-21 and v2 OneWeb samples), a synthetic streak is
ADDED to the real image 80 px beside the real streak (same angle, pixel rate, empirical profile, brightness and lit
length), so it meets the real stars, sky, pixel lattice and noise. Its cross-track wobble is a Gaussian process with
a one-layer frozen-flow PSD (LayerShape), amplitude matched to the real quadrant's PSD at 20 Hz:
  A  swept layer:      V_inj = 160 m/s x (kernel x10 of the pass / 138 m/s)   -> b should come out 1
  B  fixed in Hz:      V_inj = 160 m/s for every pass                          -> b should come out 0
Recovery uses the frozen v2 chain (lit trim, lattice mask, white level, cuts, Whittle fit). 2 seeds per job.
Writes data/ztf/v2_injection.csv and figures/ztf_v2_injection.png. Local data only.
"""
import argparse
import csv
import dataclasses
import pickle
import sys
import warnings
import zlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import gaussian_filter1d

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import kinematics as K, pipeline, quality as Q, spectra, stitch, streak, ztf  # noqa: E402

GRID = np.linspace(0.8, 3.4, 131)
OFFSET_PX = 80.0          # beside the real streak: outside its ±12 px extraction band, same star field
V0, X0 = 160.0, 138.0     # Starlink 2019-21 medians (v2 V, kernel x10)
SEEDS = (1, 2)
N_BOOT = 4000


def gp_series(n: int, dt: float, psd, rng) -> np.ndarray:
    f = np.fft.rfftfreq(n, dt); S = np.zeros_like(f); S[1:] = psd(f[1:])
    X = np.sqrt(S * n / (2 * dt)) * (rng.normal(size=len(f)) + 1j * rng.normal(size=len(f))) / np.sqrt(2); X[0] = 0
    return np.fft.irfft(X, n)


def job(args: tuple) -> dict:
    row, hyp, V_inj, seed = args
    warnings.simplefilter("ignore")
    out = dict(pass_id=row["pass_id"], cons=row["_cons"], hyp=hyp, V_inj=V_inj, seed=seed, error="")
    try:
        d = ROOT / row["dir"]
        img = fits.getdata(d / row["sci"]).astype(float)
        h = fits.getheader(d / row["sci"])
        gain, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7))
        jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
        tle = (row["tle1"], row["tle2"]) if row.get("tle1") else K.tle_near(K.norad_id(row["name"]), jd0)
        jd, c = stitch.track_icrs(row["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=tle)
        trk = stitch.quadrant_track(fits.getheader(d / row["msk"]), jd,
                                    stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"])))
        sel, _ = stitch.select_mask(fits.getdata(d / row["msk"]), trk, 150.0)
        g, ft, tpl = streak.extract(img, sel, method="template", gain=gain, read_noise_e=rn)
        win = Q.lit_window(ft.s, ft.amp)
        amp = float(np.nanmedian(ft.amp[(ft.s >= win[0]) & (ft.s <= win[1])]))
        # place the injected streak on the side that keeps it inside the image
        ny, nx = img.shape
        sign = 1.0 if (0 < g.centre[0] + OFFSET_PX * g.n[0] < nx and 0 < g.centre[1] + OFFSET_PX * g.n[1] < ny) else -1.0
        gi = streak.StreakGeometry(g.centre + sign * OFFSET_PX * g.n, g.u, g.n)
        rate = float(row["rate_px_s"]); dt = 1.0 / rate
        fs_real = pickle.load(open(d / f"framespectrum_v2_{row['name']}.pkl", "rb"))
        shape = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
        H20 = spectra.transfer_along_track(np.array([20.0]), fs_real.dt, fs_real.sigma_px)[0]
        k = np.interp(20.0, fs_real.f, fs_real.P) / (shape(np.array([20.0]), V_inj)[0] * H20)
        rng = np.random.default_rng([seed, zlib.crc32(row["pass_id"].encode())])   # reproducible across processes
        s_grid = np.arange(win[0] - 50, win[1] + 50, 0.25)
        w = gp_series(len(s_grid), 0.25 * dt, lambda f: k * shape(f, V_inj), rng)   # arcsec
        w = gaussian_filter1d(w, fs_real.sigma_px / 0.25)                          # PSF crossing time, as in v1 injection
        Y, X = np.mgrid[0:ny, 0:nx]
        p = (X - gi.centre[0]) * gi.n[0] + (Y - gi.centre[1]) * gi.n[1]
        s = (X - gi.centre[0]) * gi.u[0] + (Y - gi.centre[1]) * gi.u[1]
        lit = (s >= win[0]) & (s <= win[1])
        p_w = p - np.interp(s, s_grid, w / ztf.ZTF_PIXSCALE)
        model = np.where(lit, np.interp(p_w, tpl.p, tpl.T * amp, left=0.0, right=0.0), 0.0)
        inj = img + rng.poisson(np.maximum(model, 0) * gain) / gain                 # streak photons + their shot noise
        msk = ((np.abs(p) < 2.5) & lit).astype(np.int32)                             # bit 0: track pixels
        fs = pipeline.analyse_frame(inj, msk, rate * ztf.ZTF_PIXSCALE, gain=gain, read_noise_e=rn, trim_dark=True)
        keep = fs.keep & Q.lattice_mask(fs.f, fs.dt, fs.angle_deg)
        clean = spectra.artefact_mask(fs.f, fs.P_ctrl_t) & spectra.artefact_mask(fs.f, fs.P_ctrl_g) & Q.lattice_mask(fs.f, fs.dt, fs.angle_deg)
        W = Q.white_level(fs.f, fs.P, fs.dt, clean)
        band = (fs.f >= 5) & (fs.f < 50)
        snr = float(np.median(fs.P[band] / W)); fl = Q.series_flags(fs.y)
        nll, _ = pipeline.one_layer_profile(dataclasses.replace(fs, keep=keep), shape, GRID)
        i = int(np.argmin(nll))
        usable = (fs.n_samples >= Q.MIN_LIT_BINS and snr >= Q.SNR_MIN and fl["rms_mad"] <= Q.RMS_MAD_MAX
                  and fl["excursion"] <= Q.EXCURSION_MAX and 2 <= i <= len(GRID) - 3)
        out.update(V_rec=float(10 ** GRID[i]), snr_v2=snr, usable=usable, x10=float(row["_x10"]))
    except Exception as e:
        out["error"] = f"{type(e).__name__}: {e}"
    return out


def pick(tag: str, cons: str, passes_csv: str, manifest: str) -> list[dict]:
    """One usable quadrant per pass (median SNR_v2), joined with its manifest row."""
    P = {p["pass_id"]: float(p["x10"]) for p in csv.DictReader(open(ROOT / passes_csv))}
    M = {(r["pass_id"], r["ccd"], r["qid"]): r for r in csv.DictReader(open(ROOT / manifest))}
    by = {}
    for r in csv.DictReader(open(ROOT / f"data/ztf/v2_quadrants_{tag}.csv")):
        if r["error"] or r["usable"] != "True" or r["pass_id"] not in P:
            continue
        by.setdefault(r["pass_id"], []).append(r)
    out = []
    for pid, v in by.items():
        v.sort(key=lambda r: float(r["snr_v2"]))
        q = v[len(v) // 2]
        row = dict(M[(pid, q["ccd"], q["qid"])]); row["_cons"] = cons; row["_x10"] = P[pid]
        out.append(row)
    return out


def b_of(R: list[dict]) -> float:
    s = [r for r in R if r["cons"] == "SL"]; o = [r for r in R if r["cons"] == "OW"]
    m = lambda L: np.median(np.log10([r["V_rec"] for r in L]))
    return (m(o) - m(s)) / (np.median(np.log10([r["x10"] for r in o])) - np.median(np.log10([r["x10"] for r in s])))


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=10); a = ap.parse_args()
    warnings.simplefilter("ignore")
    rows = (pick("starlink", "SL", "data/ztf/v2_passes_starlink.csv", "data/ztf/manifest_stitched.csv")
            + pick("oneweb", "OW", "data/ztf/v2_passes_oneweb.csv", "data/ztf/manifest_oneweb.csv"))
    jobs = [(r, hyp, (V0 * r["_x10"] / X0 if hyp == "A" else V0), s) for r in rows for hyp in ("A", "B") for s in SEEDS]
    print(f"{len(rows)} quadrants ({sum(r['_cons'] == 'OW' for r in rows)} OneWeb), {len(jobs)} injections", flush=True)
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(job, jobs, chunksize=1))
    keys = sorted({k for r in res for k in r})
    with open(ROOT / "data/ztf/v2_injection.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(res)
    err = [r for r in res if r["error"]]
    print(f"errors: {len(err)}" + "".join(f"\n   {r['pass_id']} {r['hyp']}: {r['error'][:100]}" for r in err[:5]))
    ok = [r for r in res if not r["error"]]
    rng = np.random.default_rng(20261207)
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.4))
    for hyp, truth, c in [("A", 1.0, "C3"), ("B", 0.0, "C0")]:
        R = [r for r in ok if r["hyp"] == hyp and r["usable"]]
        for cons in ("SL", "OW"):
            L = [r for r in R if r["cons"] == cons]
            bias = np.median(np.log10([r["V_rec"] / r["V_inj"] for r in L]))
            print(f"hyp {hyp} {cons}: {len(L)} usable of {sum(r['hyp'] == hyp and r['cons'] == cons for r in ok)}; "
                  f"median log10(V_rec / V_inj) = {bias:+.3f} dex")
        S = [r for r in R if r["cons"] == "SL"]; O = [r for r in R if r["cons"] == "OW"]
        bs = [b_of([S[i] for i in rng.integers(0, len(S), len(S))] + [O[i] for i in rng.integers(0, len(O), len(O))])
              for _ in range(N_BOOT)]
        lo, hi = np.percentile(bs, [2.5, 97.5])
        print(f"hyp {hyp} (true b = {truth:.0f}): recovered b = {b_of(R):.2f}, 95% [{lo:.2f}, {hi:.2f}]", flush=True)
        ax[1].hist(bs, 60, color=c, alpha=0.5, label=f"{'swept layer' if hyp == 'A' else 'fixed in Hz'}: b = {b_of(R):.2f}")
        ax[1].axvline(truth, color=c, ls="--")
        a0 = ax[0]
        for cons, mk in (("SL", "o"), ("OW", "s")):
            L = [r for r in R if r["cons"] == cons]
            a0.scatter([r["V_inj"] for r in L], [r["V_rec"] for r in L], marker=mk, s=14, color=c, alpha=0.6,
                       label=f"{'A swept' if hyp == 'A' else 'B fixed'}, {'Starlink' if cons == 'SL' else 'OneWeb'}")
    ax[1].axvline(0.54, color="k", lw=1.6, label="observed v2 b = 0.54")
    ax[1].set_xlabel("b recovered (pass bootstrap)"); ax[1].set_ylabel("count"); ax[1].legend(fontsize=8)
    ax[1].set_title("What each hypothesis looks like after the full v2 pipeline", fontsize=9.5)
    xx = np.array([50, 300]); ax[0].plot(xx, xx, "k-", lw=1)
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].grid(True, which="both", alpha=0.2); ax[0].legend(fontsize=7.5)
    ax[0].set_xlabel("injected V [m/s]"); ax[0].set_ylabel("recovered V [m/s]")
    ax[0].set_title("Injection into real quadrants (80 px beside the real streak)", fontsize=9.5)
    fig.suptitle("Injection-recovery at real Starlink / OneWeb geometry (pipeline v2)", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_v2_injection.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
