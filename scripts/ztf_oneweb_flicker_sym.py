"""Post hoc check prompted by review 4 (2026-12-24): OneWeb flicker with the star strips treated exactly like the streak.
In the pre-registered analysis each strip had its own 101-bin running median removed, while the streak only had the sky from its
annulus and a cubic trend removed. Star light under the streak therefore kept its slow part and the strips' did not, and the blind
simulation could not see this (its synthetic streaks sat on the filtered strips). Here every strip gets the streak's treatment:
sky from its own 10-20 px annulus (101-bin median), then a cubic trend. The streak series is unchanged. Same estimator, same rule;
calibration from a new simulation on the new strips. Writes data/ztf/oneweb_flicker_sym.pkl; log on stdout."""
import csv, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import map_coordinates, median_filter

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_oneweb_flicker as Z  # noqa: E402
from ztf_flicker_extract import HALF, SKY, TRIM  # noqa: E402
from ztf_oneweb_flicker_extract import STRIPS, MIN_STRIPS  # noqa: E402
from trailseer import stitch, streak  # noqa: E402

warnings.simplefilter("ignore"); NW = 3


def quadrant(row: dict) -> dict:
    warnings.simplefilter("ignore"); out = dict(pass_id=row["pass_id"], ccd=row["ccd"], qid=row["qid"], error="")
    try:
        d = ROOT / row["dir"]; h = fits.getheader(d / row["sci"]); hm = fits.getheader(d / row["msk"]); fs = pickle.load(open(d / f"framespectrum_v2_{row['name']}.pkl", "rb"))
        jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd; gain, rn = float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7))
        jd, c = stitch.track_icrs(row["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(row["tle1"], row["tle2"])); trk = stitch.quadrant_track(hm, jd, stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"])))
        sel, _ = stitch.select_mask(fits.getdata(d / row["msk"]), trk, 150.0); img = fits.getdata(d / row["sci"]).astype(float); g = streak.refine_geometry(img, streak.geometry_from_mask(sel), gain=gain, read_noise_e=rn)
        w0, w1 = fs.meta["s_window"]; s = np.arange(w0, w1)[TRIM:-TRIM]; m = max(STRIPS) + SKY[1] + 1; p = np.arange(-m, m + 1)
        x = g.centre[0] + s[:, None] * g.u[0] + p[None] * g.n[0]; y = g.centre[1] + s[:, None] * g.u[1] + p[None] * g.n[1]; ny, nx = img.shape; inside = (x >= 1) & (x <= nx - 2) & (y >= 1) & (y <= ny - 2)
        ok = inside[:, np.abs(p) <= SKY[1]].all(1); i0, i1 = np.flatnonzero(ok)[[0, -1]]; x, y, inside = x[i0:i1 + 1], y[i0:i1 + 1], inside[i0:i1 + 1]; img = np.where(np.isfinite(img), img, np.nanmedian(img))
        B = map_coordinates(img, [y, x], order=3, mode="nearest"); N = map_coordinates(np.random.default_rng(1).standard_normal(img.shape), [y, x], order=3, mode="nearest")

        def series(c0: float):
            on = np.abs(p - c0) <= HALF; ann = (np.abs(p - c0) >= SKY[0]) & (np.abs(p - c0) <= SKY[1]) & ((np.abs(p) > 14) | (c0 == 0))      # a strip's annulus avoids the streak
            sky = median_filter(np.median(B[:, ann], axis=1), 101, mode="nearest"); return (B[:, on] - sky[:, None]).sum(1), sky, on, ann
        F, sky, on, _ = series(0.0); t = np.arange(len(F)) * fs.dt; tc = t - t.mean(); rob = lambda q: np.where(np.abs(q - (md := median_filter(q, 31, mode="nearest"))) > 7.4 * np.median(np.abs(q - md)), md, q)
        tr = np.polyval(np.polyfit(tc, rob(F), 3), tc)
        if (tr <= 0).any(): raise ValueError("trend not positive")
        S, NS = [], []
        for c0 in STRIPS:
            q, _, k, ann = series(c0); NS.append(N[:, k].sum(1))
            if inside[:, k | ann].all(1).mean() > 0.98: S.append(q - np.polyval(np.polyfit(tc, rob(q), 3), tc))
        if len(S) < MIN_STRIPS: raise ValueError(f"only {len(S)} strips inside")
        var = (tr * gain + on.sum() * (sky * gain + rn ** 2)) / gain ** 2
        out.update(dt=fs.dt, sigma_px=fs.sigma_px, angle=fs.angle_deg, n=len(F), trend=tr.astype(np.float32), strips=np.array(S, np.float32), noise_on=N[:, on].sum(1).astype(np.float32), noise=np.array(NS, np.float32),
                   var_streak=(tr / gain).astype(np.float32), var=var.astype(np.float32), flux=F.astype(np.float32))
    except Exception as e:
        out["error"] = f"{type(e).__name__}: {e}"
    return out


def prof(a): return Z.profile(*a)


def analyse(R: list[dict], T: dict, tmpl: np.ndarray, ex, lab: str) -> dict:
    pid = np.array([r["pass_id"] for r in R]); q = [Z.measure(r["flux"], r, r["strips"], tmpl) for r in R]; star = np.array([x["star"] for x in q]); keep = star <= Z.STAR_MAX; rng = np.random.default_rng(Z.SEED); out = {}
    net = np.array([np.where(x["ok"], (x["P"] - x["add"]) / x["H"], np.nan) for x in q])[keep]; st = np.array([x["star"] * tmpl / x["H"] for x in q])[keep]; G = Z.GRID
    print(f"{lab}: {keep.sum()} of {len(q)} sections kept ({len(set(pid[keep]))} passes); star level median {np.median(star[keep]):.2e}/Hz")
    print("   star term / net flicker (medians over sections) at " + ", ".join(f"{lo}-{hi} Hz: {np.nanmedian(st[:, (G >= lo) & (G <= hi)]):.1e} / {np.nanmedian(net[:, (G >= lo) & (G <= hi)]):.1e}" for lo, hi in ((5, 10), (15, 45), (45, 70))))
    for name, sel in (("5-90 Hz (primary)", G > 0), ("without the 5 Hz bin", G > 6), ("15-90 Hz", G > 14)):
        qq = [dict(x, ok=x["ok"] & sel) for x in q]; L = np.array(list(ex.map(prof, [(qq[i], T[pid[i]]["E"], T[pid[i]]["Rm"]) for i in np.flatnonzero(keep)], chunksize=2))); U, X = Z.by_pass(L, pid[keep]); ps, ns = Z.boot(X, np.array([u[:8] for u in U]), rng)
        out[name] = (Z.estimate(X), max(ps.std(), ns.std())); print(f"   {name}: m = {out[name][0]:+.2f}, bootstrap SD {out[name][1]:.2f}")
    return out


if __name__ == "__main__":
    T, _ = Z.setup(); M = {(r["pass_id"], r["ccd"], r["qid"]): r for r in csv.DictReader(open(D / "manifest_oneweb.csv"))}
    rows = [M[(r["pass_id"], r["ccd"], r["qid"])] for r in csv.DictReader(open(D / "v2_quadrants_oneweb.csv")) if r["usable"] == "True" and not r["error"] and r["pass_id"] in T]
    with ProcessPoolExecutor(NW) as ex:
        R = list(ex.map(quadrant, rows, chunksize=2)); bad = [r for r in R if r["error"]]; R = [r for r in R if not r["error"]]; pickle.dump(R, open(D / "oneweb_flicker_sym.pkl", "wb"))
        O = {(r["pass_id"], r["ccd"], r["qid"]): r for r in pickle.load(open(D / "oneweb_flicker.pkl", "rb"))}; common = [r for r in R if (r["pass_id"], r["ccd"], r["qid"]) in O]
        print(f"{len(R)} sections, dropped {[(r['pass_id'], r['error']) for r in bad]}; streak series identical to the pre-registered extraction: max relative difference {max(float(np.max(np.abs(r['flux'] - O[r['pass_id'], r['ccd'], r['qid']]['flux']) / np.median(r['trend']))) for r in common):.1e}")
        RO = [O[r["pass_id"], r["ccd"], r["qid"]] for r in common]; t_old, t_new = Z.star_template(RO), Z.star_template(R)
        print("star-light spectrum (mean 1) at 5, 10, 15, 20, 30, 45, 60, 90 Hz:\n   strips with their own running median (pre-registered):", t_old[[0, 1, 2, 3, 5, 8, 11, 17]].round(2), "\n   strips treated like the streak:                     ", t_new[[0, 1, 2, 3, 5, 8, 11, 17]].round(2))
        a_old = analyse(RO, T, t_old, ex, "PRE-REGISTERED strips (re-run)"); a_new = analyse(R, T, t_new, ex, "SYMMETRIC strips")
        pid = np.array([r["pass_id"] for r in R]); U = np.unique(pid); rng = np.random.default_rng(5); cal = {}
        for truth in (0., 1.):
            est = []
            for k in range(40):
                dl, ds = dict(zip(U, rng.normal(0, .15, len(U)))), dict(zip(U, rng.normal(0, Z.SIG_TAU, len(U))))
                J = [(r, T[r["pass_id"]]["E"], T[r["pass_id"]]["Rm"], truth, T[r["pass_id"]]["lev"] + dl[r["pass_id"]], 500000 + 1000 * k + i, t_new, ds[r["pass_id"]], None) for i, r in enumerate(R)]
                L = np.array(list(ex.map(Z.simulate, J, chunksize=2))); g = np.isfinite(L[:, 0, 0]); est.append(Z.estimate(Z.by_pass(L[g], pid[g])[1]))
            cal[truth] = (np.mean(est), np.std(est)); print(f"simulation on the symmetric strips, truth m = {truth:.0f}: mean estimate {cal[truth][0]:+.2f}, SD {cal[truth][1]:.2f}", flush=True)
    m, sd = a_new["5-90 Hz (primary)"]; sd = max(sd, cal[0.][1], cal[1.][1]); c = (m - cal[0.][0]) / (cal[1.][0] - cal[0.][0]); s = sd / (cal[1.][0] - cal[0.][0]); lo, hi = c - 1.96 * s, c + 1.96 * s; v0, v1 = lo <= 0 <= hi, lo <= 1 <= hi
    print(f"SYMMETRIC strips, same rule: calibrated m = {c:+.2f} [{lo:+.2f}, {hi:+.2f}] -> {'follows the sweep' if v1 and not v0 else 'ignores the sweep' if v0 and not v1 else 'undecided' if v0 and v1 else 'partial' if 0 < c < 1 else 'outside the model'}")
