"""Post hoc checks of the flicker result: aperture width, stars, brightness, class effects, direct flux-position leakage,
and the seeing a low layer would need to supply the wobble that the flicker-calibrated high layers do not."""
import csv, pickle, sys, warnings
from pathlib import Path

import numpy as np
from scipy.signal import coherence
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_amplitude_test as AT, ztf_consistency_scan as CS, ztf_flicker_check as FC, ztf_flicker_extract as FE  # noqa: E402
from trailseer import ztf  # noqa: E402
from trailseer.scintillation import LayerFlux  # noqa: E402

warnings.simplefilter("ignore")


def job(a):
    FE.HALF, row = a
    return FE.quadrant(row)


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    R = pickle.load(open(ROOT / "data/ztf/flicker_spectra.pkl", "rb")); Fl = {r["pass_id"]: r for r in csv.DictReader(open(ROOT / "data/ztf/flicker_passes.csv"))}
    good = [r for r in R if r["pass_id"] in Fl and FC.bands(r)["ctrl_abs"] <= FC.CTRL_MAX]; key = {(r["pass_id"], r["ccd"], r["qid"]) for r in good[::5]}
    rows = [r for q, ms in FE.SETS for m in ms for r in csv.DictReader(open(ROOT / "data/ztf" / m)) if (r["pass_id"], r["ccd"], r["qid"]) in key]
    with ProcessPoolExecutor(8) as ex: S = {h: [FC.bands(r)["15-45"] for r in ex.map(job, [(h, r) for r in rows])] for h in (4, 6, 9)}
    for h in (4, 9): print(f"aperture +-{h} px instead of 6: flicker 15-45 Hz changes by {np.nanmedian(np.array(S[h]) - np.array(S[6])):+.3f} dex ({len(rows)} quadrants)")
    co = []
    for r in good:
        n = min(len(r["flux"]), len(r["wob"])); w = r["wob"][r["offset"]:r["offset"] + n]; x = r["flux"][:len(w)]
        f, c = coherence(x, w, 1 / r["dt"], nperseg=int(.2 / r["dt"])); m = (f >= 15) & (f <= 45); co.append((np.mean(c[m]), 1 / (2 * len(w) * r["dt"] / .2 - 1) * 1.0))
    print("flux-position coherence 15-45 Hz: median %.3f (median expected for unrelated series, ~1/segments: %.3f)" % tuple(np.median(co, 0)))

    P = [p for p in CS.add_geometry(CS.load_passes()) if p["pass_id"] in Fl]; ni = np.array([p["night"] for p in P]); cls = np.array([p["cls"] for p in P])
    fl = np.array([float(Fl[p["pass_id"]]["15-45"]) for p in P]); wo = np.array([AT.amplitude(p["fs"], p["W"], (15., 45.), 2.0) for p in P])
    br = {}
    for r in good: br.setdefault(r["pass_id"], []).append((np.log10(r["counts"]), np.log10(max(FC.bands(r)["ctrl_abs"], 1e-9)), r["nclip"]))
    Z = np.array([np.mean(br[p["pass_id"]], 0) for p in P]); X = np.array([[p["lrate"], p["lam"], p["lwind"]] for p in P])
    D = [CS.demean(ni, v) for v in (*X.T, *Z.T, *[(cls == c).astype(float) for c in sorted(set(cls))[1:]])]; D = np.column_stack(D)
    res = lambda y: CS.demean(ni, y) - D @ np.linalg.lstsq(D, CS.demean(ni, y), rcond=None)[0]
    a, b = res(fl), res(wo); print("within-night flicker-wobble correlation after removing rate, airmass, wind, class, brightness, star level, outliers: r = %.2f (p %.1e)" % spearmanr(a, b))
    hi = Z[:, 0] > np.median(Z[:, 0]); print("   brighter half r = %.2f, fainter half r = %.2f" % (spearmanr(a[hi], b[hi])[0], spearmanr(a[~hi], b[~hi])[0]))

    # what a low layer would have to be (HV free scaled to the flicker, L0 = 8 m and 25 m)
    f = np.arange(15., 45.1, 5.); ref = LayerFlux(1e4, ztf.ZTF_APERTURE, ztf.ZTF_EPS); h, c = CS.profiles()["HV-5/7 free"]
    for L0 in (8., 25.):
        sh = CS.Shape2(L0); tilt = lambda p, h, c: np.mean(sum(ci * p["X"] / CS.J_REF * sh(f, v, t) for ci, v, t in zip(c, *CS.layer_motion(p, h))) * (f / 25) ** 2)
        fluxm = lambda p, h, c: np.mean(sum(ci * p["X"] * (hi * p["X"] / 1e4) ** 2 * ref(f, v) for ci, hi, v in zip(c, h, CS.layer_motion(p, h)[0])))
        k = np.array([10 ** l / fluxm(p, h, c) for l, p in zip(fl, P)]); miss = np.array([10 ** w - ki * tilt(p, h, c) for w, ki, p in zip(wo, k, P)])
        for hl in (300., 1000., 2000., 3000.):
            one = np.array([tilt(p, np.array([hl]), np.array([1.])) for p in P]); J = np.median(miss / one); s = np.array([fluxm(p, np.array([hl]), np.array([J])) for p in P])
            print(f"L0 {L0:.0f} m: missing wobble from one layer at {hl / 1e3:.1f} km needs seeing {CS.seeing(J):.1f}\" from that layer alone; it would add {100 * np.median(s / 10 ** fl):.0f}% of the observed flicker")
