"""Flicker check, analysis and fixed reading rules of docs/spec_flicker_check.md. Input data/ztf/flicker_spectra.pkl."""
import csv, pickle, sys, warnings
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_consistency_scan as CS  # noqa: E402
from trailseer import quality as Q, spectra, ztf  # noqa: E402
from trailseer.scintillation import LayerFlux  # noqa: E402

warnings.simplefilter("ignore")
BANDS = {"5-15": (5., 15.), "15-45": (15., 45.), "45-90": (45., 90.)}
SEED, NB = 20261224, 2000
CTRL_MAX = 1.2e-6      # /Hz, amendment 1


def bands(r: dict) -> dict:
    f, dt = r["f"], r["dt"]; fn = 0.5 / dt
    lat = Q.lattice_mask(f, dt, r["angle"]); w = lat & (f >= Q.WHITE_BAND[0] * fn) & (f <= Q.WHITE_BAND[1] * fn)
    sh = r["Pn"] / np.median(r["Pn"][w])
    from scipy.ndimage import median_filter
    sh = median_filter(sh, 21, mode="nearest"); sh /= np.median(sh[w])
    W = np.median(r["P"][w])
    ctrl = np.min([q - np.median(q[w]) * sh for q in r["Poff2"]], axis=0); net = r["P"] - W * sh - ctrl
    H = spectra.transfer_along_track(f, dt, r["sigma_px"]); out = dict(W=W, W_phot=W / r["phot"], net=net / H, f=f, lat=lat)
    for b, (lo, hi) in BANDS.items():
        m = lat & (f >= lo - .01) & (f <= hi + .01); v = np.mean(net[m] / H[m]) if m.sum() >= 2 else np.nan
        out[b] = np.log10(v) if v > 0 else (np.nan if m.sum() < 2 else -np.inf)
    m = lat & (f >= 5) & (f <= 45); out["snr"] = np.median(net[m]) / W; out["ctrl"] = np.median(ctrl[m]) / np.median(net[m]); out["ctrl_abs"] = np.median(ctrl[m])
    m = (f >= 5) & (f <= 150); out["rms"] = np.sqrt(max(np.sum((net / H)[m]) * (f[1] - f[0]), 0))
    return out


def main() -> None:
    R = pickle.load(open(ROOT / "data/ztf/flicker_spectra.pkl", "rb"))
    P = {p["pass_id"]: p for p in CS.add_geometry(CS.load_passes())}
    by = defaultdict(list)
    for r in R:
        b = bands(r)
        if r["pass_id"] in P and b["ctrl_abs"] <= CTRL_MAX: by[r["pass_id"]].append((r, b))
    L = []
    for pid, q in by.items():
        p = P[pid]; d = {b: np.array([x[1][b] for x in q]) for b in BANDS}
        d = {b: (np.mean(v[np.isfinite(v)]) if np.isfinite(v).any() else np.nan) for b, v in d.items()}
        L.append(dict(p=p, **d, neg=any(np.isneginf(x[1]["15-45"]) for x in q), **{k: np.median([x[1][k] for x in q]) for k in ("snr", "ctrl", "rms", "W_phot")}))
    print(f"{len(R)} quadrants, {sum(map(len, by.values()))} after the control cut, {len(L)} passes, {len({l['p']['night'] for l in L})} nights")
    A = lambda k: np.array([l[k] for l in L])
    pos = np.isfinite(A("15-45")).mean()
    print(f"1. net/floor (5-45 Hz): median {np.median(A('snr')):.1f} [10-90%: {np.percentile(A('snr'), 10):.2f}, {np.percentile(A('snr'), 90):.0f}]; control/net median {np.median(A('ctrl')):+.3f}; "
          f"passes with positive net {100 * pos:.0f}%; floor/photon noise {np.median(A('W_phot')):.2f}; rms (5-150 Hz) median {100 * np.median(A('rms')):.1f}% [{100 * np.percentile(A('rms'), 10):.1f}, {100 * np.percentile(A('rms'), 90):.1f}]")
    det = np.median(A("snr")) >= 3 and abs(np.median(A("ctrl"))) <= .2 and pos >= .8; print("   -> detectable:", bool(det))
    nights = np.array([l["p"]["night"] for l in L]); cls = np.array([l["p"]["cls"] for l in L]); X = np.array([[l["p"]["lrate"], l["p"]["lam"], l["p"]["lwind"]] for l in L])
    col = A("45-90") - A("5-15"); Y = {**{b: A(b) for b in BANDS}, "colour": col}
    rng = np.random.default_rng(SEED); U = np.unique(nights); ix = {n: np.flatnonzero(nights == n) for n in U}; B = defaultdict(list)
    for _ in range(NB):
        pick = rng.choice(U, len(U)); i = np.concatenate([ix[n] for n in pick]); nn = np.concatenate([np.full(len(ix[n]), k) for k, n in enumerate(pick)])
        for k, y in Y.items(): B[k].append(CS.fe_coefs(y[i], X[i], nn, cls[i]))
        B["medcol"].append(np.nanmedian(col[i]))
    ci = lambda a: np.percentile(a, [2.5, 97.5]); res = {}
    print("2./3. exponents (rate, airmass, wind) with night and class fixed effects [95% night bootstrap]")
    for k, y in Y.items():
        c = CS.fe_coefs(y, X, nights, cls); b = np.array(B[k]); res[k] = (c, b)
        print(f"   {k:6s}: " + "; ".join(f"{n} {c[j]:+.2f} [{ci(b[:, j])[0]:+.2f}, {ci(b[:, j])[1]:+.2f}]" for j, n in enumerate(("rate", "airmass", "wind"))) + f"  (n = {np.isfinite(y).sum()}, median {np.nanmedian(y):+.2f})")
    mc, mci = np.nanmedian(col), ci(B["medcol"]); print(f"   median colour {mc:+.2f} [{mci[0]:+.2f}, {mci[1]:+.2f}]")
    am, ra = ci(res["5-15"][1][:, 1]), ci(res["5-15"][1][:, 0])
    atm = am[0] > .75; print(f"   -> atmospheric (airmass 95% > 0.75): {bool(atm)}" + ("  [interval contains 0: not shown to be atmospheric]" if am[0] <= 0 <= am[1] else ""))
    v = "swept" if ra[1] < -.25 and mc > -.9 else "not swept" if ra[0] > -.75 and mc < -.9 else "unclear"
    print(f"   -> sweep reading: {v}" + ("" if det and atm else "  (not to be used: rule 1 or 2 not met)"))
    ref = LayerFlux(1e4, ztf.ZTF_APERTURE, ztf.ZTF_EPS); PR = CS.profiles(); f = np.arange(15, 45.1, 5.)
    for pn in ("HV-5/7 free", "single 10 km", "single 14 km"):
        h, c = PR[pn]; m = [np.log10(np.mean(sum(ci_ * l["p"]["X"] * (hi * l["p"]["X"] / 1e4) ** 2 * ref(f, vi) for ci_, hi, vi in zip(c, h, CS.layer_motion(l["p"], h)[0])))) for l in L]
        d = np.nanmedian(A("15-45") - np.array(m)); print(f"   level vs swept {pn}: data - model {d:+.2f} dex -> free-atmosphere seeing {CS.seeing(c.sum() * 10 ** d):.2f}\"")
    with open(ROOT / "data/ztf/flicker_passes.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["pass_id", "night", "cls", "lrate", "lam", "lwind", *BANDS, "snr", "ctrl", "rms"])
        for l in L: w.writerow([l["p"]["pass_id"], l["p"]["night"], l["p"]["cls"], l["p"]["lrate"], l["p"]["lam"], l["p"]["lwind"], *[l[b] for b in BANDS], l["snr"], l["ctrl"], l["rms"]])


if __name__ == "__main__":
    main()
