#!/usr/bin/env python
"""One row per usable quadrant of the Starlink 2022 streaks: wobble strength in three bands with its sampling error, geometry, header and wind
(exploratory; plan in docs/spec_wobble_nights.md). Input: stored wobble series of the frozen fit; nothing is fitted again.

usage: ztf_wobble_nights_table.py OUT.pkl [--workers 8] [--limit N]
Data roots are those of compgpu10 (three trees), see SETS."""
import argparse, csv, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import kinematics as K, quality as Q, spectra, ztf  # noqa: E402

B = Path("/export/data/bschuber"); LAP = B / "trailseer/data/work/laptop_jfit/data/ztf"; ERA = B / "trailseer/data/cache/era5"
SETS = {"new": (B / "trailseer", B / "trailseer/data/ztf", "v2_quadrants_windsign.csv", ["manifest_windsign.csv"]),
        "first": (None, LAP, "v2_quadrants_starlink2022.csv", ["manifest_starlink2022.csv"]),
        "conf": (B / "trailseer_check", B / "trailseer_check/data/ztf", "v2_quadrants_starlink2022c.csv", ["manifest_starlink2022c.csv", "manifest_starlink2022c_iwr.csv"])}
FLICK = B / "trailseer/data/work/second_signal/laptop/flicker_series2.pkl"; HDR = B / "trailseer/data/work/wobble_nights/laptop/post_header_table.csv"
BANDS = {"lo": (9.0, 15.0), "mid": (15.0, 45.0), "hi": (45.0, 75.0)}; NSIM = 200
HK = ["SEEING", "WINDSPD", "WINDDIR", "TEMPTURE", "HUMIDITY", "AZIMUTH", "ELVATION", "HOURANGD", "DOME_AZ", "FOCUSPOS", "FIELDID", "WINDSCAL"]


def powers(y: np.ndarray, dt: float, angle: float, sig: float) -> tuple[dict, float]:
    """Frozen amplitude (mean of (P - W)/H (f/25)^2) per band and the white level; the last axis of y is time."""
    n = min(int(round(.2 / dt)), y.shape[-1]); from scipy.signal import welch
    f, P = welch(y, fs=1 / dt, nperseg=n, detrend="linear", axis=-1); f, P = f[1:], P[..., 1:]; lat = Q.lattice_mask(f, dt, angle); fn = .5 / dt
    top = lat & (f >= Q.WHITE_BAND[0] * fn) & (f <= Q.WHITE_BAND[1] * fn); W = np.median(P[..., top], -1); H = spectra.transfer_along_track(f, dt, sig); out = {}
    for b, (lo, hi) in BANDS.items():
        m = lat & (f >= lo) & (f <= hi); out[b] = np.mean((P[..., m] - W[..., None]) / H[m] * (f[m] / 25.) ** 2, -1) if m.sum() >= (1 if b == "lo" else 3) else np.full(P.shape[:-1], np.nan)
    return out, W


def synth(n: int, dt: float, A: float, W: float, sig: float, rng) -> np.ndarray:
    """NSIM Gaussian series with the one-sided spectrum A (25/f)^2 H + W above 1 Hz, cut from longer periodic ones, cubic trend removed."""
    m = 2 * n; f = np.fft.rfftfreq(m, dt); S = np.zeros_like(f); S[1:] = A * (25 / np.maximum(f[1:], 1.)) ** 2 * spectra.transfer_along_track(f[1:], dt, sig) + W
    z = (rng.standard_normal((NSIM, len(f))) + 1j * rng.standard_normal((NSIM, len(f)))) * np.sqrt(S / (4 * m * dt)) * m; y = np.fft.irfft(z, m, axis=-1)[:, :n]
    V = np.vander(np.linspace(-1, 1, n), 4); return y - (y @ np.linalg.pinv(V).T) @ V.T


def job(a: tuple) -> dict:
    tag, root, q, m, y = a; warnings.simplefilter("ignore"); key = (q["pass_id"], q["ccd"], q["qid"]); out = dict(tag=tag, key=key, pid=key[0], night=key[0][:8], error="")
    try:
        from astropy.time import Time
        sys.path.insert(0, str(ROOT / "scripts")); import ztf_wind_cross as WC
        jd = float(q["jd_mid"]); h = {}
        if root is not None:
            from astropy.io import fits
            fs = pickle.load(open(root / m["dir"] / f"framespectrum_v2_{q['name']}.pkl", "rb")); y = fs.y; sig = fs.sigma_px; H = fits.getheader(root / m["dir"] / m["sci"]); h = {k: H.get(k) for k in HK}
        else: y, sig = y
        dt, ang = float(q["dt"]), float(q["angle"]); y = np.asarray(y, float); y = spectra.detrend_poly(np.arange(len(y)) * dt, y)
        A, W = powers(y, dt, ang, sig); rng = np.random.default_rng(int(key[0][8:14]) * 100 + int(key[1]) * 4 + int(key[2]))
        A0 = next((A[b] for b in ("mid", "hi", "lo") if A[b] > 0), 1e-4); s, _ = powers(synth(len(y), dt, A0, float(W), sig, rng), dt, ang, sig)
        for b in BANDS:
            v = s[b][s[b] > 0]; out["A_" + b] = float(np.log10(A[b])) if A[b] > 0 else np.nan
            out["e_" + b] = float(np.std(np.log10(v))) if len(v) > 5 else np.nan; out["bias_" + b] = float(np.mean(np.log10(v)) - np.log10(A0)) if len(v) > 5 else np.nan
        out["cov_midhi"] = float(np.cov(np.log10(np.clip(s["mid"], 1e-12, None)), np.log10(np.clip(s["hi"], 1e-12, None)))[0, 1]) if np.isfinite(s["hi"]).all() else np.nan
        az, el, _ = K.altaz_track(m["tle1"], m["tle2"], jd + np.arange(-2, 3) * .25 / 86400); p = dict(jd=jd, az=float(az[2]), el=float(el[2])); vfp = K.footprint_velocity(az, el, .25, 1e4)
        fr = WC.sky_frame(p, None); up, ri = fr["up"], fr["right"]                                       # components (east, north)
        a, se = np.radians(p["az"]), np.sin(np.radians(p["el"])); c1 = vfp[0] * np.cos(a) - vfp[1] * np.sin(a); c2 = (vfp[0] * np.sin(a) + vfp[1] * np.cos(a)) * se
        v = c1 * ri - c2 * up; x = v / np.hypot(*v)                                                      # direction of motion on the sky (east, north)
        u = np.array([np.cos(np.radians(ang)), np.sin(np.radians(ang))]); usky = -u; nsky = np.array([u[1], -u[0]])   # image +x = west, +y = south; wobble > 0 towards rot90(u) = (-u_y, u_x)
        sg = 1. if x @ usky > 0 else -1.
        out.update(W=float(W), W_csv=float(q["white"]), n=len(y), dt=dt, angle=ang, sig_px=sig, el=p["el"], az=p["az"], jd=jd, rate=ztf.ZTF_PIXSCALE / dt, cos=float(abs(x @ usky)), sg=sg, nE=float(nsky[0]), nN=float(nsky[1]),
                   n_up=float(nsky @ up), n_ri=float(nsky @ ri), t_open=.5 * (float(m["t_in_s"]) + float(m["t_out_s"])), t_in=float(m["t_in_s"]), field=m["field"], name=q["name"], hdr=h, y=y.astype(np.float32))
        fl = {f.stem[5:]: f for f in ERA.glob(f"era5_{Time(jd, format='jd').datetime:%Y%m%d}_*.npz")}
        if fl:
            hh = min(fl, key=lambda s_: abs(int(s_[-2:]) - (jd + .5) % 1 * 24)); d = np.load(fl[hh]); out["era_gap_h"] = abs(int(hh[-2:]) - (jd + .5) % 1 * 24)
            for z in (30, 1000, 4000, 10000): out[f"w{z}"] = [float(np.interp(ztf.ZTF_ALT + z, d["z_m"], d[c])) for c in "uv"]
            sp = np.hypot(d["u"], d["v"]); out["jet"] = float(sp[(d["z_m"] > 6000) & (d["z_m"] < 16000)].max())
    except Exception as e: out["error"] = f"{type(e).__name__}: {e}"
    return out


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--workers", type=int, default=8); ap.add_argument("--limit", type=int, default=0); a = ap.parse_args()
    F = {(r["pass_id"], str(r["ccd"]), str(r["qid"])): (r["wob"][r["offset"]:r["offset"] + r["n"]], r["sigma_px"]) for r in pickle.load(open(FLICK, "rb"))}; J = []
    for tag, (root, d, qc, mans) in SETS.items():
        M = {(r["pass_id"], r["ccd"], r["qid"]): r for m in mans for r in csv.DictReader(open(d / m))}; use = [q for q in csv.DictReader(open(d / qc)) if q["usable"] == "True" and not q["error"]]
        j = [(tag, root, q, M[k], None if root else F.get(k)) for q in use if (k := (q["pass_id"], q["ccd"], q["qid"])) in M]; miss = sum(x[1] is None and x[4] is None for x in j); j = [x for x in j if x[1] is not None or x[4] is not None]
        print(f"{tag}: usable {len(use)}, without a stored series {miss}, taken {len(j)}"); J += j[:a.limit] if a.limit else j
    with ProcessPoolExecutor(a.workers) as ex: T = list(ex.map(job, J, chunksize=4))
    bad = [t["error"] for t in T if t["error"]]; T = [t for t in T if not t["error"]]; print(f"{len(T)} rows, errors {len(bad)}: {sorted(set(bad))[:4]}")
    HT = {r["pass_id"]: r for r in csv.DictReader(open(HDR))}
    for t in T:                                                                                         # first sample: header of one quadrant per pass (table of 21 December)
        if t["tag"] == "first" and t["pid"] in HT: r = HT[t["pid"]]; t["hdr"] = dict(SEEING=float(r["seeing"]), WINDSPD=float(r["wind"]), WINDDIR=float(r["wdir"]), TEMPTURE=float(r["temp"]), AZIMUTH=float(r["az"]), DOME_AZ=float(r["dome"]), ELVATION=float(r["elv"]), HOURANGD=float(r["ha"]))
    c = np.array([t["cos"] for t in T]); r = np.array([t["W"] / t["W_csv"] for t in T]); print(f"checks: |cos| orbit direction against streak, median {np.median(c):.4f}, 1st percentile {np.percentile(c, 1):.4f}; white level against the stored one, median {np.median(r):.3f}, 5-95% {np.percentile(r, 5):.3f}-{np.percentile(r, 95):.3f}")
    for g in SETS:
        s = [t for t in T if t["tag"] == g]; print(f"{g}: {len(s)} quadrants, {len({t['pid'] for t in s})} passes, {len({t['night'] for t in s})} nights; with SEEING {sum(bool(t['hdr'].get('SEEING')) for t in s)}; finite " + ", ".join(f"{b} {sum(np.isfinite(t['A_' + b]) for t in s)}" for b in BANDS)
              + "; median sampling error [dex] " + ", ".join(f"{b} {np.nanmedian([t['e_' + b] for t in s]):.3f}" for b in BANDS) + "; median bias " + ", ".join(f"{np.nanmedian([t['bias_' + b] for t in s]):+.3f}" for b in BANDS))
    pickle.dump(T, open(a.out, "wb"))


if __name__ == "__main__":
    main()
