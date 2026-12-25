"""The wind-sign test of docs/prereg_wind_sign.md: one fixed chain from a fetched sample to the verdict.

Samples:
  new   the eight unseen nights (tag windsign): the pre-registered test. Run ONCE, after the download is complete.
  expl  the first Starlink 2022 sample, conf the confirmation sample: rehearsals on seen data, to show that this chain runs
        on a sample it has no pass tables for, and what it gives where the effect was found.

Chain (nothing here depends on the pass tables of earlier analyses):
  1. v2 quadrant analysis of every manifest row (frozen ztf_v2_rerun.quadrant); usable quadrants only.
  2. Unfiltered brightness series (ztf_flicker_extract2.quadrant), primary star control (ztf_flicker_stars.quadrant).
     Section kept if its star term is at most STAR_MAX and its net brightness power at 15-45 Hz is positive.
  3. Cross-spectrum of wobble and brightness in time order, geometry from the manifest's own orbit elements at the
     quadrant's mid-time (ztf_wind_cross.job); at least 3 Welch segments.
  4. Prediction: one frozen layer HEIGHT above the telescope, one ERA5 profile per night (the hour nearest the median time
     of the night's candidate passes), strength from the section's own net brightness power. Statistic: signed chi^2 gain G
     at 10-70 Hz. Null: NSWAP swaps of the nights' profiles, no night left in place.
  5. Checks that void the test, printed BEFORE G: counts, direction of motion, sign of the 81-82 Hz quadrature term.

usage: ztf_wind_sign_test.py expl|conf|new [--workers 4]        output: data/ztf/wind_sign_<sample>.pkl, log on stdout"""
import argparse, csv, pickle, sys, warnings
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_flicker_extract2 as FE2, ztf_flicker_stars as FS, ztf_v2_rerun as V, ztf_wind_cross as WC  # noqa: E402
from trailseer import kinematics as K, ztf  # noqa: E402

warnings.simplefilter("ignore")
SAMPLES = {"expl": dict(qcsv="v2_quadrants_starlink2022.csv", man=["manifest_starlink2022.csv"], cand="crossings_starlink_samenight.csv"),
           "conf": dict(qcsv="v2_quadrants_starlink2022c.csv", man=["manifest_starlink2022c.csv", "manifest_starlink2022c_iwr.csv"], cand="crossings_starlink_confirm16.csv"),
           "new": dict(qcsv="v2_quadrants_windsign.csv", man=["manifest_windsign.csv"], cand="crossings_starlink_wind.csv")}
HEIGHT, HEIGHT2 = 4e3, 1e4                       # layer above the telescope [m]: the test, and a jet-level comparison (no weight in the verdict)
STAR_MAX = 2.65e-6                               # star term at 5-45 Hz [1/Hz]: the cut of the seen sample
NSWAP, NB, SEED = 2000, 1000, 20261227
MIN_SECTIONS, MIN_NIGHTS, MIN_COS = 150, 6, 0.99
P_CONFIRM, P_REJECT = 0.01, 0.05
IH, IH2 = int(np.argmin(np.abs(WC.HS - HEIGHT))), int(np.argmin(np.abs(WC.HS - HEIGHT2)))
BAND = (WC.G5 >= 10) & (WC.G5 <= 70) & ~((WC.G5 >= 75) & (WC.G5 <= 90)); B15 = (WC.G5 >= 15) & (WC.G5 <= 45)


def night_hours(cand: Path) -> dict:
    """ERA5 hour of each night: the full hour nearest the median time of the night's candidate passes."""
    from astropy.time import Time
    t = {}
    for r in csv.DictReader(open(cand)): t.setdefault(r["filefracday"][:8], []).append(float(r["obsjd"]))
    return {n: Time(round(float(np.median(v)) * 24) / 24, format="jd").datetime for n, v in t.items()}


def profile(night: str, hour, strict: bool) -> tuple[dict, str]:
    """The night's wind profile. strict: the exact hour must be in the cache (the test). Otherwise (rehearsals on seen nights,
    where only the passes' own hours were ever fetched) the cached hour of that UT date nearest to it."""
    f = K.CACHE / "era5" / f"era5_{hour:%Y%m%d_%H}.npz"
    if not f.exists():
        if strict: raise FileNotFoundError(f"ERA5 profile {f.name} missing")
        have = sorted((K.CACHE / "era5").glob(f"era5_{night}_*.npz"), key=lambda p: abs(int(p.stem[-2:]) - hour.hour))
        if not have: raise FileNotFoundError(f"no ERA5 profile cached for {night}")
        f = have[0]
    d = np.load(f); return {k: d[k] for k in d.files}, f.stem[-11:]


def section(a: tuple) -> dict:
    """Steps 2 and 3 for one usable quadrant."""
    row, jd = a; warnings.simplefilter("ignore"); key = (row["pass_id"], row["ccd"], row["qid"]); out = dict(key=key, stage="series")
    r = FE2.quadrant(row)
    if r["error"]: return dict(out, error=r["error"])
    st = FS.quadrant(r); out["stage"] = "star control"
    if st["error"] or st.get(WC.PRIM) is None or not np.isfinite(st[WC.PRIM]["star"]): return dict(out, error=st["error"] or "fewer than four strips on the chip")
    b = st[WC.PRIM]; out.update(star=b["star"], F15=b["15-45"], stage="cuts")
    if b["star"] > STAR_MAX: return dict(out, error="star term above the cut")
    if not b["15-45"] > 0: return dict(out, error="no positive net brightness power at 15-45 Hz")
    az, el, _ = K.altaz_track(row["tle1"], row["tle2"], jd + np.arange(-2, 3) * 0.25 / 86400)
    p = dict(jd=jd, az=float(az[2]), el=float(el[2]), X=1.0 / np.sin(np.radians(el[2])), vfp=K.footprint_velocity(az, el, 0.25, 1e4))
    t = WC.job((r, row, p)); out["stage"] = "cross-spectrum"
    if t["error"]: return dict(out, error=t["error"])
    if t["K"] < 3: return dict(out, error="fewer than 3 segments")
    return dict(out, error="", stage="ok", **{k: t[k] for k in ("Sim", "Sre", "Py", "Px", "K", "sig", "cosb", "angle", "dt", "g", "rate", "rate_pred") if k in t}, line=t.get("line", np.nan), line_net=t.get("line_net", np.nan))


def main() -> None:
    a = argparse.ArgumentParser(); a.add_argument("sample", choices=list(SAMPLES)); a.add_argument("--workers", type=int, default=4); a = a.parse_args()
    S = SAMPLES[a.sample]; rng = np.random.default_rng(SEED); new = a.sample == "new"
    print(f"WIND-SIGN TEST, sample '{a.sample}'" + ("" if new else "  (REHEARSAL on seen data, not the test)") + f"; layer {HEIGHT / 1e3:.0f} km above the telescope, star cut {STAR_MAX:.2e} /Hz, {NSWAP} night swaps")
    rows = [r for m in S["man"] for r in csv.DictReader(open(D / m))]
    if not (D / S["qcsv"]).exists():                                         # step 1 (new sample only; the seen samples have theirs)
        with ProcessPoolExecutor(a.workers) as ex: V.write(list(ex.map(V.quadrant, rows, chunksize=2)), D / S["qcsv"])
    Q = {(q["pass_id"], q["ccd"], q["qid"]): q for q in csv.DictReader(open(D / S["qcsv"]))}
    use = [(r, float(Q[k]["jd_mid"])) for r in rows if (k := (r["pass_id"], r["ccd"], r["qid"])) in Q and Q[k]["usable"] == "True" and not Q[k]["error"]]
    print(f"quadrants in the manifest {len(rows)} ({len({r['pass_id'] for r in rows})} passes); usable in the v2 analysis {len(use)}")
    with ProcessPoolExecutor(a.workers) as ex: T = list(ex.map(section, use, chunksize=4))
    lost = Counter((t["stage"], t["error"].split(":")[0]) for t in T if t["error"]); T = [t for t in T if not t["error"]]
    for (stg, e), n in sorted(lost.items(), key=lambda x: -x[1]): print(f"   dropped at '{stg}': {n:4d}  {e}")
    ni = np.array([t["key"][0][:8] for t in T]); U = np.unique(ni); iN = np.searchsorted(U, ni); hrs = night_hours(D / S["cand"])
    print(f"sections analysed: {len(T)} from {len({t['key'][0] for t in T})} passes on {len(U)} nights: " + ", ".join(f"{n} {int((ni == n).sum())}" for n in U))
    # ---------------- checks that void the test, before any wind statistic
    cb = np.array([abs(t["cosb"]) for t in T]); rr = np.array([t["rate_pred"] / t["rate"] for t in T])
    L = [t for t in T if np.isfinite(t["line_net"])]; ang = np.radians([t["angle"] for t in L]); om = np.array([t["rate"] for t in L]); xl = -(2 * np.pi * WC.F0 / om) * np.sin(2 * ang) / 2
    k = np.abs(xl) > .05 * np.abs(xl).max() if len(L) else np.zeros(0, bool); dv = lambda key, i: np.sum(xl[i] * np.array([L[j][key] for j in i])) / np.sum(xl[i] ** 2)
    ik = np.flatnonzero(k); line = {}
    for key in ("line_net", "line"):
        if len(ik) >= 20: v = dv(key, ik); line[key] = (v, float(np.std([dv(key, rng.choice(ik, len(ik))) for _ in range(400)])))
        else: line[key] = (np.nan, np.nan)
    v0 = len(T) >= MIN_SECTIONS and len(U) >= MIN_NIGHTS; v1 = bool(np.median(cb) >= MIN_COS) if len(T) else False; zl = line["line_net"][0] / line["line_net"][1] if np.isfinite(line["line_net"][0]) else np.nan; v2 = not (zl <= -2)
    print(f"check 0, counts: {len(T)} sections (at least {MIN_SECTIONS}), {len(U)} nights (at least {MIN_NIGHTS}) -> {'ok' if v0 else 'VOID'}")
    if len(U) < 2: print("VERDICT: VOID (fewer than two nights)"); return
    print(f"check 1, direction of motion from the orbit against the streak: |cos| median {np.median(cb):.4f} (at least {MIN_COS}), 1st percentile {np.percentile(cb, 1):.4f}; predicted / measured rate median {np.median(rr):.3f} -> {'ok' if v1 else 'VOID'}")
    print(f"check 2, 81-82 Hz quadrature term, north-south minus east-west motion, neighbouring bins subtracted: {line['line_net'][0]:.2e} ± {line['line_net'][1]:.1e} arcsec^2/Hz ({zl:+.1f} SD; void if -2 SD or lower; {len(ik)} sections); "
          f"without the subtraction {line['line'][0]:.2e} ± {line['line'][1]:.1e} -> {'ok' if v2 else 'VOID'}")
    # ---------------- step 4: prediction, statistic, null
    for n in U: assert n in hrs, f"night {n} is not in the candidate list"
    profs, used = zip(*[profile(n, hrs[n], new) for n in U]); print("ERA5 profile per night (date_hour UT): " + ", ".join(f"{n}: {u}" + ("" if u[-2:] == f"{hrs[n]:%H}" else f" (rule: {hrs[n]:%H})") for n, u in zip(U, used)))
    with ProcessPoolExecutor(a.workers) as ex: ALT = np.array(list(ex.map(WC.pred_all, [(t["g"], list(profs)) for t in T], chunksize=4)))      # [section, night, height, G5], per unit 15-45 Hz brightness power
    Fq = np.array([t["F15"] for t in T]); q = np.array([t["Sim"] for t in T])[:, BAND]; re = np.array([t["Sre"] for t in T])[:, BAND]; w = np.array([2 * t["K"] / (t["Py"] * t["Px"]) for t in T])[:, BAND]
    pred = lambda ih, assign: ALT[np.arange(len(T)), assign, ih][:, BAND] * Fq[:, None]

    def swaps(ih: int, n: int) -> np.ndarray:
        out = []
        for _ in range(n):
            while True:
                pm = rng.permutation(len(U))
                if not np.any(pm == np.arange(len(U))): break
            out.append(WC.stat(q, w, pred(ih, pm[iN]))[2])
        return np.array(out)
    ix = {n: np.flatnonzero(ni == n) for n in U}; res = {}
    for lab, ih, n in ((f"{HEIGHT / 1e3:.0f} km (the test)", IH, NSWAP), (f"{HEIGHT2 / 1e3:.0f} km (comparison)", IH2, 500)):
        qp = pred(ih, iN); m, e, G = WC.stat(q, w, qp); sw = swaps(ih, n); frac = float(np.mean(sw >= G))
        bs = [WC.stat(q[i], w[i], qp[i])[0] for i in (np.concatenate([ix[U[j]] for j in rng.integers(0, len(U), len(U))]) for _ in range(NB))]
        mn = np.array([WC.stat(q[ix[x]], w[ix[x]], qp[ix[x]])[0] for x in U]); res[ih] = dict(m=m, sd=float(np.std(bs)), G=G, swaps=sw, frac=frac, nights=mn)
        print(f"layer {lab}: m = measured / predicted = {m:+.3f} ± {np.std(bs):.3f} (night bootstrap); G = {G:+.1f}; night swaps: {sw.mean():+.1f} ± {sw.std():.1f}, highest {sw.max():+.1f}; "
              f"{int((sw >= G).sum())} of {n} reach G ({100 * frac:.2f}%); nights with the predicted sign {int((mn > 0).sum())} of {len(U)}")
    print("night by night, m at the test height: " + ", ".join(f"{n} {x:+.2f}" for n, x in zip(U, res[IH]["nights"])))
    zr = np.nansum(w * re, axis=1) / np.sqrt(np.nansum(w, axis=1)); print(f"in-phase term (no weight in the verdict): mean section z {np.nanmean(zr):+.2f}, SD {np.nanstd(zr):.2f}")
    r = res[IH]; verdict = "VOID" if not (v0 and v1 and v2) else "CONFIRMED" if (r["m"] > 0 and r["frac"] <= P_CONFIRM) else "NOT CONFIRMED" if r["frac"] > P_REJECT else "UNDECIDED"
    print(f"\nVERDICT ({'pre-registered test' if new else 'rehearsal'}): {verdict}   [confirmed: m > 0 and at most {100 * P_CONFIRM:.0f}% of swaps reach G; not confirmed: more than {100 * P_REJECT:.0f}%]")
    pickle.dump(dict(sample=a.sample, keys=[t["key"] for t in T], nights=ni, U=U, q=q, w=w, re=re, Fq=Fq, qp=pred(IH, iN), g=[t["g"] for t in T], res=res, checks=dict(counts=v0, cos=v1, line=line, line_ok=v2), lost=dict(lost), verdict=verdict),
                open(D / f"wind_sign_{a.sample}.pkl", "wb"))


if __name__ == "__main__":
    main()
