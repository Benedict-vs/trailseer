"""Post hoc (review 4): how much does the repaired OneWeb flicker estimate depend on the slow trend of the star strips?
The streak series is F / cubic(F) - 1, where the cubic is fitted to the streak flux after replacing outliers (7.4 MAD around a 31-bin
median). Star light under the streak takes part in that fit. Variants for the strips beside it (own sky already removed):
  none      no trend removed (Opus 5.6 review)
  robust    cubic fitted after replacing the strip's own outliers (Fable review; ztf_oneweb_flicker_sym.py)
  plain     cubic fitted to the strip as it is
  streak    like the streak: the strip is added to the streak's smooth trend and the cubic is fitted with the STREAK's outlier threshold
Also: how much power each variant puts at 5 and 10 Hz, and which sections carry the star template."""
import pickle, sys, warnings
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_oneweb_flicker as Z  # noqa: E402

warnings.simplefilter("ignore")
RAW = ROOT / "data/reviews/review4_2026-12-24/work_opus56/oneweb_raw.pkl"        # strips with own sky removed, no trend removed (reviewer's extraction)


def detrend(s: np.ndarray, r: dict, how: str) -> np.ndarray:
    n = r["n"]; tc = (np.arange(n) - n / 2) * r["dt"]; med = lambda q: median_filter(q, 31, mode="nearest"); fit = lambda q: np.polyval(np.polyfit(tc, q, 3), tc)
    if how == "none": return s
    if how == "plain": return s - fit(s)
    if how == "robust": m = med(s); return s - fit(np.where(np.abs(s - m) > 7.4 * np.median(np.abs(s - m)), m, s))
    F = r["flux"].astype(float); thr = 7.4 * np.median(np.abs(F - med(F))); P = r["trend"] + s; m = med(P); return s - (fit(np.where(np.abs(P - m) > thr, m, P)) - fit(r["trend"].astype(float)))


if __name__ == "__main__":
    T, _ = Z.setup(False); S = {(r["pass_id"], r["ccd"], r["qid"]): r for r in pickle.load(open(D / "oneweb_flicker_sym.pkl", "rb"))}; O = {(r["pass_id"], r["ccd"], r["qid"]): r for r in pickle.load(open(RAW, "rb"))}
    base = [(S[k], O[k]["strips_own"].astype(float)) for k in S if k in O and len(O[k]["strips_own"]) >= 4 and O[k]["strips_own"].shape[1] == S[k]["n"]]; print(f"{len(base)} sections")
    for how in ("none", "robust", "streak", "plain"):
        R = [dict(r, strips=np.array([detrend(s, r, how) for s in st])) for r, st in base]; tm = Z.star_template(R); pid = np.array([r["pass_id"] for r in R]); q = [Z.measure(r["flux"], r, r["strips"], tm) for r in R]; star = np.array([x["star"] for x in q]); keep = star <= Z.STAR_MAX
        res = {}
        for lab, sel in (("5-90 Hz", Z.GRID > 0), ("15-90 Hz", Z.GRID > 14)):
            L = np.array([Z.profile(dict(q[i], ok=q[i]["ok"] & sel), T[pid[i]]["E"], T[pid[i]]["Rm"]) for i in np.flatnonzero(keep)]); res[lab] = Z.estimate(Z.by_pass(L, pid[keep])[1])
        # absolute star power at 5 Hz per section (not normalised), to see which sections carry the low-frequency end
        p5 = np.array([np.nanmean(Z.strip_power(r, r["strips"], 5 * np.sqrt(np.median(r["var"]) + (0.01 * np.median(r["trend"])) ** 2)), 0)[0] for r in R]); o = np.argsort(-p5)
        print(f"trend removed from the strips: {how:6s} | kept {keep.sum()} | star spectrum at 5/10/15 Hz (mean 1) {tm[:3].round(2)} | m = {res['5-90 Hz']:+.2f}, 15-90 Hz only {res['15-90 Hz']:+.2f} | 5 Hz star power: median {np.median(p5):.1e}, the 3 largest sections hold {p5[o[:3]].sum() / p5[p5 > 0].sum():.0%} of the sum", flush=True)
