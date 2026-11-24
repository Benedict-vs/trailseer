"""Pin down the streak-orientation effect in the fitted layer speed V.

Run from the repo root:  python -u scripts/ztf_orientation.py
Inputs: data/ztf/scaling_results.csv (discovery sample) and data/ztf/pairs_results.csv (new frames).

Facts established on the discovery sample (14 frames): all ZTF sciimg quadrants share one sky orientation
(+x -> PA 270, +y -> PA 180, rotation ~0), and for Starlink the pixel-angle sign is identical to the pass
direction (angle > 0: ascending, moving NE; angle < 0: descending, moving SE). V(desc) ~ 1.8 V(asc).

Tests (decided before looking at the new frames):
  1. Replication: the asc/desc split in V measured on new frames only (not used to find the effect).
  2. Same exposure, two quadrants (REPEAT pairs with |dt| < 5 s): identical sky streak, atmosphere and
     satellite; only the detector region/readout differs -> dlogV should be ~0 if the effect is physical.
  3. Quadrant: V vs (asc/desc, qid) to see whether the split depends on readout quadrant.
  4. Model-free check: the same split in the 50-150 / 5-50 Hz band-power ratio (no layer model).
Writes figures/ztf_orientation.png.
"""
import csv
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import kinematics as K, ztf  # noqa: E402

LOC = EarthLocation(lat=ztf.ZTF_LAT * u.deg, lon=ztf.ZTF_LON * u.deg, height=ztf.ZTF_ALT * u.m)


def motion_pa(rec: dict) -> tuple[float, float, float]:
    """Sky position angle of the satellite's motion at the trail-centre crossing, SGP4 rate, crossing offset."""
    h = fits.getheader(ROOT / rec["dir"] / rec["sci"])
    l1, l2 = K.tle_near(K.norad_id(rec["name"]), float(rec["jd"]))
    jd0 = float(h["OBSJD"])
    jd = jd0 + np.arange(-2, 33, 0.25) / 86400
    az, el, _ = K.altaz_track(l1, l2, jd)
    sep = np.hypot(((az - float(rec["az"]) + 180) % 360 - 180) * np.cos(np.radians(el)), el - float(rec["alt"]))
    i = int(np.clip(np.argmin(sep), 2, len(jd) - 3))
    c = SkyCoord(alt=el[[i - 2, i + 2]] * u.deg, az=az[[i - 2, i + 2]] * u.deg,
                 frame=AltAz(obstime=Time(jd[[i - 2, i + 2]], format="jd"), location=LOC)).icrs
    omega = c[0].separation(c[1]).deg / 1.0
    return float(c[0].position_angle(c[1]).deg % 360), float(omega), float(sep[i])


def load(path: Path, sample: str) -> list[dict]:
    out = []
    if not path.exists():
        return out
    for r in csv.DictReader(open(path)):
        if float(r["snr_5_50"]) < 10:
            continue
        try:
            pa, om, sep = motion_pa(r)
        except Exception as e:
            print(f"  geometry failed for {r['name']}: {e}")
            continue
        fs = pickle.load(open(ROOT / r["dir"] / "framespectrum.pkl", "rb"))
        b1 = np.median(fs.P[(fs.f >= 5) & (fs.f < 50)])
        b2 = np.median(fs.P[(fs.f >= 50) & (fs.f < 150)])
        logV = float(r["logV"]) + np.log10(om / float(r["ang_vel"]))
        out.append(dict(r, sample=sample, pa=pa, asc=int(pa < 90 or pa > 270), omega_sgp4=om, sep=sep,
                        logV_s=logV, band_ratio=b2 / b1))
    return out


def main() -> None:
    disc = load(ROOT / "data/ztf/scaling_results.csv", "discovery")
    new = load(ROOT / "data/ztf/pairs_results.csv", "new")
    seen = {(d["dir"]) for d in disc}
    new = [n for n in new if n["dir"] not in seen]
    # a frame can appear in several pair rows (shared partner, or one image attributed to two Mróz rows):
    # count each image once in the population statistics; `new` keeps all rows for the pair grouping below
    uniq = list({n["dir"]: n for n in new}.values())
    allf = disc + uniq
    print(f"{len(disc)} discovery frames, {len(uniq)} new frames")
    for lab, S in [("discovery", disc), ("new (replication)", uniq), ("all", allf)]:
        if not S:
            continue
        V = np.array([10 ** s["logV_s"] for s in S]); A = np.array([s["asc"] for s in S]); R = np.array([s["band_ratio"] for s in S])
        if A.sum() and (1 - A).sum():
            p = mannwhitneyu(V[A == 0], V[A == 1]).pvalue
            pr = mannwhitneyu(R[A == 0], R[A == 1]).pvalue
            print(f"{lab:18s}: desc N={int((1 - A).sum()):2d} median V {np.median(V[A == 0]):5.0f} | asc N={int(A.sum()):2d} "
                  f"median V {np.median(V[A == 1]):5.0f} | split {np.log10(np.median(V[A == 0]) / np.median(V[A == 1])):+.2f} dex "
                  f"(MWU p={p:.3f}); band ratio desc/asc {np.median(R[A == 0]) / np.median(R[A == 1]):.2f} (p={pr:.3f})")
    # same exposure, two quadrants
    by = {}
    for s in new:
        if s.get("pair_type") == "REPEAT":
            by.setdefault(s["pair_id"], []).append(s)
    print("\nREPEAT pairs (same satellite): dt, quadrants, asc, dlogV")
    same_exp = []
    for k, (a, b) in ((k, v) for k, v in by.items() if len(v) == 2):
        dt = abs(float(a["jd"]) - float(b["jd"])) * 86400
        d = a["logV_s"] - b["logV_s"]
        tag = "SAME EXPOSURE" if dt < 5 else f"{dt:.0f} s apart"
        if dt < 5:
            same_exp.append(d)
        print(f"  {a['name']:14s} {tag:14s} c{a['ccd']}q{a['qid']} / c{b['ccd']}q{b['qid']}  asc={a['asc']}  "
              f"V {10 ** a['logV_s']:.0f} / {10 ** b['logV_s']:.0f}  dlogV {d:+.3f}")
    if same_exp:
        print(f"  same-exposure |dlogV|: median {np.median(np.abs(same_exp)):.3f} dex (asc/desc split is ~0.25 dex)")
    # quadrant table
    print("\nmedian V by quadrant and pass direction (all frames):")
    for q in "1234":
        for asc in (0, 1):
            v = [10 ** s["logV_s"] for s in allf if s["qid"] == q and s["asc"] == asc]
            if v:
                print(f"  q{q} {'asc ' if asc else 'desc'}: N={len(v):2d} median V {np.median(v):5.0f}")

    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    for s in allf:
        m = "o" if s["sample"] == "discovery" else "s"
        c = f"C{int(s['qid']) - 1}"
        ax[0].plot(s["pa"], 10 ** s["logV_s"], m, color=c, mfc=c if s["sample"] == "discovery" else "none", ms=7)
        ax[1].plot(s["pa"], s["band_ratio"], m, color=c, mfc=c if s["sample"] == "discovery" else "none", ms=7)
    for a_, yl in [(ax[0], "fitted layer speed V (SGP4 time axis) [m/s]"), (ax[1], "PSD(50–150 Hz) / PSD(5–50 Hz)")]:
        a_.axvspan(0, 90, color="C0", alpha=0.06); a_.axvspan(90, 180, color="C3", alpha=0.06)
        a_.set_yscale("log"); a_.set_xlabel("direction of motion on the sky, PA [deg E of N]"); a_.set_ylabel(yl)
        a_.set_xlim(0, 180); a_.grid(alpha=0.25)
        a_.text(45, a_.get_ylim()[1], "ascending (NE)", ha="center", va="top", fontsize=9)
        a_.text(135, a_.get_ylim()[1], "descending (SE)", ha="center", va="top", fontsize=9)
    for q in "1234":
        ax[0].plot([], [], "o", color=f"C{int(q) - 1}", label=f"quadrant {q}")
    ax[0].plot([], [], "ok", label="discovery sample"); ax[0].plot([], [], "sk", mfc="none", label="new frames")
    ax[0].legend(fontsize=8, ncol=2)
    ax[0].set_title("Model-dependent: 1-layer frozen-flow speed", fontsize=9)
    ax[1].set_title("Model-free: high/low band power ratio", fontsize=9)
    fig.suptitle("Streak-orientation effect vs pass direction (ZTF Starlink)", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_orientation.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
