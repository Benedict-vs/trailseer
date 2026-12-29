"""Repeat exposures, old against new prediction, and figures/ztf_satellite_positions.png (exploratory; docs/spec_satellite_positions.md).
Run from the repo root after ztf_satpos_analyse.py and ztf_satpos_epochs.py:  python scripts/ztf_satpos_figure.py"""
import csv
import pickle
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts")); sys.path.insert(0, str(ROOT / "src"))
import ztf_satpos_population as A  # noqa: E402
from trailseer import satpos as P  # noqa: E402

Q, E, X = A.load("satpos_quadrants.csv"), A.load("satpos_ends.csv"), A.load("satpos_epochs.csv")
Pp = A.passes(Q); M = 1e3 / P.ASEC

print("REPEAT EXPOSURES of one satellite within 10 min: one radial and one cross-track displacement for both")
by = defaultdict(list)
for p in Pp:
    by[(p["norad"], p["night"])].append(p)
r1, r2, n = [], [], 0
for v in by.values():
    v.sort(key=lambda p: p["jd"])
    for a, b in zip(v, v[1:]):
        if (b["jd"] - a["jd"]) * 1440 > 10:
            continue
        n += 1
        # predict b from a, assuming the displacement seen in a is all cross-track (W) or all radial (R)
        for lst, k in ((r1, "n_W"), (r2, "n_R")):
            lst.append((a["off"] * b[k] / a[k] - b["off"]) * b["rho_km"] * M)
raw = [(a["off"] * a["rho_km"] - b["off"] * b["rho_km"]) * M for v in by.values() for a, b in zip(v, v[1:]) if (b["jd"] - a["jd"]) * 1440 <= 10]
print(f"  {n} pairs; second offset minus the one predicted from the first [m], robust scatter: as cross-track {A.mad(r1):.1f}, as radial {A.mad(r2):.1f}; "
      f"plain difference of offsets x range {A.mad(raw):.1f}; typical |offset| {np.median([abs(p['off'] * p['rho_km'] * M) for v in by.values() if len(v) > 1 for p in v]):.0f} m")

pxoff = {}
for f in ("trailseer:manifest_windsign.csv", "trailseer_check:manifest_starlink2022c.csv", "trailseer_check:manifest_starlink2022c_iwr.csv"):
    root, m = f.split(":")
    for r in csv.DictReader(open(Path("/export/data/bschuber") / root / "data/ztf" / m)):
        pxoff[r["pass_id"]] = float(r["seed_offset_px"]) * 1.012
o = np.array([p["off"] for p in Pp]); w = np.array([pxoff[p["pass_id"]] for p in Pp])
print(f"OLD PREDICTION: robust scatter of the offset {A.mad(w):.1f}\", 95% of |offset| below {np.percentile(abs(w), 95):.0f}\"; new {A.mad(o):.1f}\", {np.percentile(abs(o), 95):.0f}\"")

res = []
for p in Pp:
    if p["nq"] >= 4:
        t = np.array([q["t_mid"] for q in p["quads"]]); y = np.array([q["off"] for q in p["quads"]])
        c = np.polyfit(t - t.mean(), y, 1)
        res += list((y - np.polyval(c, t - t.mean())) * np.sqrt(len(t) / (len(t) - 2)) * p["rho_km"] * M)

rawq = {}
for f in ("windsign", "conf"):
    for r in pickle.load(open(ROOT / f"data/ztf/satpos_raw_{f}.pkl", "rb")):
        if not r["error"]:
            rawq[(r["pass_id"], r["ccd"], r["qid"])] = r
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 2, figsize=(13.5, 9.6), constrained_layout=True)
C = ("#2a6f97", "#c8553d")
a = ax[0, 0]
for e in E:
    r = rawq[(e["pass_id"], int(e["ccd"]), int(e["qid"]))]; sg = 1 if e["end"] == "open" else -1
    x = sg * (r["lc_t"] - (0 if sg > 0 else e["texp"]) - e["dt"]); k = np.argsort(x); x, y = x[k], r["lc_f"][k]
    pl = np.nanmedian(y[(x > .1) & (x < .3)]); a.plot(x * 1e3, y / pl, color=C[sg < 0], lw=0.5, alpha=0.35)
a.set(xlim=(-250, 250), ylim=(-0.15, 1.35), xlabel="time from the half-light point, into the exposure [ms]", ylabel="streak brightness / full brightness")
a.plot([], [], color=C[0], label=f"shutter opening ({sum(e['end'] == 'open' for e in E)})"); a.plot([], [], color=C[1], label=f"closing, time reversed ({sum(e['end'] == 'close' for e in E)})")
a.legend(frameon=False, loc="upper left"); a.set_title("Shutter ends: one common shape", loc="left")
a = ax[0, 1]
b = np.arange(-2.6, 1.6, 0.1)
a.hist([[e["dt"] for e in E if e["end"] == k] for k in ("open", "close")], b, stacked=True, color=C, label=["opening", "closing"])
med = np.median([e["dt"] for e in E]); a.axvline(med, color="k", lw=1.2, ls="--"); a.text(med - 0.25, a.get_ylim()[1] * 0.93, f"median {med:+.2f} s", ha="right")
a.set(xlabel="satellite time (published orbit) minus header time [s]", ylabel="shutter ends"); a.legend(frameon=False, loc="upper right")
a.set_title("Orbit time against ZTF header time", loc="left")
a = ax[1, 0]
a.hist(np.clip(res, -4, 4), np.arange(-4, 4.01, 0.25), color=C[0]); a.set(xlabel="quadrant minus its pass's straight line [m at the satellite]", ylabel="quadrants")
a.set_title(f"Across the motion: quadrants of a pass agree to {A.mad(res):.1f} m", loc="left")
a.text(0.02, 0.9, f"{len(res)} quadrants\npublished orbits miss by\n{np.median(abs(o * [p['rho_km'] * M for p in Pp])):.0f} m (median)", transform=a.transAxes, va="top")
a = ax[1, 1]
ag = np.array([x["age_d"] for x in X]); om = np.array([abs(x["off_m"]) for x in X]); dt = np.array([x["dt"] for x in X])
ed = [-6, -4, -2.5, -1.5, -.75, -.25, .25, .75, 1.5, 2.5, 4, 6]; mid = [(l + h) / 2 for l, h in zip(ed, ed[1:])]
acr = [np.median(om[(ag >= l) & (ag < h)]) for l, h in zip(ed, ed[1:])]
alo = [np.median(np.abs(dt[(ag >= l) & (ag < h) & np.isfinite(dt)] - med)) * 7600 for l, h in zip(ed, ed[1:])]
a.semilogy(mid, acr, "o-", color=C[0]); a.semilogy(mid, alo, "s-", color=C[1])
a.text(3.6, 300, "across the motion", color=C[0], va="top"); a.text(mid[-1], alo[-1] * 1.25, "along the motion\n(common offset removed)", color=C[1], ha="right", va="bottom")
a.set(xlabel="observation minus epoch of the elements [days]", ylabel="median error of the published orbit [m]", ylim=(50, 1e5))
a.set_title("Published orbits: error against age", loc="left")
fig.suptitle("Satellite positions from ZTF streaks (495 Starlink passes of 2022, exploratory)", x=0.01, ha="left", fontsize=14)
fig.savefig(ROOT / "figures/ztf_satellite_positions.png", dpi=150)
print("ages", mid); print("across", np.round(acr)); print("along", np.round(alo)); print("median dt", med, "within-pass", A.mad(res))
