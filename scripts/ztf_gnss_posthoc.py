"""After the clock test (docs/prereg_gnss_clock.md), no weight in its verdicts: (1) the one deviating end, (2) night-to-night scatter without it, (3) opening and closing against the
position in the field, (4) the clock taken out of the Starlink shutter ends. Run from the repo root: python scripts/ztf_gnss_posthoc.py"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ztf_gnss_clock_test as C  # noqa: E402
import ztf_satpos_population as A  # noqa: E402

R = [{k: (v if k in ("dir", "night", "sat", "error") else float(v)) for k, v in r.items()} for r in csv.DictReader(open(ROOT / "data/ztf/gnss_clock_new.csv"))]
sci = {r["dir"].split("/")[-1]: ROOT / r["dir"] / r["sci"] for r in csv.DictReader(open(ROOT / "data/ztf/manifest_gnss.csv"))}
from astropy.io import fits  # noqa: E402
from astropy.time import Time  # noqa: E402
for r in R:
    h = fits.getheader(sci[r["dir"]]); r["info"] = int(h.get("INFOBITS", 0)); r["T"] = float((Time(h["SHUTCLSD"]) - Time(h["SHUTOPEN"])).sec)
print("1. header exposure lengths [s]:", sorted({round(r["T"], 3) for r in R}))
for r in R:
    if np.isfinite(r["start"]) and np.isfinite(r["stop"]) and abs(r["stop"] - r["start"]) > 0.15:
        print(f"   {r['dir']} {r['sat']}: start {r['start']:+.3f}, stop {r['stop']:+.3f}, header length {r['T']:.3f}, trail length {r['T'] + r['stop'] - r['start']:.3f} s")
print("   INFOBITS of the images themselves, where not 0:", {f"{r['dir']} {r['sat']}": r["info"] for r in R if r["info"]})
BAD = {r["dir"] for r in R if r["info"] >= 2 ** 25}          # bit 25: image flagged bad by ZTF
U = C.usable(R)
for lab, V in (("test nights", [u for u in U if u["night"] not in C.SEEN_NIGHTS]), ("test nights without the image flagged bad", [u for u in U if u["night"] not in C.SEEN_NIGHTS and u["dir"] not in BAD])):
    N = C.night_values(V); v, s = np.array([n[1] for n in N]), np.array([n[2] for n in N]); m0, p, t, m = C.extra_scatter(v, s)
    rng = np.random.default_rng(1); bs = []
    for _ in range(4000):
        i = rng.integers(0, len(v), len(v)); w = 1 / (s[i] ** 2 + t ** 2); bs.append(np.sum(w * v[i]) / w.sum())
    print(f"2. {lab}: mean {m:+.3f} s, 95% [{np.percentile(bs, 2.5):+.3f}, {np.percentile(bs, 97.5):+.3f}], p = {p:.2g}, extra scatter {t * 1e3:.0f} ms, range {v.min():+.3f} .. {v.max():+.3f}, median {np.median(v):+.3f}")
    for lo, hi in (("202204", "202210"), ("202211", "202212")):
        k = np.array([lo <= n[0][:6] <= hi for n in N]); m0, p, t, m = C.extra_scatter(v[k], s[k]); print(f"      {lo}-{hi}: {k.sum()} nights, mean {m:+.3f}, p = {p:.2g}, extra scatter {t * 1e3:.0f} ms")
V = [u for u in U if u["night"] not in C.SEEN_NIGHTS and u["dir"] not in BAD]
print("   p without the bad image for other values of the 15 ms floor:", {f: float(f"{C.extra_scatter(*[np.array([n[q] for n in C.night_values([dict(u, s=np.sqrt(u['s'] ** 2 - 0.015 ** 2 + (f / 1e3) ** 2)) for u in V])]) for q in (1, 2)])[1]:.1g}") for f in (15, 20, 25, 30)})
G = [r for r in R if np.isfinite(r["start"]) and np.isfinite(r["stop"]) and max(r["start_injsd"], r["stop_injsd"]) < 0.02 and abs(r["stop"]) < 0.5]
a = np.array([[r["start"], r["stop"]] for r in G]); L = a[:, 1] - a[:, 0]; col = np.array([(int(r["dir"].split("_c")[1][:2]) - 1) % 4 for r in G])
print(f"3. {len(G)} sharp trails: closing minus opening: median {np.median(L) * 1e3:+.0f} ms, scatter {A.mad(L) * 1e3:.0f} ms; scatter of openings {A.mad(a[:, 0]) * 1e3:.0f}, closings {A.mad(a[:, 1]) * 1e3:.0f} ms")
for c in range(4):
    print(f"      ccd column {c}: {np.sum(col == c)} trails, opening {np.median(a[col == c, 0]):+.3f}, closing {np.median(a[col == c, 1]):+.3f}")
late = np.array([r["night"] >= "202211" for r in G]); se = lambda x: x.std(ddof=1) / np.sqrt(len(x)); X = np.array([r["T"] for r in G]) + L
for lab, x in (("opening", a[:, 0]), ("closing", a[:, 1]), ("length of the trail", X)):
    print(f"      {lab}: April to October {x[~late].mean():+.3f} +- {se(x[~late]):.3f}, November and December {x[late].mean():+.3f} +- {se(x[late]):.3f} s; difference {(x[late].mean() - x[~late].mean()) * 1e3:+.0f} +- {np.hypot(se(x[late]), se(x[~late])) * 1e3:.0f} ms")
clock = {n: v for n, v, s, k in C.night_values([u for u in U if u["dir"] not in BAD])}
E = A.load("satpos_ends.csv"); by = defaultdict(list)
for e in E:
    by[e["pass_id"]].append(e)
P_ = [dict(night=v[0]["night"], dt=np.mean([e["dt"] for e in v]), c=clock.get(v[0]["night"], np.nan), age=v[0]["age_d"]) for v in by.values()]
P_ = [p for p in P_ if np.isfinite(p["c"])]
for lab, V in (("all", P_), ("elements younger than 0.35 d", [p for p in P_ if abs(p["age"]) < 0.35])):
    d = np.array([p["dt"] - p["c"] for p in V]); b = A.boot([dict(p, d=x) for p, x in zip(V, d)], lambda L: np.median([p["d"] for p in L]), 4000)
    print(f"4. Starlink, clock removed night by night ({lab}): {len(d)} passes, median {np.median(d):+.3f} s, 95% [{np.percentile(b, 2.5):+.3f}, {np.percentile(b, 97.5):+.3f}] "
          f"({np.median(d) * 7.6:+.2f} km along the motion), scatter {A.mad(d):.3f} s, median |error| {np.median(np.abs(d)) * 7.6:.2f} km")
W = {lab: [e["width"] for e in E if lo <= e["night"][:6] <= hi] for lab, lo, hi in (("April to October", "202204", "202210"), ("November and December", "202211", "202212"))}
wn = defaultdict(list)
for e in E:
    wn[e["night"]].append(e["width"] * 1e3)
print("   per night:", {n: round(float(np.median(v))) for n, v in sorted(wn.items())})
print("5. width of the shutter's step in the Starlink ends [ms]:", {k: f"{np.median(v) * 1e3:.0f} ({len(v)} ends)" for k, v in W.items()})

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
nights = sorted({u["night"] for u in U}); fig, ax = plt.subplots(figsize=(12, 5), constrained_layout=True)
for e, c, x in (("start", "#2a6f97", -0.13), ("stop", "#c8553d", 0.13)):
    k = [u for u in U if u["end"] == e and u["dir"] not in BAD]
    ax.errorbar([nights.index(u["night"]) + x for u in k], [u["v"] for u in k], [u["s"] for u in k], fmt="o", ms=4.5, lw=1, color=c, label="shutter opens" if e == "start" else "shutter closes")
for lo, hi, txt in (("202204", "202210", 0), ("202211", "202212", 0)):
    i = [j for j, n in enumerate(nights) if lo <= n[:6] <= hi]
    m = C.extra_scatter(*[np.array([v[q] for v in C.night_values([u for u in U if lo <= u["night"][:6] <= hi and u["dir"] not in BAD and u["night"] not in C.SEEN_NIGHTS])]) for q in (1, 2)])[3]
    ax.plot([i[0] - 0.4, i[-1] + 0.4], [m, m], color="0.35", lw=1.4, zorder=0); ax.text(i[0] - 0.4, -0.185, f"mean {m:+.3f} s", color="0.25")
j = nights.index("20221124"); ax.annotate("one faulty image: +0.77 s", (j, -0.165), (j, -0.165), ha="center", color="#c8553d", fontsize=10)
ax.set(ylim=(-0.42, -0.15), xlim=(-0.7, len(nights) - 0.3), xlabel="night of 2022 (04-05 and 06-10 are not part of the test)", ylabel="satellite time minus header time [s]")
ax.set_xticks(range(len(nights)), [f"{n[4:6]}-{n[6:]}" for n in nights], rotation=60); ax.legend(frameon=False, ncol=2, loc="lower left")
ax.set_title("ZTF header times lag the shutter by about 0.3 s (navigation satellites, 23 nights)", loc="left"); fig.savefig(ROOT / "figures/ztf_gnss_clock.png", dpi=150)
