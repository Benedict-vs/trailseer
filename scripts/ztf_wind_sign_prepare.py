"""Preparation of the wind-sign test (docs/prereg_wind_sign.md). Uses no image of the new nights.

  candidates  writes data/ztf/crossings_starlink_wind.csv: the candidate passes of the nights that were selected for the
              amplitude confirmation on 2026-12-12 and never fetched (crossings_starlink_confirm.csv minus the 16-night list).
  winds       one CDS request: ERA5 u, v, z on pressure levels at Palomar for every UT hour 02-14 of the eight dates.
  power       the planned test on the planned geometry: every candidate's predicted signal for the night's own wind profile
              and for the other nights' profiles, noise from the seen sections (their measured cross-spectra minus their own
              fitted signal, with their weights and brightness power), then the test's statistic and night swaps.

usage: ztf_wind_sign_prepare.py candidates|winds|power"""
import csv, pickle, sys, warnings
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_wind_cross as WC, ztf_wind_sign_test as WT  # noqa: E402
from trailseer import kinematics as K, orbits, ztf  # noqa: E402

warnings.simplefilter("ignore")
OUT = D / "crossings_starlink_wind.csv"; HOURS = range(2, 15); SEED = 20261228


def candidates() -> None:
    C = list(csv.DictReader(open(D / "crossings_starlink_confirm.csv"))); done = {(r["filefracday"], r["name"]) for r in csv.DictReader(open(D / "crossings_starlink_confirm16.csv"))}
    seen = {r["pass_id"][:8] for m in D.glob("manifest*.csv") for r in csv.DictReader(open(m)) if "pass_id" in r}
    new = [r for r in C if (r["filefracday"], r["name"]) not in done]; nights = Counter(r["night"] for r in new)
    assert not (set(nights) & seen), f"nights with fetched images: {set(nights) & seen}"
    with open(OUT, "w", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(C[0])); w.writeheader(); w.writerows(new)
    print(f"{len(new)} candidate passes on {len(nights)} nights never fetched -> {OUT.relative_to(ROOT)}: " + ", ".join(f"{n} {c}" for n, c in sorted(nights.items())))


def winds() -> None:
    import ztf_amplitude_confirmation as AC
    from astropy.time import Time
    nights = sorted({r["night"] for r in csv.DictReader(open(OUT))}); AC.TAG = "windsign"
    jds = [Time(f"{n[:4]}-{n[4:6]}-{n[6:]}T{h:02d}:00:00", scale="utc").jd for n in nights for h in HOURS]; AC.era5_batch(jds)
    have = sum((K.CACHE / "era5" / f"era5_{n}_{h:02d}.npz").exists() for n in nights for h in HOURS); print(f"ERA5 profiles in the cache: {have} of {len(nights) * len(HOURS)} (eight dates, UT hours {HOURS[0]}-{HOURS[-1]})")
    hrs = WT.night_hours(OUT)
    print("hour of each night (nearest the median candidate time) and its wind (east, north) [m/s] at 4 km and 10 km above the telescope:")
    for n in nights:
        pr, used = WT.profile(n, hrs[n], True); wv = [(np.interp(ztf.ZTF_ALT + h, pr["z_m"], pr["u"]), np.interp(ztf.ZTF_ALT + h, pr["z_m"], pr["v"])) for h in (4e3, 1e4)]
        print(f"   {n}: {hrs[n]:%H} UT | ({wv[0][0]:+5.1f}, {wv[0][1]:+5.1f}) | ({wv[1][0]:+5.1f}, {wv[1][1]:+5.1f})")


def planned(a: tuple) -> np.ndarray | None:
    """Predicted quadrature term per unit brightness power for one candidate, for each night's profile: [night, band]. Sky axes."""
    r, tle, profs = a; warnings.simplefilter("ignore"); jd = float(r["obsjd"])
    try:
        az, el, _ = K.altaz_track(*tle, jd + np.arange(-2, 3) * 0.25 / 86400); p = dict(jd=jd, az=float(az[2]), el=float(el[2]), X=1.0 / np.sin(np.radians(el[2])), vfp=K.footprint_velocity(az, el, 0.25, 1e4))
        fr = WC.sky_frame(p, None); fr.update(az=np.radians(p["az"]), se=np.sin(np.radians(p["el"]))); b = WC.to_pix(np.asarray(p["vfp"], float), fr); bh = b / np.hypot(*b)
        g = dict(fr, vfp=np.asarray(p["vfp"], float), xhat=bh, yhat=np.array([-bh[1], bh[0]]), beam10=float(np.hypot(*b)), X=p["X"])
        return WC.pred_all((g, profs))[:, WT.IH][:, WT.BAND]
    except Exception:
        return None


def power() -> None:
    rng = np.random.default_rng(SEED); C = list(csv.DictReader(open(OUT))); nights = sorted({r["night"] for r in C}); hrs = WT.night_hours(OUT); profs = [WT.profile(n, hrs[n], True)[0] for n in nights]
    store = orbits.TLEStore.default(keep={int(r["norad"]) for r in C})
    with ProcessPoolExecutor(6) as ex: A = list(ex.map(planned, [(r, store.near(int(r["norad"]), float(r["obsjd"])), profs) for r in C], chunksize=8))
    ok = [i for i, x in enumerate(A) if x is not None]; A = np.array([A[i] for i in ok]); cn = np.array([nights.index(C[i]["night"]) for i in ok]); print(f"{len(ok)} of {len(C)} candidates with a prediction; nights {nights}")
    # noise and weights from the seen sections (both rehearsals): measured minus their own fitted signal
    pool = []; kdist = []
    for s in ("expl", "conf"):
        d = pickle.load(open(D / f"wind_sign_{s}.pkl", "rb")); m = d["res"][WT.IH]["m"]; pool += [(d["q"][i] - m * d["qp"][i], d["w"][i], d["Fq"][i]) for i in range(len(d["Fq"]))]
        if s == "expl": kdist = list(Counter(k[0] for k in d["keys"]).values())
        print(f"   seen sample {s}: {len(d['Fq'])} sections, m {m:+.3f}, median |predicted| x sqrt(weight) per bin {np.nanmedian(np.abs(d['qp']) * np.sqrt(d['w'])):.3f}")
    own = A[np.arange(len(ok)), cn]; sig = lambda P_: np.nanmedian(np.abs(P_)); print(f"   planned: median |predicted quadrature per unit brightness power| own night {sig(own):.3e}; with another night's wind {np.median([sig(A[np.arange(len(ok)), (cn + j) % len(nights)]) for j in range(1, len(nights))]):.3e}")
    for n_i, n in enumerate(nights):
        k = cn == n_i; cs = [np.nansum(own[k] * A[k][:, j]) / np.sqrt(np.nansum(own[k] ** 2) * np.nansum(A[k][:, j] ** 2)) for j in range(len(nights))]
        print(f"   {n}: {k.sum():3d} candidates; correlation of its predicted signal with the one the other nights' winds would give: " + " ".join(f"{c:+.2f}" for c in cs))
    print("power of the planned test (300 simulated samples, 300 night swaps each; noise = seen sections' residuals)")
    for label, yield_, kcap in (("all quadrants", 0.44, 99), ("two quadrants per pass", 0.44, 2), ("all quadrants, yield 0.30", 0.30, 99)):
        for m_true in (0.20, 0.15, 0.10, 0.0):
            hit1 = hit5 = 0; ns = []
            for _ in range(300):
                use = np.flatnonzero(rng.random(len(ok)) < yield_); sec = np.repeat(use, np.minimum(rng.choice(kdist, len(use)), kcap)); src = rng.integers(0, len(pool), len(sec))
                R_ = np.array([pool[i][0] for i in src]); W_ = np.array([pool[i][1] for i in src]); F_ = np.array([pool[i][2] for i in src]); nn = cn[sec]
                q = R_ + m_true * F_[:, None] * A[sec, nn]; G = WC.stat(q, W_, F_[:, None] * A[sec, nn])[2]; cnt = 0
                for _ in range(300):
                    while True:
                        pm = rng.permutation(len(nights))
                        if not np.any(pm == np.arange(len(nights))): break
                    cnt += WC.stat(q, W_, F_[:, None] * A[sec, pm[nn]])[2] >= G
                hit1 += cnt / 300 <= 0.01; hit5 += cnt / 300 <= 0.05; ns.append(len(sec))
            print(f"   {label:26s} true m {m_true:.2f}: sections median {np.median(ns):.0f}; confirmed (at most 1% of swaps reach G) in {100 * hit1 / 300:.0f}% of samples; at most 5% in {100 * hit5 / 300:.0f}%")


if __name__ == "__main__":
    {"candidates": candidates, "winds": winds, "power": power}[sys.argv[1]]()
