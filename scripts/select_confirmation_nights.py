"""Night selection for the amplitude confirmation test (rule in docs/prereg_amplitude_confirmation.md, committed first).

Stage 1 (--stage 1): one CDS request: ERA5 u, v at 250 hPa, 08 UT, every day of 2022, tiny area around Palomar.
Stage 2 (--stage 2): predicted class-contrast vector c(n) of the wind part w for every candidate night (class-median
footprint geometry of the same-night Starlink sample), greedy farthest-point order in c-space (start: largest |c|),
then the Starlink crossing screen (local 2022 bulk elements, IRSA exposure log, one query per night, cached) until 24
nights with >= 10 candidates in >= 2 classes. Uses no ZTF image data.
Writes data/ztf/confirmation_nights.csv and data/ztf/crossings_starlink_confirm.csv (candidates to fetch, in order).
Stage 3 (--stage 3): writes the Starlink element sets of the selected nights into the local TLE store for the fetch.
"""
import argparse
import csv
import sys
from collections import defaultdict
from datetime import date, timedelta
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from trailseer import kinematics as K, orbits, ztf  # noqa: E402

WIND = ROOT / "data/cache/era5/cds_2022_250hPa_08UT.grib"
EXCLUDE = (date(2022, 10, 14), date(2022, 11, 12))       # inclusive: nights of the analysed 2022 samples
N_NIGHTS = 24
MIN_CAND, MIN_CLASSES = 10, 2
SEED = 20261212


def stage1() -> None:
    import cdsapi
    if WIND.exists():
        print(f"{WIND} exists"); return
    cdsapi.Client(quiet=False, progress=False).retrieve("reanalysis-era5-pressure-levels", {
        "product_type": ["reanalysis"], "variable": ["u_component_of_wind", "v_component_of_wind"],
        "pressure_level": ["250"], "year": ["2022"], "month": [f"{m:02d}" for m in range(1, 13)],
        "day": [f"{d:02d}" for d in range(1, 32)], "time": ["08:00"],
        "area": [33.75, -117.25, 33.0, -116.5], "data_format": "grib"}, str(WIND))
    print(f"wrote {WIND}")


def winds() -> dict[str, np.ndarray]:
    import xarray as xr
    ds = xr.open_dataset(WIND, engine="cfgrib", indexpath="")
    pt = dict(latitude=ztf.ZTF_LAT, longitude=ztf.ZTF_LON)
    u = ds.u.interp(**pt).values; v = ds.v.interp(**pt).values
    t = [str(x)[:10].replace("-", "") for x in ds.time.values]
    return {n: np.array([a, b]) for n, a, b in zip(t, u, v)}


def class_geometry() -> dict[str, tuple[np.ndarray, float, float]]:
    """Class -> (median footprint velocity at 10 km [m/s, (e, n)], mean az, mean el) from the same-night Starlink passes."""
    KP = {p["pass_id"]: p for p in csv.DictReader(open(ROOT / "data/ztf/kernelfix_passes.csv")) if p["cons"] == "SL"}
    vq = defaultdict(list)
    for q in csv.DictReader(open(ROOT / "data/ztf/v2_quadrants_starlink2022.csv")):
        if q["usable"] == "True" and q["pass_id"] in KP:
            vq[q["pass_id"]].append((float(q["vfp_e"]), float(q["vfp_n"])))
    by = defaultdict(list)
    for pid, v in vq.items():
        k = KP[pid]; vf = np.mean(v, axis=0)
        cls = f"{'polar' if k['polar'] == 'True' else 'incl'}-{'N' if vf[1] > 0 else 'S'}"
        by[cls].append((vf, float(k["az"]), float(k["el"])))
    out = {}
    for c, L in by.items():
        vf = np.median([x[0] for x in L], axis=0)
        az = float(np.degrees(np.angle(np.mean(np.exp(1j * np.radians([x[1] for x in L]))))) % 360)
        out[c] = (vf, az, float(np.median([x[2] for x in L])))
    return out


def contrast(w: np.ndarray, G: dict) -> np.ndarray:
    """Wind part of each class (log10 |w - v_fp|_perp - log10 |v_fp|_perp) relative to inclined southward."""
    wp = {c: np.log10(K.los_transverse(w - vf, az, el)) - np.log10(K.los_transverse(vf, az, el)) for c, (vf, az, el) in G.items()}
    return np.array([wp[c] - wp["incl-S"] for c in sorted(G) if c != "incl-S"])


def farthest_point(C: dict[str, np.ndarray]) -> list[str]:
    nights = sorted(C); X = np.array([C[n] for n in nights])
    order = [int(np.argmax(np.linalg.norm(X, axis=1)))]
    d = np.linalg.norm(X - X[order[0]], axis=1)
    while len(order) < len(nights):
        k = int(np.argmax(d)); order.append(k)
        d = np.minimum(d, np.linalg.norm(X - X[k], axis=1))
    return [nights[k] for k in order]


def bulk_starlink(nights: list[str], ids: set[int]) -> dict[str, dict[int, tuple[str, str]]]:
    import ztf_crm_overlap as CO
    from astropy.time import Time
    jds = {n: Time(f"{n[:4]}-{n[4:6]}-{n[6:]}T08:00:00", scale="utc").jd for n in nights}
    best = {n: {} for n in nights}
    l1 = None
    with open(CO.BULK, errors="replace") as fh:
        for line in fh:
            line = line.rstrip().rstrip("\\").rstrip()
            if line.startswith("1 "):
                l1 = line; continue
            if not (line.startswith("2 ") and l1):
                continue
            norad = int(l1[2:7])
            if norad in ids:
                ep = orbits.epoch_jd(l1)
                for n, j in jds.items():
                    d = abs(ep - j)
                    if d <= 3.0 and (norad not in best[n] or d < best[n][norad][0]):
                        best[n][norad] = (d, l1, line)
            l1 = None
    return {n: {k: (v[1], v[2]) for k, v in b.items()} for n, b in best.items()}


def pass_class(tle: tuple[str, str], jd: float) -> str:
    from sgp4.api import Satrec
    s = Satrec.twoline2rv(*tle)
    _, r, v = s.sgp4(np.floor(jd - 0.5) + 0.5, jd - (np.floor(jd - 0.5) + 0.5))
    return f"{'polar' if float(tle[1][8:16]) > 90 else 'incl'}-{'N' if v[2] > 0 else 'S'}"


def stage2() -> None:
    import ztf_find_crossings as FC
    W = winds(); G = class_geometry()
    print("class geometry: " + "; ".join(f"{c}: v_fp ({g[0][0]:.0f}, {g[0][1]:.0f}) m/s, az {g[1]:.0f}, el {g[2]:.0f}"
                                         for c, g in sorted(G.items())))
    cand = {n: contrast(w, G) for n, w in W.items()
            if not (EXCLUDE[0] <= date(int(n[:4]), int(n[4:6]), int(n[6:])) <= EXCLUDE[1])}
    order = farthest_point(cand)
    print(f"{len(cand)} candidate nights; farthest-point order starts {order[:6]}")
    names = orbits.norad_ids("STARLINK-")
    kept, rows, batch = [], [], 40
    for b0 in range(0, len(order), batch):
        todo = order[b0:b0 + batch]
        els = bulk_starlink(todo, set(names))
        for n in todo:
            r = FC.search_night(n, lambda jd, n=n: els[n], names)
            cls = {pass_class(els[n][x["norad"]], float(x["obsjd"])) for x in r}
            ok = len(r) >= MIN_CAND and len(cls) >= MIN_CLASSES
            print(f"  {n}: c = {np.round(cand[n], 3)}, {len(r)} candidates, classes {sorted(cls)} -> {'KEEP' if ok else 'skip'}", flush=True)
            if ok:
                kept.append(dict(night=n, n_cand=len(r), classes=" ".join(sorted(cls)),
                                 **{f"c_{c}": round(float(x), 4) for c, x in zip([c for c in sorted(G) if c != "incl-S"], cand[n])},
                                 wind_u=round(float(W[n][0]), 1), wind_v=round(float(W[n][1]), 1)))
                rows += r
            if len(kept) >= N_NIGHTS:
                break
        if len(kept) >= N_NIGHTS:
            break
    for path, L in ((ROOT / "data/ztf/confirmation_nights.csv", kept), (ROOT / "data/ztf/crossings_starlink_confirm.csv", rows)):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(L[0])); w.writeheader(); w.writerows(L)
    print(f"done: {len(kept)} nights, {len(rows)} candidates")


def stage3() -> None:
    """Local element store for the fetch: every Starlink element set within 3 days of a selected night (the fetch
    uses TLEStore.near, the same nearest-epoch rule as the screen)."""
    import ztf_crm_overlap as CO
    from astropy.time import Time
    nights = [r["night"] for r in csv.DictReader(open(ROOT / "data/ztf/confirmation_nights.csv"))]
    jds = [Time(f"{n[:4]}-{n[4:6]}-{n[6:]}T08:00:00", scale="utc").jd for n in nights]
    ids = set(orbits.norad_ids("STARLINK-"))
    out = ROOT / "data/cache/orbits/tle/bulk2022_starlink_confirm.tle"
    n_sets, l1 = 0, None
    with open(CO.BULK, errors="replace") as fh, open(out, "w") as fo:
        for line in fh:
            line = line.rstrip().rstrip("\\").rstrip()
            if line.startswith("1 "):
                l1 = line; continue
            if line.startswith("2 ") and l1 and int(l1[2:7]) in ids:
                ep = orbits.epoch_jd(l1)
                if any(abs(ep - j) <= 3.0 for j in jds):
                    fo.write(l1 + "\n" + line + "\n"); n_sets += 1
            l1 = None
    print(f"wrote {n_sets} Starlink element sets for {len(nights)} nights -> {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", type=int, required=True)
    a = ap.parse_args()
    {1: stage1, 2: stage2, 3: stage3}[a.stage]()
