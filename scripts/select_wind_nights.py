#!/usr/bin/env python
"""Order of the nights for the second wind test (docs/prereg_wind_test_2.md), from the ERA5 wind at 250 hPa, 08 UT, alone.

Table docs/prereg_wind_test_2_winds.csv: date, wind towards east and north [m/s] at Palomar, and why a date is excluded (seen: an image of the night has been
analysed; near: within one day of such a night; block: 14 October to 12 November 2022; slow: below 12 m/s).
Rule: first the allowed date with the largest speed. Then always the date that maximises s1 + 0.1 s2, with s1 <= s2 the eigenvalues of the sum over the chosen
dates of (v - mean v)(v - mean v)^T, v the wind vector with its speed capped at 35 m/s, at least 2 days from every date chosen. Ties: the earlier date.
A date that fails the check against ZTF's exposure log is given with --failed and the order is worked out again step by step without it.

usage: select_wind_nights.py [--n 22] [--failed YYYYMMDD ...]          Contains modified Copernicus Climate Change Service information 2026."""
import argparse
import csv
from datetime import date
from pathlib import Path

import numpy as np

CAP = 35.0


def order(wind: dict[str, np.ndarray], n: int) -> list[str]:
    day = {k: date(int(k[:4]), int(k[4:6]), int(k[6:])) for k in wind}; dates = sorted(wind)
    v = {k: w * min(1.0, CAP / np.hypot(*w)) for k, w in wind.items()}
    chosen = [max(dates, key=lambda k: (round(float(np.hypot(*wind[k])), 6), -day[k].toordinal()))]
    while len(chosen) < n:
        best = None
        for k in dates:
            if any(abs((day[k] - day[c]).days) < 2 for c in chosen): continue
            X = np.array([v[c] for c in chosen + [k]]); X = X - X.mean(0); s = np.linalg.eigvalsh(X.T @ X); g = round(float(s[0] + 0.1 * s[1]), 6)
            if best is None or g > best[0]: best = (g, k)
        if best is None: break
        chosen.append(best[1])
    return chosen


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--n", type=int, default=22); ap.add_argument("--failed", nargs="*", default=[]); a = ap.parse_args()
    T = list(csv.DictReader(open(Path(__file__).resolve().parents[1] / "docs/prereg_wind_test_2_winds.csv")))
    W = {r["date"]: np.array([float(r["east"]), float(r["north"])]) for r in T if not r["excluded"] and r["date"] not in a.failed}
    print(f"{len(W)} allowed dates"); [print(f"{i + 1:3d}  {k}  ({W[k][0]:+.0f}, {W[k][1]:+.0f}) m/s") for i, k in enumerate(order(W, a.n))]
