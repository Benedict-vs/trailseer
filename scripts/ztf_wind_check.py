"""Predict each frame's effective screen speed from its pass geometry (SGP4) and ERA5 winds, and
compare with the fitted layer speed V from scripts/ztf_scaling_test.py.

Run from the repo root:  python -u scripts/ztf_wind_check.py
Needs ~/.netrc (Space-Track) and ~/.cdsapirc (ERA5). Writes data/ztf/wind_check.csv and
figures/ztf_wind_check.png.

Per frame: SGP4 track over the 30 s exposure; crossing time = closest approach to the Mróz trail
centre (alt/az); footprint velocity v_fp(h) of the line of sight at heights h above the site;
ERA5 wind w(h) (nearest hour, site); predicted speed V_pred(h) = |w(h) - v_fp(h)|.
"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import kinematics as K  # noqa: E402

H_GRID = np.arange(1e3, 20.01e3, 0.5e3)   # m above site


def frame_geometry(rec: dict) -> dict:
    nid = K.norad_id(rec["name"])
    l1, l2 = K.tle_near(nid, float(rec["jd"]))
    h = fits.getheader(ROOT / rec["dir"] / rec["sci"])
    jd0 = float(h["OBSJD"])
    jd = jd0 + np.arange(-2, 33, 0.25) / 86400
    az, el, rng = K.altaz_track(l1, l2, jd)
    alt_c, az_c = float(rec["alt"]), float(rec["az"])
    sep = np.hypot(((az - az_c + 180) % 360 - 180) * np.cos(np.radians(el)), el - alt_c)
    i = int(np.argmin(sep))
    k = slice(max(i - 2, 0), min(i + 3, len(jd)))
    daz = (np.diff(az[k]) + 180) % 360 - 180
    omega = np.degrees(np.hypot(np.radians(daz) * np.cos(np.radians(el[k][:-1])), np.radians(np.diff(el[k])))).mean() / 0.25
    heading = float(np.degrees(np.arctan2(np.mean(daz * np.cos(np.radians(el[k][:-1]))), np.mean(np.diff(el[k])))) % 360)
    vfp = np.array([K.footprint_velocity(az[k], el[k], 0.25, hh) for hh in H_GRID])
    return dict(norad=nid, t_cross_s=(jd[i] - jd0) * 86400, sep_deg=float(sep[i]), omega_sgp4=omega,
                range_sgp4=float(rng[i]), sky_heading_deg=heading, vfp=vfp, el=float(el[i]), az=float(az[i]))


def main() -> None:
    res = [r for r in csv.DictReader(open(ROOT / "data/ztf/scaling_results.csv")) if float(r["snr_5_50"]) >= 10]
    out = []
    for r in res:
        try:
            g = frame_geometry(r)
            print(f"{r['name']:14s} NORAD {g['norad']} crossing t+{g['t_cross_s']:.1f}s sep {g['sep_deg']:.2f}deg "
                  f"omega SGP4 {g['omega_sgp4']:.3f} (Mroz {float(r['ang_vel']):.3f}) heading {g['sky_heading_deg']:.0f} deg",
                  flush=True)
            prof = K.era5_profile(float(r["jd"]))
            Vp = np.array([K.effective_speed(hh, v, prof) for hh, v in zip(H_GRID, g["vfp"])])
            Vps = np.hypot(g["vfp"][:, 0], g["vfp"][:, 1])
            z10 = 1668 + 10e3
            w10 = (np.interp(z10, prof["z_m"], prof["u"]), np.interp(z10, prof["z_m"], prof["v"]))
            print(f"    ERA5 wind at 10 km: u={w10[0]:.1f} v={w10[1]:.1f} m/s; V_pred(10 km)={np.interp(10e3, H_GRID, Vp):.0f} "
                  f"(pure pseudo {np.interp(10e3, H_GRID, Vps):.0f}); measured V={10 ** float(r['logV']):.0f}", flush=True)
            out.append(dict(r, **g, Vp=Vp, Vps=Vps, u10=w10[0], v10=w10[1]))
        except Exception as e:
            print(f"FAILED {r['name']}: {e}", flush=True)
    # Time axis correction: the fit used the Mróz mean angular rate; SGP4 at the trail-centre crossing is
    # more accurate. A wrong rate stretches the spectrum in frequency, so V scales exactly by the ratio.
    logV = np.array([float(o["logV"]) + np.log10(o["omega_sgp4"] / float(o["ang_vel"])) for o in out])
    for o, lv in zip(out, logV):
        o["logV_sgp4"] = lv
    # Scaling test redone with the SGP4 kernel: x = |v_fp(10 km)| (pure pseudo-wind speed at 10 km)
    i10 = int(np.argmin(np.abs(H_GRID - 10e3)))
    x = np.log10([np.hypot(*o["vfp"][i10]) if "vfp" in o else np.nan for o in out])
    A = np.vstack([np.ones_like(x), x]).T
    beta, res_, *_ = np.linalg.lstsq(A, logV, rcond=None)
    sig = np.sqrt(res_[0] / (len(x) - 2)) if len(res_) else np.nan
    se = sig * np.sqrt(np.linalg.inv(A.T @ A)[1, 1])
    print(f"\nSGP4-corrected scaling: slope of log V on log |v_fp(10 km)| = {beta[1]:.2f} +/- {se:.2f} "
          f"(atmosphere 1, instrument 0); residual scatter {sig:.3f} dex")
    # best common layer height: minimise scatter of log(V / V_pred(h)); compare with pure pseudo-wind
    def scat(P):
        d = logV[:, None] - np.log10(P)
        return d.std(axis=0)
    Vp = np.array([o["Vp"] for o in out]); Vps = np.array([o["Vps"] for o in out])
    s_w, s_ps = scat(Vp), scat(Vps)
    j, jps = int(np.argmin(s_w)), int(np.argmin(s_ps))
    print(f"\nscatter of log V about prediction: with ERA5 wind min {s_w[j]:.3f} dex at h={H_GRID[j]/1e3:.1f} km; "
          f"pure pseudo-wind {s_ps[jps]:.3f} dex at h={H_GRID[jps]/1e3:.1f} km; constant V {logV.std():.3f} dex")
    r_w = np.corrcoef(logV, np.log10(Vp[:, j]))[0, 1]; r_ps = np.corrcoef(logV, np.log10(Vps[:, jps]))[0, 1]
    print(f"correlation log V vs log V_pred: with wind {r_w:.2f}; pure pseudo-wind {r_ps:.2f}  (N={len(out)})")
    ang = np.array([float(o["angle"]) for o in out])
    for lab, m in [("angle<0", (ang < 0) & (ang > -89)), ("angle>0", ang > 0)]:
        print(f"{lab}: median measured V {np.median(10 ** logV[m]):.0f}, median predicted (wind, h*) {np.median(Vp[m, j]):.0f}, "
              f"median heading {np.median([o['sky_heading_deg'] for o, mm in zip(out, m) if mm]):.0f} deg")
    keys = [k for k in out[0] if k not in ("Vp", "Vps", "vfp")]
    with open(ROOT / "data/ztf/wind_check.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys + ["Vpred_hstar"], extrasaction="ignore")
        w.writeheader()
        for o, v in zip(out, Vp[:, j]):
            w.writerow({**{k: o[k] for k in keys}, "Vpred_hstar": v})
    # Figure at a fixed 10 km layer (a free "best" height is degenerate when nothing correlates)
    i10 = int(np.argmin(np.abs(H_GRID - 10e3)))
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.5))
    Vm = 10 ** logV
    for a_, P, t in [(ax[0], Vps[:, i10], "pure pseudo-wind at 10 km"), (ax[1], Vp[:, i10], "pseudo-wind + ERA5 wind at 10 km")]:
        r_ = np.corrcoef(logV, np.log10(P))[0, 1]
        for o, xv, yv in zip(out, P, Vm):
            c = "C3" if float(o["angle"]) < 0 else "C0"
            a_.plot(xv, yv, "o", color=c)
            a_.annotate(o["name"].replace("STARLINK-", ""), (xv, yv), fontsize=7, textcoords="offset points", xytext=(4, 3))
        lo, hi = 0.8 * min(P.min(), Vm.min()), 1.25 * max(P.max(), Vm.max())
        a_.plot([lo, hi], [lo, hi], "k--", lw=0.8, label="V = prediction")
        a_.set_xscale("log"); a_.set_yscale("log"); a_.set_xlim(lo, hi); a_.set_ylim(lo, hi)
        a_.set_xlabel("predicted screen speed at 10 km [m/s]"); a_.set_ylabel("fitted layer speed V (SGP4 time axis) [m/s]")
        a_.set_title(f"{t}: r = {r_:.2f}", fontsize=9); a_.grid(True, which="both", alpha=0.25)
    ax[0].plot([], [], "o", color="C3", label="streak angle < 0"); ax[0].plot([], [], "o", color="C0", label="streak angle > 0")
    ax[0].legend(fontsize=8)
    fig.suptitle(f"Fitted layer speed vs prediction from SGP4 pass geometry and ERA5 wind ({len(out)} ZTF frames)")
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_wind_check.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
