"""Measure navigation-satellite trails in images on disk against their precise orbits. Exploratory.
Usage (repo root): python scripts/ztf_gnss_measure.py out.png root/dir:SAT [...]   e.g. trailseer_check/data/ztf/20220405142269_f455_c13_q1:E02
Prints, per image: offset across the motion ["], start and stop of the trail minus the header's shutter times [ms]."""
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from scipy.special import erf

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ztf_gnss_count as G  # noqa: E402

warnings.simplefilter("ignore")
BASE = Path("/export/data/bschuber")


def measure(d: Path, sat: str) -> dict:
    f = next(d.glob("*sciimg.fits")); img = fits.getdata(f).astype(float); h = fits.getheader(f); w = WCS(h)
    t0 = Time(h["SHUTOPEN"], scale="utc"); T = float((Time(h["SHUTCLSD"], scale="utc") - t0).sec)
    n = d.name[:8]; jd0 = Time(f"{n[:4]}-{n[4:6]}-{n[6:]}").jd
    ep, pos = G.read_sp3(G.GN / G.sp3_name(jd0)[1])
    ts = np.arange(-6, T + 6.001, 0.01)
    g = np.arange(-6, T + 6.6, 0.5); v, rho, z, lit = G.gnss_track(ep, pos[sat], jd0, t0, g)
    c = SkyCoord(np.degrees(np.arctan2(v[:, 1], v[:, 0])), np.degrees(np.arcsin(v[:, 2] / np.linalg.norm(v, axis=1))), unit="deg")
    X, Y = w.world_to_pixel(c); cx, cy = np.polyfit(g - T / 2, X, 4), np.polyfit(g - T / 2, Y, 4)
    fit_err = max(np.abs(np.polyval(cx, g - T / 2) - X).max(), np.abs(np.polyval(cy, g - T / 2) - Y).max())
    x, y = np.polyval(cx, ts - T / 2), np.polyval(cy, ts - T / 2)
    ux, uy = np.gradient(x), np.gradient(y); L = np.hypot(ux, uy); rate = np.median(L) / 0.01; ux, uy = ux / L, uy / L
    p = np.arange(-25, 25.01, 0.5)
    def cut(im, off=0.0):
        q = p + off
        S = map_coordinates(im, [y[:, None] + q * ux[:, None], x[:, None] - q * uy[:, None]], order=1, cval=np.nan)
        return S - np.nanmedian(S[:, np.abs(p) > 8], axis=1)[:, None]
    def xy(t, off):
        X0, Y0 = np.polyval(cx, t - T / 2), np.polyval(cy, t - T / 2); a, b = np.interp(t, ts, ux), np.interp(t, ts, uy)
        return X0 - off * b, Y0 + off * a
    S = cut(img)
    return dict(S=S, p=p, ts=ts, T=T, rate=rate, rate_as=float(np.degrees(np.linalg.norm(v[-1] - v[0])) * 3600 / (g[-1] - g[0])), rho=rho[0], img=img, cut=cut, xy=xy, z=z[0], h=h, fit_err=fit_err)


def light(Sb: np.ndarray, p: np.ndarray, mu: float, sg: float) -> np.ndarray:
    """Brightness per time bin [DN summed across]: least-squares amplitude of the trail's Gaussian profile."""
    g = np.exp(-0.5 * ((p - mu) / sg) ** 2)
    return (Sb @ g) / (g @ g) * sg * np.sqrt(2 * np.pi)


def ends(tb: np.ndarray, lc: np.ndarray, T: float, sg: float, rate: float) -> list[tuple[float, float]]:
    """(start - 0, stop - T) [s] with formal errors: a step smoothed by the image width along the motion and the shutter (50 ms)."""
    out = []; w0 = np.hypot(sg / rate, 0.05); fin = np.isfinite(lc)
    for nom, sgn in ((0.0, 1), (T, -1)):
        xx = (tb - nom) * sgn; kk = (xx > -4) & (xx < 5) & fin
        if kk.sum() < 60 or (xx[kk] < -1).sum() < 15 or (xx[kk] > 1).sum() < 15:
            out.append((np.nan, np.nan)); continue
        hgt = np.nanmedian(lc[(tb > 1) & (tb < T - 1)]); y = lc[kk]; dark = y[xx[kk] < -1]; sc = max(1.4826 * np.median(np.abs(dark - np.median(dark))), 1e-6)
        best = None
        for s0 in (-0.6, -0.2, 0.2, 0.6):
            e = least_squares(lambda u: (u[1] * .5 * (1 + erf((xx[kk] - u[0]) / np.sqrt(2) / w0)) + u[2] - y) / sc, [s0, hgt, 0], loss="soft_l1", x_scale=[.05, hgt, sc], diff_step=1e-3)
            best = e if best is None or e.cost < best.cost else best
        cov = np.linalg.pinv(best.jac.T @ best.jac); out.append((sgn * best.x[0], np.sqrt(cov[0, 0])))
    return out


def injections(m: dict, mu: float, sg: float, peak: float, out: list, n: int = 40) -> list[tuple[float, float]]:
    """Known trails (random common shift of +-0.4 s) added to the image parallel to the real one, measured the same way:
    (mean error, robust scatter) [s] of start and stop. Trail light is integrated over time in 4 ms steps on the pixel grid."""
    rng = np.random.default_rng(5); err = [[], []]; T, rate = m["T"], m["rate"]
    for off in rng.permutation(np.r_[np.linspace(-160, -28, n // 2), np.linspace(28, 160, n // 2)]):
        sh = rng.uniform(-0.4, 0.4); tt = np.arange(-0.15, T + 0.1501, 0.004)
        amp = 0.5 * (erf(tt / np.sqrt(2) / 0.05) - erf((tt - T) / np.sqrt(2) / 0.05))
        cx, cy = m["xy"](tt + sh, off + mu); img = m["img"].copy(); R = 5
        ix, iy = np.round(cx).astype(int), np.round(cy).astype(int)
        for dx in range(-R, R + 1):
            for dy in range(-R, R + 1):
                X, Y = ix + dx, iy + dy; k = (X >= 0) & (X < img.shape[1]) & (Y >= 0) & (Y < img.shape[0])
                f = amp * np.exp(-((X - cx) ** 2 + (Y - cy) ** 2) / (2 * sg ** 2)) * peak * rate * 0.004 / (np.sqrt(2 * np.pi) * sg)
                np.add.at(img, (Y[k], X[k]), f[k])
        S = m["cut"](img, off); nb = 10; Sb = np.mean(S[:len(m["ts"]) // nb * nb].reshape(-1, nb, len(m["p"])), 1)
        tb = m["ts"][:len(m["ts"]) // nb * nb].reshape(-1, nb).mean(1)
        for lst, (e, _) in zip(err, ends(tb, light(Sb, m["p"], mu, sg), T, sg, rate)):
            lst.append(e - sh)
    return [(np.nanmedian(v), 1.4826 * np.nanmedian(np.abs(np.array(v) - np.nanmedian(v)))) if np.isfinite(v).sum() > 5 else (np.nan, np.nan) for v in err]


def main() -> None:
    items = sys.argv[2:]
    fig, ax = plt.subplots(len(items), 3, figsize=(17, 4 * len(items)), squeeze=False, constrained_layout=True)
    for a, it in zip(ax, items):
        d, sat = it.rsplit(":", 1); m = measure(BASE / d, sat); S, p, ts, T = m["S"], m["p"], m["ts"], m["T"]
        nb = 10; tb = ts[:len(ts) // nb * nb].reshape(-1, nb).mean(1)
        Sb = np.nanmean(S[:len(ts) // nb * nb].reshape(-1, nb, len(p)), 1)
        vv = np.nanpercentile(Sb, [5, 99]); a[0].imshow(Sb.T, aspect="auto", origin="lower", extent=[ts[0], ts[-1], p[0], p[-1]], vmin=vv[0], vmax=vv[1], cmap="gray")
        a[0].axvline(0, color="r", lw=.5); a[0].axvline(T, color="r", lw=.5); a[0].set(title=f"{Path(d).name} {sat}", xlabel="t (orbit, header clock) [s]", ylabel="across [px]")
        k = (tb > 1) & (tb < T - 1); prof = np.nanmedian(Sb[k], 0); a[1].plot(p, prof)
        # cross-track centre by a Gaussian fit to the median profile
        q = np.abs(p) < 20; i = np.nanargmax(np.where(q, prof, -np.inf))
        r = least_squares(lambda u: u[0] * np.exp(-.5 * ((p - u[1]) / u[2]) ** 2) + u[3] - prof, [prof[i], p[i], 1.2, 0], loss="soft_l1", f_scale=max(np.nanstd(prof[np.abs(p - p[i]) > 6]), 1e-3))
        mu, sg = r.x[1], abs(r.x[2]); noise = np.nanstd(prof[np.abs(p - mu) > 6])
        lc = light(Sb, p, mu, sg); a[2].plot(tb, lc, lw=.6); a[2].set_ylim(np.nanpercentile(lc, 2) * 1.5 - 20, np.nanpercentile(lc, 90) * 2)
        out = ends(tb, lc, T, sg, m["rate"])
        for (e, _), nom in zip(out, (0.0, T)):
            a[2].axvline(nom + e, color="r", lw=.5)
        inj = injections(m, mu, sg, r.x[0], out)
        print(f"{Path(d).name} {sat}: el {90 - m['z']:.0f}, range {m['rho'] / 1e6:.1f} Mm, rate {m['rate']:.1f} px/s, peak {r.x[0]:.1f} DN (noise {noise:.2f}), width {sg:.2f} px; across {mu * 1.012:+.2f}\"; "
              f"start - SHUTOPEN {out[0][0] * 1e3:+.0f} +- {out[0][1] * 1e3:.0f} ms, stop - SHUTCLSD {out[1][0] * 1e3:+.0f} +- {out[1][1] * 1e3:.0f} ms; injected trails (error median, scatter): start {inj[0][0] * 1e3:+.0f}, {inj[0][1] * 1e3:.0f}; stop {inj[1][0] * 1e3:+.0f}, {inj[1][1] * 1e3:.0f} ms; track fit error {m['fit_err']:.3f} px; WCS rms {m['h']['ASTRRMS1'] * 3600:.2f}\"")
    fig.savefig(sys.argv[1], dpi=65)


if __name__ == "__main__":
    main()
