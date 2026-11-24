"""Streak geometry and per-bin cross-track centroid extraction on the native pixel grid.

Coordinates: pixel units throughout, (x, y) = (column, row) with the origin at pixel centre (0, 0).
For a straight streak with centre c, along-track unit vector u and cross-track unit vector n,
every pixel gets s = (r - c)·u (along-track) and p = (r - c)·n (cross-track).
Pixels are grouped into 1-px bins in s; each bin's pixels sample the cross-track profile at
their own (sub-pixel) p, so no image interpolation is needed.

Time axis: t = s * pixscale / angular_rate, valid while the angular rate is constant across the
streak (true to <1% over a ZTF quadrant crossing of ~1-3 s).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares


@dataclass(frozen=True)
class StreakGeometry:
    centre: np.ndarray  # (x, y) [px]
    u: np.ndarray       # along-track unit vector, oriented with u_x >= 0
    n: np.ndarray       # cross-track unit vector, n = rot90(u)

    @property
    def angle_deg(self) -> float:
        return float(np.degrees(np.arctan2(self.u[1], self.u[0])))


@dataclass
class BinFits:
    """Per-bin fit results; NaN where a bin could not be fitted. Lengths [px], amplitudes [DN]."""
    s: np.ndarray        # bin centre along track
    mu: np.ndarray       # cross-track centroid offset
    sig_mu: np.ndarray   # 1-sigma error of mu (scaled by sqrt(reduced chi2) when > 1)
    amp: np.ndarray      # profile amplitude (Gaussian peak, or template scale)
    width: np.ndarray    # Gaussian sigma (NaN for template fits)
    bkg: np.ndarray      # local background
    chi2: np.ndarray     # reduced chi2
    npix: np.ndarray     # pixels in the bin


def _orient(u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    u = u / np.linalg.norm(u)
    if u[0] < 0 or (u[0] == 0 and u[1] < 0):
        u = -u
    return u, np.array([-u[1], u[0]])


def geometry_from_mask(mask: np.ndarray, bit: int = 0) -> StreakGeometry:
    """Principal axis of the pixels flagged with `bit` (ZTF mskimg bit 0 = aircraft/satellite track)."""
    yy, xx = np.nonzero(mask.astype(np.int64) & (1 << bit))
    if len(xx) < 100:
        raise ValueError(f"only {len(xx)} pixels carry mask bit {bit}")
    P = np.vstack([xx, yy]).astype(float)
    c = P.mean(axis=1)
    _, V = np.linalg.eigh(np.cov(P - c[:, None]))
    u, n = _orient(V[:, -1])
    return StreakGeometry(c, u, n)


def band_coords(shape: tuple[int, int], geom: StreakGeometry, half_width: float):
    """(s, p, flat_index) for all pixels with |p| < half_width."""
    ny, nx = shape
    Y, X = np.mgrid[0:ny, 0:nx]
    dx, dy = X - geom.centre[0], Y - geom.centre[1]
    p = dx * geom.n[0] + dy * geom.n[1]
    sel = np.abs(p) < half_width
    s = dx[sel] * geom.u[0] + dy[sel] * geom.u[1]
    return s, p[sel], np.flatnonzero(sel.ravel())


def _group(s: np.ndarray, edges: np.ndarray):
    idx = np.digitize(s, edges) - 1
    order = np.argsort(idx, kind="stable")
    starts = np.searchsorted(idx[order], np.arange(len(edges)))
    return order, starts


def _noise_sigma(v: np.ndarray, gain: float, read_noise_e: float) -> np.ndarray:
    """Per-pixel 1-sigma [DN]: Poisson on the (sky+source) level + read noise."""
    return np.sqrt(np.maximum(v, 1.0) / gain + (read_noise_e / gain) ** 2)


def _gauss(q, p):
    A, mu, sig, B = q
    return A * np.exp(-0.5 * ((p - mu) / sig) ** 2) + B


def fit_bins_gaussian(img: np.ndarray, geom: StreakGeometry, *, half_width: float = 12.0,
                      bin_px: float = 1.0, gain: float = 6.0, read_noise_e: float = 8.7,
                      s_range: tuple[float, float] | None = None) -> BinFits:
    """Gaussian + constant fit of the cross-track profile in each along-track bin."""
    s, p, fi = band_coords(img.shape, geom, half_width)
    v = img.ravel()[fi].astype(float)
    lo, hi = s_range if s_range is not None else (s.min(), s.max())
    edges = np.arange(np.floor(lo), hi, bin_px)
    order, starts = _group(s, edges)
    s, p, v = s[order], p[order], v[order]
    nb = len(edges) - 1
    out = BinFits(*(np.full(nb, np.nan) for _ in range(8)))
    out.s[:] = 0.5 * (edges[1:] + edges[:-1])
    for k in range(nb):
        a, b = starts[k], starts[k + 1]
        if b - a < 10:
            continue
        pk, vk = p[a:b], v[a:b]
        B0 = np.percentile(vk, 20)
        q0 = [max(vk.max() - B0, 1.0), pk[np.argmax(vk)], 1.4, B0]
        err = _noise_sigma(vk, gain, read_noise_e)
        r = least_squares(lambda q: (_gauss(q, pk) - vk) / err, q0,
                          bounds=([0, -half_width, 0.3, -np.inf], [np.inf, half_width, half_width, np.inf]))
        _store(out, k, r, len(vk), width=r.x[2], amp=r.x[0], mu=r.x[1], bkg=r.x[3], imu=1)
    return out


def _store(out: BinFits, k: int, r, npts: int, *, width, amp, mu, bkg, imu: int) -> None:
    dof = max(npts - len(r.x), 1)
    chi2 = 2 * r.cost / dof
    try:
        cov = np.linalg.inv(r.jac.T @ r.jac) * max(chi2, 1.0)
    except np.linalg.LinAlgError:
        return
    out.mu[k], out.sig_mu[k] = mu, np.sqrt(cov[imu, imu])
    out.amp[k], out.width[k], out.bkg[k], out.chi2[k], out.npix[k] = amp, width, bkg, chi2, npts


def refine_geometry(img: np.ndarray, geom: StreakGeometry, *, coarse_bin: float = 20.0,
                    half_width: float = 25.0, **kw) -> StreakGeometry:
    """Re-fit centre/direction from coarse-bin Gaussian centroids (a straight line in (s, p))."""
    f = fit_bins_gaussian(img, geom, half_width=half_width, bin_px=coarse_bin, **kw)
    ok = np.isfinite(f.mu)
    slope, icpt = np.polyfit(f.s[ok], f.mu[ok], 1)
    a = np.arctan(slope)
    u = np.cos(a) * geom.u + np.sin(a) * geom.n
    c = geom.centre + icpt * geom.n
    u, n = _orient(u)
    return StreakGeometry(c, u, n)


@dataclass
class Template:
    """Empirical pixel-integrated cross-track profile T(p), peak-normalised, on a fine p grid [px]."""
    p: np.ndarray
    T: np.ndarray

    def spline(self) -> CubicSpline:
        return CubicSpline(self.p, self.T, extrapolate=False)


def stack_template(img: np.ndarray, geom: StreakGeometry, s_bins: np.ndarray, mu: np.ndarray,
                   bkg: np.ndarray, amp: np.ndarray, *, half_width: float = 12.0,
                   step: float = 0.05) -> Template:
    """Shift-and-stack: each pixel value, background-subtracted and amplitude-normalised by its
    bin's fit, is placed at p - mu(s). Median in fine p bins gives the pixel-integrated profile,
    which already includes the pixel response, so fitting it removes pixel-phase centroid bias
    for a profile that is constant along the streak."""
    s, p, fi = band_coords(img.shape, geom, half_width)
    v = img.ravel()[fi].astype(float)
    ok = np.isfinite(mu) & np.isfinite(amp) & np.isfinite(bkg)
    mu_i = np.interp(s, s_bins[ok], mu[ok])
    b_i = np.interp(s, s_bins[ok], bkg[ok])
    a_i = np.interp(s, s_bins[ok], amp[ok])
    inside = (s > s_bins[ok][0]) & (s < s_bins[ok][-1])
    x = (p - mu_i)[inside]
    y = ((v - b_i) / a_i)[inside]
    edges = np.arange(-half_width + 1.0, half_width - 1.0 + 1e-9, step)
    order, starts = _group(x, edges)
    ys = y[order]
    T = np.array([np.median(ys[starts[k]:starts[k + 1]]) if starts[k + 1] > starts[k] else np.nan
                  for k in range(len(edges) - 1)])
    pc = 0.5 * (edges[1:] + edges[:-1])
    good = np.isfinite(T)
    T = np.interp(pc, pc[good], T[good])
    return Template(pc, T / T.max())


def fit_bins_template(img: np.ndarray, geom: StreakGeometry, tpl: Template, *, half_width: float = 12.0,
                      bin_px: float = 1.0, gain: float = 6.0, read_noise_e: float = 8.7,
                      s_range: tuple[float, float] | None = None, mu_guess: np.ndarray | None = None,
                      stretch: bool = True) -> BinFits:
    """Fit amp * T((p - mu) / w) + bkg per bin (w fixed to 1 if not `stretch`).
    T is the stacked empirical profile (`stack_template`); `width` stores w."""
    spl = tpl.spline()
    pmin, pmax = tpl.p[0], tpl.p[-1]

    def model(q, p):
        # optional stretch w absorbs profile-width fluctuations, which would otherwise leak into mu
        # through the template's asymmetry
        A, mu, B = q[:3]
        w = q[3] if stretch else 1.0
        x = (p - mu) / w
        t = np.where((x > pmin) & (x < pmax), spl(np.clip(x, pmin, pmax)), 0.0)
        return A * t + B

    s, p, fi = band_coords(img.shape, geom, half_width)
    v = img.ravel()[fi].astype(float)
    lo, hi = s_range if s_range is not None else (s.min(), s.max())
    edges = np.arange(np.floor(lo), hi, bin_px)
    order, starts = _group(s, edges)
    s, p, v = s[order], p[order], v[order]
    nb = len(edges) - 1
    out = BinFits(*(np.full(nb, np.nan) for _ in range(8)))
    out.s[:] = 0.5 * (edges[1:] + edges[:-1])
    for k in range(nb):
        a, b = starts[k], starts[k + 1]
        if b - a < 10:
            continue
        pk, vk = p[a:b], v[a:b]
        B0 = np.percentile(vk, 20)
        m0 = mu_guess[k] if mu_guess is not None and np.isfinite(mu_guess[k]) else 0.0
        m0 = float(np.clip(m0, -half_width / 2 + 1e-3, half_width / 2 - 1e-3))
        err = _noise_sigma(vk, gain, read_noise_e)
        q0 = [max(vk.max() - B0, 1.0), m0, B0] + ([1.0] if stretch else [])
        lb = [0, -half_width / 2, -np.inf] + ([0.5] if stretch else [])
        ub = [np.inf, half_width / 2, np.inf] + ([2.0] if stretch else [])
        r = least_squares(lambda q: (model(q, pk) - vk) / err, q0, bounds=(lb, ub))
        _store(out, k, r, len(vk), width=r.x[3] if stretch else np.nan, amp=r.x[0], mu=r.x[1],
               bkg=r.x[2], imu=1)
    return out


def extract(img: np.ndarray, mask: np.ndarray, *, method: str = "template", n_iter: int = 2,
            half_width: float = 12.0, gain: float = 6.0, read_noise_e: float = 8.7,
            stretch: bool = True):
    """Full extraction: mask geometry -> refined line -> Gaussian bins -> (template iterations).

    Returns (geometry, BinFits, Template | None).
    """
    geom = refine_geometry(img, geometry_from_mask(mask), gain=gain, read_noise_e=read_noise_e)
    fits_g = fit_bins_gaussian(img, geom, half_width=half_width, gain=gain, read_noise_e=read_noise_e)
    if method == "gaussian":
        return geom, fits_g, None
    cur, tpl = fits_g, None
    for _ in range(n_iter):
        tpl = stack_template(img, geom, cur.s, cur.mu, cur.bkg, cur.amp, half_width=half_width)
        cur = fit_bins_template(img, geom, tpl, half_width=half_width, gain=gain,
                                read_noise_e=read_noise_e, mu_guess=cur.mu, stretch=stretch)
    return geom, cur, tpl


def centroid_series(f: BinFits, *, pixscale: float, rate_arcsec_s: float, trim: int = 40,
                    clip_sigma: float = 5.0, clip_window: int = 31) -> dict:
    """Bin fits -> evenly sampled time series [s, arcsec].

    Failed bins are linearly interpolated; outliers (stars crossing the band) beyond `clip_sigma`
    robust sigma from a running median are replaced by the running median. `trim` bins are dropped
    at each end (partially covered edge bins).
    """
    from scipy.ndimage import median_filter

    ok = np.isfinite(f.mu)
    s = f.s.copy()
    mu = np.interp(s, s[ok], f.mu[ok]) * pixscale
    amp = np.interp(s, s[ok], f.amp[ok])
    first, last = np.flatnonzero(ok)[[0, -1]]
    sl = slice(first + trim, last - trim + 1)
    s, mu, amp, filled = s[sl], mu[sl], amp[sl], ~ok[sl]
    med = median_filter(mu, clip_window, mode="nearest")
    res = mu - med
    mad = 1.4826 * np.median(np.abs(res))
    clipped = np.abs(res) > clip_sigma * mad
    mu = np.where(clipped, med, mu)
    dt = pixscale / rate_arcsec_s
    return dict(t=(s - s[0]) * dt, s=s, mu=mu, amp=amp, dt=dt, n_filled=int(filled.sum()),
                n_clipped=int(clipped.sum()))


def synthetic_straight_streak(shape: tuple[int, int], geom: StreakGeometry, profile_p: np.ndarray,
                              profile_v: np.ndarray, *, sky: float, gain: float, read_noise_e: float,
                              rng: np.random.Generator, wobble_s: np.ndarray | None = None,
                              wobble_px: np.ndarray | None = None) -> np.ndarray:
    """Control image [DN]: a straight streak with cross-track profile `profile_v(profile_p)`
    (pixel-integrated, DN above sky), constant along track, plus Poisson and read noise.
    Any wobble extracted from it is method noise/bias. Optionally the profile is displaced by an
    injected cross-track wobble `wobble_px` sampled at along-track positions `wobble_s` [px]
    (for injection-recovery tests)."""
    ny, nx = shape
    Y, X = np.mgrid[0:ny, 0:nx]
    p = (X - geom.centre[0]) * geom.n[0] + (Y - geom.centre[1]) * geom.n[1]
    if wobble_px is not None:
        s = (X - geom.centre[0]) * geom.u[0] + (Y - geom.centre[1]) * geom.u[1]
        p = p - np.interp(s, wobble_s, wobble_px)
    model = np.interp(p, profile_p, profile_v, left=0.0, right=0.0)
    e = rng.poisson(np.maximum(model + sky, 0.0) * gain) + rng.normal(0.0, read_noise_e, model.shape)
    return (e / gain).astype(np.float32)
