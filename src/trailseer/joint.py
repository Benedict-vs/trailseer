"""Joint multi-pass decomposition: shared-per-night layer profile vs a fixed-in-Hz (instrument) component.

Model for quadrant q (pass p, night n), Welch PSD of the cross-track centroid [arcsec^2/Hz]:

    M_q(f) = H_q(f) * [ X_q * sum_k a_{n,k} S(f; V_{q,k})  +  c_p * G(f) ]  +  b_q

  S(f; V)    single-layer G-tilt PSD shape (spectra.LayerShape; exact scaling F(f/V)/V conserves variance)
  V_{q,k}    |w(h_k) - v_fp,q(h_k)|: ERA5 wind minus the line-of-sight footprint velocity at height h_k;
             v_fp is exactly linear in h on a flat Earth (r_h = h / tan(el)), so v_fp(h) = v_fp(10 km) h / 10 km.
             Approximation: LayerShape assumes motion along the streak (theta = 0); valid while the sweep
             dominates the wind (h >~ 3 km); for low layers the knee falls below the 5 Hz band edge anyway.
  X_q        airmass (tilt variance ~ integral of Cn^2 along the slant path); a_{n,k} >= 0 shared by all
             passes of night n (profile assumed stationary over the night's passes, <= ~1 h apart).
  G(f)       one shape for all passes, fixed in time frequency: log-log linear spline on knots, normalised
             G(20 Hz) = 1, smoothness penalty on second differences; c_p >= 0 per pass.
  H_q, b_q   along-track transfer (known) and white centroid-noise floor (free per quadrant).
Likelihood: Whittle for a K-segment averaged periodogram, NLL = sum K (log M + P_hat / M).
Separation rests on one thing only: a night's layers must explain passes with different sweep speeds,
while G may not move. Units: SI internally; spectra in arcsec^2/Hz.
"""
from __future__ import annotations

from dataclasses import dataclass

import jax
import jax.numpy as jnp
import numpy as np
from scipy.optimize import minimize

jax.config.update("jax_enable_x64", True)

HEIGHTS = np.array([0.2, 1.0, 2.0, 4.0, 7.0, 10.0, 13.0, 16.0]) * 1e3     # m above site
G_KNOTS = np.geomspace(5.0, 400.0, 10)                                     # Hz
G_REF = 20.0                                                               # Hz, G(G_REF) = 1
SMOOTH = 50.0      # NLL penalty per dex^2 of second difference of log G between knots (x1.6 in f): G stays smooth


@dataclass
class Data:
    """Quadrant spectra on a padded common index (w = 0 marks padding / masked bins)."""
    f: np.ndarray          # (Q, F) Hz
    P: np.ndarray          # (Q, F) measured PSD
    w: np.ndarray          # (Q, F) K for kept bins, 0 otherwise
    H: np.ndarray          # (Q, F) along-track transfer
    S: np.ndarray          # (Q, L, F) layer shapes at each quadrant's V_{q,k}
    X: np.ndarray          # (Q,) airmass
    V: np.ndarray          # (Q, L) effective layer speeds [m/s]
    night: np.ndarray      # (Q,) night index
    pas: np.ndarray        # (Q,) pass index
    n_night: int
    n_pass: int
    pass_ids: list
    night_ids: list


def layer_speeds(vfp10: np.ndarray, wind: np.ndarray) -> np.ndarray:
    """(L,) |w(h_k) - v_fp(10 km) h_k / 10 km|; vfp10, wind[k] are (east, north) [m/s]."""
    return np.hypot(*(wind - vfp10[None, :] * (HEIGHTS / 10e3)[:, None]).T)


def build(quads: list[dict], shape, wind_of) -> Data:
    """quads: dicts with fs (FrameSpectrum), pass_id, el, vfp_e, vfp_n, jd_mid. wind_of(jd) -> (L, 2) wind at HEIGHTS."""
    from . import spectra
    nF = max(int(q["fs"].keep.sum()) for q in quads)
    Q, L = len(quads), len(HEIGHTS)
    out = {k: np.zeros((Q, nF)) for k in ("f", "P", "w", "H")}
    out["f"][:] = 100.0; out["P"][:] = 1.0; out["H"][:] = 1.0
    S = np.zeros((Q, L, nF)); V = np.zeros((Q, L)); X = np.zeros(Q)
    pass_ids = sorted({q["pass_id"] for q in quads})
    night_ids = sorted({p[:8] for p in pass_ids})
    for i, q in enumerate(quads):
        fs = q["fs"]
        f = fs.f[fs.keep]; m = len(f)
        out["f"][i, :m] = f; out["P"][i, :m] = fs.P[fs.keep]; out["w"][i, :m] = fs.K
        out["H"][i, :m] = spectra.transfer_along_track(f, fs.dt, fs.sigma_px)
        V[i] = layer_speeds(np.array([q["vfp_e"], q["vfp_n"]]), wind_of(q["jd_mid"]))
        for k in range(L):
            S[i, k, :m] = shape(f, max(V[i, k], 1.0))
        X[i] = 1.0 / np.sin(np.radians(q["el"]))
    return Data(out["f"], out["P"], out["w"], out["H"], S, X, V,
                np.array([night_ids.index(q["pass_id"][:8]) for q in quads]),
                np.array([pass_ids.index(q["pass_id"]) for q in quads]),
                len(night_ids), len(pass_ids), pass_ids, night_ids)


def g_shape(gk: jnp.ndarray, f: jnp.ndarray) -> jnp.ndarray:
    """log-log linear spline through (G_KNOTS, 10**gk), normalised to 1 at G_REF; flat extrapolation."""
    lg = jnp.interp(jnp.log10(f), jnp.log10(G_KNOTS), gk)
    return 10 ** (lg - jnp.interp(jnp.log10(G_REF), jnp.log10(G_KNOTS), gk))


class Model:
    """Parameter vector (all log10): a[n_night, L], c[n_pass], b[Q], g[n_knots]. Variants switch blocks off."""

    def __init__(self, d: Data, variant: str = "both"):
        assert variant in ("both", "atm", "vib")
        self.d, self.variant = d, variant
        self.sizes = dict(a=d.n_night * len(HEIGHTS), c=d.n_pass, b=len(d.X), g=len(G_KNOTS))
        self.j = {k: jnp.asarray(getattr(d, k)) for k in ("f", "P", "w", "H", "S", "X", "night", "pas")}

    def split(self, th):
        o, out = 0, {}
        for k, n in self.sizes.items():
            out[k] = th[o:o + n]; o += n
        out["a"] = out["a"].reshape(self.d.n_night, len(HEIGHTS))
        return out

    def components(self, th):
        p, j = self.split(th), self.j
        a = 10 ** p["a"][j["night"]]                                  # (Q, L)
        atm = j["X"][:, None] * jnp.einsum("ql,qlf->qf", a, j["S"])
        vib = (10 ** p["c"])[j["pas"]][:, None] * g_shape(p["g"], j["f"])
        if self.variant == "atm":
            vib = vib * 0.0
        if self.variant == "vib":
            atm = atm * 0.0
        return j["H"] * atm, j["H"] * vib, (10 ** p["b"])[:, None] * jnp.ones_like(j["f"])

    def nll(self, th):
        atm, vib, flo = self.components(th)
        M = atm + vib + flo
        j = self.j
        data = jnp.sum(j["w"] * (jnp.log(M) + j["P"] / M))
        g = self.split(th)["g"]
        # G is normalised at G_REF, so its overall offset is a flat direction: pin it weakly
        return data + SMOOTH * jnp.sum(jnp.diff(g, 2) ** 2) + 1e-3 * jnp.mean(g) ** 2

    def init(self) -> np.ndarray:
        d = self.d
        # 5-50 Hz: some quadrants have every 10-30 Hz bin masked (pixel-lattice combs), so use a wider band
        sel = lambda i: (d.w[i] > 0) & (d.f[i] >= 5) & (d.f[i] < 50)
        P20 = np.array([np.median(d.P[i][sel(i)]) if sel(i).any() else np.nan for i in range(len(d.X))])
        S20 = np.array([np.median(d.S[i, int(np.argmin(np.abs(HEIGHTS - 10e3)))][sel(i)]) if sel(i).any() else np.nan for i in range(len(d.X))])
        a0 = np.log10(np.nanmedian(P20 / (d.X * S20)) / len(HEIGHTS))
        flo = np.array([np.median(d.P[i][(d.w[i] > 0) & (d.f[i] > 250)]) if np.any((d.w[i] > 0) & (d.f[i] > 250))
                        else np.min(d.P[i][d.w[i] > 0]) for i in range(len(d.X))])
        c0 = np.log10(np.nanmedian(P20)) - 0.5
        g0 = -3.0 * np.log10(G_KNOTS / G_REF)
        return np.concatenate([np.full(self.sizes["a"], a0), np.full(self.sizes["c"], c0), np.log10(flo), g0])

    def bounds(self):
        lo_a = (-40.0, 10.0)
        return ([lo_a] * self.sizes["a"] + [(-40.0, 10.0)] * self.sizes["c"] + [(-40.0, 10.0)] * self.sizes["b"]
                + [(-15.0, 15.0)] * self.sizes["g"])

    def fit(self, th0: np.ndarray | None = None, maxiter: int = 5000):
        f = jax.jit(jax.value_and_grad(self.nll))
        fun = lambda t: tuple(np.asarray(x, dtype=float) for x in f(jnp.asarray(t)))
        th0 = self.init() if th0 is None else th0
        r = minimize(fun, th0, jac=True, method="L-BFGS-B", bounds=self.bounds(),
                     options=dict(maxiter=maxiter, maxfun=4 * maxiter))
        return r.x, float(r.fun), r

    def n_free(self) -> int:
        n = self.sizes["b"]
        if self.variant in ("both", "atm"):
            n += self.sizes["a"]
        if self.variant in ("both", "vib"):
            n += self.sizes["c"] + self.sizes["g"] - 1
        return n


def swept_fraction(model: Model, th, band: tuple[float, float] = (20.0, 100.0)) -> np.ndarray:
    """Per pass: layer power / (layer + fixed-Hz) power in `band`, floor excluded, summed over quadrants."""
    atm, vib, _ = (np.asarray(x) for x in model.components(jnp.asarray(th)))
    d = model.d
    m = (d.f >= band[0]) & (d.f < band[1]) & (d.w > 0)
    A = np.bincount(d.pas, weights=(atm * m).sum(1), minlength=d.n_pass)
    B = np.bincount(d.pas, weights=(vib * m).sum(1), minlength=d.n_pass)
    return A / (A + B)


def simulate(model: Model, th, rng: np.random.Generator, slope_jitter: float = 0.0) -> Data:
    """Synthetic periodograms from the model: Gamma(K, M/K) per bin (averaged-periodogram statistics), plus an
    optional per-quadrant spectral-slope distortion exp(e log(f/30 Hz)), e ~ N(0, slope_jitter), standing in
    for the real spectra's departure from the layer shapes."""
    atm, vib, flo = (np.asarray(x) for x in model.components(jnp.asarray(th)))
    d = model.d
    M = atm + vib
    e = rng.normal(0, slope_jitter, size=(len(d.X), 1))
    M = M * np.exp(e * np.log(d.f / 30.0)) + flo
    K = np.maximum(d.w, 1)
    P = rng.gamma(K, M / K)
    out = Data(**{k: getattr(d, k) for k in d.__dataclass_fields__})
    out.P = np.where(d.w > 0, P, d.P)
    return out
