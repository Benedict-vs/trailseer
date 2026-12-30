"""Streak fit that models every pixel of the band (docs/spec_joint_fit.md). The frozen fit in `streak.py` is not changed.

Model, for pixel i with cross-track coordinate p_i and the 1-px bins k along the streak:

    value_i = sum_k F_ik * [ A_k * T((p_i - mu_k) / w_k) + B_k ]

with scale A, centre mu, background B and stretch w per bin, as in the frozen fit. What differs:

* F says which bins a pixel belongs to. "hard": the bin that holds its centre (the frozen rule). "lin": linear weights to the
  two nearest bin centres. "area": the share of the pixel's area inside each bin, from its footprint along the streak (a
  trapezoid set by the streak angle). The cross-track pixel shape stays in the profile T; that separation is exact to first
  order because the second moments of a square are the same in every direction.
* The profile T is a cubic spline on fixed knots. It is fitted to the same pixels, with the same weights and the same model
  as the bins, together with the bins' backgrounds. It has no hard steps and ends at zero with zero slope.
* The fit is a fixed recipe: Gaussian first pass, one bin step on a Gaussian profile, then two rounds of
  (profile step, bin step). Further
  rounds keep changing the centres slowly (by 1e-3 px, falling by a fifth per round), because the bins' scale, stretch and
  background can imitate smooth changes of the profile; the data hardly decide along those directions. The result is
  therefore unique for a given image, and it depends weakly on the first pass (docs/spec_joint_fit.md, K8).
* Three freedoms that the cost cannot see are fixed by convention in every profile step. Against a common shift of the
  centres: the profile's first moment under a Gaussian window of the first pass's width is zero. Against the scales: its
  light under that window equals the Gaussian's own. Against the profile's width: the median stretch is 1.
* Pixels that carry a star are taken out once, before the first step, from the Gaussian first pass.
* The bins are solved by damped Newton steps with exact second derivatives (Gauss-Newton where those do not describe a
  minimum; docs/spec_own_bins_validation.md says why), with the noise taken from the model. The joint solve of "lin" and
  "area" is still damped Gauss-Newton on the banded normal equations. A parameter that runs into its limit is held there.
  A bin counts as converged only if its last full step was small while its damping was small; the others are returned as
  missing. So are bins with (almost) no streak light, whose centre is undetermined; they do not enter the profile either.

Units: pixels and DN, as in `streak.py`.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
from scipy.interpolate import BSpline
from scipy.linalg import solveh_banded

from . import streak

MODES = ("hard", "lin", "area")
MIN_PIXELS = 10.0            # a bin needs this much summed pixel weight (the frozen fit: 10 pixels)
STEP_TOL = 1e-9              # px (centre) and relative (the other parameters): last step of a converged bin
ROUND_OFF = 1e-12            # a bin's cost may rise by this much (relative, and per pixel) without the step being refused: round-off
DAMP_OK = 1e-2               # a small step counts as convergence only while the damping is below this
BOUNDS_W = (0.5, 2.0)        # limits of the stretch, as in the frozen fit
MAX_ITER = 40                # Gauss-Newton iterations per sweep for all bins together
MAX_ITER_REST = 300          # and for the few bins that are still moving after that, on their own pixels
ROUNDS = 2                   # rounds of (profile step, bin step), as in the frozen fit
FAINT = 0.05                 # a bin with less than this share of the median light holds no streak: it has no centre
GLARE = 3.0                  # a bin with more than this multiple of it holds a star: it would dominate the profile, where bins count by light squared
COVERED = 0.75               # a bin with fewer than this share of the usual pixels (image edge, stars taken out) stays out of the profile
CHI2_BAD = 10.0              # a bin fitted this much worse than the median bin (a star under the streak) does not enter the profile or a joint solve
STAR_SIGMA, STAR_FROM = 6.0, 4.0     # a pixel this many sigma above the first pass, this far [px] from the centre, is a star
PROFILE_XMAX = 11.0          # px: the profile is zero beyond (the frozen template: 10.975)


# ----------------------------------------------------------------------------------------------------------- weights
def _footprint_cdf(x: np.ndarray, u: np.ndarray) -> np.ndarray:
    """Share of a unit square pixel's area that lies at along-track offsets below x (x measured from the pixel centre).
    The pixel's footprint along the streak is the convolution of two boxes of width |u_x| and |u_y|."""
    a, b = sorted((abs(float(u[0])), abs(float(u[1]))))
    lo, hi = (b - a) / 2, (a + b) / 2
    ax = np.abs(x)
    upper = np.where(ax <= lo, 0.5 + ax / b, 1.0 - np.clip(hi - ax, 0.0, None) ** 2 / (2 * max(a, 1e-12) * b))
    upper = np.where(ax >= hi, 1.0, upper)
    return np.where(x >= 0, upper, 1.0 - upper)


def bin_weights(s: np.ndarray, edges: np.ndarray, u: np.ndarray, mode: str) -> sp.csr_matrix:
    """F[i, k]: weight of pixel i (along-track coordinate s_i of its centre) in bin k (edges[k] <= s < edges[k + 1]).
    Rows sum to 1 for pixels that lie fully inside the bin range and to less at its two ends."""
    n = len(edges) - 1
    q = s - edges[0]; rows = np.arange(len(s))
    if mode == "hard":
        parts = [(np.floor(q).astype(int), np.ones(len(s)))]
    elif mode == "lin":
        k0 = np.floor(q - 0.5).astype(int); t = q - 0.5 - k0; parts = [(k0, 1.0 - t), (k0 + 1, t)]
    elif mode == "area":
        kc = np.floor(q).astype(int)
        parts = [(kc + j, _footprint_cdf(kc + j + 1 - q, u) - _footprint_cdf(kc + j - q, u)) for j in (-1, 0, 1)]
    else:
        raise ValueError(f"mode must be one of {MODES}")
    cols, vals = np.concatenate([c for c, _ in parts]), np.concatenate([v for _, v in parts]); rows = np.tile(rows, len(parts))
    ok = (cols >= 0) & (cols < n) & (vals > 1e-12)
    return sp.csr_matrix((vals[ok], (rows[ok], cols[ok])), shape=(len(s), n))


# ----------------------------------------------------------------------------------------------------------- profile
def knot_vector(xmax: float) -> np.ndarray:
    """Knots every 0.5 px for |x| <= 6 px and every 1 px beyond. A finer core (0.25 px until 2026-12-29) lets the profile take
    up a ripple at the pixel spacing across the streak (0.71 px at 45 degrees), which the centres then follow: 15% more noise
    on simulated streaks at 45 degrees (docs/spec_own_bins_validation.md)."""
    pos = np.r_[np.arange(0.0, 6.0 + 1e-9, 0.5), np.arange(7.0, xmax - 1.0 + 1e-9, 1.0)]
    return np.r_[[-xmax] * 4, -pos[:0:-1], pos, [xmax] * 4]


@dataclass
class Profile:
    """Cross-track profile T(x): zero with zero slope at |x| = xmax and zero beyond. It is pixel-integrated, like the frozen
    template, because it is fitted to pixel values at the pixels' own cross-track positions."""
    coef: np.ndarray             # coefficients of all basis functions (the first and last two are zero)
    xmax: float
    spline: BSpline = field(init=False, repr=False)
    d1: BSpline = field(init=False, repr=False)
    d2: BSpline = field(init=False, repr=False)

    def __post_init__(self) -> None:
        self.spline = BSpline(knot_vector(self.xmax), self.coef, 3); self.d1 = self.spline.derivative(); self.d2 = self.d1.derivative()

    def __call__(self, x: np.ndarray) -> np.ndarray:
        return np.where(np.abs(x) < self.xmax, self.spline(np.clip(x, -self.xmax, self.xmax)), 0.0)

    def deriv(self, x: np.ndarray) -> np.ndarray:
        return np.where(np.abs(x) < self.xmax, self.d1(np.clip(x, -self.xmax, self.xmax)), 0.0)

    def deriv2(self, x: np.ndarray) -> np.ndarray:
        return np.where(np.abs(x) < self.xmax, self.d2(np.clip(x, -self.xmax, self.xmax)), 0.0)

    def moments(self, sigma: float) -> tuple[float, float, float]:
        """Light, first moment and the first moment's change per unit shift, all under a Gaussian window of width sigma."""
        x = np.linspace(-self.xmax, self.xmax, 4401); g = np.exp(-0.5 * (x / sigma) ** 2); h = x[1] - x[0]
        return float((g * self.spline(x)).sum() * h), float((x * g * self.spline(x)).sum() * h), float((x * g * self.d1(x)).sum() * h)


def gaussian_profile(sigma: float, xmax: float) -> Profile:
    """Start profile: a Gaussian of the first pass's width, in the same spline space."""
    t = knot_vector(xmax); x = np.linspace(-xmax, xmax, 8001)[1:-1]; B = BSpline.design_matrix(x, t, 3).tocsr()[:, 2:-2]
    c = np.linalg.solve((B.T @ B).toarray(), B.T @ np.exp(-0.5 * (x / sigma) ** 2))
    return Profile(np.r_[0.0, 0.0, c, 0.0, 0.0], xmax)


# ----------------------------------------------------------------------------------------------------------- problem
def limits(mid: np.ndarray, half_width: float) -> tuple[np.ndarray, np.ndarray]:
    """Limits of A, mu, B, w per bin. The centre may lie half a band's half-width away (as in the frozen fit) from where the
    streak runs (`mid`), not from the line of the geometry: stars can pull that line several pixels off the streak."""
    n = len(mid); reach = half_width - 2.0; one = np.ones(n)
    lo = np.stack([0.0 * one, np.clip(mid - half_width / 2, -reach, reach), -np.inf * one, BOUNDS_W[0] * one], 1)
    return lo, np.stack([np.inf * one, np.clip(mid + half_width / 2, -reach, reach), np.inf * one, BOUNDS_W[1] * one], 1)


def streak_line(s: np.ndarray, mu: np.ndarray, block: int = 50) -> tuple[float, float]:
    """Straight line through the first pass's centres that stars do not pull: medians of blocks of bins, median of all
    slopes between the blocks, median offset."""
    m = len(s) // block
    if m < 3:
        return 0.0, float(np.median(mu))
    x, y = (np.array([np.median(c) for c in np.array_split(a, m)]) for a in (s, mu)); i, j = np.triu_indices(m, 1)
    k = float(np.median((y[j] - y[i]) / (x[j] - x[i]))); return k, float(np.median(y - k * x))


class _Problem:
    """Pixels, their weights in the bins and the profile: model, cost, normal equations of the bins, and the profile step."""

    def __init__(self, p: np.ndarray, v: np.ndarray, F: sp.csr_matrix, prof: Profile, gain: float, read_noise_e: float, on: np.ndarray, mid: np.ndarray):
        coo = F.tocoo(); self.pi, self.bk, self.fw = coo.row, coo.col, coo.data
        self.p, self.v, self.prof, self.n, self.gain, self.rn = p, v, prof, F.shape[1], gain, read_noise_e
        self.band = {1: 3, 2: 7}.get(int(np.diff(F.indptr).max()), 11)       # half-bandwidth of the normal matrix
        self.mid = mid; self.on = on.astype(float); self.npix = np.bincount(self.bk, self.fw * self.on[self.pi], self.n); self.sig = np.ones(len(p))

    def model(self, q: np.ndarray):
        x = (self.p[self.pi] - q[self.bk, 1]) / q[self.bk, 3]; t = self.prof(x)
        return np.bincount(self.pi, self.fw * (q[self.bk, 0] * t + q[self.bk, 2]), len(self.p)), x, t

    def set_noise(self, m: np.ndarray) -> None:
        """Noise from the model's own prediction (Poisson + read noise), not from the measured values."""
        self.sig = np.sqrt(np.maximum(m, 1.0) / self.gain + (self.rn / self.gain) ** 2)

    def costs(self, m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        r = (self.v - m) / self.sig * self.on
        return r, np.bincount(self.bk, self.fw * r[self.pi] ** 2, self.n)

    def normal(self, q: np.ndarray, x: np.ndarray, t: np.ndarray, r: np.ndarray):
        t1 = self.prof.deriv(x); wgt = self.fw / self.sig[self.pi] * self.on[self.pi]; A, w = q[self.bk, 0], q[self.bk, 3]
        cols = [wgt * t, -wgt * A * t1 / w, wgt, -wgt * A * t1 * x / w]
        J = sp.csr_matrix((np.concatenate(cols), (np.tile(self.pi, 4), np.concatenate([4 * self.bk + j for j in range(4)]))), shape=(len(self.p), 4 * self.n))
        return (J.T @ J).tocsr(), J.T @ r

    def step(self, N, g: np.ndarray, free: np.ndarray, lam: np.ndarray) -> np.ndarray:
        """Damped step; parameters that are not free keep a unit diagonal and no coupling."""
        dg = N.diagonal(); keep = free.ravel() & (dg > 0); ab = np.zeros((self.band + 1, 4 * self.n))
        for d in range(1, self.band + 1):
            ab[self.band - d, d:] = N.diagonal(d) * (keep[d:] & keep[:-d])
        ab[self.band] = np.where(keep, dg * (1.0 + np.repeat(lam, 4)), 1.0)
        return solveh_banded(ab, np.where(keep, g, 0.0), check_finite=False).reshape(self.n, 4)

    def fit_profile(self, q: np.ndarray, use_bins: np.ndarray, own_bin: np.ndarray | None = None) -> Profile:
        """The profile that minimises the same cost for fixed bins: the model is linear in the spline's coefficients.
        Only pixels that belong mostly to `use_bins` take part.

        With `own_bin` (each pixel's single bin) the bins' backgrounds are solved along with the profile and written into q.
        A faint pedestal of the profile and a lower background describe a bin's pixels almost equally well, so stepping the
        two in turn creeps; solved together they are found at once. A background enters only its own bin, so it drops out
        when design and data are centred per bin."""
        t = knot_vector(self.prof.xmax); x = (self.p[self.pi] - q[self.bk, 1]) / q[self.bk, 3]; ins = np.abs(x) < self.prof.xmax
        Bx = sp.diags(self.fw[ins] * q[self.bk[ins], 0]) @ BSpline.design_matrix(x[ins], t, 3).tocsr()[:, 2:-2]
        D = sp.csr_matrix((np.ones(ins.sum()), (self.pi[ins], np.arange(ins.sum()))), shape=(len(self.p), ins.sum())) @ Bx      # per pixel
        good = np.bincount(self.pi, self.fw * use_bins[self.bk], len(self.p)) > 0.5
        wt = self.on * good / self.sig ** 2
        if own_bin is None:
            rhs = self.v - np.bincount(self.pi, self.fw * q[self.bk, 2], len(self.p)); Dc = D
        else:
            S = sp.csr_matrix((wt, (own_bin, np.arange(len(self.p)))), shape=(self.n, len(self.p))); sw = np.maximum(np.asarray(S.sum(1)).ravel(), 1e-300)
            mean_D = sp.diags(1.0 / sw) @ (S @ D); mean_v = (S @ self.v) / sw             # weighted means per bin
            Dc = D - sp.csr_matrix((np.ones(len(self.p)), (np.arange(len(self.p)), own_bin)), shape=(len(self.p), self.n)) @ mean_D; rhs = self.v - mean_v[own_bin]
        N = (Dc.T @ sp.diags(wt) @ Dc).toarray(); c = np.linalg.solve(N + 1e-12 * np.trace(N) / len(N) * np.eye(len(N)), Dc.T @ (wt * rhs))
        if own_bin is not None:
            q[:, 2] = np.where(use_bins & (sw > 1e-200), mean_v - mean_D @ c, q[:, 2])
        return Profile(np.r_[0.0, 0.0, c, 0.0, 0.0], self.prof.xmax)


def _size(q2: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Step size per bin: px in the centre, absolute in the stretch, relative in scale and background."""
    return np.maximum.reduce([np.abs(q2[:, 1] - q[:, 1]), np.abs(q2[:, 3] - q[:, 3]), np.abs(q2[:, 0] - q[:, 0]) / np.maximum(q[:, 0], 1.0),
                              np.abs(q2[:, 2] - q[:, 2]) / np.maximum(np.abs(q[:, 2]), 1.0)])


def _curvature(P: _Problem, q: np.ndarray, x: np.ndarray, t: np.ndarray, r: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per bin, on its own pixels (weights "hard"): the Gauss-Newton matrix J'J, the exact second derivative of half the cost,
    and the downhill gradient. They differ by the residuals times the model's second derivatives. In a bin whose stretch,
    scale and background nearly imitate each other that term exceeds J'J along one direction, and Gauss-Newton steps then
    grow instead of shrinking however close the bin is to its minimum."""
    k, o = P.bk, P.on[P.pi] / P.sig[P.pi]; A, w = q[k, 0], q[k, 3]; t1, t2 = P.prof.deriv(x), P.prof.deriv2(x); e = o * r[P.pi]
    J = [o * t, -o * A * t1 / w, o, -o * A * t1 * x / w]; S = {(0, 1): -t1 / w, (0, 3): -t1 * x / w, (1, 1): A * t2 / w ** 2,
         (1, 3): A * (t2 * x + t1) / w ** 2, (3, 3): A * (t2 * x ** 2 + 2 * t1 * x) / w ** 2}
    N = np.zeros((P.n, 4, 4)); H = np.zeros((P.n, 4, 4)); g = np.stack([np.bincount(k, Ji * r[P.pi], P.n) for Ji in J], 1)
    for i in range(4):
        for j in range(i, 4):
            N[:, i, j] = N[:, j, i] = np.bincount(k, J[i] * J[j], P.n)
            H[:, i, j] = H[:, j, i] = N[:, i, j] - (np.bincount(k, e * S[i, j], P.n) if (i, j) in S else 0.0)
    return N, H, g


def _newton_step(N: np.ndarray, H: np.ndarray, g: np.ndarray, free: np.ndarray, lam: np.ndarray) -> np.ndarray:
    """Damped step per bin in units of each parameter's own error: with the exact second derivatives where they describe a
    minimum, otherwise with J'J. Parameters that are not free do not move."""
    d = np.sqrt(np.maximum(np.einsum("kii->ki", N), 1e-300)); ok = free & (d > 1e-140); eye = np.eye(4); pair = ok[:, :, None] & ok[:, None, :]
    unit = lambda M: np.where(pair, M / (d[:, :, None] * d[:, None, :]), eye)
    Nu, Hu = unit(N), unit(H); use = np.linalg.eigvalsh(Hu)[:, 0] > 1e-8
    M = np.where(use[:, None, None], Hu, Nu) + lam[:, None, None] * eye + 1e-14 * eye
    return np.where(ok, np.linalg.solve(M, np.where(ok, g / d, 0.0)[..., None])[..., 0] / d, 0.0)


def _solve_separate(P: _Problem, q: np.ndarray, active: np.ndarray, half_width: float, max_iter: int = MAX_ITER,
                    tols: tuple = (1e-6, STEP_TOL, STEP_TOL)) -> tuple[np.ndarray, dict]:
    """Every bin on its own pixels (weights "hard"): damped Newton with one damping per bin, raised when the bin's
    cost goes up and lowered when it goes down. A parameter that runs into its limit is held there."""
    n = P.n; lo, hi = limits(P.mid, half_width); lam = np.full(n, 1e-3); last = np.full(n, np.inf); done = np.zeros(n, bool); its = 0
    held = np.zeros((n, 4), bool); m, x, t = P.model(q)
    for tol in tols:                                       # the noise is refreshed from the model before every sweep
        P.set_noise(m); r, cost = P.costs(m); done[:] = False; lam = np.minimum(lam, 1e-3); held[:] = False; left = []
        for _ in range(max_iter):
            its += 1; N, H, g = _curvature(P, q, x, t, r)
            trial = q + _newton_step(N, H, g, active[:, None] & ~held, lam); out_of = (trial < lo) | (trial > hi); q2 = np.clip(trial, lo, hi)
            m2, _, _ = P.model(q2); _, cost2 = P.costs(m2); take = active & (cost2 <= cost + ROUND_OFF * (cost + P.npix)); size = _size(q2, q)
            q = np.where(take[:, None], q2, q); held |= take[:, None] & out_of
            last = np.where(take, size, last); done = np.where(take, (size < tol) & (lam <= DAMP_OK), done & ~take)
            lam = np.where(take, np.maximum(lam / 4.0, 1e-9), np.minimum(lam * 6.0, 1e9))
            m, x, t = P.model(q); r, cost = P.costs(m); left.append(int((active & ~done).sum()))
            if left[-1] == 0 or (max_iter == MAX_ITER and len(left) > 6 and left[-1] <= max(5, n // 100) and left[-1] >= left[-4]):
                break                                      # all done, or only a few slow bins are left: they are finished separately
    N, _ = P.normal(q, x, t, r)
    return q, dict(done=active & done, held=held, cost=cost, N=N, iterations=its, last=last)


def _solve_rest(P: _Problem, F: sp.csr_matrix, q: np.ndarray, rep: dict, active: np.ndarray, half_width: float) -> None:
    """The few bins that are still moving (stars under the streak) get more iterations on their own pixels."""
    rest = np.flatnonzero(active & ~rep["done"])
    if not len(rest):
        return
    pix = np.unique(P.pi[np.isin(P.bk, rest)])
    sub = _Problem(P.p[pix], P.v[pix], F[pix][:, rest], P.prof, P.gain, P.rn, P.on[pix], P.mid[rest])
    sub.sig = P.sig[pix]
    qs, rs = _solve_separate(sub, q[rest], np.ones(len(rest), bool), half_width, MAX_ITER_REST, (STEP_TOL,))
    q[rest] = qs; rep["done"][rest] = rs["done"]; rep["held"][rest] = rs["held"]; rep["cost"][rest] = rs["cost"]; rep["last"][rest] = rs["last"]
    m, x, t = P.model(q); rep["N"], _ = P.normal(q, x, t, P.costs(m)[0])      # the errors belong to the final parameters


JOINT_TOL = 1e-7             # px: last step of a bin that counts as solved jointly
JOINT_ITER = 90


def _solve_joint(P: _Problem, q: np.ndarray, free: np.ndarray, half_width: float) -> tuple[np.ndarray, dict]:
    """All free bins together, starting from the separate solution: Gauss-Newton, a step accepted when the total cost
    falls. Bins that are not free keep their values and still contribute to the pixels they share with their neighbours.
    Nearly all bins are close to linear and need no damping. A bin whose steps do not shrink is damped on its own, so that
    it does not swing; when a step is refused, the bins whose own share of the cost rose most are put back to their
    separate solution and left out. Bins left out, still moving or still damped at the end count as not solved jointly."""
    lo, hi = limits(P.mid, half_width); n = P.n; its = 0; free = free.copy(); out = np.zeros(n, bool); q0 = q.copy()
    lam = np.full(n, 1e-7); prev = np.full(n, np.inf); size = np.full(n, np.inf); m, x, t = P.model(q)
    for sweep in range(2):                                 # the noise is refreshed from the model once
        P.set_noise(m); r, cost = P.costs(m); total = cost.sum(); prev[:] = np.inf
        for _ in range(JOINT_ITER):
            its += 1; N, g = P.normal(q, x, t, r); fr = free[:, None] & np.ones(4, bool)
            q2 = np.where(fr, np.clip(q + P.step(N, g, fr, lam), lo, hi), q); m2, x2, t2 = P.model(q2); r2, cost2 = P.costs(m2)
            if cost2.sum() > total * (1 + 1e-13):
                rise = np.where(free, cost2 - cost, -np.inf); worst = free & (rise > 0.25 * rise.max())
                free &= ~worst; out |= worst; q = np.where(worst[:, None], q0, q)
                m, x, t = P.model(q); r, cost = P.costs(m); total = cost.sum(); continue
            size = _size(q2, q); q, m, x, t, r, cost, total = q2, m2, x2, t2, r2, cost2, cost2.sum()
            swing = free & (size > 0.8 * prev) & (size > JOINT_TOL)
            lam = np.where(swing, np.minimum(lam * 5.0, 1e3), np.maximum(lam / 2.0, 1e-7)); prev = size
            if np.all(size[free] < JOINT_TOL) and np.all(lam[free] <= DAMP_OK):
                break
    N, _ = P.normal(q, x, t, r); late = free & ((size >= JOINT_TOL) | (lam > DAMP_OK)); solved = free & ~late
    return q, dict(ok=bool(solved.sum() > 0.9 * max(free.sum(), 1)), cost=cost, N=N, iterations=its, last=float(size[solved].max()) if solved.any() else np.inf,
                   free=solved, taken_out=out | late)


def _centre_error(N, chi2: np.ndarray, good: np.ndarray) -> np.ndarray:
    """Error of the centre from the bin's own 4 x 4 block of the normal matrix, scaled like `streak._store`."""
    n = len(chi2); blocks = np.zeros((n, 4, 4)); out = np.full(n, np.nan)
    for i in range(4):
        for j in range(i, 4):
            d = N.diagonal(j - i)[i::4]; blocks[:len(d), i, j] = d; blocks[:len(d), j, i] = d
    for k in np.flatnonzero(good):
        try:
            out[k] = np.sqrt(abs(np.linalg.inv(blocks[k])[1, 1]) * max(chi2[k], 1.0))
        except np.linalg.LinAlgError:
            pass
    return out


def _conventions(P: _Problem, q: np.ndarray, use: np.ndarray, sigma: float, own_bin: np.ndarray | None = None) -> None:
    """Profile step, with what the cost cannot see fixed by convention (see the module text). The bins' parameters are
    transformed along, so the model's prediction stays the same."""
    light = sigma * np.sqrt(np.pi)                         # a unit Gaussian's light under its own window
    for _ in range(8):
        q[:, 3] = np.clip(q[:, 3] / np.median(q[use, 3]), *BOUNDS_W)
        P.prof = P.fit_profile(q, use, own_bin); m0, m1, dm1 = P.prof.moments(sigma)
        x0 = -m1 / dm1; h = m0 / light                     # the profile's centre lies at x0; moving the bins there puts it at 0
        q[:, 1] += x0 * q[:, 3]; q[:, 0] *= h; P.prof = Profile(P.prof.coef / h, P.prof.xmax)
        if abs(x0) < 1e-12:
            break


# -------------------------------------------------------------------------------------------------------------- fits
def fit_bins(img: np.ndarray, geom: streak.StreakGeometry, *, mode: str = "area", gain: float = 6.0, read_noise_e: float = 8.7,
             s_range: tuple[float, float] | None = None, half_width: float = 12.0,
             start: streak.BinFits | None = None, w_start: float = 1.0, mu_shift: float | np.ndarray = 0.0) -> tuple[streak.BinFits, Profile, dict]:
    """Fit of all 1-px bins of the band, on the frozen fit's bins (integer edges in the along-track coordinate).

    `start` is the Gaussian first pass on the same bins (computed with the frozen `fit_bins_gaussian` if not given).
    `w_start` and `mu_shift` change the start values; they exist to test that the result does not depend on them.
    Two rounds of (profile step, bin step). For "lin" and "area" the bins are then solved once more with the pixels shared
    between neighbours, on that profile; bins fitted poorly on their own (stars) stay out of it and keep their own result.
    Returns the fits (NaN where a bin has too few pixels, no light or did not converge), the profile and a report of the solver.
    A bin that ends at one of its limits (`info["at_limit"]`, one flag per bin; nearly always the stretch, under a star) is
    returned like any other, as by the frozen fit, but its centre is usually wrong by more than 0.5 px."""
    t0 = time.time()
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}")
    if start is None:
        start = streak.fit_bins_gaussian(img, geom, half_width=half_width, gain=gain, read_noise_e=read_noise_e, s_range=s_range)
    s, p, fi = streak.band_coords(img.shape, geom, half_width); v = img.ravel()[fi].astype(float)
    lo, hi = s_range if s_range is not None else (s.min(), s.max())
    edges = np.arange(np.floor(lo), hi, 1.0); n = len(edges) - 1; centres = 0.5 * (edges[1:] + edges[:-1])
    assert n == len(start.s) and np.allclose(centres, start.s), "start values are on other bins"
    inside = (s >= edges[0]) & (s < edges[-1]); s, p, v = s[inside], p[inside], v[inside]      # the pixels of the frozen fit's bins
    Fh = bin_weights(s, edges, geom.u, "hard"); kb = Fh.indices                                   # each pixel's own bin
    ok = np.isfinite(start.mu) & np.isfinite(start.amp) & np.isfinite(start.bkg) & np.isfinite(start.width) & (start.amp > 0)
    # the first pass locks onto a bright star in some bins (heights of 1e5 DN at the band's edge); such bins would decide the
    # first profile on their own. A bin is used as a start only if its first pass looks like the streak's other bins.
    med = lambda a: float(np.median(a[ok])); k_line, b_line = streak_line(centres[ok], start.mu[ok]); mid = b_line + k_line * centres
    ok &= (start.amp < 5 * med(start.amp)) & (start.amp > 0.2 * med(start.amp)) & (np.abs(start.mu - mid) < 3.0) \
        & (start.width < 2 * med(start.width)) & (start.width > 0.5 * med(start.width))
    fill = lambda a: np.interp(centres, centres[ok], a[ok])          # for the centre: relative to the line
    g_amp, g_mu, g_bkg, g_sig = fill(start.amp), mid + fill(start.mu - mid), fill(start.bkg), fill(start.width)
    # stars: pixels far above the first pass, away from the streak's core; taken out once and for all
    first = g_amp[kb] * np.exp(-0.5 * ((p - g_mu[kb]) / g_sig[kb]) ** 2) + g_bkg[kb]
    star = (np.abs(p - g_mu[kb]) > STAR_FROM) & (v - first > STAR_SIGMA * np.sqrt(np.maximum(first, 1.0) / gain + (read_noise_e / gain) ** 2))
    on = ~star; active = np.asarray(Fh.T @ on.astype(float)).ravel() >= MIN_PIXELS

    q = np.clip(np.stack([g_amp, g_mu + mu_shift, g_bkg, np.full(n, float(w_start))], 1), *limits(mid, half_width))   # the first pass allows more
    P = _Problem(p, v, Fh, gaussian_profile(float(np.median(start.width[ok])), min(PROFILE_XMAX, half_width - 1.0)), gain, read_noise_e, on, mid)
    P.set_noise(P.model(q)[0]); use = active & ok; sig0 = float(np.median(start.width[ok]))
    info = dict(mode=mode, bins=n, pixels=int(len(p)), star_pixels=int(star.sum()), active=int(active.sum()), first_pass_used=int(ok.sum())); its = 0

    def bin_step(q, tols):
        q, rep = _solve_separate(P, q, active, half_width, tols=tols); _solve_rest(P, Fh, q, rep, active, half_width)
        chi2 = rep["cost"] / np.maximum(P.npix - 4.0, 1.0)
        light = q[:, 0] * q[:, 3] / np.median((q[:, 0] * q[:, 3])[active]); bright = light > FAINT
        plain = (chi2 < CHI2_BAD * max(1.0, np.median(chi2[active]))) & bright & (light < GLARE) \
            & (P.npix > COVERED * np.median(P.npix[active])) & (np.abs(q[:, 1] - mid) < 3.0)
        return q, rep, chi2, rep["done"] & ~rep["held"].any(1) & plain, bright      # the fourth: bins that may enter the profile

    # the first pass comes from a solver that stops early, with other last digits on every machine: bring each bin to its
    # minimum on the Gaussian profile first, so that the first profile does not inherit them
    q, rep, chi2, use, bright = bin_step(q, (1e-6, STEP_TOL)); its += rep["iterations"]; use &= ok
    sig0 *= float(np.median(q[use, 3]))                    # the window of the conventions, from the solved bins for the same reason
    for rnd in range(ROUNDS):
        if use.sum() < 50:
            raise RuntimeError(f"only {int(use.sum())} bins fit for a profile in round {rnd + 1}")
        _conventions(P, q, use, sig0, kb); q, rep, chi2, use, bright = bin_step(q, (1e-6, STEP_TOL, STEP_TOL)); its += rep["iterations"]
    good = rep["done"] & bright                            # beyond the streak's ends, or wiped out by a star: any centre fits
    info.update(iterations=its, at_limit=good & rep["held"].any(1), faint=int((active & ~bright).sum()), in_profile=int(use.sum()), converged=int(good.sum()), held=int((good & rep["held"].any(1)).sum()))
    N, npix = rep["N"], P.npix
    if mode != "hard":
        F = bin_weights(s, edges, geom.u, mode); whole = np.asarray(F.sum(1)).ravel() > 1.0 - 1e-9
        on_j = on & whole & (np.asarray(F[:, ~use].sum(1)).ravel() < 0.5)          # pixels that mostly belong to bins solved jointly
        free = use & (np.asarray(F.T @ on_j.astype(float)).ravel() >= MIN_PIXELS)
        PJ = _Problem(p, v, F, P.prof, gain, read_noise_e, on_j, mid); PJ.sig = P.sig      # the profile of the separate solution is kept
        qj, rj = _solve_joint(PJ, q, free, half_width); ok_j = bool(rj["ok"]); solved = rj["free"]
        info.update(joint_iterations=rj["iterations"], joint_ok=ok_j, joint_bins=int(solved.sum()), joint_taken_out=int(rj["taken_out"].sum()), joint_last_step=rj["last"])
        if ok_j:
            q = np.where(solved[:, None], qj, q); nj = PJ.npix; chi2 = np.where(solved, rj["cost"] / np.maximum(nj - 4.0, 1.0), chi2)
            N = rj["N"]; npix = np.where(solved, nj, npix); P = PJ; good = good & ~rj["taken_out"]
        else:
            good = good & ~free                            # the joint solution was not reached: those bins are missing
    nan = lambda a: np.where(good, a, np.nan)
    fits_ = streak.BinFits(centres, nan(q[:, 1]), _centre_error(N, chi2, good), nan(q[:, 0]), nan(q[:, 3]), nan(q[:, 2]), nan(chi2), npix)
    info.update(seconds=time.time() - t0, missing=int((active & bright & ~good).sum()))
    return fits_, P.prof, info


LIT_MARGIN = 60.0            # px: bins kept beyond each end of the lit part, as in the validation


def extract(img: np.ndarray, mask: np.ndarray, *, mode: str = "area", gain: float = 6.0, read_noise_e: float = 8.7):
    """Counterpart of `streak.extract`: the same line (mask geometry, refined), then the fit of this module on the lit part of
    the line (longest run with streak light in the first pass, `quality.lit_window`) and LIT_MARGIN px on either side. The
    fit compares bins with the median bin, so it needs most of its bins to hold the streak.
    Two limits: a line with less than about 10% of its length lit, or a peak below about 10 times the pixel noise, can return
    dark bins as finite centres; and a dark gap costs everything on its shorter side, because only the longest run is kept."""
    from . import quality
    geom = streak.refine_geometry(img, streak.geometry_from_mask(mask), gain=gain, read_noise_e=read_noise_e)
    first = streak.fit_bins_gaussian(img, geom, gain=gain, read_noise_e=read_noise_e); win = quality.lit_window(first.s, first.amp)
    keep = np.ones(len(first.s), bool) if win is None else (first.s >= win[0] - LIT_MARGIN) & (first.s <= win[1] + LIT_MARGIN)
    first = streak.BinFits(*(getattr(first, k)[keep] for k in streak.BinFits.__dataclass_fields__))
    # bin edges are integers: from the first kept bin's lower edge to the last one's upper edge
    fits_, prof, info = fit_bins(img, geom, mode=mode, gain=gain, read_noise_e=read_noise_e, start=first, s_range=(first.s[0] - 0.5, first.s[-1] + 0.75))
    return geom, fits_, prof, info
