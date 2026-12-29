"""Own-bins fit (docs/spec_own_bins_validation.md): every bin with enough pixels is solved, the known wobble comes back, and the
last digits of the image do not matter. With the Gauss-Newton solver of 2026-12-28 the first test loses 9 bins."""
import numpy as np

from trailseer import streak, streakfit


def _streak(angle: float = 30.0, sigma: float = 0.8, seed: int = 1):
    """Straight streak with a changing width and a 0.3 px sinusoidal wobble, Poisson and read noise."""
    a = np.radians(angle); g = streak.StreakGeometry(np.array([500., 60.]), np.array([np.cos(a), np.sin(a)]), np.array([-np.sin(a), np.cos(a)])); rng = np.random.default_rng(seed)
    Y, X = np.mgrid[0:120, 0:1000]; s = (X - 500) * g.u[0] + (Y - 60) * g.u[1]; p = (X - 500) * g.n[0] + (Y - 60) * g.n[1]
    w = sigma * (1 + 0.25 * np.sin(2 * np.pi * s / 70)); x = (p - _wobble(s)) / w
    m = 1300 * (0.85 * np.exp(-0.5 * x ** 2) + 0.15 * (1 + (x / 1.6) ** 2) ** -2.5) + 1375
    return (rng.poisson(m * 6) + rng.normal(0, 8.7, m.shape)) / 6, g


def _wobble(s):
    return 0.3 * np.sin(2 * np.pi * s / 90)


def _fit(img, g):
    return streakfit.fit_bins(img, g, mode="hard", s_range=(-450, 450))


def test_no_bin_is_lost_and_the_wobble_returns():
    b, _, info = _fit(*_streak()); ok = np.isfinite(b.mu) & (np.abs(b.s) < 100)
    assert info["missing"] == 0
    assert np.std(b.mu[ok] - _wobble(b.s[ok])) < 0.05


def test_the_last_digit_does_not_matter():
    img, g = _streak(); a = _fit(img, g)[0].mu; b = _fit(img + 1e-9 * np.random.default_rng(1).normal(size=img.shape), g)[0].mu
    assert np.array_equal(np.isfinite(a), np.isfinite(b)) and np.nanmax(np.abs(a - b)) < 1e-5
