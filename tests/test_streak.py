"""Extraction recovers an injected cross-track wobble and stays flat on a straight streak."""
import numpy as np
import pytest

from trailseer.streak import StreakGeometry, extract, centroid_series


def _render(wobble_px, angle_deg=-46.6, shape=(600, 600), amp=8000.0, sigma=1.35, sky=1000.0, seed=0):
    rng = np.random.default_rng(seed)
    a = np.radians(angle_deg)
    u = np.array([np.cos(a), np.sin(a)]); n = np.array([-u[1], u[0]])
    c = np.array([shape[1] / 2, shape[0] / 2])
    Y, X = np.mgrid[0:shape[0], 0:shape[1]]
    s = (X - c[0]) * u[0] + (Y - c[1]) * u[1]
    p = (X - c[0]) * n[0] + (Y - c[1]) * n[1]
    img = np.zeros(shape)
    for ox in (np.arange(4) + 0.5) / 4 - 0.5:          # pixel integration by 4x4 subsampling
        for oy in (np.arange(4) + 0.5) / 4 - 0.5:
            pp = p + ox * n[0] + oy * n[1] - wobble_px(s + ox * u[0] + oy * u[1])
            img += amp * np.exp(-0.5 * (pp / sigma) ** 2) / 16
    mask = (np.abs(p) < 6).astype(np.int32)            # bit 0 = track
    noisy = rng.poisson((img + sky) * 6.0) / 6.0
    return noisy, mask


@pytest.mark.parametrize("method", ["gaussian", "template"])
def test_recovers_sinusoid(method):
    period_px, A = 50.0, 0.3
    img, mask = _render(lambda s: A * np.sin(2 * np.pi * s / period_px))
    geom, f, _ = extract(img, mask, method=method)
    ts = centroid_series(f, pixscale=1.0, rate_arcsec_s=1.0, trim=20)
    y = ts["mu"] - np.polyval(np.polyfit(ts["s"], ts["mu"], 1), ts["s"])
    # project onto the injected sinusoid (sign of s may flip with orientation)
    basis = np.vstack([np.sin(2 * np.pi * ts["s"] / period_px), np.cos(2 * np.pi * ts["s"] / period_px)])
    coef = np.linalg.lstsq(basis.T, y, rcond=None)[0]
    assert np.hypot(*coef) == pytest.approx(A, rel=0.05)


def test_straight_streak_is_flat():
    img, mask = _render(lambda s: 0.0 * s)
    _, f, _ = extract(img, mask, method="template")
    ts = centroid_series(f, pixscale=1.0, rate_arcsec_s=1.0, trim=20)
    y = ts["mu"] - np.polyval(np.polyfit(ts["s"], ts["mu"], 1), ts["s"])
    assert y.std() < 0.02
