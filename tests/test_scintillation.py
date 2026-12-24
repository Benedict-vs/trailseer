import numpy as np
from trailseer.scintillation import LayerFlux, intensity_spectrum


def test_large_aperture_variance():
    """sigma_I^2 -> 17.34 D^(-7/3) z^2 J for D >> Fresnel scale (Roddier 1981); convergence is slow (0.92 at 1.2 m)."""
    z = 1e4
    ratio = [LayerFlux(z, D).variance() / (17.34 * D ** (-7 / 3) * z ** 2) for D in (1.2, 12.0)]
    assert 0.90 < ratio[0] < 0.95 and 0.95 < ratio[1] < 1.0


def test_point_aperture_variance():
    """sigma_I^2 = 19.12 lam^(-7/6) z^(5/6) J for a point receiver (Roddier 1981)."""
    lam, z = 600e-9, 1e4
    k = np.logspace(-3, 3, 400000)
    v = np.trapezoid(2 * np.pi * k * intensity_spectrum(k, z, 1e-5, lam=lam), k)
    assert np.isclose(v / (19.12 * lam ** (-7 / 6) * z ** (5 / 6)), 1.0, rtol=0.02)


def test_achromatic_and_z2():
    a, b, c = LayerFlux(1e4, 1.2, lam=500e-9), LayerFlux(1e4, 1.2, lam=800e-9), LayerFlux(5e3, 1.2, lam=500e-9)
    assert np.isclose(a.variance(), b.variance(), rtol=0.05)
    assert np.isclose(a.variance() / c.variance(), 4.0, rtol=0.05)


def test_low_frequency_plateau_scales_inversely_with_speed():
    """Below the knee P is proportional to 1/V: a faster sweep gives LESS low-frequency flicker (tilt with an f^-2 spectrum gives more)."""
    L = LayerFlux(1.5e4, 1.2446, 0.47)
    f = np.array([5.0, 10.0])
    assert np.allclose(np.log(L(f, 130.0) / L(f, 100.0)) / np.log(1.3), -1.0, atol=0.05)


def test_streak_kernel_against_wave_optics():
    """Static air: light per streak length / light into the aperture = 0.42 +- 0.03 at k = 0.15-0.45 /m (wave-optics run, L0 = 8 m)."""
    from trailseer.scintillation import streak_flux_psd
    D, e, z, V = 1.2446, 0.47, 1e4, 100.0
    f = np.arange(15.0, 45.1, 2.5)
    one = np.ones(1)
    s = streak_flux_psd(f, V * one, V * one, one, z * one, one, D, e, 8.0)
    a = streak_flux_psd(f, V * one, 1e12 * one, one, z * one, one, D, e, 8.0)      # beam -> infinity removes the cancellation
    assert 0.36 < s.mean() / a.mean() < 0.50
    assert np.isclose(streak_flux_psd(f, V * one, 1e12 * one, one, z * one, one, D, e).mean() / LayerFlux(z, D, e)(f, V).mean(), 1.0, rtol=0.05)
