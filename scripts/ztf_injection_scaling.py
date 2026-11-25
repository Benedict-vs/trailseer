"""Injection-recovery: can the frozen pipeline (trailseer.pipeline) see a 1.47x change in layer speed?

Run from the repo root:  python -u scripts/ztf_injection_scaling.py
Single-layer frozen-flow wobble (LayerShape, same C_n^2 normalisation) at V = 150 and 220 m/s, injected as a
synthetic streak with the real profile, sky and noise of the reference frame 20191214 c14 q1; 4 seeds each.
Result (2026-11-25): recovered V ratio 1.44 (injected 1.47), per-frame scatter ~0.04 dex; median-frequency
ratio 1.20. Real stitched LOW/HIGH passes show 1.00, so their null is not a pipeline blind spot.
"""
import sys, pickle, warnings
sys.path.insert(0, "src")
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from trailseer import pipeline, spectra, streak, ztf
B = "data/ztf/20191214_f420_c14_q1/ztf_20191214545683_000420_zg_c14_o_q1_"
RATE = 0.712 * 3600
GRID = np.linspace(0.8, 3.4, 131)
F = np.geomspace(5, 400, 40)

def gp_series(n, dt, psd_fn, rng):
    f = np.fft.rfftfreq(n, dt); S = np.zeros_like(f); S[1:] = psd_fn(f[1:])
    X = np.sqrt(S * n / (2 * dt)) * (rng.normal(size=len(f)) + 1j * rng.normal(size=len(f))) / np.sqrt(2); X[0] = 0
    return np.fft.irfft(X, n)

def run(args):
    V, seed = args
    warnings.simplefilter("ignore")
    img = fits.getdata(B + "sciimg.fits").astype(float); msk = fits.getdata(B + "mskimg.fits")
    dt = ztf.ZTF_PIXSCALE / RATE
    geom, ft, tpl = streak.extract(img, msk, method="template")
    sig_px = float(np.nanmedian(streak.fit_bins_gaussian(img, geom).width))
    shape = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
    fs_real = pickle.load(open("data/ztf/20191214_f420_c14_q1/framespectrum.pkl", "rb"))
    P20 = np.interp(20, fs_real.f, fs_real.P)
    k = P20 / shape(np.array([20.0]), 150.0)[0]          # same amplitude normalisation for both V (atmosphere: same Cn2)
    rng = np.random.default_rng(seed)
    s_grid = np.arange(-2300, 2300, 0.25)
    w = gp_series(len(s_grid), 0.25 * dt, lambda f: k * shape(f, V), rng)
    w = gaussian_filter1d(w, sig_px / 0.25)
    inj = streak.synthetic_straight_streak(img.shape, geom, tpl.p, tpl.T * np.nanmedian(ft.amp), sky=float(np.nanmedian(ft.bkg)),
                                           gain=6.0, read_noise_e=8.7, rng=rng, wobble_s=s_grid, wobble_px=w / ztf.ZTF_PIXSCALE)
    fs = pipeline.analyse_frame(inj, msk, RATE, seed=seed)
    nll, _ = pipeline.one_layer_profile(fs, shape, GRID)
    lv = pipeline.logV_interval(GRID, nll)[0]
    p = np.interp(F, fs.f[fs.keep], (fs.P - fs.P_ctrl_t)[fs.keep]); c = np.cumsum(p * np.gradient(F))
    return V, seed, 10 ** lv, float(np.interp(0.5, c / c[-1], F))

if __name__ == "__main__":
    jobs = [(V, s) for V in (150.0, 220.0) for s in (1, 2, 3, 4)]
    with ProcessPoolExecutor(8) as ex:
        out = list(ex.map(run, jobs))
    for V, s, v, fm in out:
        print(f"inject V={V:5.0f} seed {s}: recovered 1-layer V = {v:6.1f}  f_med = {fm:5.1f} Hz")
    for V in (150.0, 220.0):
        r = [o for o in out if o[0] == V]
        print(f"V={V:.0f}: median recovered V {np.median([o[2] for o in r]):.0f}, f_med {np.median([o[3] for o in r]):.1f} Hz")
    a = [o for o in out if o[0] == 150.0]; b = [o for o in out if o[0] == 220.0]
    print(f"recovered ratio V: {np.median([o[2] for o in b]) / np.median([o[2] for o in a]):.2f}; f_med ratio "
          f"{np.median([o[3] for o in b]) / np.median([o[3] for o in a]):.2f}  (injected 1.47; real data LOW/HIGH: f_med 1.00)")
