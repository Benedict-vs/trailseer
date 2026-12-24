"""Would a stricter fit, chosen by fit quality or by brightness, change the wobble? Four example streaks (profile_examples.pkl):
bins failing a criterion are replaced by interpolation between accepted neighbours; the 25 Hz amplitude is recomputed."""
import pickle, sys
from pathlib import Path
import numpy as np
from scipy.ndimage import median_filter
ROOT = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_flicker_extract as FE  # noqa: E402
from trailseer import spectra  # noqa: E402
T = {}
for o in pickle.load(open(ROOT / "data/ztf/profile_examples.pkl", "rb")):
    F = o["fit"]; mu = np.interp(F["s"], F["s"][np.isfinite(F["mu"])], F["mu"][np.isfinite(F["mu"])]) * 1.012; t = np.arange(len(mu)) * o["dt"]
    fx = F["amp"] * F["width"]; fx = fx / median_filter(fx, 201) - 1; c, w = F["chi2"], F["width"] / median_filter(F["width"], 201) - 1; q = lambda x, f: np.nanquantile(x, f)
    H = lambda f: spectra.transfer_along_track(f, o["dt"], o["sigma_px"])
    def amp(ok, lo=15, hi=45):
        y = np.interp(t, t[ok], FE.clip(mu)[0][ok]); f, P, _ = FE.psd(spectra.detrend_poly(t, y, 3), o["dt"], .2); m = (f >= lo) & (f <= hi); fn = .5 / o["dt"]; W = np.median(P[(f > .6 * fn) & (f < .95 * fn)])
        return np.mean((P[m] - W) / H(f[m]) * (f[m] / 25) ** 2)
    a0 = amp(np.isfinite(mu)); r = {}
    for lab, ok in (("drop the 10% worst fits", c <= q(c, .9)), ("drop the 30% worst fits", c <= q(c, .7)), ("drop brightness changes beyond the middle 70%", (fx > q(fx, .15)) & (fx < q(fx, .85))), ("keep only the brighter half", fx > q(fx, .5)), ("keep only the fainter half", fx < q(fx, .5)), ("drop the 30% most unusual widths", np.abs(w) <= q(np.abs(w), .7)),
                    ("(for scale) drop 30% at random", np.random.default_rng(1).random(len(mu)) > .3), ("(for scale) drop 50% at random", np.random.default_rng(2).random(len(mu)) > .5)):
        T.setdefault(lab, []).append(amp(ok) / a0)
for l, v in T.items(): print(f"{l:46s}: wobble power x " + "  ".join(f"{x:.2f}" for x in v) + f"   mean {np.mean(v):.2f}")
