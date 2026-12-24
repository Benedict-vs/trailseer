# Validation of a faster position fit (specification, 2026-12-24; written before any run)

## Why
`scripts/ztf_shape_fit.py` contains a linearised version of the frozen per-bin template fit. On 186 real sections it gave the same
wobble power as the cached frozen analysis (0.98–0.99 at 15–150 Hz) with a 23% lower noise floor. That shows the two agree. It does
not show that either is right, and a lower floor with unchanged low-frequency power is also what shrinkage towards the smoothed start
values would look like. The fit is therefore tested against known answers here, on the same images as the frozen fit.

**Use if it passes:** new data only. No published number is recomputed.

## The fits compared
- **Frozen:** `streak.extract(method="template")`: Gaussian fit per 1-px bin, then twice (stack the template, fit amplitude, position,
  background and width per bin with `scipy.optimize.least_squares`, weights from the measured pixel values, ±12 px).
- **Linear, one step** (as measured on 2026-12-24): frozen Gaussian fits; template stacked once; start values = Gaussian positions
  (5σ outliers replaced, smoothed with σ = 2 bins) and amplitudes (15-bin median, σ = 3 bins); one weighted linear step for
  amplitude, position, background and width; weights from the smooth model; ±8 px; template smoothed by 0.35 px for its derivative.
- **Linear, two steps:** the same, followed by a second step that starts from the first step's own per-bin result. It no longer
  depends on the smoothing.
- Bins without enough pixels are returned as missing, never as the start value. Both fits use the same geometry, bins, lit window,
  40-bin trim and outlier rule (`streak.centroid_series`).

## Test A: known wobble on real images
About 32 Starlink 2022 sections, evenly spread over the angle between streak and pixel rows. A synthetic streak with the real
streak's template, brightness and direction is added 45 or 80 px beside it (window clipped to the image), with its own shot noise.
It carries, at the same time:
1. **Swept wobble:** Gaussian series with the swept-tilt spectrum of the pass, level matched to the real streak at 15–45 Hz, blurred
   by the image's crossing time. Amplitude ×1; for the linear fits also ×2 and ×4.
2. **White jitter:** an independent shift of 0.03 px rms per 1-px step (about 1.3e-6 arcsec²/Hz, the size of the real extra floor),
   on a grid with a random offset to the fit's bins. It tests the response up to the Nyquist frequency.
3. **Changing shape:** lean (third-derivative term) and width (second-derivative term) of the profile, as Gaussian series with the
   spectra measured on real streaks (real minus synthetic, `data/ztf/shape_fit.log`). These do not move the centre of light.

**Truth** = centre of light of the injected profile, averaged over each bin.
**Measures**, by cross-spectrum with the truth (0.2 s Welch segments), in bands 5–15, 15–45, 45–90, 90–150, 150–300 Hz and
300 Hz–0.9 Nyquist: gain = Re(cross) / truth power; incoherent power = fit power − |cross|² / truth power.

## Test B: speckle streaks on the pixel grid
Wave-optics streaks of `scripts/sim_streak_pixels.py` (10 km layer swept at 100 m/s plus a ground layer; image shape changes by
itself), 12 realisations, each seen by the pixel grid at 3°, 15° and 45°, with photon and read noise. The model that makes the
streak is not the fit's model. Truth = centre of light of the noise-free fine-grid streak in each bin. Same measures.

## Criteria (fixed)
| | Criterion |
|---|---|
| K1 signal | Test A, ×1: median gain within 0.97–1.03 in each band from 15 to 150 Hz, and within ±0.02 of the frozen fit |
| K2 no shrinkage | Test A, ×1: median gain within 0.95–1.05 in 150–300 Hz and 300 Hz–0.9 Nyquist, and within ±0.03 of the frozen fit |
| K3 linearity | Test A: median gain at ×2 and ×4 within ±0.03 of the gain at ×1, 15–150 Hz |
| K4 noise | Test A, ×1: median incoherent power not above the frozen fit's in 300 Hz–0.9 Nyquist, and not more than 5% above it in any band from 15 to 150 Hz |
| K5 speckle | Test B: median gain within ±0.03 of the frozen fit's in each band from 15 to 150 Hz, at each angle |
| K6 missing bins | fewer than 0.5% of the bins in the lit window missing |

- **Choice:** the two-step fit is adopted if it meets K1–K6. If it does not and the one-step fit does, the one-step fit is adopted.
  Otherwise neither.
- If the *frozen* fit itself misses 0.97–1.03 in K1, that is reported; it does not count against the linear fit, which is then
  judged on the comparison with the frozen fit only.
- Reported without a criterion: both fits' gains against the truth in Test B, and Test A split by angle, brightness and blur.

Code: `scripts/ztf_fit_validation.py` → `data/ztf/fit_validation.log`, `data/ztf/fit_validation.pkl`.

## Amendment 1 (2026-12-24, after smoke runs of the test harness on single sections, before the full run)
The smoke runs exposed three faults of the test itself. Criteria K1–K6 are unchanged.
1. **Truth per bin.** At small angles all pixels of a bin lie at nearly one along-track position, up to 0.5 px from the bin's
   centre. A truth averaged uniformly over the bin then misplaces the fast jitter by up to one bin: the gain above 300 Hz came out
   negative for every fit alike, and normal (0.96–1.2) in an isolated test on a clean synthetic streak. The truth is now averaged over
   the bin's own pixels with the fit's sensitivity weights (T'² / variance). Same in Test B, where the centre of light is first averaged
   over one pixel length.
2. **Shape modes** are tapered to |x| < 6 px and made exactly neutral in light and centre of light. Their raw first moments were
   already below 0.004 px.
3. **Reference fit.** The literal `streak.extract` stacks its template from every bin on the line, including bins without streak
   light. In the smoke section, where the injected streak lit only 1543 of 3080 bins, its gain was 0.57–0.75; restricted to the lit
   window 0.82–0.93 (one section, old truth). On real streaks the linear fit and the cached frozen analysis agree at all angles
   (power ratio 0.96–1.01, `data/ztf/shape_fit.pkl`). **The reference for K1, K2 and K4 is therefore the frozen algorithm on the lit
   window.** The literal `extract` is run and reported as well; a deficit there is a finding about partly lit lines, not a criterion.
