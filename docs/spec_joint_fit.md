# A streak fit that models every pixel (specification, 2026-12-28; written before any candidate was run)

## Why
The frozen fit (`streak.extract`) has three weaknesses, found on 2026-12-28 on one seen quadrant
(`scripts/ztf_machine_check.py`, `scripts/ztf_fit_walkthrough.py`):

1. **Its result is not unique.** The stacked profile is a median in 0.05-px steps fed through an interpolating spline. Its noise
   gives the per-bin cost about ten separate dips along the stretch. The solver stops in one of them, and the last digits of the
   arithmetic decide which. Two machines differ by more than 0.01 px in 12% of the bins.
2. **Each pixel is given whole to the bin that holds its centre.** At a streak angle of 69° a pixel is 1.29 px long along the streak
   and only 77% of its area lies in its own bin. The along-track position of a bin's data therefore wanders by up to 0.5 px in a
   pattern that repeats with the pixel grid. The validation of 12-24 had to define its truth at the pixels' own positions for this
   reason (amendment 1 there).
3. **It never checks how a fit ended**, and 27% of the fits stop at the evaluation limit.

Benedict asked (2026-12-28) for the form that models every pixel, for a fast implementation, and for its effect on the wobble and
brightness spectra. This file fixes what is compared, how, and what a candidate must achieve, before any candidate is run.

**Data:** seen quadrants and simulated streaks only. No candidate is run on an image of the eight wind-sign nights, not even for
timing. **Use if a candidate passes:** Benedict decides. Using it in the wind-sign test changes the registered chain and needs a
dated note before the run, plus both rehearsals again.

## The fits compared
- **F0, frozen:** `streak.extract(method="template")`, on the lit window (the reference of 12-24).
- **F1, smoothed profile:** the frozen two rounds with the stacked profile smoothed (Savitzky-Golay, 21 points of 0.05 px, cubic).
  Measured separately on 2026-12-28 with the harness of 12-24.
- **J, the new fit** (new module, the frozen code is not edited). One model for all pixels of the band:

      value_i  =  sum over bins k of  F_ik · [ A_k · T((p_i − μ_k) / w_k) + B_k ]

  with the same four numbers per 1-px bin as the frozen fit (scale A, centre μ, background B, stretch w), and:
  - **Profile T:** a least-squares cubic spline on fixed knots, fitted directly to the shifted and scaled pixels with outliers
    down-weighted. It has no hard steps, it is smooth, and it ends at zero with zero slope.
  - **Weights** from the model's own prediction (Poisson + read noise), not from the measured pixel values.
  - **Solver:** damped Gauss-Newton with analytic derivatives on the banded normal equations, iterated until the step is below
    10⁻⁸ px. Bins that do not converge are returned as missing.
  - **Start:** the Gaussian first pass, stretch 1. Two rounds of (stack, fit), as in the frozen fit.
  - Three choices of the weights F, which is the only difference between them:
    - **J-hard:** F = 1 for the bin that holds the pixel's centre (the frozen assignment). Isolates profile and solver.
    - **J-lin:** linear weights to the two nearest bin centres at the pixel's own along-track position.
    - **J-area:** F_ik = share of the pixel's area that lies in bin k (the pixel's footprint along the streak is a trapezoid set by the
      streak angle). This is the pixel-integrated model for a streak described bin by bin.
  The cross-track pixel shape stays in the stacked profile, as now. The error of that separation is of second order, because the
  second moments of a square pixel are the same in every direction.

## Tests
Both tests of `docs/spec_fit_validation.md` are reused (`scripts/ztf_fit_validation.py`: generators, shape modes, `measures`), with
three changes that the question requires:

- **Injection in Test A:** each injected pixel is displaced by the wobble averaged over the pixel's own footprint along the streak,
  not by the wobble at its centre. The 12-24 injection treated a pixel as a point along the streak, which is the frozen fit's own
  assumption and cannot judge it. Amplitudes ×1, ×2 and ×4 for every fit, the frozen one included (the gap noted on 12-24).
- **Two truths, both reported.** *Bin truth:* the centre of light averaged over each 1-px stretch of track. It does not depend on
  any fit and is the series the spectrum assumes. *Harness truth:* as on 12-24, at the pixels' own positions with the fit's
  sensitivity weights (for the J fits with their weights F).
- **Lit window** from the Gaussian first pass, the same for all fits.

Test A: about 19 seen Starlink 2022 sections spread over the streak angle. Test B: 9 wave-optics streaks, each at 3°, 15° and 45°.
The slow part (injection, frozen fits, truths) is computed once and stored; each candidate then costs only its own fit.

**Measures**, per band 5–15, 15–45, 45–90, 90–150, 150–300 Hz and 300 Hz–0.9 Nyquist, by cross-spectrum with the truth (0.2-s
Welch segments): gain = Re(cross) / truth power; phase of the cross-spectrum, quoted as a time offset in bins; incoherent power =
fit power − |cross|² / truth power; noise at equal response = incoherent power / gain².

## Criteria (fixed)
The reference is F0 on the lit window. "SD" is the bootstrap standard deviation of a median over sections or streaks.

| | Criterion |
|---|---|
| K1 signal | Test A ×1, bin truth: median gain within 0.97–1.03 in each band from 5 to 150 Hz |
| K2 no shrinkage | Test A ×1, bin truth: median gain within 0.95–1.05 at 150–300 Hz; above 300 Hz the gain is reported, and it must not be lower than the frozen fit's |
| K3 linearity | Test A: median gain at ×2 and ×4 within ±0.03 of the gain at ×1, in each band from 5 to 150 Hz |
| K4 noise | Tests A and B: noise at equal response not above the frozen fit's by more than 2 SD in any band from 5 to 150 Hz |
| K5 speckle streaks | Test B, bin truth: median gain within ±0.03 of the frozen fit's in each band from 5 to 150 Hz, at each angle |
| K6 missing bins | fewer than 0.5% of the bins in the lit window missing (not converged or too few pixels) |
| K7 timing | Tests A and B, bin truth: median time offset within ±0.05 bin in each band from 5 to 150 Hz, at each angle group |
| K8 one answer | on the seen quadrant of the walk-through: (a) image changed by 10⁻⁹ DN, (b) start values changed (stretch 0.9 and 1.1, centre ±0.05 px), (c) laptop against server: in each case at least 99.5% of the bins agree to 10⁻⁶ px and none differs by more than 10⁻³ px |
| K9 pixel-grid lines | control streak (straight, no wobble) of each Test A section: power at the predicted pixel-grid frequencies relative to the neighbouring bins not above the frozen fit's by more than 2 SD |

If the frozen fit itself misses K1, K2, K3 or K7 against the bin truth, that is reported as a finding about the frozen fit. It does
not excuse a candidate.

**Choice (fixed):**
1. A candidate can be adopted only if it meets K1–K9.
2. Among those, the simplest is recommended: J-hard before J-lin before J-area. A less simple one replaces it only if it is better
   by more than 2 SD in at least one of (noise at equal response at 5–90 Hz in Test B; pixel-grid lines; gain or time offset against
   the bin truth at 5–150 Hz) and worse by more than 2 SD in none.
3. If no J fit meets K1–K9, or none beats F1 by more than 2 SD in noise at equal response at 5–90 Hz in Test B or in K8, the
   smoothed profile F1 is what I recommend, and the reason is stated.

**Not criteria:** the wind-sign numbers m and G, and any other science result. The rehearsals on the seen samples are run once,
with the fit chosen by the rule above, after the criteria are met.

## What is reported besides the criteria
- **Response and noise colour.** A fit in which neighbouring bins share pixels changes the response and the noise spectrum at high
  frequencies by construction. The response is measured with the white jitter of Test A and the floor with the control streak,
  before any real spectra are compared. `quality.white_level`, the S/N cut and `spectra.transfer_along_track` assume independent
  bins; how many usable flags change on the seen confirmation sample is counted.
- **Wobble spectrum on seen quadrants:** band powers of each candidate against the frozen fit, after its measured response.
- **Brightness:** the test's brightness series is an aperture sum (`ztf_flicker_extract2.py`) and is not changed here. The fit's own
  light per unit length (A · w) is compared with it as a spectrum and by coherence, as information only.
- **Speed** per quadrant, and how each fit ended.

Code: `src/trailseer/streakfit.py` (the fit), `scripts/ztf_joint_fit_validation.py` (prepare, evaluate).

## Amendment 1 (2026-12-28, after development on the walk-through quadrant, before any fit was evaluated on the validation set)
The J fit was developed on the one seen quadrant of the walk-through (20220920516458_STARLINK-4349), which is also the quadrant
of K8. Nothing below uses the validation set. K1–K9 and the choice rule are unchanged.

**How J is built now** (`src/trailseer/streakfit.py`; where it differs from the text above):
- **Profile:** a cubic spline on fixed knots, fitted by least squares to the same pixels, with the same weights and the same model
  as the bins, together with the bins' backgrounds. There is no separate robust reweighting. Instead, pixels more than 6σ above the
  Gaussian first pass and more than 4 px from its centre are taken out once, before the first step (stars beside the streak).
- **Conventions** for what the cost cannot see: first moment of the profile under a Gaussian window of the first pass's width is
  zero, its light under that window equals the Gaussian's own, median stretch is 1.
- **Solver, J-hard:** each bin on its own pixels, damped Gauss-Newton with one damping per bin; a parameter that reaches its limit
  is held there (this happens under stars, and the series' outlier rule then replaces the bin, as with the frozen fit).
- **Solver, J-lin and J-area:** the J-hard result first. Then the bins are solved together with the shared pixels, on the J-hard
  profile. Bins fitted poorly on their own (χ² per degree of freedom above 10, or a held parameter) stay out and keep their own
  result. Bins that do not settle to 10⁻⁷ px in the joint solve are returned as missing.
- **Two rounds** of (profile step, bin step), as specified.

**What the development showed about K8** (it is the criterion's own quadrant, so this is its result, stated before the rest is run):
- **K8(a), last digit:** met by all three J fits. Largest change 4 × 10⁻¹⁰ px (frozen fit: 12% of bins above 10⁻² px).
- **K8(b), start values:** **not met, and this design cannot meet it.** Moving all start centres by 0.05 px changes the result by
  about 10⁻³ px in the median. The reason: profile and bins are stepped in turn for two rounds, and further rounds keep changing
  the centres by about 10⁻³ px per round, falling by only a fifth per round. The bins' scale, stretch and background can imitate
  smooth changes of the profile, so the data hardly decide along those directions. Three ways to reach the common minimum were
  tried and failed: more rounds (too slow), extrapolating the profile over the rounds (unstable), and one Newton solution for
  profile and bins together (did not converge). The start values are the deterministic Gaussian first pass, which two machines
  reproduce to 10⁻⁹ px, so this does not make results differ between machines or runs. It does mean that the result is "the fit
  after two rounds from this first pass", as for the frozen fit, and not the minimum of a cost.
- **K8(c), laptop against server:** still to be run.
- **K6 on this quadrant:** missing bins 0.24% for J-hard, 1.5% for J-lin, 1.0% for J-area.

**Consequence for the choice rule, stated now:** K8(b) is left as written. By rule 1 no J fit can then be adopted under the rule,
and rule 3 points to the smoothed profile F1. F1 itself fails K8(a), the weaker property. I will report the rule's outcome and,
separately and marked as such, what the measurements say. The decision is Benedict's.

## Amendment 2 (2026-12-28, after a first evaluation attempt that failed on three sections; no result was looked at)
The first evaluation of J-hard and J-area raised an error on 3 of the 19 seen sections (A 09, A 11, A 17) and was stopped before
J-lin finished. Only the error messages and the count of evaluated streaks were read; the report was not run.

- **Cause:** in those sections the Gaussian first pass locks onto a bright star at the edge of the band in some bins (heights up
  to 176,000 DN, against about 1,000 DN for the streak). In the profile step a bin's weight grows with the square of its height,
  so these bins decided the first profile on their own, and every later step failed.
- **Change to J:** a bin's first pass is used as a start, and in the first profile step, only if it looks like the streak's other
  bins: height between 0.2 and 5 times the median, centre within 3 px of the median, width between 0.5 and 2 times the median.
  The other bins start from interpolated values and are fitted as before.
- Seen on the three sections after the change (J-area, amplitude ×0 and ×1): the fit runs; between 0.3% and 13% of the bins are
  returned as missing, most of them bins that the joint solve did not settle. K6 will show this.
- K1–K9 and the choice rule are unchanged. All fits are evaluated again from the start with this version.
