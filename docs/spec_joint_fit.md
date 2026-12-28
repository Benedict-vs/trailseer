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

## RESULT (2026-12-28; `data/reviews/joint_fit_2026-12-28/cases/report.log`, not in the repository)
19 seen sections (Test A, amplitudes ×0, ×1, ×2, ×4) and 27 wave-optics streaks (Test B). Fits: frozen, F1 (smoothed profile),
J-hard, J-lin, J-area. No error in any evaluation. Gains are against the bin truth.

**By the fixed rule: no J fit is adopted, and rule 3 points to the smoothed profile F1.** The frozen fit and F1 miss several of the
criteria as well, so the rule's outcome says little by itself. Criterion by criterion:

| | Frozen | F1 smoothed profile | J-hard | J-lin | J-area |
|---|---|---|---|---|---|
| K1 gain 5–150 Hz, Test A (0.97–1.03) | missed at 45–90 Hz: 0.947 ± 0.024 | missed: 0.943 ± 0.039 | missed: 0.950 ± 0.032 | missed | missed |
| K2 gain 150–300 Hz, Test A (0.95–1.05) | missed: 0.870 | missed: 0.898 | missed: 0.892 | missed: 1.10 ± 0.06 where the joint solve worked | missed: 1.08 ± 0.05 there |
| K3 linearity (within 0.03) | met (largest 0.023) | missed: −0.041 ± 0.029 at ×4, 90–150 Hz | missed: −0.040 ± 0.021, same place | not measurable: −0.07 ± 0.06 there | not measurable: −0.05 ± 0.06 |
| K4 noise at equal response, 5–150 Hz | reference | 0.89–0.96 (A), 0.84–0.92 (B) | 0.87–0.94 (A), 0.83–0.92 (B) | 0.87–1.04 (A, where it worked), 0.84–0.98 (B) | 0.96–1.03 (A, where it worked), 0.84–0.98 (B) |
| K5 gain against frozen per angle, Test B (within 0.03) | reference | met (largest 0.008) | met (largest 0.017) | missed: −0.10 below 10° | missed: −0.11 below 10° |
| K6 missing bins (below 0.5%) | 0.003% | 0.005% | **missed: 2.8%** in Test A (median section 0.36%; above 0.5% in 8 of 19 sections; two sections 17% and 21%); 0.06% in B | missed: 34% in A (the joint solve failed outright on 6 of 19 sections; 3.6% in the median of the others), 2.1% in B | missed: 34% in A (same 6 sections; 3.4% otherwise), 2.0% in B |
| K7 time offset 5–150 Hz (within 0.05 bin) | missed | missed | missed | missed | missed |
| K8 one answer | (a) missed | (a) missed | (a) met, (b) missed, (c) met | as J-hard | as J-hard |
| K9 pixel-grid lines against frozen | reference | 1.02 ± 0.02 | 1.00 ± 0.04 | 0.98 ± 0.03 | 1.01 ± 0.03 |

Notes on single criteria:
- **K1, K2:** all fits that give each pixel to one bin (frozen, F1, J-hard) have the same gain within the errors in every band. The
  bootstrap error of a median over 19 sections is 0.02–0.04, as large as the window of K1; the window was too narrow for this test.
  The loss above 150 Hz against the bin truth (gain 0.87–0.90) is the wandering position of a bin's data.
- **K7:** a window in bins cannot be tested at low frequencies (error 0.2–0.3 bin at 5–15 Hz), so "missed" says little. As a
  phase, every fit, the frozen one included, shows +0.02 to +0.04 rad at 5–90 Hz in Test A (the fit leads; about 2 SD per band)
  and −0.01 to +0.03 rad in Test B, with mixed sign. It does not separate the fits. Whether a phase of 0.02 rad is real is open;
  it matters because the wind-sign statistic is a quadrature term.
- **K8(c):** laptop against server, everything computed on each machine: median difference 1.6 × 10⁻⁹ px, 99.97% of the bins
  within 10⁻⁶ px, largest 1.2 × 10⁻⁶ px, the same bins fitted, for all three J fits.

**What the measurements say (my reading, outside the rule):**
1. **Response at 5–90 Hz:** frozen, F1 and J-hard are equal within the errors (Test B, per angle: within 0.01).
2. **Noise:** F1 and J-hard have 6–13% less noise than the frozen fit at 5–90 Hz in both tests (2–10 SD), and are equal to each
   other within the errors. The gain comes from the smooth profile, not from the new solver.
3. **One answer:** only the J fits give the same result on two machines. F1 does not.
4. **Speed** (seconds per streak, first pass included, nine processes sharing the laptop's cores): J-hard 11 (A) and 5 (B),
   J-area 18 and 9, F1 53 and 15; the frozen fit takes about 110 s alone.
5. **J-hard is not ready:** in some sections it returns too many bins as missing (K6; why the two worst sections lose 17% and 21%
   has not been examined), and like F1 it loses 4% of gain at four times the real wobble at 90–150 Hz.
6. **Sharing pixels between bins (J-lin, J-area), as implemented, does not help at 5–90 Hz, and its joint solve is not robust.**
   The model is the right physics; what fails is my solver. On 6 of the 19 injected sections it lost nearly all bins, among them
   3 of the 5 streaks within 10° of a pixel axis; the Test A numbers above for those fits are therefore taken from the other 13
   sections. What can be said:
   - **Above 150 Hz it changes the response, as the model predicts.** Test B: gain 0.98 at 150–300 Hz and 1.02 above 300 Hz,
     against 0.95 and 0.83 for the fits that give each pixel to one bin. Test A (13 sections): 1.08–1.10 and 1.2–1.3, so there it
     over-responds. The price is bluer noise: the control streak's floor above 300 Hz is 2.3–2.4 times the frozen fit's.
   - **At 5–90 Hz there is nothing to gain.** A pixel's footprint of 1.29 px along the streak lowers the power by 0.2% at 30 Hz,
     1.0% at 75 Hz, 4% at 150 Hz and 15% at 300 Hz (walk-through quadrant). Response and noise at 5–90 Hz are not better than the
     frozen fit's in Test A and not better than J-hard's in either test.
   - **Near a pixel axis** (Test B, streaks at 3°) the gain is 0.03 to 0.11 lower than the frozen fit's at 15–150 Hz.
   - **Pixel-grid lines** in the control streak are unchanged (K9).

**Not done, because no J fit passed:** response and noise colour applied to real spectra, usable-flag changes on the seen
confirmation sample, rehearsals of the wind-sign test with a new fit.

**K8 with the evaluated version** (the numbers in amendment 1 were measured before amendment 2 changed the fit; on the walk-through
quadrant that change moved the centres by 0.0025 px in the median, which shows the same weak dependence on the first profile):
- (a) last digit: largest change 7 × 10⁻¹² px. Met.
- (b) start values: all start centres moved by 0.05 px: median change 3 × 10⁻⁵ px, 0.03% of bins above 10⁻³ px; start centres moved
  at random by up to 0.05 px: median 5 × 10⁻⁴ px, 13% above 10⁻³ px. Not met.
- (c) laptop against server, everything computed on each machine: median 1.6 × 10⁻⁹ px, every bin within 10⁻⁶ px, largest
  2.1 × 10⁻⁸ px, the same bins fitted, for all three J fits. Met.
- Missing bins on this quadrant: 0.12% (J-hard), 0.6% (J-lin), 0.5% (J-area). Time for the fit without the first pass: 2.6 s, 5.5 s
  and 6.6 s on the laptop; the first pass takes 2.4 s.

Pictures of the options and of these results: `scripts/ztf_fit_options.py`.
