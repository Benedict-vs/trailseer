# Star control for the Starlink flicker: specification

2026-12-25. Written before the run; criteria fixed here. The data are the Starlink 2022 quadrants already analysed, so this is a
repair of a method, not a test on unseen data.

## Why
The brightness of a streak contains the light of stars it crosses. That light is estimated from strips beside the streak and
subtracted in the spectrum. Two faults in the published analysis (`ztf_flicker_extract.py`, `ztf_flicker_check.py`):

1. Each strip had a 101-bin running median removed. The streak only had its sky and a cubic trend removed, so star light under
   the streak kept its slow part and the strips' did not (found for OneWeb by review 4; the same code served Starlink).
2. The lower of two strips was used, which underestimates the star light on average.

A further asymmetry, noticed while writing this: outliers are replaced when they exceed 5 MAD of the series' own scatter. The
streak's scatter contains flicker and its own photon noise, so its threshold is higher than a strip's. A star can be cut out of a
strip and stay under the streak.

The ideas agent (2026-12-25, `data/reviews/ideas_2026-12-25/`) re-extracted with strips treated like the streak and reported that
the flicker's rate exponent moves towards the swept prediction. Its star term is about three times the published one, and the
exponent moves smoothly with the amount subtracted. So the level of the star term must be validated before any number is quoted.

## Extraction (`scripts/ztf_flicker_extract2.py`)
Per quadrant, unfiltered series are stored so that every treatment below is applied afterwards:
- streak: sum over ±6 px, and its sky (median of the flanks at 10–20 px, 101-bin running median);
- strips of ±6 px at ±22, ±28, ±35, ±48, ±61, ±74, ±87 px from the streak: sum, and the strip's own sky from its own flanks at
  10–20 px (excluding everything within 14 px of the streak). A strip counts if at least 98% of its bins lie on the chip.
- ±28 px is the published position and overlaps its neighbours; it is used only to reproduce the published numbers.

## Treatments, one change at a time
All on the 299 passes of the published analysis (its control cut), so that only the treatment changes.

| Step | Strips | Filter on the strip | Outlier threshold | Combination |
|---|---|---|---|---|
| 0 published | ±28 | 101-bin running median | strip's own | lower of two |
| 1 | ±28 | own sky, cubic trend | strip's own | lower of two |
| 2 | ±28 | own sky, cubic trend | the streak's | lower of two |
| 3 | ±28 | own sky, cubic trend | the streak's | mean of two |
| 4 **primary** | ±35 … ±87 (up to ten, at least four) | own sky, cubic trend | the streak's | mean |

Step 0 must reproduce the published exponents (rate −0.09 at 5–15 Hz, +0.11 at 15–45 Hz; ratio rate − airmass −1.56).
Variants of step 4, reported but not primary: no trend removed from the strips; 101-bin running median; inner strips (±35, ±48)
against outer (±61 … ±87).

At every step: number of passes, share of quadrants and of passes with non-positive net power per band, and the exponents of
rate and airmass **separately** (flicker at 5–15, 15–45, 45–75 Hz; flicker/wobble ratio at 15–45 and 45–75 Hz). The difference
rate − airmass is given as well, but it does not count as agreement on its own: both exponents can be wrong by the same amount.

Bands end at 75 Hz because of the 81–82 Hz line (see `docs/ztf_record.md`).

The estimator is otherwise the published one: median-Welch spectrum with 0.2 s segments, white level from 0.6–0.95 Nyquist,
band value = log of the mean net power, pass value = mean over its quadrants with positive net power, regression on log rate,
log airmass and the wind part with night and class fixed effects, night bootstrap.

**Cut for the full-sample numbers.** The published cut (control ≤ 1.2e-6 /Hz) kept 647 of 928 quadrants. The new star term is
larger, so the same fraction is kept: the 70% of quadrants with the lowest star term at 5–45 Hz.

## Validation on real backgrounds (decides adoption)
In every quadrant one strip of the primary set (rotating through the positions) hosts a synthetic streak: the real streak's
smooth brightness, a synthetic flicker series, photon noise of the real streak's size, on top of the strip's own content (its
stars and sky noise). The other strips are the control. The complete chain runs on these pseudo-streaks: cut, pass average,
regression. Twenty realisations.

Synthetic flicker: Gaussian series with the stacked measured spectrum shape. Level per pass from a known law with the pass's
real rate and airmass, a random offset per night (0.2 dex) and per pass (0.25 dex), median equal to the measured median:
- N0: no flicker;
- L1: rate exponent −0.3, airmass +2.7 (swept-like);
- L2: rate exponent +0.3, airmass +2.7.

Criteria:
- **V1, null.** N0: median net power over passes within ±5% of the real median net flicker, in each of 5–15, 15–45, 45–75 Hz.
- **V2, recovery.** L1 and L2: recovered rate and airmass exponents (mean over realisations) within 0.15 of the input at
  15–45 Hz and within 0.25 at 5–15 Hz and 45–75 Hz. The two laws must come out 0.6 ± 0.15 apart in the rate exponent.
- **V3, selection.** Real data, primary treatment: at most 10% of passes without positive net power at 15–45 Hz.
- **V4, star-poor half.** Real data: rate and airmass exponents at 15–45 Hz in the half of the passes with the lower star term
  agree with the full sample within 2 SD of the difference (night bootstrap of the difference).

If V1–V4 hold, the primary treatment replaces the published one, and the flicker exponents, the ratio and the shares are
requoted. If one fails, it is named, the published numbers get a caveat and no replacement.

**What this cannot test.** That stars under the streak are like stars beside it. A quality cut that depends on what lies under
the streak would break this. For OneWeb the star counts behind and beside the streaks agreed (1.01, 0.95).

## Swept predictions to compare with
From `ztf_closure_ratio.py` (profiles 6–14 km and HV-5/7, outer scale 8 and 25 m), computed for the same passes at run time.
Approximate ranges from the earlier run: flicker at 15–45 Hz rate −0.2 to −0.4, airmass +2.7; ratio rate −1.1 to −1.7,
airmass +0.4 to +0.9.
