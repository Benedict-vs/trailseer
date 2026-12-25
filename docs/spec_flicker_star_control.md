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

## RESULT (2026-12-25, `data/ztf/flicker_stars.log`; spec and extraction committed before the run, ec9a52e)

**Verdict: V1–V4 all hold. The primary treatment replaces the published star control.**

**Deviations from the text above, all made before the validation was run:**
- For the two published strips (±28 px) no check that they lie on the chip is applied in steps 0–3, because the published
  analysis applied none. With it, step 0 would have 283 passes and would not reproduce the published numbers.
- One quadrant of 929 has a brightness trend that is not positive everywhere and is left out (as in the published extraction).

### One change at a time (the 299 passes of the published analysis)
Step 0 reproduces the published numbers exactly.

| Step | Star term / net flicker | Flicker rate exponent, 5–15 Hz | Flicker rate, 15–45 Hz | Flicker airmass, 15–45 Hz | Ratio rate, 15–45 Hz | Ratio airmass, 15–45 Hz |
|---|---|---|---|---|---|---|
| 0 published | 0.05 | −0.09 | +0.11 | +2.70 | −0.36 | +1.20 |
| 1 filter as for the streak | 0.06 | −0.57 | +0.12 | +2.74 | −0.35 | +1.25 |
| 2 + the streak's outlier threshold | 0.09 | −0.64 | +0.16 | +2.84 | −0.31 | +1.35 |
| 3 + mean of the two strips | 0.15 | −0.62 | +0.10 | +2.94 | −0.38 | +1.47 |
| 4 primary: up to ten other strips | 0.16 | −0.81 | −0.11 | +2.80 | −0.59 | +1.33 |

- **The star term more than triples** (0.05 → 0.16 of the net flicker). Filter, threshold and mean each contribute.
- **5–15 Hz:** the filter is what matters. The running median had removed the strips' star light below about 14 Hz.
- **15–45 Hz:** steps 1–3 leave the rate exponent where it was. It moves only when other strips are used (step 4), by about one
  standard error. The published "+0.11" and the repaired "−0.11" are the same measurement with different realisations of the
  star term.
- **Ratio, rate − airmass:** −1.56 → −1.92. This comes mostly from the airmass exponent rising in step 3, away from the swept
  value. The difference alone is misleading here.
- Variants of step 4: no trend removed from the strips: identical at 15–45 Hz (−0.11, +2.80); 101-bin running median: 5–15 Hz
  rate back at −0.13; inner strips only: −0.21 (255 passes); outer strips only: −0.50 ± 0.26 (236 passes).

### Validation on real backgrounds (20 realisations)
| Criterion | Result | |
|---|---|---|
| V1 null: net power with no flicker injected, relative to the real median | −0.003 ± 0.004 (5–15 Hz), +0.001 ± 0.003 (15–45), −0.003 ± 0.004 (45–75); limit ±0.05 | holds |
| V2 recovery, input rate −0.3, airmass +2.7 | −0.27, +2.55 (5–15); −0.28, +2.55 (15–45); −0.27, +2.52 (45–75) | holds |
| V2 recovery, input rate +0.3, airmass +2.7 | +0.35, +2.61; +0.28, +2.58; +0.29, +2.53 | holds |
| V2 separation of the two laws at 15–45 Hz | +0.56 (0.60 ± 0.15 required) | holds |
| V3 passes without positive net power at 15–45 Hz | 0.7% (limit 10%) | holds |
| V4 star-poor half against all, 15–45 Hz | rate −0.13 against −0.22 (difference +0.09 ± 0.24); airmass +3.21 against +2.63 (+0.58 ± 0.30) | holds (airmass at 1.9 SD) |

- The recovered airmass exponent is low by about 0.15 in every band and for both laws. This is inside the tolerance and is
  not corrected.
- One realisation scatters by ±0.3 in the rate exponent, as large as the real data's error. The method is unbiased, not precise.

### Requoted numbers (primary treatment, own cut: 299 passes, 26 nights; errors: night bootstrap SD)
| Quantity | Measured | Swept prediction (6–14 km, HV-5/7; outer scale 8 and 25 m) |
|---|---|---|
| Flicker, rate exponent, 5–15 Hz | −0.67 ± 0.57 | −0.7 to −0.9 |
| Flicker, rate exponent, 15–45 Hz | −0.22 ± 0.25 | −0.13 to −0.50 |
| Flicker, airmass exponent, 15–45 Hz | +2.63 ± 0.35 | +2.49 to +2.86 |
| Flicker, rate exponent, 45–75 Hz | +0.12 ± 0.38 | −0.19 to +0.55 |
| Flicker / wobble, rate exponent, 15–45 Hz | −0.70 [−1.15, −0.31] | −1.08 to −1.71 |
| Flicker / wobble, airmass exponent, 15–45 Hz | +1.13 [+0.53, +1.72] | +0.32 to +0.92 |
| Flicker / wobble, rate exponent, 45–75 Hz | −0.89 [−1.52, −0.13] | −0.71 to −2.00 |
| Flicker / wobble, airmass exponent, 45–75 Hz | +0.72 [+0.12, +1.44] | 0.00 to +1.29 |
| Flicker / wobble, level at 15–45 Hz, measured / predicted | 0.54 to 0.91 | 1 |
| Flicker / wobble, level at 45–75 Hz, measured / predicted | 0.43 to 0.65 | 1 |

(`scripts/ztf_closure_ratio.py flicker_passes_sym.csv`, `data/ztf/closure_ratio_sym.log`; the 5–15 Hz prediction is the earlier one.)

**What this settles.** The flicker's own dependence on the satellite's rate and on airmass agrees with swept air in all three
bands. The earlier "the flicker shows the weak speed dependence too" (review 4) does not survive the repaired star control, but
the errors are large (±0.25 at best), so this is absence of a contradiction, not a confirmation.

**What stays open.** The flicker/wobble ratio at 15–45 Hz still depends too weakly on the rate for layers at 6–10 km and for
HV-5/7 (3 to 5 standard errors). Only a 14 km layer with an 8 m outer scale is within two, and that layer fails at 45–75 Hz
(rate −2.0 against −0.89). Since the flicker fits, the misfit sits in the wobble: on these passes its rate exponent is +0.48
(flicker minus ratio), where swept tilt gives +0.9 to +1.5 for 6–10 km and HV-5/7, and +0.6 to +0.9 for 14 km. The flicker level
is 10% lower than published, and the shares of the wobble explained by swept tilt fall with it.
