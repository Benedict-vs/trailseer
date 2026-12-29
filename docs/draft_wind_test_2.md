# DRAFT: second wind test, on new nights with varied winds

**Status: draft of 2026-12-29, 16:53 UT. Not registered. No image or image list of the planned nights has been requested.** Points still open are marked OPEN.
It becomes a registration only through a later commit that says so, after Benedict has approved it.

## Why a second test
The first wind-sign test (`docs/prereg_wind_sign.md`) was confirmed, at about 2.5 to 3 standard deviations. Its review showed two weaknesses:
- The data contain a second quarter-period signal, image motion that is larger along the horizontal (`docs/wind_sign_result/second_signal.md`). The first test did not allow for it.
- Eight nights, several with similar winds, are few. Two nights carried most of the result.

This test fits both signals together, uses more nights and chooses them so that their winds differ as much as possible.

## Claims to be tested
1. **Primary.** The quarter-period link between wobble and brightness follows each night's own wind across the streak, with the horizontal term fitted alongside.
2. **Second, separate claim.** The horizontal term is there on new nights with the same sign (more motion along the horizontal than along the vertical).

Neither tests whether the satellite's sweep speed sets the spectrum, and neither says what causes the horizontal term.

## What the seen nights show (exploratory)
All 34 nights seen so far (985 sections: first test 8 nights, first 2022 sample 11, confirmation sample 15), with the statistic below. It was chosen on these nights, so its numbers
there are not evidence of the same rank as a test.

| Layer whose wind is used | m | Gain G | Nights with m > 0 |
|---|---|---|---|
| 2 km | 0.07 | 150 | 24 of 34 |
| 4 km (first test) | 0.19 | 384 | 30 |
| 6 km | 0.30 | 535 | 29 |
| 8 km | 0.35 | 528 | 31 |
| 10 km | 0.43 | 551 | 31 |
| 14 km | 0.76 | 347 | 27 |
| **mean of 6, 8 and 10 km (chosen)** | **0.37 +- 0.04** | **568** | **31** |

- For the chosen layer none of 200,000 random swaps of the 34 nights' winds reaches G.
- With the horizontal term fitted night by night the three samples agree: at 10 km m = 0.47, 0.34 and 0.46, at 6 km 0.29, 0.30 and 0.31.
- Winds at 6 to 10 km fit better than those at 4 km or 14 km (night bootstrap: G at 10 km above G at 4 km in 99% of draws). This is new and is a secondary question below.

## Analysis (to be fixed)
1. Quadrant analysis, brightness series, star control, cuts and cross-spectrum as in the first test (`scripts/ztf_wind_sign_test.py`, steps 1 to 3).
   **OPEN: the streak fit.** The frozen fit, or the new fit if its validation succeeds (`docs/spec_joint_fit.md`). Whichever is used, all rehearsals are repeated with it. If the frozen fit is
   used, the two guard runs of the first test are repeated as well, because its last step has no unique result.
2. **One quadrant per pass**: the usable one with the best signal-to-noise. The seen nights show that further quadrants of a pass add little (below).
3. Prediction p: mean of the predictions for frozen layers at 6, 8 and 10 km above the telescope, each scaled to the section's own brightness power at 15 to 45 Hz; outer scale 8 m; one ERA5 profile per
   night, at the full hour nearest the median time of its candidate passes. The hour is rounded before it is formatted (the fault of the first test).
4. Horizontal term c: as in `scripts/ztf_image_motion_axis.py` (f^-2.8, times airmass - 1), with one free size per night. It is projected out of the data and of every prediction, night by night.
5. Band 10 to 70 Hz in 5 Hz bins, weights from the measured spectra, as before.
6. **Primary statistic:** G, the signed chi-squared gain of p after step 4, summed over nights with one common m.
7. **Null:** the nights' wind profiles are permuted among the nights. **All permutations count, also those that leave some nights their own wind**; the true arrangement is one of them, which
   makes the test exact. After step 4 G depends on the permutation only through two tables (nights x winds), so 1,000,000 random permutations take seconds. A full count is not feasible
   (16 nights have 2 x 10^13 arrangements) and not needed. p = (1 + number that reach G) / (1 + number drawn), with a random generator of its own.

## Decision rules
**Primary claim**
- **Confirmed:** m > 0 and p <= 0.001.
- **Not confirmed:** p > 0.05.
- Between the two: undecided.
- **Void:** fewer than 12 nights with at least 6 sections, fewer than 120 sections, median |cos| between orbit and streak below 0.99, or the 81-82 Hz check with the wrong sign by 2 SD or more.

**Second claim** (its own rule, no weight in the first)
- Size of the horizontal term per night, own wind fitted alongside. **Confirmed:** the sign is negative (more motion along the horizontal) on so many nights that a sign test gives p <= 0.01
  (14 of 16). **Not confirmed:** p > 0.05 (11 of 16 or fewer).

**Reported without weight:** m with its night bootstrap; every night's m; G for single layers at 2 to 14 km; whether G at 10 km exceeds G at 4 km in at least 95% of night bootstraps; G without the
horizontal term; each night left out once.

**What "confirmed" would mean:** part of the link follows the nights' own winds, with the known second signal allowed for. It would not prove that nothing else that turns with the wind from
night to night takes part, such as shaking driven by the wind.

## Nights
Chosen from the ERA5 wind at 250 hPa (about 9 km above the telescope, 08 UT) alone, before any list of images is looked at.
- **Pool:** all dates of 2022 with at least 12 m/s, without the nights of which any image has been analysed and without 14 October to 12 November (OneWeb and Starlink samples).
- **Order:** the date with the strongest wind first; then always the date that makes the set most varied: largest s1 + 0.1 s2, with s1 <= s2 the eigenvalues of the scatter matrix of the wind vectors (speeds
  capped at 35 m/s), at least 2 days from every date chosen.
- **A date is skipped** if ZTF took no 30 s images or fewer than 25 candidate passes are found; the order then continues with the dates kept.

Provisional first 16 (wind towards east, north in m/s): 02-15 (+57, +8), 01-23 (-12, -36), 07-18 (-11, +15), 12-24 (+30, -29), 08-10 (-3, +18), 04-19 (+44, +11), 12-21 (+19, -31), 12-15 (+35, -4), 06-22
(+11, +30), 02-10 (-15, -23), 08-04 (-13, +9), 04-23 (+32, -14), 03-21 (-3, -50), 03-30 (+42, -20), 11-27 (+33, -16), 06-18 (+23, +27). Weather is not known, so some will drop out. Next in order: 07-14, 03-05, 02-24, 08-06, 06-12, 04-14.

Winds at Palomar blow mostly towards the east. The rule brings in the rarer directions; no date with a strong wind towards the west exists in 2022.

## Size and power
Every planned night borrows a seen night (geometry, weights and residuals, so the horizontal term and all scatter between nights stay in) and gets the signal of its own planned wind. 100 simulated tests per
row; share that would be confirmed at p <= 0.001, and share with p <= 0.01.

| Nights chosen | Number | Sections | Signal as seen (m = 0.37) | Half of it | None |
|---|---|---|---|---|---|
| by the rule | 12 | 193 | 98%, 100% | 33%, 69% | 0%, 1% |
| **by the rule** | **16** | **257** | **100%, 100%** | **57%, 84%** | **0%, 2%** |
| by the rule | 20 | 322 | 100%, 100% | 69%, 94% | 0%, 1% |
| at random | 16 | 256 | 61%, 90% | 7%, 28% | 0%, 0% |

- **The choice of nights matters more than their number:** 12 varied nights do better than 20 random ones (70% at p <= 0.001).
- **All quadrants instead of one** (at most 16 passes a night, 474 instead of 211 sections) change 98% to 100% and, for half the signal, 52% to 46%: no clear gain for about twice the images.
- **Severe false-alarm test:** if every night kept a signal of full size but with a random sign, the rule would confirm in 1.0% of 400 trials (first test's rule: about 7%).
- **Optimistic in one respect:** the signal size and the statistic come from the same seen nights. The half-size column is the cautious one.

**Proposal: 16 nights.**

## Download
- Stop a night after 25 passes with a usable quadrant; one quadrant (image and mask, 57 MB) per pass.
- From the first test: 43% of the candidates gave a usable pass, and finding the streak and failed candidates cost about 65 MB per candidate.
- For 16 nights with 25 usable passes at most: 600 to 930 candidates, 15 to 23 GB kept, **about 55 to 85 GB transferred, 22 to 34 hours** at 0.7 MB/s. The first test transferred about 60 GB for 8 nights.
- One IRSA stream through `scripts/fetch_supervised.py`, not at the same time as another download.

## Two satellites in one exposure
It was considered to prefer exposures with two satellites, to test for shaking along the horizontal. That needs both streaks to begin or end inside an image, so that their clocks can be aligned to milliseconds.
None of the 12 pairs seen so far is known to have both. This test therefore does not depend on such pairs; any that turn up are kept for a separate analysis.

## Before it can be registered
1. Benedict's decision on: the two claims and their rules, 16 nights, one quadrant per pass, the download.
2. OPEN: the streak fit (validation running).
3. The orbit elements of the whole of 2022 and the lists of all images ever fetched are on the laptop: check the pool against them.
4. ERA5 profiles of the chosen nights (Copernicus), then the power again with the real profiles, and the candidate list from ZTF's exposure log (a query, no image).
5. The final script, rehearsed on the seen samples and reviewed; then the registration commit; only then the first image.
