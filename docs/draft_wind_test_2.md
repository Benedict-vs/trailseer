# DRAFT: second wind test, on new nights with varied winds

**Status: draft of 2026-12-29, 17:27 UT. Not registered. No image or image list of the planned nights has been requested.** Points still open are marked OPEN.
It becomes a registration only through a later commit that says so, after the project owner has approved it. A reviewer with fresh context has read the first version; its findings are worked in.
Changed since then, after `docs/wobble_nights.md`: the band starts at 15 Hz instead of 10 Hz, all numbers are recomputed for it, and two ways to set the size of the horizontal term are compared. This change has not been reviewed.

## Why a second test
The first wind-sign test (`docs/prereg_wind_sign.md`) was confirmed, at about 2.5 to 3 standard deviations. Its review showed two weaknesses:
- The data contain a second quarter-period signal, image motion that is larger along the horizontal (`docs/wind_sign_result/second_signal.md`). The first test did not allow for it.
- Eight nights, several with similar winds, are few. Two nights carried most of the result.

This test fits both signals together, uses more nights and chooses them so that their winds differ as much as possible.

## Claims to be tested
1. **Primary.** The quarter-period link between wobble and brightness fits the wind across the streak better with each night's own ERA5 wind than with the winds of the other nights, with the
   horizontal term fitted alongside.
2. **Second, separate claim.** The horizontal term is there on new nights with the same sign (more motion along the horizontal than along the vertical).

Neither tests whether the satellite's sweep speed sets the spectrum, and neither says what causes the horizontal term.

## What the seen nights show (exploratory)
All 34 nights seen so far (985 sections: first test 8 nights, first 2022 sample 11, confirmation sample 15), with the statistic below. It was chosen on these nights, so its numbers
there are not evidence of the same rank as a test. m is the measured signal divided by the predicted one; G is how much the prediction improves the fit (chi-squared gain, with the sign of m).

| Layer whose wind is used | m | Gain G | Nights with m > 0 |
|---|---|---|---|
| 2 km | 0.08 | 139 | 25 of 34 |
| 4 km (first test) | 0.19 | 351 | 28 |
| 6 km | 0.30 | 510 | 28 |
| 8 km | 0.35 | 509 | 33 |
| 10 km | 0.43 | 539 | 32 |
| 14 km | 0.79 | 359 | 29 |
| **mean of 6, 8 and 10 km (chosen)** | **0.37 +- 0.04** | **547** | **31** |

- For the chosen layer none of 200,000 random swaps of the 34 nights' winds reaches G.
- With the horizontal term fitted night by night the three samples agree: at 10 km m = 0.47, 0.36 and 0.46, at 6 km 0.29, 0.31 and 0.30.
- The choice of layers matters little: chosen on a random half of the nights, m falls by about 5% on the other half (calculated with the band from 10 Hz).
- Winds at 6 to 10 km fit better than those at 4 km or 14 km (night bootstrap: G at 10 km above G at 4 km in more than 99% of draws). This is new and is a secondary question below.

## Analysis (to be fixed)
1. Quadrant analysis, brightness series, star control, cuts and cross-spectrum as in the first test (`scripts/ztf_wind_sign_test.py`, steps 1 to 3).
   **OPEN: the streak fit.** The frozen fit, or the new fit if its validation succeeds (`docs/spec_joint_fit.md`). Whichever is used, all rehearsals are repeated with it. If the frozen fit is
   used, the two guard runs of the first test are repeated as well, because its last step has no unique result.
2. **One quadrant per pass**: the first usable one in order of decreasing predicted chord length (`ztf_fetch_crossings.py --max-quadrants 1`), as for the confirmation sample. The quality flag is read from
   that quadrant's own record. If the later quadrant analysis rejects it, the pass is lost; no other quadrant is fetched.
3. Prediction p: mean of the predictions for frozen layers at 6, 8 and 10 km above the telescope, each scaled to the section's own brightness power at 15 to 45 Hz; outer scale 8 m. **Two ERA5 profiles per
   night**, at the full hours nearest the median times of its evening and of its morning candidates (before and after 08 UT); they are exchanged together, as one pair per night. A night with only one group
   uses that profile for both. The hour is rounded before it is formatted (the fault of the first test).
4. Horizontal term c: as in `scripts/ztf_image_motion_axis.py` (f^-2.8, times airmass - 1), with one free size per night. It is projected out of the data and of every prediction, night by night.
   One common size times the night's wobble power was considered instead (see "Two choices compared").
5. Band **15 to 70 Hz** in 5 Hz bins, weights from the measured spectra, as before. The first test began at 10 Hz. After the shutter opens the telescope swings at about 4 Hz for some seconds, and with segments of 0.2 s this
   leaks into the 10 Hz bin (`docs/wobble_nights.md`, section 5). A pure 4 Hz oscillation leaves 24% of the power of the 5 Hz bin at 10 Hz and 0.05% at 15 Hz.
6. **Primary statistic:** G, the signed chi-squared gain of p after step 4, summed over nights with one common m.
7. **Null:** the nights' winds are permuted among the nights. **All permutations count, also those that leave some nights their own wind**; the true arrangement is one of them. After step 4 G depends on the
   permutation only through two tables (nights x winds), so 1,000,000 random permutations take seconds; a full count is not feasible (16 nights have 2 x 10^13 arrangements) and not needed.
   p = (1 + number that reach G) / (1 + number drawn), with a random generator of its own.
   **Condition:** p is exact if, without the link, the nights' data are unrelated to which night had which wind. The winds were not assigned at random and partly follow the season, so a signal that changes with
   the season in step with the wind could also give a small p. A seasonal vector of the size of the second signal, with the least favourable sign, would be confirmed in about 3% of cases (calculated with the band from 10 Hz).
8. Nights with fewer than 6 sections after all cuts are left out of G, of the permutations and of the second claim.
9. The test is run once, after every listed candidate is done or its night has reached the stop. If the download ends early for outside reasons, it is run on the complete nights only.

## Decision rules
**Primary claim**
- **Confirmed:** m > 0 and p <= 0.001.
- **Not confirmed:** m <= 0 or p > 0.05.
- Between the two: undecided.
- **Void** (both claims): fewer than 12 nights with at least 6 sections, fewer than 120 sections, median |cos| between orbit and streak below 0.99, or the 81-82 Hz check with the wrong sign by 2 SD or more.
- If guard runs are needed (frozen fit): the verdict is that of run 0. If a guard run gives another verdict, the result is "undecided: depends on the numerical noise of the fit".

**Second claim** (its own rule, no weight in the first)
- Size of the horizontal term per night, next to the own wind with the common m of the primary fit; one-sided sign test over the nights, for more motion along the horizontal.
- **Confirmed** at p <= 0.01: from 11 of 12, 12 of 13, 12 of 14, 13 of 15 or 14 of 16 nights. **Not confirmed** at p > 0.05: up to 9, 9, 10, 11 or 11. Between the two: undecided.
- Drawing from the seen nights, 14 or more of 16 nights have the sign in about 88% of trials.

**Reported without weight:** m with its night bootstrap; every night's m; G for single layers at 2 to 14 km; whether G at 10 km exceeds G at 4 km in at least 95% of night bootstraps; G without the
horizontal term; each night left out once; p from permutations within each half-year (April to September, October to March); the result with the 10 Hz bin; the result without the sections that
begin less than 5 s after the true opening of the shutter (header time minus 0.29 s); the result with one common size of the horizontal term times the night's 15 to 45 Hz wobble power.

**What "confirmed" would mean:** part of the link turns with the nights' own winds, with the known second signal allowed for. It would not prove that wind-carried air makes it: anything else that turns with the
wind from night to night would pass as well, such as shaking driven by the wind, or a signal that follows the season as the winds do. **"Not confirmed" would not exclude a small link:** a quarter of the signal
seen so far would be confirmed in about 8% of cases only.

## Nights
Chosen from the ERA5 wind at 250 hPa (about 9 km above the telescope, 08 UT) alone, before any list of images is looked at.
- **Rule and table:** `scripts/select_wind_nights.py` with `docs/draft_wind_test_2_winds.csv`. Two people get the same list.
- **Pool:** 191 dates of 2022 with at least 12 m/s, at least 2 days from every night of which an image has been analysed, and outside 14 October to 12 November (OneWeb and Starlink samples).
- **Order:** first the date with the strongest wind. Then always the date that maximises s1 + 0.1 s2, with s1 <= s2 the eigenvalues of the sum over the chosen dates of (v - mean v)(v - mean v)^T, v the wind vector with
  its speed capped at 35 m/s; at least 2 days from every date chosen; ties: the earlier date.
- **Check:** dates are checked one at a time in this order against ZTF's exposure log. A date without 30 s images or with fewer than 25 candidate passes is removed, and the same step is repeated without it. The 16
  nights and the candidate list are committed before the first image. No night is replaced or added after that.

Provisional first 16 (wind towards east, north in m/s): 12-29 (+33, -59), 06-22 (+11, +30), 02-10 (-15, -23), 02-24 (+36, -6), 08-04 (-13, +9), 12-15 (+35, -4), 01-23 (-12, -36), 07-18 (-11, +15), 03-17 (+37, -18),
12-09 (+35, +34), 11-27 (+33, -16), 03-30 (+42, -20), 08-06 (+5, +26), 02-01 (+54, +12), 03-07 (+47, +1), 03-21 (-3, -50). Weather is not known, so some will drop out.

Winds at Palomar blow mostly towards the east. The rule brings in the rarer directions; no date with a strong wind towards the west exists in 2022.

## Size and power
Every planned night borrows a seen night (geometry, weights and residuals, so the horizontal term and the scatter between nights stay in) and gets the signal of its own planned wind. 300 simulated tests per
row; share that would be confirmed (p <= 0.001), and in brackets the share with p <= 0.01.

| Nights | Number | Sections | Signal as seen (m = 0.37) | Half of it | None |
|---|---|---|---|---|---|
| by the rule | 12 | 192 | 97% (100%) | 40% (79%) | 0% (0%) |
| **by the rule** | **16** | **258** | **100% (100%)** | **67% (87%)** | **0% (1%)** |
| by the rule | 20 | 323 | 100% (100%) | 77% (96%) | 0% (2%) |
| by the rule, 40% of the dates missing (three draws) | 16 | 257 | 100% | 56 to 61% | 0% |
| at random (six draws) | 16 | 258 | 42 to 86% | 6 to 19% | 0% |

With 300 trials these shares are uncertain by up to 3 points.

- **The choice of nights matters more than their number** for the signal as seen, in this simulation: 12 nights by the rule do better than 16 random ones.
- **All quadrants instead of one** gave no clear gain for about twice the images (calculated for the first version of the list).
- **Severe false-alarm test:** if every night kept a signal of full size but with a random sign, 16 nights would be confirmed in 1% of trials (first test's rule: 7 to 8%).
- **Optimistic in two respects:** signal size and statistic come from the same seen nights, and the scatter of m between nights may grow with the stronger planned winds. With 60% extra scatter 16 nights
  confirm in 95% (signal as seen) and 50% (half of it).
- The simulation gives the wind the same direction at 6, 8 and 10 km and uses one profile per night.

**Proposal: 16 nights.**

### Two choices compared
The same simulated draws of 16 nights by the rule, share confirmed at p <= 0.001:

| | Sections | Horizontal term: free size per night, half the signal | Common size x night's wobble power, half the signal | Quarter of the signal (free / common) |
|---|---|---|---|---|
| Band from 10 Hz, all sections (earlier draft) | 258 | 65% | 65% | 8% / 13% |
| **Band from 15 Hz, all sections** | 258 | **67%** | 66% | 8% / 12% |
| From 10 Hz, sections beginning in the first 5 s dropped | 198 | 50% | 58% | 7% / 9% |
| From 10 Hz, quadrants chosen among those beginning after 5 s | 217 | 49% | 63% | 7% / 10% |

With the signal as seen every row gives 99 to 100%, without a signal 0%.
- **Band from 15 Hz.** It costs nothing in this simulation, while leaving out the first 5 s costs a quarter of the sections. On the seen nights G falls from 567 to 547 without the 10 Hz bin and to 468 without the first 5 s; m stays between 0.36 and 0.37.
- **Free size per night.** With the proposed band the common size brings no clear gain. It rests on a relation that is itself exploratory and only partial (it takes about a third of what a free size on every night takes). On the seen nights
  it also gives a larger G for the wind (726 against 547) while it removes less of the horizontal term (845 against 1215), so part of that term may pass into the wind signal. The free size is the safer choice, and the second claim needs a size for
  every night in any case. The common size is reported without weight.
- The effect of the oscillation on the first test, whose band began at 10 Hz: `docs/prereg_wind_sign.md`, last section. It does not change that result.

## Download
- One quadrant (image and mask, 57 MB) per pass. Stop a night after 25 passes that the fetch itself calls usable. The candidates of a night are fetched in a random order with a fixed seed, committed with the
  list, so that the stop does not favour the evening.
- From the first test: 43% of the candidates gave a usable pass, and finding the streak and failed candidates cost about 65 MB per candidate.
- For 16 nights with 25 usable passes at most: 600 to 930 candidates, 15 to 23 GB kept, **about 55 to 85 GB transferred, 22 to 34 hours** at 0.7 MB/s. The first test transferred about 60 GB for 8 nights.
- One IRSA stream through `scripts/fetch_supervised.py`, not at the same time as another download.

## Two satellites in one exposure
It was considered to prefer exposures with two satellites, to test for shaking along the horizontal. That needs both streaks to begin or end inside an image, so that their clocks can be aligned to milliseconds.
None of the 12 pairs seen so far is known to have both. This test therefore does not depend on such pairs; any that turn up are kept for a separate analysis.

## Before it can be registered
1. The project owner's decision on: the two claims and their rules, 16 nights, one quadrant per pass, the download.
2. OPEN: the streak fit (validation running).
3. Done (2026-12-29): the pool was checked against the lists of all files ever fetched on every machine. Seven more dates had images (17, 18, 20, 25 October, 1, 2, 11 November); all lie in the excluded block, so the pool and the order do not change.
4. ERA5 profiles of the chosen nights (Copernicus), then the power again with the real profiles, and the candidate list from ZTF's exposure log (a query, no image).
5. The final script, rehearsed on the seen samples and reviewed; the scripts of the power estimate and of the table of seen nights, committed with it; then the registration commit; only then the first image.
