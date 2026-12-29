# DRAFT: second wind test, on new nights with varied winds

**Status: draft of 2026-12-29, 22:41 UT. Not registered. No image of the planned nights has been requested.** ZTF's exposure log was queried for the dates of 2021 to 2023 (times, fields and exposure times; no images). Points still open are marked OPEN.
It becomes a registration only through a later commit that says so, after the project owner has approved it. Two reviewers with fresh context have read earlier versions; their findings are worked in.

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
The 28 nights seen so far that have at least 6 sections (1000 sections: first test and confirmation sample with the new streak fit, first 2022 sample with the old one), with the statistic below (`scripts/ztf_wind_test_2_seen.py`). The statistic was chosen on
these nights, so its numbers there are not evidence of the same rank as a test. m is the measured signal divided by the predicted one; G is how much the prediction improves the fit (chi-squared gain, with the sign of m).

| Layer whose wind is used | m | Gain G | Nights with m > 0 |
|---|---|---|---|
| 2 km | 0.09 | 224 | 24 of 28 |
| 4 km (first test) | 0.21 | 443 | 26 |
| 6 km | 0.32 | 573 | 25 |
| 8 km | 0.38 | 586 | 26 |
| 10 km | 0.46 | 571 | 27 |
| 14 km | 0.79 | 396 | 23 |
| **mean of 6, 8 and 10 km (chosen)** | **0.40 +- 0.04** | **610** | **26** |

- For the chosen layers none of 1,000,000 random permutations of the nights' winds reaches G.
- The three samples agree: m = 0.39, 0.39 and 0.44 for the chosen layers.
- The choice of layers matters little: chosen on a random half of the nights, m falls by about 5% on the other half (calculated for an earlier version of the statistic).
- Winds at 6 to 10 km fit better than those at 4 km or 14 km (G at 10 km above G at 4 km in 98% of night bootstraps). This is new and is a secondary question below.

## Analysis (to be fixed)
1. Quadrant analysis, brightness series, star control, cuts and cross-spectrum as in the first test (`scripts/ztf_wind_sign_test.py`, steps 1 to 3).
   **Streak fit: the new one with own bins** (`src/trailseer/streakfit.py`), put into the chain by `scripts/ztf_wind_sign_ownbins.py`. The project owner chose it on 29 December. It passed its second validation (`docs/spec_own_bins_validation.md`), has
   4 to 11% less noise than the frozen fit, and gives one answer on every machine. The guard runs of the first test are therefore not needed.
   On both seen samples it gives the same wind signal as the frozen fit: with the statistic below m = 0.387 against 0.390 (first test's nights) and 0.442 against 0.433 (confirmation sample).
   **Outlier rule: kept.** Positions farther than 5 robust standard deviations from a running median over 31 bins are replaced by it. This removes stars, and with them some real fast motion. See "Outlier rule" below.
   **OPEN: the frozen fit as a second analysis.** Proposal: one run on the same images in a folder of its own, after the verdict is on record, without weight in it. It would show whether the result depends on the fit; about 420 core hours.
2. **All quadrants of a pass**, as in the first test. Sections of one pass are not independent; the permutations exchange whole nights, so p does not assume that they are.
3. Prediction p: mean of the predictions for frozen layers at 6, 8 and 10 km above the telescope, each scaled to the section's own brightness power at 15 to 45 Hz; outer scale 8 m. **Two ERA5 profiles per
   night**, at the full hours nearest the median times of its evening and of its morning candidates (before and after 08 UT); they are exchanged together, as one pair per night. A night with only one group
   uses that profile for both. The hour is rounded before it is formatted (the fault of the first test).
4. Horizontal term c: as in `scripts/ztf_image_motion_axis.py` (f^-2.8, times airmass - 1), with one free size per night. It is projected out of the data and of every prediction, night by night.
   One common size times the night's wobble power was considered instead (`docs/wobble_nights.md`). In the simulation it brings no clear gain (66% against 67% for half the signal), it rests on a relation that is exploratory and only partial, and
   on the seen nights it leaves more of the horizontal term in the data (it removes a gain of 845 against 1215). It is reported without weight.
5. Band **15 to 70 Hz** in 5 Hz bins, weights from the measured spectra, as before. The first test began at 10 Hz. After the shutter opens the telescope swings at about 4 Hz for some seconds, and with segments of 0.2 s this
   leaks into the 10 Hz bin (`docs/wobble_nights.md`, section 5). A pure 4 Hz oscillation leaves 24% of the power of the 5 Hz bin at 10 Hz and 0.05% at 15 Hz.
6. **Primary statistic:** G, the signed chi-squared gain of p after step 4, summed over nights with one common m.
7. **Null:** the nights' winds are permuted among the nights. **1,000,000 random permutations are drawn; a permutation may leave nights their own wind.** After step 4 G depends on the
   permutation only through two tables (nights x winds), so this takes seconds.
   p = (1 + number that reach G) / (1 + number drawn), with a random generator of its own.
   **Condition:** p is exact only if, without the link, neither the data of a night nor its number of sections is related to its wind. This does not hold strictly:
   - In A the nights with strong predicted signal have fewer satellites. Without a signal p <= 0.001 therefore occurs in about 0.2% of simulated tests instead of 0.1%; in B in 0.1% (second reviewer, own simulation).
   - The winds partly follow the season. If the signal followed the mean wind of the half-year and not the night's own wind, p <= 0.001 would occur in about 1% (A) or 3% (B) of simulated tests, and p <= 0.05 in 26% or 50%. So "confirmed" is
     well protected, and "undecided" says little against a seasonal signal. The permutations within half-years, reported below, do not separate the two either.
8. Sections without a finite value are left out. Nights with fewer than 6 sections after all cuts are left out of G, of the permutations and of the second claim.
9. **When the test runs:** once, after every listed candidate is finished: fetched, dropped by the fetch, skipped because its night has reached the stop, or lost. A candidate is lost if it fails twice for a reason other than the network; it is listed and not
   replaced. If the download ends early for outside reasons, the test is run on the complete nights only. The script checks this, and it does not overwrite a result.

## Decision rules
**Primary claim**
- **Confirmed:** m > 0 and p <= 0.001.
- **Not confirmed:** m <= 0 or p > 0.05.
- Between the two: undecided.
- **Void** (both claims): fewer than 12 nights with at least 6 sections, fewer than 250 sections, median |cos| between orbit and streak below 0.99, or the 81-82 Hz check with the wrong sign by 2 SD or more.
- An 81-82 Hz check with fewer than 20 usable sections cannot be tested and does not void the test.

**Second claim** (its own rule, no weight in the first)
- Size of the horizontal term per night, next to the own wind with the common m of the primary fit; one-sided sign test over the nights, for more motion along the horizontal.
- **Confirmed** at p <= 0.01, **not confirmed** at p > 0.05, between the two undecided:

  | Nights | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
  |---|---|---|---|---|---|---|---|---|---|
  | Confirmed from | 11 | 12 | 12 | 13 | 14 | 14 | 15 | 15 | 16 |
  | Not confirmed up to | 9 | 9 | 10 | 11 | 11 | 12 | 12 | 13 | 14 |

- With the horizontal term as on the seen nights this claim is confirmed in nearly all simulated tests.

**Reported without weight:** m with its night bootstrap; every night's m; G for single layers at 2 to 14 km; whether G at 10 km exceeds G at 4 km in at least 95% of night bootstraps; G without the
horizontal term; each night left out once; p from permutations within each half-year (April to September, October to March); the result with the 10 Hz bin; the result without the sections that
begin less than 5 s after the true opening of the shutter (header time minus 0.29 s); the result with one common size of the horizontal term times the night's 15 to 45 Hz wobble power.

**What "confirmed" would mean:** part of the link turns with the nights' own winds, with the known second signal allowed for. It would not prove that wind-carried air makes it: anything else that turns with the
wind from night to night would pass as well, such as shaking driven by the wind, or a signal that follows the season as the winds do. **"Not confirmed" would not exclude a small link:** a quarter of the signal
seen so far would be confirmed in 8% (A) or 22% (B) of cases only.

## Nights
Chosen from the ERA5 wind at 250 hPa (about 9 km above the telescope, 08 UT) alone; the number of images and satellites only decides whether a date can be used.
- **Rule and table:** `scripts/select_wind_nights.py` with `docs/draft_wind_test_2_winds.csv`. Two people get the same list.
- **Pool:** 191 dates of 2022 (for B also 304 of 2023) with at least 12 m/s, at least 2 days from every night of which an image has ever been fetched (no night of 2023), and outside 14 October to 12 November 2022 (OneWeb and Starlink samples).
- **Order:** first the date with the strongest wind. Then always the date that maximises s1 + 0.1 s2, with s1 <= s2 the eigenvalues of the sum over the chosen dates of (v - mean v)(v - mean v)^T, v the wind vector with
  its speed capped at 35 m/s; at least 2 days from every date chosen; ties: the earlier date.
- **Check:** dates are checked one at a time in this order against ZTF's exposure log (`scripts/prepare_wind_test_2.py`). A date without 30 s images or with fewer than 25 candidate passes is removed, and the same step is repeated
  without it. The nights and the candidate list are committed before the first image. No night is replaced or added after that.

**Result for 2022** (candidate passes in brackets; list: `docs/draft_wind_test_2_candidates.csv`). ZTF took no images on many dates from January to March and in December 2022.
02-15 (41), 07-18 (62), 05-04 (25), 12-09 (38), 12-24 (73), 06-12 (73), 08-05 (42), 02-28 (30), 11-20 (89), 02-18 (46), 11-17 (73), 12-11 (33), 08-10 (45), 04-28 (56), 06-23 (44), 04-15 (28); then 04-10 (40), 06-19 (54), 02-26 (35), 07-14 (44).
The first 16 nights have 798 candidates, all 20 have 971.

## Size and power
Every planned night borrows a seen night (geometry, weights and residuals, so the horizontal term and the scatter between nights stay in) and gets the signal of its own planned winds: two ERA5 profiles per night at 6, 8 and 10 km. The number of passes
follows from its candidates and the yield of the first test (0.32 passes with a section per candidate, 0.28 with one quadrant). Script: `scripts/ztf_wind_test_2_power.py`. 600 to 1200 simulated tests per row. Uncertain by about 5 points, mostly from the choice of seen nights to borrow from (one simulated test contains only 7 to 9 different ones). Share confirmed (p <= 0.001):

| | Candidates | Sections | Signal as seen (m = 0.37) | Same, 60% extra scatter | Half of it | Half, 60% extra scatter | Transfer |
|---|---|---|---|---|---|---|---|
| 2022, 16 nights, one quadrant (as first planned) | 798 | 194 | 73% | 56% | 16% | 14% | 64 GB |
| 2022, 16 nights, all quadrants | 798 | 768 | 100% | 86% | 46% | 36% | 107 GB |
| **A: 2022, 20 nights, all quadrants** | 971 | 951 | 100% | 91% | 54% | 44% | 133 GB |
| **B: 2022 and 2023, 16 nights, all quadrants** | 1158 (estimated) | 912 | 100% | 98% | 92% | 79% | 126 GB |
| 2022 and 2023, 20 nights, all quadrants | 1450 (estimated) | 1135 | 100% | 99% | 97% | 87% | 156 GB |

- On the first test's own nights the planned statistic gives G = 300 with all quadrants (394 sections) and 92 with one quadrant per pass (105 sections).
- **More quadrants help more than more nights**, because their cost is only the image: finding a pass costs as much as an image and is paid anyway.
- **2023 helps because of its winds:** more clear nights with strong winds from different directions, and more satellites.
- **False alarms:** see step 7. If every night kept a signal of full size but with a random sign, 2% would be confirmed.
- A reviewer's own simulation gives the same power within 3 points.
- **Optimistic in one respect:** signal size and statistic come from the same seen nights.
- The rows with all quadrants borrow from the 12 seen nights that have several quadrants per pass, the row with one quadrant from 25.

**B was chosen by the project owner on 2026-12-29** (also recommended by the second reviewer).
- B needs the orbit elements of 2023 (one yearly file from Space-Track). A can start without further data. B would have 14 nights of 2023 and 2 of 2022; the list is made by the same script and rule as that of A.
- The candidate numbers of 2023 are estimated from the number of exposures and of satellites in orbit. For single dates of 2022 this estimate is off by factors of 0.7 to 1.45.
- How well the streaks of the newer satellites pass the cuts is not known before the download. B loses to A only if they do so at less than about 60% of the rate of the first test.
- **If the counted candidates give B less than 70% power for half the signal, A is used.** This is decided before any image.

**Correction.** The earlier versions gave 16 nights with one quadrant 99% (signal as seen) and 67% (half of it), and said that more quadrants bring no clear gain. That was wrong for three reasons. The dates had not been checked for images. The number of
sections per night was taken from the seen nights and not from the planned ones. And the comparison of one quadrant with all drew mostly on nights that have only one quadrant per pass.

## Download and computing
- Quadrant images and masks of 57 MB, all quadrants a streak crosses (3.4 per pass in the first test). A night is stopped after 25 passes that the fetch itself calls usable (`scripts/ztf_fetch_crossings_capped.py`, whose header has the full command). The candidates of a night are fetched in a
  random order with a fixed seed, committed with the list, so that the stop does not favour the evening.
- From the first test: 43% of the candidates gave a usable pass, and finding the streak and failed candidates cost about 65 MB per candidate. At 0.7 MB/s A takes about 53 hours and B about 50.
- One IRSA stream through `scripts/fetch_supervised.py`, not at the same time as another download.
- With the new fit the first test's 599 quadrants took 40 minutes on 28 cores. About 1400 quadrants take 1.5 to 3 hours, depending on the load of the server. The images take about 80 GB; 5.2 TB are free.

## Outlier rule
Exploratory check on 396 seen sections of 20 nights (`scripts/ztf_outlier_rule.py`), with the new fit and the statistic of this test:

| Positions replaced by the running median | Share (median) | m | m relative to the rule | G |
|---|---|---|---|---|
| **beyond the limit (the rule as it is)** | 0.43% | 0.389 +- 0.047 | 1 | 272 |
| beyond the limit and badly fitted | 0.26% | 0.404 +- 0.049 | 1.04 +- 0.02 | 272 |
| badly fitted, no limit | 0.47% | 0.404 +- 0.050 | 1.04 +- 0.03 | 274 |
| none | 0 | 0.443 +- 0.064 | 1.14 +- 0.10 | 194 |

- The rule makes m about 4% too small, a third of its error. It changes neither G nor p, and it does not know the wind, so it cannot make a false "confirmed".
- Without any rule the stars stay in and G falls by almost a third.
- The two gentler versions gain nothing for this test and would need a validation of their own. **So the rule stays.** For statements about the size of m, or about fast wobble above 45 Hz, the loss has to be allowed for: in single sections it reaches 5% of the
  response at 15 to 45 Hz and 14% at 45 to 90 Hz (`docs/spec_own_bins_validation.md`).
- Logs: `docs/wind_test_2/`.

## Two satellites in one exposure
It was considered to prefer exposures with two satellites, to test for shaking along the horizontal. That needs both streaks to begin or end inside an image, so that their clocks can be aligned to milliseconds.
None of the 12 pairs seen so far is known to have both. This test therefore does not depend on such pairs; any that turn up are kept for a separate analysis.

## Before it can be registered
Done:
- Pool checked against the lists of all files ever fetched on every machine, for 2022 and 2023.
- Orbit elements of 2022, exposure log of 2021 to 2023, ERA5 profiles (`scripts/fetch_era5_public.py`), candidate list of A.
- Test script `scripts/ztf_wind_test_2.py`, rehearsed from the images to the verdict on two seen samples. With the frozen fit its sections are identical to those of the first test's chain, and its statistic agrees with an independent least-squares calculation.
  With the new fit: confirmation sample (12 nights, 193 sections) m = +0.44 +- 0.08, p = 0.0001; first test's nights (8 nights, 415 sections) m = +0.39 +- 0.06, p = 0.0003. Both samples helped to shape the statistic.
- Fault tests: missing values, a missing wind profile, an incomplete download, a lost candidate, a second run.

Left:
1. Orbit elements of 2023, then nights, candidates and power of B with the counted satellites.
2. A last check of the final list and power with fresh context.
3. The project owner sees the final version.
4. The registration commit, and only then the first image.
