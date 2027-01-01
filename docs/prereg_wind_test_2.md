# Second wind test, on new nights with varied winds: pre-registration

**Status: registered on 2026-12-30 by the commit that adds this file under this name, before any image of the planned nights was requested.** The project owner approved it on 2026-12-30. Only ZTF's exposure log was queried for the dates of 2021 to 2023
(times, fields and exposure times; no images). From here on the analysis and the decision rules are fixed; anything that happens later is added at the end as a dated note.
Three reviewers with fresh context read it at different stages, the last one with the final list and power; their findings are worked in. Earlier versions: `docs/draft_wind_test_2.md` in the history of this repository.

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
The 28 nights seen so far that have at least 6 sections (1005 sections: first test and confirmation sample with the new streak fit, first 2022 sample with the old one), with the statistic below (`scripts/ztf_wind_test_2_seen.py`). The statistic was chosen on
these nights, so its numbers there are not evidence of the same rank as a test. m is the measured signal divided by the predicted one; G is how much the prediction improves the fit (chi-squared gain, with the sign of m).

| Layer whose wind is used | m | Gain G | Nights with m > 0 |
|---|---|---|---|
| 2 km | 0.09 | 221 | 24 of 28 |
| 4 km (first test) | 0.21 | 440 | 26 |
| 6 km | 0.32 | 572 | 25 |
| 8 km | 0.38 | 584 | 26 |
| 10 km | 0.46 | 571 | 27 |
| 14 km | 0.79 | 396 | 23 |
| **mean of 6, 8 and 10 km (chosen)** | **0.40 +- 0.04** | **608** | **26** |

- For the chosen layers none of 1,000,000 random permutations of the nights' winds reaches G.
- The three samples agree: m = 0.39, 0.39 and 0.44 for the chosen layers.
- The choice of layers matters little: chosen on a random half of the nights, m falls by about 5% on the other half (calculated for an earlier version of the statistic).
- Winds at 6 to 10 km fit better than those at 4 km or 14 km (G at 10 km above G at 4 km in 99% of night bootstraps). This is new and is a secondary question below.

## Analysis (fixed)
1. Quadrant analysis, brightness series, star control, cuts and cross-spectrum as in the first test (`scripts/ztf_wind_sign_test.py`, steps 1 to 3).
   **Streak fit: the new one with own bins** (`src/trailseer/streakfit.py`), put into the chain by `scripts/ztf_wind_sign_ownbins.py`. The project owner chose it on 29 December. It passed its second validation (`docs/spec_own_bins_validation.md`), has
   4 to 11% less noise than the frozen fit, and gives one answer on every machine. The guard runs of the first test are therefore not needed.
   On both seen samples it gives the same wind signal as the frozen fit: with the statistic below m = 0.386 against 0.390 (first test's nights) and 0.438 against 0.433 (confirmation sample).
   **Outlier rule: kept.** Positions farther than 5 robust standard deviations from a running median over 31 bins are replaced by it. This removes stars, and with them some real fast motion. See "Outlier rule" below.
   **Streaks outside the range the new fit is validated for are left out:** median fitted peak below 24 times the sky's expected pixel noise, or more than 10% of the bins with less than 5% of the median light. This covers very faint, flashing and
   mostly dark streaks. See "Range of the new fit" below.
   **Second analysis with the frozen fit, without weight** (decided by the project owner on 2026-12-30): one run of the same two steps on the same images with `WIND2_FIT=frozen`, in a folder of its own, only after the verdict is on record here. It shows whether
   the result depends on the fit and changes neither verdict. It takes about 420 core hours. The rule for faint and dark streaks applies to its own fitted peaks.
2. **All quadrants of a pass**, as in the first test. Sections of one pass are not independent; the permutations exchange whole nights, so p does not assume that they are.
3. Prediction p: mean of the predictions for frozen layers at 6, 8 and 10 km above the telescope, each scaled to the section's own brightness power at 15 to 45 Hz; outer scale 8 m. **Two ERA5 profiles per
   night**, at the full hours nearest the median times of its evening and of its morning candidates (before and after 08 UT); they are exchanged together, as one pair per night. A night with only one group
   uses that profile for both. The hour is rounded before it is formatted (the fault of the first test).
4. Horizontal term c: as in `scripts/ztf_image_motion_axis.py` (f^-2.8, times airmass - 1), with one free size per night. It is projected out of the data and of every prediction, night by night.
   One common size times the night's wobble power was considered instead (`docs/wobble_nights.md`). In the simulation of an earlier design it brings no clear gain (66% against 67% for half the signal), it rests on a relation that is exploratory and only partial, and
   on the seen nights it leaves more of the horizontal term in the data (it removes a gain of 845 against 1215). It is reported without weight.
5. Band **15 to 70 Hz** in 5 Hz bins, weights from the measured spectra, as before. The first test began at 10 Hz. After the shutter opens the telescope swings at about 4 Hz for some seconds, and with segments of 0.2 s this
   leaks into the 10 Hz bin (`docs/wobble_nights.md`, section 5). A pure 4 Hz oscillation leaves 24% of the power of the 5 Hz bin at 10 Hz and 0.05% at 15 Hz.
6. **Primary statistic:** G, the signed chi-squared gain of p after step 4, summed over nights with one common m.
7. **Null:** the nights' winds are permuted among the nights. **1,000,000 random permutations are drawn; a permutation may leave nights their own wind.** After step 4 G depends on the
   permutation only through two tables (nights x winds), so this takes seconds.
   p = (1 + number that reach G) / (1 + number drawn), with a random generator of its own.
   **Condition:** p is exact only if, without the link, neither the data of a night nor its number of sections is related to its wind. This does not hold strictly:
   - The number of sections per night is not independent of the night's wind. In the simulation of the chosen nights this does no harm: without a signal p <= 0.001 occurs in 0.1% and p <= 0.05 in 5% of 6000 simulated tests.
   - The winds partly follow the season. If the signal followed the mean wind of the half-year and not the night's own wind, p <= 0.001 would occur in about 2% of simulated tests, and p <= 0.05 in 39%. A seasonal
     signal of full size would thus be called confirmed rarely, but 20 times more often than chance alone, and "undecided" says little against it. The permutations within half-years, reported below, do not separate the two either.
8. Sections without a finite value are left out. Nights with fewer than 6 sections after all cuts are left out of G, of the permutations and of the second claim.
9. **When the test runs:** once, after every listed candidate is finished: fetched, dropped by the fetch, skipped because its night has reached the stop, or lost. A candidate is lost if the archive twice says that it does not have the file, or if the file itself is faulty; it is listed and not
   replaced. If the download ends early for outside reasons, the test is run on the complete nights only. The script checks this, and it does not overwrite a result.
   **Technical faults must not cost data.** Any other error stops the download for inspection; a fault on our side (full disk, missing local file, program error) is repaired and the candidate is fetched again. The analysis is run in two steps: first the
   sections (`--stage sections`), which use no wind and show no result; their counts and errors are read and technical faults are repaired. Then the test (`--stage test`), once. The first step stops by itself if the candidate list is not the committed one,
   if an image is missing or cut off, or if more than 1% of the quadrants end with a technical error. Every such repair is noted here with its error text.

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
seen so far would be confirmed in 20% of cases only.

## Nights
Chosen from the ERA5 wind at 250 hPa (about 9 km above the telescope, 08 UT) alone; the number of images and satellites only decides whether a date can be used.
- **Rule and table:** `scripts/select_wind_nights.py` with `docs/prereg_wind_test_2_winds.csv`. Two people get the same list.
- **Pool:** 191 dates of 2022 and 304 of 2023 with at least 12 m/s, at least 2 days from every night of which an image has ever been fetched (no night of 2023), and outside 14 October to 12 November 2022 (OneWeb and Starlink samples).
- **Order:** first the date with the strongest wind. Then always the date that maximises s1 + 0.1 s2, with s1 <= s2 the eigenvalues of the sum over the chosen dates of (v - mean v)(v - mean v)^T, v the wind vector with
  its speed capped at 35 m/s; at least 2 days from every date chosen; ties: the earlier date.
- **Check:** dates are checked one at a time in this order against ZTF's exposure log (`scripts/prepare_wind_test_2.py`). A date without 30 s images or with fewer than 25 candidate passes is removed, and the same step is repeated
  without it. The nights and the candidate list are committed before the first image. No night is replaced or added after that.

**Result: 16 nights with 993 candidate passes**, 4 nights of 2022 and 12 of 2023, in the order of the choice (candidate passes in brackets; list: `docs/prereg_wind_test_2_candidates.csv`):
2022-02-15 (41), 2023-10-19 (100), 2023-10-10 (61), 2023-05-03 (37), 2023-12-13 (143), 2023-02-03 (35), 2022-07-18 (62), 2023-10-24 (36), 2023-03-26 (63), 2023-02-19 (54), 2023-07-22 (82), 2023-01-25 (42), 2023-11-15 (74), 2022-08-05 (42),
2023-02-21 (48), 2022-12-24 (73).
- 46 dates were removed on the way: 38 without a 30 s image and 8 with fewer than 25 candidates (2023-01-23 with 24).
- **Orbit elements:** no element set is more than 0.7 days from its exposure, except on 2023-07-22, where the catalogue has a gap (median 1.2 days, at most 2.0; the limit is 3). Predicted positions are less exact there and more candidates may be lost.
  The night stays, because the rule chose it. Without it the power is the same within the uncertainty (88% for half the signal).

## Size and power
Every planned night borrows a seen night (geometry, weights and residuals, so the horizontal term and the scatter between nights stay in) and gets the signal of its own planned winds: two ERA5 profiles per night at 6, 8 and 10 km. The number of passes
follows from its candidates and the yield of the first test (0.32 passes with a section per candidate, 0.28 with one quadrant). Script: `scripts/ztf_wind_test_2_power.py`. 600 to 1200 simulated tests per row. Uncertain by about 5 points, mostly from the choice of seen nights to borrow from (one simulated test contains only 7 to 9 different ones). Share confirmed (p <= 0.001):

| | Candidates | Sections | Signal as seen (m = 0.37) | Same, 60% extra scatter | Half of it | Half, 60% extra scatter | Transfer |
|---|---|---|---|---|---|---|---|
| **2022 and 2023, 16 nights, all quadrants (chosen)** | 993 | 868 | 100% | 99% | **87%** | 76% | 119 GB |
| the same, if 20% fewer of the fetched passes survive the cuts | 993 | 667 | 100% | 95% | 70% | 55% | |
| the same, 30% fewer | 993 | 565 | 100% | 93% | 56% | 46% | |
| the same, 40% fewer | 993 | 467 | 99% | 89% | 43% | 38% | |
| 2022 only, 20 nights, all quadrants | 971 | 958 | 100% | 93% | 58% | 47% | 133 GB |
| 2022 only, 16 nights, all quadrants (frozen fit) | 798 | 768 | 100% | 86% | 46% | 36% | 107 GB |
| 2022 only, 16 nights, one quadrant (as first planned; frozen fit) | 798 | 194 | 73% | 56% | 16% | 14% | 64 GB |

- On the first test's own nights the planned statistic gives, with the frozen fit, G = 300 with all quadrants (394 sections) and 92 with one quadrant per pass (105 sections).
- **More quadrants help more than more nights**, because their cost is only the image: finding a pass costs as much as an image and is paid anyway.
- **2023 helps because of its winds:** more clear nights with strong winds from different directions, and more satellites.
- **False alarms:** see step 7. If every night kept a signal of full size but with a random sign, 2% would be confirmed.
- For the earlier version of this table a reviewer's own simulation gave the same power within 3 points.
- **Power for a quarter of the signal:** 20%.
- **Optimistic in one respect:** signal size and statistic come from the same seen nights. The size used here (0.37) was fixed before the statistic took its final form; the seen nights now give 0.40.
- The rows with all quadrants borrow from the seen nights that have several quadrants per pass (14 with the new fit, 12 with the frozen one), the row with one quadrant from 25.

**Nights of 2022 and 2023 were chosen by the project owner on 2026-12-29** (also recommended by the second reviewer), with the condition, written down before the count, that the nights of 2022 alone are used if the counted candidates give less than 70%
power for half the signal. The count gives 87%, so the condition is met. (The estimate before the count was 1158 candidates and 92%.)
- How well the streaks of the newer satellites pass the cuts is not known before the download. The choice loses to 2022 alone if they do so at less than about 70% of the rate of the first test (rows with fewer surviving passes). An earlier version said 60%; it had let the loss happen
  during the download, where the stop at 25 passes makes up for it on nights with many candidates.

**Correction.** The earlier versions gave 16 nights with one quadrant 99% (signal as seen) and 67% (half of it), and said that more quadrants bring no clear gain. That was wrong for three reasons. The dates had not been checked for images. The number of
sections per night was taken from the seen nights and not from the planned ones. And the comparison of one quadrant with all drew mostly on nights that have only one quadrant per pass.

## Download and computing
- Quadrant images and masks of 57 MB, all quadrants a streak crosses (3.4 per pass in the first test). A night is stopped after 25 passes that the fetch itself calls usable (`scripts/ztf_fetch_crossings_capped.py`, whose header has the full command). The candidates of a night are fetched in a
  random order with a fixed seed, committed with the list, so that the stop does not favour the evening.
- From the first test: 43% of the candidates gave a usable pass, and finding the streak and failed candidates cost about 65 MB per candidate. At 0.7 MB/s the download takes about 47 hours (119 GB); at 0.13 MB/s, the slowest rate during the first test, 10 days.
- One IRSA stream through `scripts/fetch_supervised.py`, not at the same time as another download.
- With the new fit the first test's 599 quadrants took 40 minutes on 28 cores. About 1200 quadrants take 1.5 to 3 hours, depending on the load of the server. The images take about 120 GB in all, 67 GB of them in the pass table; 5.2 TB are free.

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

## Range of the new fit
The fit is validated for steady streaks with a peak of 24 to 565 times the pixel noise. It is not tested for much fainter ones, flashing satellites are not covered, and on a line with less than about 10% of its length lit it can return positions where there is no
light (`docs/spec_own_bins_validation.md`). This could matter for the satellites of 2023, whose brightness is not known in advance. The rule in step 1 leaves such streaks out before any wind is used.
- **On the seen samples it removes nothing:** the 621 sections have peaks of at least 26.9 times the noise and at least 99% of their bins lit. A run of the section stage on the confirmation sample gives the same 204 sections, number for number.
  Constructed cases (20 times fainter, 15% dark bins, 92% of the line dark, no light) are left out.
- **The download already keeps most of them away:** it only takes streaks whose median peak in the middle 1600 px is above 20 times the scatter of the sky.
- **New satellite type:** 42 of the 993 candidates (4%, on 7 nights) are the larger satellites launched since February 2023 (names from STARLINK-30000). The others are of the types already seen. If all of the new type were lost, the test would lose about as many percent of its sections.
- The number of streaks left out is reported.

## Two satellites in one exposure
It was considered to prefer exposures with two satellites, to test for shaking along the horizontal. That needs both streaks to begin or end inside an image, so that their clocks can be aligned to milliseconds.
None of the 12 pairs seen so far is known to have both. This test therefore does not depend on such pairs; any that turn up are kept for a separate analysis.

## Done before the registration
- Pool checked against the lists of all files ever fetched on every machine, for 2022 and 2023.
- Orbit elements of 2022 and 2023, exposure log of 2021 to 2023, night list, candidate list, ERA5 profiles (`scripts/fetch_era5_public.py`), power with the counted candidates.
- Test script `scripts/ztf_wind_test_2.py`, rehearsed from the images to the verdict on two seen samples. With the frozen fit its sections are identical to those of the first test's chain, and its statistic agrees with an independent least-squares calculation.
  With the new fit, on the sections of the first test's chain: confirmation sample (12 nights, 196 sections) m = +0.44 +- 0.08, p = 0.0001; first test's nights (8 nights, 417 sections) m = +0.39 +- 0.06, p = 0.0003. Both samples helped to shape the statistic.
- The section step with the new fit and the brightness rule gives the same 204 sections as the first test's chain on the confirmation sample. The last reviewer ran the test step on the 16 planned nights with an artificial signal and from images to sections on 8 seen quadrants.
- Fault tests: missing values, a missing wind profile, an incomplete download, a lost candidate, a second run, a missing or cut-off image, a cut-off result file, another candidate list, missing orbit elements, a crash of the supervisor.
- Fixed by the commit: `docs/wind_test_2/inputs.sha256` (candidate list, wind profiles, orbit elements) and `docs/wind_test_2/packages.txt` (program versions). The orbit files themselves may not be passed on.

## Notes after the registration
- **2026-12-30, 09:40 UT.** The download began at 00:57 UT, after the registration commit (00:56 UT). Two numbers under "Download and computing" were wrong; neither touches the analysis. (1) The free space of 5.2 TB was that of the whole disk; the share available here is 2.1 TB.
  (2) After the first 91 candidates handled, each has cost about 190 MB and not the 150 MB planned, so the images will take about 120 to 150 GB instead of 119 GB.
- **2026-12-31, 21:10 UT. Download complete, one file check repaired before the analysis began.** All 993 candidates were finished at 20:57 UT: 306 usable passes, 1044 quadrants on 16 nights, 103 GB, none lost, 234 skipped because their night had its 25 passes. One candidate timed out and was
  fetched again. The first start of the section step stopped at once with "1 passes with usable quadrants in the log are not in the pass table: ['20230125575544_STARLINK-1765']". The table is complete: the check read the log wrongly, because it did not recognise the next
  satellite's name, "STARLINK-1130 (DARKSAT)", which contains a space, and so credited that satellite's quadrant to the one before. A separate count gives the same 306 passes with the same number of quadrants each in log and table. The line in `check_files` now accepts names with a space.
  Nothing had been analysed at that time, and neither the analysis nor the decision rules are touched.

## RESULT (2026-12-31)
**Primary claim: CONFIRMED by the registered rule.** m = +0.439 +- 0.040 (night bootstrap), G = +781.6, p = 2.0e-6: 1 of 1,000,000 random permutations of the nights' winds reaches G.
**Second claim: CONFIRMED by its rule.** More image motion along the horizontal than along the vertical on 13 of 14 nights, one-sided p = 0.0009.
Not yet reviewed independently. Logs, unedited: `docs/wind_test_2/result/`.

**How it was run.** Section step from 21:03 to 22:01 UT, test step once at 22:03 UT on 2026-12-31, both on the server of the download, at commit 8d89657. (The last note above was written at 21:04 UT, not 21:10.) The counts were read between the two steps:
- 1044 quadrants, none with a technical error; 1027 usable; 1 left out as outside the new fit's range; 648 sections from 206 passes. Dropped: 339 for too much star light, 27 without positive net brightness power, 12 in the star control ("trend not positive", a rule of the
  chain and not a fault).
- 648 sections are 75% of the 868 expected. 14 of the 16 nights have at least 6 sections: 2023-05-03 gave none and 2023-02-03 two.
- Checks: 14 nights (at least 12), 646 sections (at least 250), median |cos| 1.0000, the 81-82 Hz term has the right sign (+2.2 SD). All ok.

| Night | Sections | m | Horizontal minus vertical motion (1e-5 arcsec^2/Hz) |
|---|---|---|---|
| 2022-02-15 | 57 | +0.44 | +6.8 |
| 2022-07-18 | 61 | +0.33 | +4.7 |
| 2022-08-05 | 36 | +0.66 | +5.2 |
| 2022-12-24 | 59 | +0.29 | +3.0 |
| 2023-01-25 | 31 | +0.38 | +3.1 |
| 2023-02-19 | 7 | +0.74 | +19.2 |
| 2023-02-21 | 11 | +0.32 | +24.7 |
| 2023-03-26 | 43 | +0.27 | +5.6 |
| 2023-07-22 | 57 | +0.40 | +6.1 |
| 2023-10-10 | 80 | +0.54 | +8.4 |
| 2023-10-19 | 64 | +0.60 | +12.3 |
| 2023-10-24 | 51 | +0.34 | -3.5 |
| 2023-11-15 | 33 | +0.53 | +3.0 |
| 2023-12-13 | 56 | +0.56 | +8.1 |

**Reported without weight**
- m is positive on all 14 nights. Without any one night G stays at 523 or more and m between 0.41 and 0.46, so no single night carries the result. In the first test two of eight nights did.
- m agrees with the seen nights (0.40 +- 0.04).
- Single layers: G is largest at 8 to 10 km (780 and 796), 360 at 4 km and 403 at 14 km. G at 10 km exceeds G at 4 km in 99.2% of night bootstraps. The seen nights showed the same.
- Without the horizontal term m = +0.387, G = 847.
- Permutations within half-years: p = 5e-5 (3 nights April to September, 11 October to March).
- With the 10 Hz bin p = 1e-5; without the 81 sections that begin in the first 5 s p = 1e-5.
- One common size of the horizontal term times the night's wobble power: m = +0.451, G = 1086; one common size for all nights: m = +0.453, G = 1094.

**What this shows.** On 14 nights chosen before any of their images was seen, the quarter-period link between wobble and brightness fits each night's own wind at 6 to 10 km much better than the winds of the other nights, with the known second signal allowed for.
**What it does not show.** As written before the test: it does not prove that wind-carried air makes the link. Anything else that turns with the wind from night to night would pass as well, such as shaking driven by the wind. It does not test whether the satellite's sweep speed sets the
spectrum. The signal is 0.44 of what frozen layers with an outer scale of 8 m predict; why it is smaller is open. The cause of the horizontal term is open too.

The second analysis with the frozen fit follows now, without weight.

## After the result (2026-12-31, post hoc, no weight in the verdicts)
**Independent review** (an AI process with fresh context, same data): `docs/wind_test_2/result/review.md`. "The test was run as registered. Both verdicts are correct, and I reproduce them with my own geometry, prediction and permutations." We repeated its two main new findings with our own code (`scripts/ztf_wind_test_2_posthoc.py`,
log in `docs/wind_test_2/result/`). Corrections and additions to the RESULT section above:

1. **Shaking of the telescope driven by the wind is not a likely explanation; the text above was too cautious.** When the whole image moves, its quarter-period term does not change when the force reverses, while the measured link does change sign with the wind. "Anything else that turns with the
   wind" should read: anything else that acts like a vector turning with the night's wind, which mainly means moving air. With image shaking of free size, axis and spectrum fitted on every night the link stays:

   | Fitted alongside, separately on every night | m | G | Permutations that reach G |
   |---|---|---|---|
   | horizontal term (as registered) | +0.44 | 782 | 1 of 2,000,000 |
   | free shaking (22 numbers per night) | +0.38 | 499 | 30 |
   | the same with a part that grows with airmass (44) | +0.42 | 457 | 12 |
   | free shaking, evening and morning separately (up to 44) | +0.40 | 492 | 51 |

   m is positive on all 14 nights in every row. Not covered: shaking that is not steady within a night (or within its evening and morning).
2. **Strength: about 4 standard deviations.** p = 2e-6 is the chance under the registered null, in which the data have no relation to any wind. If every night is granted a link of full size in a random direction, G is reached in 6e-5 of simulated samples (reviewer). Our simpler version, turning every
   night's winds by a random angle, gives 5e-6 for the registered fit and up to 8e-5 with free shaking. Permutations restricted to similar seasons or winds give up to 5.5e-4 (reviewer). G rests on about 7 effective nights: three nights of October to December 2023 hold 56% of its denominator.
3. **The data point to the wind direction by themselves.** The turn of each night's ERA5 winds that fits best lies within 50 degrees of zero on all 14 nights (ours, steps of 10 degrees). With free shaking fitted alongside, single nights are less certain: up to 80 degrees, and 110 on one night with evening and morning separate. Fitted freely, without ERA5, the directions agree with ERA5 within 55 degrees (reviewer).
4. **The size 0.44 depends on how the prediction is scaled and weighted.** +-0.040 covers only the scatter between nights. With each night's typical brightness power in place of each section's own m = 0.16, with one value for all sections 0.10 (reviewer); these fit worse, and the link survives both. Errors for every night
   are in the review: they are large (typically 0.1 to 0.25), and one common m fits all nights.
5. **Two p-values are limits.** For the 10 Hz bin and for the first 5 s, none of 100,000 permutations reached G, so p <= 1e-5 in both.
6. **Season:** a link that followed the half-year's mean wind at full size would be called confirmed in 2 to 4% of cases, but stayed below the measured G (at most 617 against 782, in 150 simulations; reviewer). It is very unlikely to be the cause.
7. **Height:** 6 to 10 km are the layers chosen in advance, not a measured height; winds at neighbouring heights are alike.
8. No fixed effect of image axis, horizontal or direction of motion was found that could make the result (reviewer). m is positive in all 34 subsets; the lowest is filter g, 0.25 +- 0.06 against 0.45 +- 0.04 in r, which the reviewer does not interpret. Not checked by the reviewer, among others: star
   control, star cut, brightness power and weights (taken over from us), the night selection, and the ERA5 files against the originals.

## Second analysis with the frozen fit (2027-01-01, planned, without weight)
Run as registered: the same two steps on the same images in a folder of their own, started after the result above was on record (section step 2026-12-31, 22:04 UT to 2027-01-01, 08:18 UT; test step once at 08:18 UT). Logs: `docs/wind_test_2/result/*_frozen_fit.log`.

| | New fit (the registered test) | Frozen fit |
|---|---|---|
| Usable quadrants | 1027 | 964 |
| Sections (on nights with at least 6) | 646 | 592 |
| m | +0.439 +- 0.040 | +0.442 +- 0.042 |
| G | 782 | 722 |
| Permutations that reach G | 1 of 1,000,000 | 0 of 1,000,000 |
| Nights with m > 0 | 14 of 14 | 14 of 14 |
| More motion along the horizontal | 13 of 14 | 13 of 14 |

- **The result does not depend on which of the two fits is used.** m differs by at most 0.09 on any night. Both fits share the line, the first pass and the outlier rule, so this is no check of those.
- The frozen fit loses 8% of the sections; 590 of these sections are common to both. 26 of its quadrants stop at the chain's guard "wobble and brightness series not aligned" (8 of 299 in the first test's rehearsal), none with the new fit.
