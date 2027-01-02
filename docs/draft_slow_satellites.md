# DRAFT, NOT REGISTERED: does the satellite's speed set the strength of the streak wobble?

**Status (2027-01-02): draft, reviewed twice by readers with fresh context; the findings are worked in. Claim 5 was added after the second review and has had no second reader. No image of the planned passes has been requested. It becomes a pre-registration only when the project owner approves the final text and it is committed as `docs/prereg_slow_satellites.md`.**
Basis: `docs/slow_satellites.md` (feasibility, exploratory).

## Question
If a satellite sweeps the line of sight through the air, a slower satellite must show less wobble at a fixed frequency. Starlink satellites are too alike, and OneWeb too similar to them, to test this.
Satellites on high orbits cross ZTF images at 150 to 600 arcsec/s, against about 1600 for Starlink.

## Claims
1. **Speed.** At 15-25 Hz the wobble power of slow satellites is lower than that of Starlink on the same night, after dividing both by the airmass.
2. **Share.** How much of Starlink's wobble power would also be there for a satellite that does not move ("share that does not follow the satellite").
3. **Own wind.** Differences between the slow satellites fit each night's own wind at 6 to 10 km better than the winds of other nights.
4. **Wind direction.** They also fit the true direction of the wind, against the satellite's motion, better than other directions at the same wind speed.
5. **Head wind or tail wind.** They fit the wind as it blew better than the same wind reversed.

Why claims 3 to 5 are needed: claim 1 has a rival that is not air, a pattern fixed on the detector or an error of the fit that repeats from pixel to pixel. Its power at a fixed frequency is proportional to the speed, which looks almost the same as swept air (expected log10 ratio about -0.7 in both cases).
- Such a pattern knows nothing of the wind, so alone it fails claim 3.
- Together with shaking that grows with the wind it can pass claim 3, and if the shaking is the same in all directions it fails claim 4.
- **Shaking along the wind can pass claim 4 too,** because a streak shows only the motion across itself. But no shaking, and no air that only the wind moves, changes its power when the wind is reversed. Air swept by the satellite does: what counts there is the wind against the satellite's own sweep. That is claim 5.

Any power law in the speed is removed before claims 3 to 5 are tested.

**Speed or distance.** In this sample the two go together (correlation of the logarithms -0.96 to -0.99). "Speed" in claim 1 therefore always means "speed or distance". Light that moves about on the satellite itself would also be smaller for distant satellites. It would have to move by about 0.2 m at 20 Hz to explain the Starlink wobble, which is a lot for a steady body, and it would push the share of claim 2 well below zero (-0.5 to -0.3 in the simulation). It fails claims 3 to 5.

## What each outcome would and would not show
| Claim 1 (speed) | Claims on the wind | Shows | Does not show |
|---|---|---|---|
| confirmed | 3, 4 and 5 confirmed | The strength depends on the satellite's speed, on the night's wind, on its angle to the streak and on whether it blows with or against the satellite's sweep. No mixture without swept air that was tried passes all four in more than 4% of cases. **Only here may the result be called "air swept by the satellite"** | The height of the air or a turbulence profile; how much of the wobble is swept (claim 2 gives only an upper limit, because a detector pattern counts there as following the satellite); anything above 25 Hz |
| confirmed | 3 and 4, not 5 | The strength depends on the speed or distance, on the night's wind and on the angle between wind and streak. **Swept air is the simplest explanation, not the only one** | That swept air is the cause: a detector pattern together with shaking along the wind, or with air that only the wind moves, can do the same |
| confirmed | 3, not 4 | The strength depends on the speed or distance and on how windy the night is. A detector pattern alone is excluded | That swept air is the cause: shaking of any kind together with a detector pattern would do the same |
| **confirmed** | **not 3** | **Part of the wobble depends on the satellite's speed or distance. That part is not motion shared by every object in the image, such as telescope shake, dome air or the ordinary dancing of star images. "Most of the wobble" may be said only if claim 2 says so** | **That air is the cause. A detector pattern gives this same result nearly every time. With about 80 streaks it counts against wobble that is almost all swept at 6 to 10 km (claims 3 and 4 both missed in 0 to 1% of cases). It does not count against air at 14 km (both missed in 5 to 35%) or against swept air with a quarter of the wobble shared (28 to 56%). The answer would be "speed matters, cause open"** |
| lower than Starlink, but not shown to be lower than the control group | any | The slow satellites differ from Starlink, but fast old satellites may do so too. The difference may come from the kind of satellite | That speed is the reason |
| undecided (p between 0.001 and 0.05) | any | Nothing firm about the speed; claim 2 is reported as it stands | |
| not confirmed | 3 and 4 not confirmed, claim 2 above 0.5 | Most of the wobble is the same at any speed. The satellite's speed then cannot serve as a ruler for height in ZTF images | Which shared source it is: shake, dome air or unswept air |
| not confirmed | 3 and 4 not confirmed, claim 2 undecided | No conclusion | |
| not confirmed | 3 and 4 not confirmed, claim 2 "follows the satellite" | Contradictory; no conclusion | |
| not confirmed | 3 or 4 confirmed | Unexpected: wind matters, speed does not. Reported as such, not explained without new data | |
| void | void | Too few usable streaks; nothing is concluded | |

Claim 4 or 5 confirmed without the ones before it is reported, but does not move the result to a higher row.
"Not confirmed" for claims 3 to 5 includes "undecided" and "not shown"; which of the two it is, is always stated.
Earlier results speak against a detector pattern as the only source: the wobble follows the seeing and the airmass, and its link with the brightness follows the wind (`docs/prereg_wind_test_2.md`). They are not part of this test and may be mentioned only as such.

## Sample (fixed; `docs/slow_satellites/passes.csv`)
Made by `scripts/slow_satellites/sample.py` and `inputs.py` from orbits, ZTF's exposure log and the Starlink table; no image was used.
- **Slow group, 136 passes on 39 nights:** every catalogued object with a radar cross-section of at least 3 m2 that crosses a 30 s exposure at 150 to 600 arcsec/s above 30 degrees, with at least 3 Starlink passes measured within 1.5 hours. One pass per satellite and night, the one that is longest in one image;
  in that image for at least 4 s; at least 3 of the 4 frequencies of the band free of pixel-grid lines at the predicted angle and speed. The speed limits hold for the median over the exposure; inside the image the slow group reaches 151 to 602 and the control group 889 to 1814 arcsec/s. Median speed 303 arcsec/s (10-90%: 166 to 558), median range 4,100 km. One pass (COSMOS 1783 on 2023-10-10) turned out to have only two usable Starlink passes and will drop out.
- **Control group, 75 passes on 38 nights:** the same at 900 to 1700 arcsec/s, not Starlink, apogee up to 1300 km, at least 1.8 s in the image; on each night the two closest in elevation to the slow ones. It shows whether old satellites and rocket stages differ from Starlink for another reason than speed.
- **Left out:** images on disk and satellites already seen on the same night, among them all chance streaks of the feasibility study.
- **Starlink reference** (`starlink_reference.csv`): measured already, 1879 quadrants. Six nights of the first 2022 sample use the old fit, all others the own-bins fit; on quadrants measured with both, the two differ by 0.003 in log10 (reviewer).
- **Winds** (`winds.csv`): one ERA5 profile for the evening and one for the morning of each night.
- The public tables leave out the predicted sky positions, ranges and motions, because these come from Space-Track orbits. An earlier version of the list, with these columns, is in the history of the working branch (commit a1bbe7b); whether it is removed is the owner's decision. The full tables are fixed by their checksums (`inputs.sha256`), which the script verifies.
- **Download:** 211 science images of 38 MB, 8 GB, about 3.5 hours at the usual rate. One IRSA stream through `scripts/fetch_supervised.py` with `scripts/ztf_slow_fetch.py`. Masks are not needed.
- **Missing images:** the download stops at an image after two failed attempts. If that happens on each of two different days, the image is declared lost, listed here, and not replaced (the count is cleared by hand once, on the second day). The decision is taken before any image is measured; the script refuses to drop a pass whose image is there.

## Measurement (`scripts/ztf_slow_test.py measure`)
1. Search within 150 px and 0.6 degrees of the predicted line; straight line; longest lit run; own-bins fit (`streakfit.py`); series as for Starlink. Offset and angle of every streak are listed with the result, so that a wrong satellite can be recognised.
2. Power: Welch spectrum with 0.4 s segments; white noise from the top of the streak's own spectrum; correction for the blur along the streak; mean over the free frequencies from 15 to below 25 Hz, scaled with f^2 to 25 Hz. The Starlink reference is measured by the same function.
3. **Cuts, none of which uses the streak's own wobble:** not found; wrong angle (more than 1 degree); image flagged as unusable by ZTF (INFOBITS bit 25); shorter than 3 s (control 1.5 s); more than 10% of the bins below 20% of the median light or without a fit; fewer than 3 free frequencies;
   noise in the band above half of the Starlink reference. The last one compares with the Starlink level of the night, which also enters the result; the bias is about -0.01 in log10 (reviewer's estimate), against an expected effect of -0.7.
4. The step prints only how many streaks each cut removes. Technical errors are repaired before the test and noted here; a repeat of the step measures only the streaks that had failed and leaves all others as they are.

**Checked on streaks drawn with a known wobble** (`drawn_streaks.log`): the kept ones return 0.98 to 1.13 of the true power at 300 and 580 arcsec/s and 1.02 to 1.26 at 160 (1.20 for a wider image, reviewer). The error is upwards, so it works against claim 1 and raises the share by a few hundredths.
Flashing streaks and streaks that are dark for a third of the time are removed; flicker of 60% does no harm.

## Statistics (`scripts/ztf_slow_test.py test`, once)
- y = log10 of (power / airmass) over the median of the Starlink passes within 1.5 hours. Ratios below 0.05, negative ones included, are set to 0.05. This has little effect on claim 1 (about -0.01 if speed has no influence).
- **Claim 1:** mean of y over the slow streaks of each night, then a one-sided t-test over the nights; and the same mean minus that of the control group (Welch).
- **Claim 2:** share F fitted to y with (1 - F) x swept prediction + F, for eight models (layer at 6, 10, 14 km or HV-5/7; outer scale 8 or 25 m); night bootstrap. The result is the range over all eight.
- **Claim 3:** y against the prediction for layers at 6, 8 and 10 km after removing an offset and a power law in the speed; gain in chi-squared, with the sign of the slope, compared with 100,000 random exchanges of the nights' winds (evening and morning profile together).
- **Claim 4:** the same gain, compared with 100,000 draws in which every night keeps its wind speeds but all its winds are turned by one random angle out of 16.
- **Claim 5:** y against half the difference between the predictions for the true and for the reversed wind, after removing an offset, the power law in the speed, the mean of the two predictions, and the shape of shaking along the 10 km wind and along the surface wind (each Starlink pass with its own geometry). The gain is compared with 100,000 draws in which each night's wind is reversed or not at random.
  Seven choices of the removed terms were compared in simulations; this one was taken because without the two shaking terms up to a third of the mixtures without swept air pass.

## Decision rules
- **Void:** fewer than 12 nights or 20 streaks in the slow group, or fewer than 10 control streaks.
- **Claim 1** confirmed: p <= 0.001 and lower than the control group at p <= 0.05. If only the first holds: "lower than Starlink, but not shown to be lower than the control group". Not confirmed: p > 0.05. Otherwise undecided.
- **Claim 2:** "most of the power follows the satellite" if the upper 95% limit is below 0.5 in all models; "most does not" if the lower limit is above 0.5 in all; otherwise undecided.
- **Claims 3, 4 and 5,** each: confirmed with a positive slope and p <= 0.01; not shown with a negative slope or p > 0.05; otherwise undecided.
- **"Air swept by the satellite"** may be said only if claims 1, 3, 4 and 5 are all confirmed.

## Power (`test_power.log`; 630 simulated tests per row)
Streaks survive by brightness, scaled from 60 large objects on disk (`yield.log`: about 98 of 136 bright enough), and a further 15 or 55% are lost at random to flashing, gaps and the like. Their noise follows from the brightness. Scatter 0.2 per streak and 0.12 per night. Share of simulated tests in %, for 44 / 83 usable slow streaks:

| Truth | Claim 1 | Claim 2 "follows" | Claim 3 | Claim 4 | Claim 5 | 1, 3, 4 | **1, 3, 4, 5** |
|---|---|---|---|---|---|---|---|
| Swept air, 10 km, ERA5 wrong by 5 m/s per component | 100 / 100 | 100 / 100 | 98 / 100 | 91 / 100 | 40 / 71 | 90 / 100 | **40 / 71** |
| Swept air, HV-5/7, outer scale 8 m, ERA5 wrong | 100 / 100 | 100 / 100 | 89 / 100 | 80 / 97 | 24 / 45 | 76 / 96 | **24 / 45** |
| Swept air, another of the eight models every night, ERA5 wrong | 100 / 100 | 100 / 100 | 83 / 99 | 77 / 96 | 25 / 49 | 73 / 96 | **23 / 49** |
| Swept air, 14 km | 100 / 100 | 100 / 100 | 28 / 64 | 63 / 94 | 22 / 51 | 26 / 64 | **9 / 38** |
| Swept, 10 km, a quarter shared by all objects, ERA5 wrong | 99 / 100 | 90 / 98 | 40 / 66 | 29 / 49 | 9 / 11 | 25 / 43 | **5 / 9** |
| Swept, 10 km, half shared, ERA5 wrong | 61 / 91 | 1 / 1 | 9 / 14 | 9 / 12 | 3 / 3 | 4 / 5 | **0.6 / 1** |
| Speed has no influence | 0 / 0 | 0 / 0 | 1 / 0 | 1 / 1 | 1 / 1 | 0 / 0 | **0 / 0** |
| **Detector pattern** | 100 / 100 | 100 / 100 | 1 / 1 | 1 / 2 | 1 / 1 | 0.2 / 0.8 | **0 / 0.2** |
| Light moving on the satellite | 100 / 100 | 100 / 100 | 1 / 1 | 3 / 3 | 1 / 2 | 0.5 / 0.5 | **0.2 / 0** |
| Pattern + 25% shake, 10 km wind, all directions | 100 / 100 | 95 / 100 | 14 / 27 | 0 / 0 | 0 / 0 | 0.2 / 0 | **0 / 0** |
| Pattern + 10% shake along the 10 km wind | 100 / 100 | 100 / 100 | 57 / 89 | 39 / 62 | 1 / 0 | 34 / 60 | **0.6 / 0.5** |
| Pattern + 25% shake along the 10 km wind | 99 / 100 | 92 / 100 | 89 / 100 | 75 / 98 | 1 / 2 | 72 / 98 | **1 / 2** |
| Pattern + 50% shake along the 10 km wind | 44 / 87 | 15 / 23 | 99 / 100 | 95 / 100 | 2 / 2 | 43 / 86 | **1 / 2** |
| Pattern + 25% shake along the 5 km wind | 100 / 100 | 96 / 100 | 76 / 96 | 44 / 77 | 1 / 0 | 42 / 76 | **1 / 0.3** |
| Pattern + 10% shake along the surface wind | 100 / 100 | 100 / 100 | 12 / 30 | 12 / 21 | 0 / 0 | 6 / 15 | **0.2 / 0.3** |
| Pattern + 25% shake along the surface wind | 99 / 100 | 94 / 100 | 38 / 70 | 30 / 50 | 1 / 1 | 22 / 45 | **0.8 / 1** |
| Pattern + 50% shake along the surface wind | 59 / 91 | 19 / 22 | 56 / 91 | 39 / 77 | 3 / 4 | 20 / 68 | **0.5 / 4** |
| Pattern + 25% shake along 10 km wind, power ~ wind | 99 / 100 | 87 / 99 | 82 / 99 | 86 / 99 | 2 / 4 | 75 / 99 | **2 / 4** |
| Pattern + 25% shake, half along the 10 km wind | 100 / 100 | 98 / 100 | 50 / 83 | 12 / 21 | 0 / 0 | 11 / 21 | **0.2 / 0.3** |
| Light on satellite + 25% shake along 10 km wind | 100 / 100 | 100 / 100 | 100 / 100 | 93 / 100 | 2 / 2 | 92 / 100 | **2 / 2** |
| Pattern + 25% air moved by the wind only | 99 / 100 | 85 / 97 | 52 / 82 | 12 / 19 | 0 / 0 | 11 / 19 | **0.3 / 0.2** |
| Pattern + 50% air moved by the wind only | 55 / 91 | 1 / 1 | 69 / 95 | 19 / 37 | 0 / 0 | 10 / 34 | **0.2 / 0.2** |

- **The rows without swept air are the reason for the table of outcomes.** Claims 1 and 2 cannot tell a detector pattern from swept air. Claims 1, 3 and 4 together are passed by a pattern with shaking along the wind in up to 99% of cases; with claim 5 no row exceeds 4%.
- How likely such shaking is: earlier results find no rise of the wobble with the surface wind and put shake and dome air at no more than about a fifth of the power (`docs/ztf_record.md`). The rows with the 10 km wind are an upper bound.
- **The speed question is nearly certain to be answered; the cause is not.** If the air is swept and no more than a quarter of the wobble is shared, claims 1, 3 and 4 are all confirmed in 25 to 100% of cases and all four in only 5 to 71%. It depends on the height of the air, on how much is shared and on the number of usable streaks.
- Optimistic: the wind error is the same at all heights, and the scatter is the one of the seen nights.

## What has been seen
- The Starlink wobble of all 39 nights and the winds.
- 22 chance streaks of slower satellites, which suggested this test (`docs/slow_satellites.md`), and the same kind of streaks in the rehearsal of this script (`rehearsal.log`, 14 kept, too few for a verdict): slow ones below and fast ones above Starlink. None is in the sample.
- None of the 211 planned images.

## Changes after the first review (2027-01-02)
A reviewer with fresh context derived the prediction with own code, rebuilt the sample and found no error in them. "Ready after the changes below":
- Claim 4 is new. The reviewer showed that a detector pattern plus wind-driven motion passes claim 3 in 11 to 81% of cases without any swept air.
- "Claim 1 confirmed" now says "part of the wobble", not "most".
- The table of outcomes covers all combinations; the control-group case has its own verdict; rules for lost images, repeated measurement and flagged images.
- The power simulation is harder: other air every night, losses and noise by brightness, mixtures without swept air.
- The speed is now that inside the image, not the median over the exposure. With it some passes of the first list had too few free frequencies, so the list was made again by the same rules (130 to 136 slow passes).

## Changes after the second review (2027-01-02)
A second reviewer with fresh context read the changed version: "ready after the changes below" (`docs/slow_satellites/review2.md`).
- **Claim 5 is new.** The reviewer showed that a detector pattern with shaking along the wind passes claims 1, 3 and 4 without any swept air, in up to 98% of cases, and proposed the test of the wind's sign. Both were reproduced with own code (`testpower.py`). The earlier text said that no such mixture could pass; that was wrong.
- The simulation now gives every Starlink pass its own geometry. Before, it took that of the slow pass, which made air moved only by the wind look less dangerous.
- "Speed" is now "speed or distance", and the row for claim 1 without the wind claims says when it does count against swept air.
- The rule for lost images fits what the download script does; the measuring script refuses wrong lists.
