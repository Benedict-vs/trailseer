# DRAFT, NOT REGISTERED: does the satellite's speed set the strength of the streak wobble?

**Status (2027-01-02): draft for review. No image of the planned passes has been requested. It becomes a pre-registration only when the project owner approves the final text and it is committed as `docs/prereg_slow_satellites.md`.**
Basis: `docs/slow_satellites.md` (feasibility, exploratory).

## Question
If a satellite sweeps the line of sight through the air, a slower satellite must show less wobble at a fixed frequency. Starlink satellites are too alike, and OneWeb too similar to them, to test this.
Satellites on high orbits cross ZTF images at 150 to 600 arcsec/s, against about 1600 for Starlink.

## Claims
1. **Speed.** At 15-25 Hz the wobble power of slow satellites is lower than that of Starlink on the same night, after dividing both by the airmass.
2. **Share.** How much of Starlink's wobble power would also be there for a satellite that does not move ("share that does not follow the satellite").
3. **Wind.** Among the slow satellites, those on nights with more wind at 6 to 10 km along the right direction wobble more, as the night's own wind predicts. Any power law in the speed is removed first.

Claim 3 is needed because claim 1 has a rival that is not air: a pattern fixed on the detector, or an error of the fit that repeats from pixel to pixel. Its power at a fixed frequency is proportional to the speed, which looks almost the same as swept air
(expected log10 ratio about -0.7 in both cases). Such a pattern knows nothing of the wind.

## What each outcome would and would not show
| Claim 1 | Claim 3 | Shows | Does not show |
|---|---|---|---|
| confirmed | confirmed | The strength of the wobble depends on the satellite's speed, and on the wind of the night. A detector pattern alone is excluded. Air swept by the satellite and moved by the wind is the simplest explanation | The height of the air or a turbulence profile; that all of the wobble is swept (see claim 2); anything above 25 Hz |
| **confirmed** | **undecided or not shown** | **The strength falls with the satellite's speed. So most of the wobble is not motion that every object in the image shares, such as telescope shake, dome air or the ordinary dancing of star images** | **That air is the cause. A detector pattern would give the same result and stays possible. It would also not count against swept air: for air at 14 km, or if a quarter of the wobble does not follow the satellite, claim 3 is missed in 40 to 75% of cases (table below). The word "swept" may then not be used for the result** |
| undecided | any | Nothing firm. Possible if about half of the wobble follows the satellite, or if the fast control satellites are low as well | |
| not confirmed | not confirmed | With claim 2 above 0.5: most of the wobble is the same at any speed. The satellite's speed then cannot serve as a ruler for height in ZTF images | Which of the shared sources it is: shake, dome air or unswept air |
| not confirmed | confirmed | Unexpected: wind matters, speed does not. To be reported as such and not explained without new data | |

Earlier results speak against a detector pattern as the only source: the wobble follows the seeing and the airmass, and its link with the brightness follows the wind (`docs/prereg_wind_test_2.md`). They are not part of this test and may be mentioned only as such.
**Claim 2 counts power that does not follow the speed. Only if claims 1 and 3 are both confirmed may the rest be called swept air.**

## Sample (fixed; `docs/slow_satellites/passes.csv`)
Made by `scripts/slow_satellites/sample.py` and `inputs.py` from orbits, ZTF's exposure log and the Starlink table; no image was used.
- **Slow group, 130 passes on 39 nights:** every catalogued object with a radar cross-section of at least 3 m2 that crosses a 30 s exposure at 150 to 600 arcsec/s above 30 degrees, with at least 3 Starlink passes measured within 1.5 hours. One pass per satellite and night, the one that is longest in one image;
  in that image for at least 4 s; at least 3 of the 4 frequencies of the band free of pixel-grid lines at the predicted angle. Median speed 306 arcsec/s (10-90%: 164 to 561), median range 4,100 km.
- **Control group, 75 passes on 38 nights:** the same at 900 to 1700 arcsec/s, not Starlink, at least 1.8 s in the image; on each night the two closest in elevation to the slow ones. It shows whether old satellites and rocket stages differ from Starlink for another reason than speed.
- **Left out:** images on disk and satellites already seen on the same night, among them all chance streaks of the feasibility study.
- **Starlink reference** (`starlink_reference.csv`): measured already, 1871 quadrants. Nights of the first 2022 sample use the old fit, all others the own-bins fit.
- **Winds** (`winds.csv`): one ERA5 profile for the evening and one for the morning of each night.
- **Download:** 205 science images of 38 MB, 7.8 GB, about 3 hours at the usual rate. One IRSA stream through `scripts/fetch_supervised.py` with `scripts/ztf_slow_fetch.py`. Masks are not needed.

## Measurement (`scripts/ztf_slow_test.py measure`)
1. Search within 150 px and 0.6 degrees of the predicted line; straight line; longest lit run; own-bins fit (`streakfit.py`); series as for Starlink.
2. Power: Welch spectrum with 0.4 s segments; white noise from the top of the streak's own spectrum; correction for the blur along the streak; mean over the free frequencies from 15 to below 25 Hz, scaled with f^2 to 25 Hz. The Starlink reference is measured by the same function.
3. **Cuts, none of which uses the wobble strength:** not found; wrong angle (more than 1 degree); shorter than 3 s (control 1.5 s); more than 10% of the bins below 20% of the median light or without a fit; fewer than 3 free frequencies; noise in the band above half of the Starlink reference.
4. The step prints only how many streaks each cut removes. Technical errors are repaired before the test and noted here.

**Checked on streaks drawn with a known wobble** (`drawn_streaks.log`): the kept ones return 0.98 to 1.13 of the true power at 300 and 580 arcsec/s and 1.02 to 1.26 at 160. The error is upwards, so it works against claim 1 and raises the share by a few hundredths.
Flashing streaks and streaks that are dark for a third of the time are removed; flicker of 60% does no harm.

## Statistics (`scripts/ztf_slow_test.py test`, once)
- y = log10 of (power / airmass) over the median of the Starlink passes within 1.5 hours. Ratios below 0.05, negative ones included, are set to 0.05; this can only weaken claim 1.
- **Claim 1:** mean of y over the slow streaks of each night, then a one-sided t-test over the nights; and the same mean minus that of the control group (Welch).
- **Claim 2:** share F fitted to y with (1 - F) x swept prediction + F, for eight models (layer at 6, 10, 14 km or HV-5/7; outer scale 8 or 25 m); night bootstrap. The result is the range over all eight.
- **Claim 3:** y against the prediction for layers at 6, 8 and 10 km after removing an offset and a power law in the speed; gain in chi-squared, with the sign of the slope, compared with 100,000 random exchanges of the nights' winds (evening and morning profile together).

## Decision rules
- **Void:** fewer than 12 nights or 20 streaks in the slow group, or fewer than 10 control streaks.
- **Claim 1** confirmed: p <= 0.001 and lower than the control group at p <= 0.05. Not confirmed: p > 0.05. Otherwise undecided.
- **Claim 2:** "most of the power follows the satellite" if the upper 95% limit is below 0.5 in all models; "most does not" if the lower limit is above 0.5 in all; otherwise undecided.
- **Claim 3** confirmed: positive slope and p <= 0.01. Not shown: negative slope or p > 0.05. Otherwise undecided.

## Power (`test_power.log`; 840 simulated tests per row, scatter 0.2 per streak and 0.12 per night)
| Truth | 32 streaks: claim 1 / claim 2 "follows" / claim 3 confirmed | 64 streaks |
|---|---|---|
| Swept air, 10 km, outer scale 25 m | 100 / 100 / 99% | 100 / 100 / 100% |
| the same, ERA5 wrong by 5 m/s per component | 100 / 100 / 92% | 100 / 100 / 100% |
| Swept air, HV-5/7, outer scale 8 m, ERA5 wrong by 5 m/s | 99 / 99 / 73% | 100 / 100 / 96% |
| Swept air, 14 km | 100 / 100 / **24%** | 100 / 100 / **60%** |
| 10 km, a quarter does not follow, ERA5 wrong | 98 / 85 / **27%** | 100 / 97 / **58%** |
| 10 km, half does not follow, ERA5 wrong | 59 / 1 / 7% | 80 / 1 / 12% |
| **Detector pattern** | **100 / 100** / 0% | **100 / 100** / 2% |
| Speed has no influence | 0 / 0 / 1% | 0 / 0 / 2% |

- **The detector-pattern row is the reason for the table of outcomes:** claims 1 and 2 cannot tell it from swept air.
- **Number of streaks:** unknown before the download. Scaling the brightness of 60 large objects on disk to the planned passes gives about 94 of 130 bright enough (`yield.log`). Flashing and dark ones are lost on top, so 40 to 80 are expected.
- Optimistic: one kind of air for all nights, and a wind error that is the same at all heights.

## What has been seen
- The Starlink wobble of all 39 nights and the winds.
- 22 chance streaks of slower satellites, which suggested this test (`docs/slow_satellites.md`), and the same kind of streaks in the rehearsal of this script (`rehearsal.log`, 14 kept): slow ones below and fast ones above Starlink, as expected. None is in the sample.
- None of the 205 planned images.
