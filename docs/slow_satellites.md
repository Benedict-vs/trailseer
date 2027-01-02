# Can ZTF settle whether the satellite's speed sets the wobble spectrum? (feasibility, 2027-01-02, exploratory)

No image was downloaded, nothing was registered and no frozen test was rerun. Scripts: `scripts/slow_satellites/`, logs: `docs/slow_satellites/`, figure: `figures/ztf_slow_satellites.png`.
Reviewed on the same day by a reader with fresh context; corrections are listed at the end.

## Answer
- **With Starlink and OneWeb alone: no.** That is why the earlier tests ended undecided.
- **With slower satellites: very likely yes.** Old rocket stages on high or elongated orbits cross ZTF images at 150 to 600 arcsec/s, 3 to 10 times slower than Starlink (about 1600), at the same elevations.
  If the satellite sweeps the air, their wobble at 15-25 Hz must be 4 to 9 times weaker than Starlink's on the same night. If its speed does not matter, it must be the same.
- 106 such passes lie on 39 nights whose Starlink images are already on compgpu10. One image per pass is 38 MB, about **4 GB** in all.
- 22 slower satellites were found by chance in images already on disk. Their wobble does fall with speed, about as swept air predicts. This is a hint from seen images, with only four streaks below 600 arcsec/s, and no test.

## Why the earlier tests could not decide
| | Speed against Starlink | Expected wobble power at 15-45 Hz, swept air | Problem |
|---|---|---|---|
| Starlink among themselves | within a factor of about 2 | | speed and airmass are tied by the orbit (correlation -0.89 within a night, `docs/ztf_record.md`): with airmass exponent 1 imposed the speed exponent is +0.09, with 2 it is +0.76 (2510 quadrants, 51 nights) |
| OneWeb | 0.6 | 0.37 to 0.66 | small contrast once the wind is included; faint; few nights with both |
| **Rocket stages, 150-600 arcsec/s** | 0.1 to 0.4 | **about 0.1 to 0.35** | needs new images |
| Navigation satellites, 35 arcsec/s | 0.02 | about 0.05 to 0.2 | the image takes 30 ms to move one pixel: nothing is left above about 6 Hz |

Expected values: frozen layers at 6, 10 or 14 km or HV-5/7, outer scale 8 or 25 m, ERA5 winds of 33 hours (`expected.log`). Below about 300 arcsec/s the wind, not the satellite, moves the air through the beam, so the wobble stops falling.

## What the images on disk show (exploratory)
All objects of the Space-Track catalogue were propagated through the 895 exposures on compgpu10. 22 streaks of 19 satellites (11 nights) are bright enough (peak at least 12 times the noise) and move at 190 to 1600 arcsec/s. Wobble power relative to Starlink on the same night, log10:

| Speed | Streaks | Measured | Swept air (range of models) | Speed has no influence |
|---|---|---|---|---|
| below 600 | 4 | -0.41 +- 0.12 | -0.71 to -0.30 | +0.05 |
| 600-900 | 8 | -0.16 +- 0.08 | -0.44 to 0.00 | +0.01 |
| above 900 | 10 | +0.13 +- 0.07 | +0.01 to +0.17 | +0.03 |

- Slope of log(power / airmass) on log speed: +0.93 +- 0.18 (bootstrap of the 11 nights), +0.82 +- 0.28 without the four slowest (`chance_slope.log`). So the wobble of these streaks does rise with speed. This was worked out after seeing them.
- Chi-squared with an assumed scatter of 0.2: 9 to 27 for swept air, 31 if speed has no influence, for 22 streaks. On its own this excludes neither.
- Share of the Starlink power that does not follow the satellite: 0.08 to 0.28 depending on the model, each about +- 0.12 or worse. The consistency scan of December asked for at least about 0.2.
- **They do not exclude a pattern fixed on the detector** (power proportional to speed, so a slope of +1; chi-squared 15).
- The brightness limit was chosen after seeing the streaks' brightness, not their wobble.

**Does the fit work on slow streaks?** Streaks drawn with a known wobble come back right at 15-25 Hz from 190 arcsec/s on (1.07 to 1.16 at 190, 0.98 to 1.04 from 350 on) and at 15-45 Hz from 350 arcsec/s on (1.02 to 1.11; `known_wobble_rates.log`, `known_wobble_angles.log`). At 190 arcsec/s 25-45 Hz is not usable.
Pixel-grid lines fall into the band for slow streaks; at some angles they leave no usable frequency.

## Proposed test
- **Images:** the 106 passes: rocket stages with a radar cross-section above 3 m2, 150 to 600 arcsec/s, above 30 degrees, at least 3 Starlink passes on disk within 1.5 hours, one pass per satellite and night, one image each (no mask needed). None has been looked at.
- **Yield:** of the large stages on elongated orbits found on disk all 8 streaks were bright enough (7 of them farther away and slower than the planned ones; scaled to 5000 km and 200 arcsec/s they stay above 30 times the noise), of the small SL-8 stages on low round orbits 2 of 10. 70 of the 106 are on elongated orbits. After the pixel-grid loss 30 to 60 usable streaks are realistic.
- **Claim 1:** the power at 15-25 Hz (15-45 Hz above 350 arcsec/s) is lower than without an influence of the speed. Nights are the units.
- **Claim 2:** the share that does not follow the satellite, with its range over the models fixed in advance. This is also what the planned star test (`docs/prereg_crm_star_test.md`) asks, with images anyone can fetch.
- **Claim 3, against a detector pattern:** among the slow satellites the power follows the night's wind at 6 to 14 km.

**Power** (simulated on the real candidates, scatter 0.25 per streak and 0.12 per night; `power.log`, `detector_pattern.log`):

| True share that does not follow the satellite | Claim 1 at 3 standard errors, 26 streaks | 53 streaks |
|---|---|---|
| 0 | 100% | 100% |
| 0.25 | 99% | 100% |
| 0.5 | 66% | 92% |
| 1 (speed has no influence) | 0% | 1% |

The share itself would be known to about +- 0.06 from the noise; the choice of model adds roughly 0.1. Claim 3 reaches 3 standard deviations in at least 95% of cases, but this assumes that ERA5 gives the right wind and the layer is known. That is optimistic: in the wind tests the signal was less than half of the prediction.

## Confounders
| Confounder | Handling |
|---|---|
| Airmass | matched within about 0.2 in log power by the choice of passes; no regression on airmass needed |
| Turbulence changes in the night (evening and morning differ by a factor of 2) | Starlink within 1.5 hours; night as unit |
| Detector pattern fixed in pixels: predicts nearly the same drop (-0.78 against -0.63 to -0.96) | only the claims on the wind separate it (claims 3 to 5 of the registered test). Claim 1 alone would not prove swept air |
| Blurring along the streak, larger for slow satellites | correction checked with known wobble; no band where less than 15% of the power is left |
| Noise of faint streaks | noise taken from each streak; negative powers must be kept, not dropped by a logarithm |
| Tumbling stages: brightness changes, light centre moving over a 10 m body (0.5 arcsec at 4000 km) | slow (seconds); would add wobble and so work against the claim. Flashing streaks need a cut fixed in advance |
| Pixel-grid lines in the band | mask; rule for the minimum number of frequencies |
| Unswept air near the ground, dome air, telescope shake | not separated from each other; together they are the share of claim 2 |

## Laptop data
- **OneWeb images (9 GB): not needed.** The contrast is too small to decide anything, and the three OneWeb tests are on record.
- **First 2022 Starlink sample (39 GB): not needed.** Its wobble series are on compgpu10. 13 of the 106 passes are on its nights; refitting those nights with the new fit would need the images, otherwise the old series serve or the 13 passes are left out.

## Before a registration
Fix the rules for brightness, flashing and pixel-grid loss; validate the fit on faint and flashing slow streaks; write the candidate list; have it reviewed by a fresh reader. The passes are not to be looked at before.

## Added later the same day
**The registered test differs from the proposal above.** `docs/prereg_slow_satellites.md` takes every large object, not only rocket stages, and works out pixel-grid lines and time in the image before choosing a pass: 136 slow passes on the same 39 nights. It adds 75 fast satellites as a control (8 GB in all)
and two more claims on the wind: its direction, and head wind against tail wind. The last one is needed because shaking of the telescope along the wind could pass all the others. Its power table replaces the one above: if the air is swept, the speed is nearly certain to be confirmed, but the cause only in 7 to 81% of cases.

**Corrections after the review:** the speed exponents quoted for Starlink alone had come from the fit with the chance streaks (+0.13 instead of +0.09); the OneWeb range began at 0.4; "speed matters" had been drawn from the chi-squared, which does not show it, and is now based on the slope; "the lead is carried by a few
of them" was wrong; one 96% was 95%.
