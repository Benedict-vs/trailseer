# How similar is the wobble from image to image and from night to night? (exploratory, 2026-12-29)

Question from Benedict, 23 December. Plan, fixed before any number was computed: `docs/spec_wobble_nights.md`. What was added after the plan is marked.
Scripts: `scripts/ztf_wobble_nights_table.py`, `ztf_wobble_nights.py`, `ztf_wobble_nights_figure.py`; full output `docs/wobble_nights.log`; figure
`figures/ztf_wobble_nights.png`. Data: 1483 usable quadrants of Starlink streaks, 656 passes, 35 nights of 2022 (first sample 11 nights, confirmation
sample 16, wind test 8; the plan said 12 and 15 for the first two). Wobble series of the frozen fit. Nothing was downloaded. All data had been seen before in other analyses.

## Answer
- **The wiggle itself never repeats.** Two exposures have no common waveform (mean correlation -0.002 +- 0.002 over 6000 pairs).
- **Its spectrum has nearly the same shape every night.** The ratio of 45-75 Hz to 15-45 Hz differs by only 8% from night to night.
- **Its strength differs.** At equal elevation and satellite speed the power differs by a typical factor of 1.2 between sections of one streak, 1.4 between
  streaks of one night and 1.6 between nights.
- **Nights with blurrier stars wobble more.** This was known from two samples and holds on the eight nights of the wind test. It explains about 40% of the
  variance between nights. The wind does not explain the rest.
- **The horizontal excess** (`docs/wind_sign_result/second_signal.md`) is larger on nights with more wobble, not on windier nights, and it is not stronger just after the
  shutter opened. That is what air does, and not what is expected of shaking by wind or shutter. It is no proof of air.

## 1. Strength (15-45 Hz)
Scatter of log10 power after removing airmass and angular rate and the sampling error (error: night bootstrap).

| | Scatter [dex] | Factor |
|---|---|---|
| Sections (quadrants) of one streak, seconds apart | 0.086 +- 0.006 | 1.22 |
| Streaks of one night | 0.153 +- 0.008 | 1.42 |
| Nights | 0.198 +- 0.043 | 1.58 |
| Nights without 2022-11-24 (five to six times the usual power, reason unknown) | 0.151 | 1.42 |

Typical difference of two sections against the time between them (same units): 0.09 within 2 s, 0.12 at 2-10 s, 0.17 at 10-40 s, 0.19 from 1 to 15 min, 0.20 at 15-45 min, 0.22
at 45-120 min, 0.31 at 4 to 14 h (evening against morning), 0.33 for different nights. So half of the difference in log power is there after 10-40 s, evening and morning differ
almost as much as two nights. Time and distance on the sky are mixed within one streak: its sections are also up to a few degrees apart.

## 2. Shape
Scatter of the ratio 45-75 / 15-45 Hz: 0.06 dex within a streak, 0.04 between streaks, 0.03 between nights (8%). For 10-15 / 15-45 Hz 0.10, 0.09 and 0.07; part of this is the
oscillation after the shutter opens (section 5).

## 3. What goes with the strength
- **Seeing** (SEEING in the header, size of the star images). Slope of log power on log SEEING; Kolmogorov air would give 5/3 if the image size came from air alone.

| | Within nights | Between nights |
|---|---|---|
| Known before (first and confirmation sample) | +0.88 +- 0.21 | +1.55 |
| Eight nights of the wind test (not looked at before) | +1.21 +- 0.17 | +1.16 +- 0.36 |
| All | +1.00 +- 0.14 | +1.57 +- 0.37 (30 nights, rank correlation 0.60, p = 0.0005); without 2022-11-24 +1.20 +- 0.27 |

- **Wind.** Within nights nothing with header wind or ERA5 wind at 30 m, 4 km or 10 km. Between nights a weak link with the ERA5 wind at 4 km and 10 km (rank correlations 0.50 and 0.42,
  p = 0.005 and 0.02; slopes 0.31 +- 0.16 and 0.25 +- 0.15, where air carried by the wind alone would give about 1). None with the wind at the telescope.
- **Time since the shutter opened:** no effect at 15-45 Hz.

## 4. The horizontal excess night by night
The excess is the size of the axis term in the link between wobble and brightness, V_right - V_up at 20 Hz and airmass 2.
- **As planned** (rank correlation over 26 nights): with the night's wobble power +0.44 (p = 0.02), with SEEING +0.12, header wind -0.29, ERA5 wind at 30 m +0.15 and 10 km -0.16, temperature +0.29.
  The plan asked for p below 0.008, so none counts as a hint.
- **Added after the plan**, using the errors of the sections: one size on all nights against one size times a quantity of the night. Null: the same factors dealt to the nights at random.

| Factor | Gain in chi-squared over the same size on all nights | Random deals that do as well |
|---|---|---|
| Night's wobble power | +126 (new +61, first +5, confirmation +61) | 0.04% |
| SEEING^(5/3) | +15 | 13% |
| Header wind, header wind squared | -105, -250 | 83%, 89% |
| ERA5 wind at 30 m, 10 km | -47, -202 | 17%, 90% |

  No single night carries this: without any one of them the gain stays between +64 and +136. Without 2022-12-19 (weakest wobble, no excess) and 2022-11-24 it is +63 (about 1%).
- **Not stronger after the shutter opened** (added after a hint from the shutter analysis): in the first 8 s against later -2.9 +- 1.4 / -3.1 +- 0.5 (first), -0.8 +- 1.8 / -3.4 +- 1.1 (confirmation), -4.5 +- 1.2 /
  -6.3 +- 0.7 (new) in 1e-5 arcsec^2/Hz. Vibration set off by the shutter or the slew should die away.
- **Reading.** For shaking, the size would have to follow the strength of the turbulence by chance. A shake that is itself a fixed share of the wobble on every night is not excluded by
  this, but the wobble follows seeing and airmass, which a shake has no reason to do. Turbulence with a preferred axis is now the more likely of the two causes left. The excess is then a share of
  about 0.18 to 0.33 of the wobble power at 20 Hz and airmass 2.

## 5. Two side results
**The direct test cannot decide, but it points at an old puzzle.** If image motion is stronger along the horizontal, streaks that measure the horizontal should wobble more. Direction, elevation and angular
rate of a satellite are tied together by its orbit, so this effect and the dependence on the rate can stand in for each other:
- As planned (one size per sample): coefficient -0.09 +- 0.41, where 1 is the expected size: 2.7 standard errors below 1. By the plan's rule **undecided**.
- With a size that follows the night's power (added after the plan): +0.84 +- 0.50.
- Put in at its expected size, the excess changes the exponents of the wobble power: rate from 0.60 +- 0.10 to 1.01 +- 0.09, airmass from 1.81 to 2.30 +- 0.14. A layer swept by the satellite with the measured f^-2
  spectrum gives 1 and 2. **The weak dependence on the satellite's speed, open since December, may be the horizontal excess in disguise.** The likelihood does not prefer either description (-2 ln L differs by 2; by 4 the
  other way with one size per sample). An idea for a test, not a result.

**The telescope's oscillation after the shutter opens reaches the 10 Hz bin.** With the usual 0.2 s segments the 10-15 Hz power is 2.2 times higher in the first 2 s and 1.7 times at 2-4 s. With 0.8 s segments the
excess lies below 7.5 Hz and nothing is seen from 7.5 to 75 Hz, so the 10 Hz bin only picks up leakage from about 4 Hz. An analysis that uses 10 Hz with 0.2 s segments should leave out the first 4 to 5 s or start at 15 Hz.

**Seen but not explained:** a wobble along north-south is stronger than one along east-west by 10^(2 x 0.04) = 1.2 at 15-45 Hz and 1.3 at 45-75 Hz (3 to 5 standard errors), less without streaks close to the pixel axes
(0.02 +- 0.02 and 0.04 +- 0.02 instead of 0.04 and 0.06). It may come from the pixel grid.

## Limits
- Exploratory throughout. About ten quantities were compared with the strength and six with the excess.
- SEEING is one number per image and includes optics and focus. For the first sample it was taken from one quadrant per streak.
- ERA5 winds are model winds of the cached hour nearest in time.
- The strengths come from the frozen fit, whose last step is not unique (`docs/prereg_wind_sign.md`); the first sample was fitted on another computer than the other two.
