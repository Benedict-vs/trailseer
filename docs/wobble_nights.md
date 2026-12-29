# How similar is the wobble from image to image and from night to night? (exploratory, 2026-12-29)

Question from Benedict, 23 December. Plan, fixed before any number was computed: `docs/spec_wobble_nights.md`. What was added after the plan is marked.
Scripts: `scripts/ztf_wobble_nights_table.py`, `ztf_wobble_nights.py`, `ztf_wobble_nights_figure.py`; full output `docs/wobble_nights.log`; figure
`figures/ztf_wobble_nights.png`. Data: 1483 usable quadrants of Starlink streaks, 656 passes, 35 nights of 2022 (first sample 11 nights, confirmation
sample 16, wind test 8; the plan said 12 and 15 for the first two). Wobble series of the frozen fit. Nothing was downloaded. All data had been seen before in other analyses.

A reviewer with fresh context checked this text with own code before it was merged; the corrections are listed at the end.

## Answer
- **The wiggle itself does not repeat.** At 5-45 Hz two exposures have no common waveform; a common part of 30% of the power would have been seen, one of 10% not clearly.
- **Its spectrum has nearly the same shape every night** at 15-75 Hz: the ratio of 45-75 Hz to 15-45 Hz scatters by 8% between nights.
- **Its strength differs.** At equal elevation and satellite speed, two sections of one streak a second or two apart differ in power by typically a factor of 1.2, two streaks of the same hour by 1.6 and two streaks of different nights by 2.1.
- **Nights with blurrier stars wobble more.** Known from two samples; the eight nights of the wind test show the same slope. It explains roughly 40% of the variance between nights. ERA5 winds add nothing clear to it.
- **The horizontal excess** (`docs/wind_sign_result/second_signal.md`) partly follows the night's wobble power. It does not grow with the wind, and it is not stronger just after the shutter opened. This fits air better than shaking by wind or
  shutter. It is no proof: the seeing is too coarse a measure to test it, and dome air and fast low layers stay possible.

## 1. Strength (15-45 Hz)
Scatter (standard deviation) of log10 power on each level after removing airmass and angular rate and the sampling error (error: night bootstrap). The levels add up: two streaks of different nights differ by the square root of twice the sum of the squares.
The 15-45 Hz strength exists for 1337 of the 1483 quadrants (595 streaks); in the others, mostly close to a pixel axis, the pixel-grid mask leaves too few frequencies.

| | Scatter [dex] | As a factor |
|---|---|---|
| Sections (quadrants) of one streak, seconds apart | 0.086 +- 0.006 | 1.22 |
| Streaks of one night | 0.153 +- 0.008 | 1.42 |
| Nights | 0.198 +- 0.043 | 1.58 |
| Nights without 2022-11-24 (five to six times the usual power, reason unknown; added after the plan) | 0.151 | 1.42 |

Typical difference of two sections against the time between them (same units): 0.09 within 2 s, 0.12 at 2-10 s, 0.17 at 10-40 s, 0.19 from 1 to 15 min, 0.20 at 15-45 min, 0.22
at 45-120 min, 0.31 at 4 to 14 h (evening against morning), 0.33 for different nights. So half of the rms difference (a quarter of the variance) is there after 10-40 s, and evening and morning differ
almost as much as two nights. Time and distance on the sky are mixed within one streak: its sections are also up to a few degrees apart.

## 2. Waveform and shape
**Waveform.** 6000 pairs of streaks from different exposures, at the same time after the shutter opened: the highest correlation within +-0.3 s is the same as with one partner reversed in time (difference -0.0008 +- 0.0010). A fully common waveform would give
+0.32, a common share of 30% of the power +0.024 and one of 10% +0.004 +- 0.002 (reviewer). The 4 Hz oscillation after the shutter opens lies outside the 5-45 Hz used here.

**Shape.** Scatter of the ratio 45-75 / 15-45 Hz: 0.06 dex within a streak, 0.04 between streaks, 0.03 between nights (8%; 12% among the eight nights of the wind test). For 10-15 / 15-45 Hz 0.10, 0.09 and 0.07 (18% between nights); part of this is the
oscillation after the shutter opens (section 5).

## 3. What goes with the strength
- **Seeing** (SEEING in the header, size of the star images). Slope of log power on log SEEING; Kolmogorov air would give 5/3 if the image size came from air alone.

| | Within nights | Between nights |
|---|---|---|
| Known before (first and confirmation sample) | +0.88 +- 0.21 | +1.55 |
| Eight nights of the wind test (not looked at before) | +1.21 +- 0.17 | +1.16 +- 0.36 |
| All | +1.00 +- 0.14 | +1.57 +- 0.37 (30 nights, rank correlation 0.60, p = 0.0005); without 2022-11-24 (added after the plan) +1.20 +- 0.27 |

  SEEING takes 37% of the variance between nights (reviewer's 68% interval: 29 to 49%). On the eight new nights alone the rank correlation is 0.71 (p = 0.047) and rests on the two nights with the worst seeing.

- **Wind.** Within nights nothing with header wind or ERA5 wind at 30 m, 4 km or 10 km. Between nights, wind taken alone, a weak link with the ERA5 wind at 4 km and 10 km (rank correlations 0.50 and 0.42,
  p = 0.005 and 0.02; slopes 0.31 +- 0.16 and 0.25 +- 0.15, where air carried by the wind alone would give about 1). Next to SEEING (added after the plan) 0.05 +- 0.15 and
  0.15 +- 0.12 are left. More wind at the telescope goes with less wobble, not more (-0.57 +- 0.23), and this hangs mostly on 2022-11-24 (next to SEEING -0.65 +- 0.16 with and -0.29 +- 0.17 without that night).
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
| For comparison: a free size on every night (31 more numbers) | +345 | |

  So the wobble power takes about a third of what a free size on every night would take; a strict proportionality does not fit either (reviewer: chi-squared 68 for 24, 139 for a constant size).
  SEEING cannot test this: if the excess were exactly proportional to the wobble power, SEEING^(5/3) would gain only +13, between -14 and +39 (reviewer).
  No single night carries the gain: without any one of them the gain stays between +64 and +136. Without 2022-12-19 (weakest wobble, no excess) and 2022-11-24 it is +63 (about 1%).
- **No artefact found** (reviewer, own code): the gain stays when the section's own power is taken out of the weights, when the excess is taken from half of the streaks and the power from the others, and when the own wind is not subtracted.
  One check is borderline: with the power taken only from streaks that are not in the brightness link the gain is -3, where equally many streaks drawn from all give +92 (5 to 95%: -3 to +146).
- **Not stronger after the shutter opened** (added after a hint from the shutter analysis), in 1e-5 arcsec^2/Hz, V_up - V_right:

| Time since opening | First | Confirmation | New |
|---|---|---|---|
| 0-3 s | -5.9 +- 2.4 | -5.5 +- 2.4 | -3.4 +- 2.2 |
| 0-8 s | -2.9 +- 1.4 | -0.8 +- 1.8 | -4.5 +- 1.2 |
| 8-40 s | -3.1 +- 0.5 | -3.4 +- 1.1 | -6.3 +- 0.7 |

  Together the size in the first 3 s is 0.84 +- 0.31 of the later one (reviewer). Vibration set off by the shutter or the slew should die away. This says nothing about other shaking.
- **Reading.** For shaking, the size would have to follow the strength of the turbulence by chance. Of the two signs of air named in the plan, wobble power and SEEING, only the first is seen, and the second could not have been seen. The excess fits
  air better than shaking by the wind or the shutter. It does not say which air: turbulence with a preferred axis, dome air, air that is not frozen and low layers faster than ERA5 would all follow the wobble power. Averaged over each sample the
  excess is 0.18 to 0.33 of the wobble power at 20 Hz and airmass 2; single nights run from about 0 to 0.8.

## 5. Two side results
**The direct test does not show the excess in the strength.** If image motion is stronger along the horizontal, streaks that measure the horizontal should wobble more. Direction, elevation and angular
rate of a satellite are tied together by its orbit, so this effect and the dependence on the rate can stand in for each other. Coefficient, 1 = the expected size, 0 = no difference:

| | First | Confirmation | New | All, common exponents | All, exponents free in each sample |
|---|---|---|---|---|---|
| As planned, one size per sample | -1.72 +- 0.94 | -0.32 +- 1.49 | -0.63 +- 0.62 | -0.09 +- 0.41 | -0.93 +- 0.50 |
| Size follows the night's power (added after the plan) | -1.07 +- 1.24 | -0.06 +- 1.99 | +1.05 +- 0.86 | +0.84 +- 0.50 | -0.05 +- 0.75 |

- By the plan's rule the planned version is **undecided** with common exponents (2.7 standard errors below 1) and on the edge of "contradicted" with exponents free in each sample. The plan did not say which of the two counts.
- The version added later decides nothing either way.
- **An idea, not a result** (added after the plan): put in at the size that follows the night's power, the excess changes the rate exponent of the wobble from 0.60 +- 0.10 to 1.01 +- 0.09 and the airmass exponent from 1.81 to 2.30 +- 0.14; one layer swept by the
  satellite gives 1 and 2. So the weak dependence on the satellite's speed, open since December, and the horizontal excess may be connected. Against it: any term correlated with the rate moves the exponent; the airmass exponent overshoots; the first
  sample has a rate exponent of 1.02 without the term and 1.28 with it; and the likelihood does not ask for it (-2 ln L better by 2 with common exponents, worse by 1.8 with free ones; worse by 4 and 6.3 for one size per sample; values with free exponents from the reviewer).

**The telescope's oscillation after the shutter opens reaches the 10 Hz bin.** With the usual 0.2 s segments the 10-15 Hz power is 2.2 times higher in the first 2 s and 1.7 times at 2-4 s
(more at 10 Hz itself: by rounding of the segment length the 15 Hz bin falls into this band in half of the quadrants and into 15-45 Hz in the others). With 0.8 s segments (added after the plan) the excess lies below 7.5 Hz and nothing clear is seen from 7.5 to 75 Hz, so the
10 Hz bin only picks up leakage from about 4 Hz. In the first 1.5 to 2 s the 45-75 Hz power is higher by 1.2 +- 0.14, a weak hint. An analysis that uses 10 Hz with 0.2 s segments should leave out the first 4 to 5 s or start at 15 Hz.

**Seen but not explained:** a wobble along north-south is stronger than one along east-west by 10^(2 x 0.04) = 1.2 at 15-45 Hz and 1.3 at 45-75 Hz (3 to 5 standard errors), less without streaks close to the pixel axes (added after the plan)
(0.02 +- 0.02 and 0.04 +- 0.02 instead of 0.04 and 0.06). It may come from the pixel grid.

## Limits
- Exploratory throughout. About ten quantities were compared with the strength and six with the excess.
- SEEING is one number per image and includes optics and focus. For the first sample it was taken from one quadrant per streak.
- ERA5 winds are model winds of the cached hour nearest in time.
- The strengths come from the frozen fit, whose last step is not unique (`docs/prereg_wind_sign.md`); the first sample was fitted on another computer than the other two.

## Corrections after the review (same day, before the merge)
A reviewer with fresh context recomputed the main numbers with own code and found no error that changes them, and no artefact behind section 4. Changed because of the review: the direct test is given per sample and with free exponents, and the idea about the
satellite's speed with what speaks against it; the relation with the wobble power is called partial, with the comparison to a free size on every night; dome air and fast low layers are named; the factors in the answer are now differences between two
sections and not standard deviations; the waveform statement rests on the search within +-0.3 s and gives its limit (equal-time correlation, quoted before, cannot show it, because the orbit clocks differ by tenths of a second); wind and SEEING are fitted together; the first 3 s after
the shutter opened are given; additions to the plan are marked throughout.
