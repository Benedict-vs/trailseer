# The second signal in the wind-sign data (exploratory, 2026-12-29, 16:08 UT)

Post hoc, on data already seen; no weight in the verdict of the wind-sign test. Script: `scripts/ztf_image_motion_axis.py`.

**Result.** The second quarter-period signal is what image motion gives when it is larger along the horizontal than along the vertical. The review
had described it as a constant vector along the image x axis; that description fits one sample only. The new one has one free number per sample. Its
sign and its axis are the same in all three samples. Its size is not: it is twice as large in the new sample as in the other two, and it differs
between nights by more than the errors. **Why** the motion is larger along the horizontal is not known.

This text was corrected on the same day after a second reviewer with fresh context had checked it, before it was merged.

## Why unequal motion gives a quarter-period signal
Image motion along the streak bunches and spreads the light, F = -(1/omega) d(xi)/dt. Motion across it is the wobble W. If the motion has a preferred
axis at a slant to the streak, both contain the same movement, one as its derivative, so they are linked with a quarter-period shift. The link is
zero for streaks along or across the axis, largest at 45 degrees, and has opposite signs for the two directions of slant. For equal motion in both
directions it is zero.

## Numbers
Own 4 km wind and one term for V_up - V_right, the difference of the motion's power along the vertical and the horizontal, growing as (airmass - 1).

| | New sample | First 2022 sample | Confirmation sample |
|---|---|---|---|
| V_up - V_right at 20 Hz, airmass 2 [1e-5 arcsec^2/Hz] | -5.9 +- 0.6 | -3.1 +- 0.5 | -2.9 +- 0.9 |
| Gain added by this one number | 669 | 204 | 90 |
| Highest gain in 1000 trials with random signs per pass | 219 | 55 | 48 |
| For comparison: gain added by the constant vector (two numbers) | 514 | 72 | 3 |
| Nights with this sign, of those with at least 8 sections | 7 of 8 | 8 of 8 | 10 of 10 |
| m of the own wind alongside | +0.184 +- 0.030 | +0.169 +- 0.036 | +0.214 +- 0.040 |

- **The size is not constant.** Night by night one common value does not fit: chi-squared 45 for 7 (new), 15 for 7 (first 2022 sample) and 83 for 9
  (confirmation sample). The low pooled value of the confirmation sample comes largely from one night (2022-12-19, -0.1 +- 0.9); 2022-10-07 gives
  -9.4 +- 1.3.
- **The axis was not put in.** With a free axis in the alt-azimuth frame the fit returns vertical/horizontal in all three samples: in the units of the
  table the part at 45 degrees is -0.3 +- 0.8, -1.0 +- 0.9 and -0.5 +- 1.2, against -5.9, -3.2 and -2.8 for the vertical/horizontal part. An axis fixed to the
  telescope (north-south/east-west) fits worse everywhere (gain 338, 45, 4).
- **Size.** The difference is a share of 0.34 to 0.39 (new) and 0.25 to 0.29 (confirmation), each +- 0.04 to 0.05, of each section's own wobble power times
  cos^2(elevation). The two values of each pair come from two separate estimates of the wobble power from the stored wobble
  series, the second reviewer's and ours (not part of the script). At 30 degrees elevation the motion's power is then about 1.2 to 1.35 times larger along the horizontal.
- **It replaces the constant vector** in the new sample: on top of this term the vector adds 36 instead of 514. In the other two it still adds 49
  and 43, not explained.

## What it changes for the wind-sign test
- The wind-following part stays, with m between 0.17 and 0.21 in the three samples.
- The evidence for it does not get stronger: with the term fitted for each frequency, G is 258 instead of 204, but 26 instead of 3 of the 14,833
  exchanges reach it (true winds: rank 184 of 40,320). For the 10 km layer still none does (rank 3).
- The third exchange loses its tie: with the term (as a share of the wobble power) removed, the true winds give 327 and the third exchange 217.
- m still scatters between nights (chi-squared 13.9 for 7, 22.7 before).

## What causes it
- **Not a drift of the air.** No single wind at 50 m to 10 km that is the same for all nights does as well.
- **Not simply the ground wind as measured.** Low air drifting with the wind from the image headers adds a gain of at most 66 of 669 in the new sample.
  With the ERA5 wind it is at most a third there (30 to 50 m; almost nothing at 500 m to 2 km), and so close to the ground it needs far more turbulence than the
  seeing allows.
- **Ordinary turbulence in winds of unknown direction is not enough** (possible cause named by the second reviewer; test below). Horizontal winds seen at a
  slant look more horizontal than vertical, and at these frequencies a drifting layer moves the image more along its drift. That gives the right sign
  and pattern, but far too little strength.
- **Open: turbulence with a preferred axis.** Belen'kii and Rye measured tilt variances 1.3 to 3.3 times larger along the horizontal than along the
  vertical at the Maui site ([SPIE 6304](https://doi.org/10.1117/12.679093)). The size here is at or below the lower end of that. Read as a summary only.
- **Open: shaking of telescope or dome along the horizontal.** Whether the term follows the wobble's own
  power, as air would, is not clear: this fits better in the confirmation sample and worse in the new one.
- **Two satellites in one exposure do not decide it.** Shaking, or air close to the telescope, would move both streaks together. In 12 pairs (8 older
  exposures and 3 exposures of the new nights) no shared motion along the horizontal is found (p = 0.77), but a shared motion of the full size would be found in only
  6% of trials, because the clocks of the two orbits are uncertain by some tenths of a second. With known clocks the same pairs would give about 4
  standard deviations.
- **A test that does not use the brightness** agrees in direction but is too uncertain: at airmass 2 the wobble power of streaks crossing vertically
  should be larger. Measured ratio at 25-45 Hz: 1.6 (new) and 1.4 (confirmation), both compatible with 1.

## Limits
- About 20 descriptions were tried on the same three samples before this one was found. One number at 10, 6 and 3 times its error in the
  three samples is unlikely to come from that search alone, but the confirmation sample by itself is weak evidence. The exact form (airmass - 1, f^-2.8) is not established: a share that does not depend on elevation
  fits about as well.
- The elevation dependence is weakly tested: 61 sections of the new sample lie below airmass 1.3.

## Test: can ordinary turbulence make the excess? (exploratory, added 2026-12-29, 16:28 UT)
How it would be read was written down before the computation. Scripts are kept outside the repository.

**Model.** Turbulence without a preferred axis in layers at 30 m to 14 km, drifting with the ERA5 wind of the cached hour nearest to each section, fitted to the same
data next to the own 4 km wind. **Bound:** all layers together may not exceed the turbulence that would by itself make the median image size in the
headers (2.05 arcsec; C_n^2 dh = 1.6e-12 m^(1/3) at the zenith). This is generous, because optics and focus are part of the image size.

| Layers within the bound: gain (axis term: 669, 204, 90), and share of the axis term still needed on top | New | First 2022 | Confirmation |
|---|---|---|---|
| ERA5 winds as given | 79, 102% | 50, 96% | 78, 112% |
| Direction unknown at 1 km and below | 103, 99% | 75, 93% | 85, 99% |
| The same with twice the ERA5 speed there | 285, 80% | 152, 62% | 130, 70% |
| Direction unknown, strengths free on every night | 311, 77% | 131, 89% | 77, 96% |

- **Reading: not enough.** The rule was: more than half of the axis term left in the new and the first sample, even in the most generous variant.
- **Control for one actual, random wind direction per night** (one layer at the full bound, no noise). With ERA5 speeds, air at 30 m to 1 km gives on average
  1 to 15% of the measured excess and reaches it in fewer than 1% of the draws. It would be enough only at 600 m to 1 km with two to three times the ERA5
  speed. At 2 km the average is 9 to 39%, with either sign from draw to draw, while the measured sign is the same on 25 of 26 nights.
- **A standard profile makes it worse.** The HV 5/7 shape at the bound with the ERA5 winds predicts an excess of the opposite sign (0.2 to 0.7 of the measured
  size).
- **Not covered:** winds near the ground much faster than ERA5 gives for this mountain, layers that are not frozen, and turbulence inside the dome.

What remains is turbulence with a preferred axis, or shaking along the horizontal.
