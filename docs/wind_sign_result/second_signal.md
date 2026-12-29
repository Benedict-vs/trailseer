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
- **Open: ordinary turbulence in winds of unknown direction** (named by the second reviewer). Horizontal winds seen at a slant look more horizontal than
  vertical, and at these frequencies a drifting layer moves the image more along its drift. Averaged over wind directions this gives the same sign and
  nearly the same dependence on angle and elevation without a preferred axis in the turbulence. One layer at 1 km with 30 m/s gives gains of 553, 186
  and 81 against 669, 204 and 90, but these nights did not have such a wind; with realistic speeds near the ground it needs too much turbulence. Not
  excluded.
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
