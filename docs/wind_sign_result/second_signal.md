# The second signal in the wind-sign data (exploratory, 2026-12-29, 16:08 UT)

Post hoc, on data already seen; no weight in the verdict of the wind-sign test. Script: `scripts/ztf_image_motion_axis.py`.

**Result.** The second quarter-period signal is what image motion gives when it is larger along the horizontal than along the vertical. The review
had described it as a constant vector along the image x axis; that description fits one sample only. The new one has one free number and holds in all
three samples. **Why** the motion is larger along the horizontal is not known.

## Why unequal motion gives a quarter-period signal
Image motion along the streak bunches and spreads the light, F = -(1/omega) d(xi)/dt. Motion across it is the wobble W. If the motion has a preferred
axis at a slant to the streak, both contain the same movement, one as its derivative, so they are linked with a quarter-period shift. The link is
zero for streaks along or across the axis and changes sign between them. For equal motion in both directions it is zero.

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

- **The axis was not put in.** With a free axis in the alt-azimuth frame the fit returns vertical/horizontal in all three samples: the part at 45
  degrees is +0.02 +- 0.26, +0.01 +- 0.26 and +0.13 +- 0.33, against -2.2, -1.1 and -1.1 for the vertical/horizontal part. An axis fixed to the
  telescope (north-south/east-west) fits worse everywhere (gain 338, 45, 4).
- **Size.** The difference is a share of 0.39 +- 0.04 (new) and 0.29 +- 0.05 (confirmation) of each section's own wobble power times
  cos^2(elevation). At 30 degrees elevation the motion's power is then about 1.25 to 1.35 times larger along the horizontal.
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
- **Not the ground wind as measured.** Low air (30 m to 2 km) drifting with the wind from the image headers or from ERA5 explains only a small part.
- **Open: turbulence with a preferred axis.** Belen'kii and Rye measured tilt variances 1.3 to 3.3 times larger along the horizontal than along the
  vertical at the Maui site ([SPIE 6304](https://doi.org/10.1117/12.679093)). The size here is at the lower end of that. Read as an abstract only.
- **Open: shaking of telescope or dome along the horizontal.** That the term follows the wobble's own power speaks for air, but does not exclude it.
- **A test that does not use the brightness** agrees in direction but is too uncertain: at airmass 2 the wobble power of streaks crossing vertically
  should be larger. Measured ratio at 25-45 Hz: 1.6 (new) and 1.4 (confirmation), both compatible with 1.

## Limits
- About 20 descriptions were tried on the same three samples before this one was found. One number at 5 to 10 times the scatter in each of three
  samples is not explained by that search, but the exact form (airmass - 1, f^-2.8) is not established: a share that does not depend on elevation
  fits about as well.
- The elevation dependence is weakly tested: 61 sections of the new sample lie below airmass 1.3.
