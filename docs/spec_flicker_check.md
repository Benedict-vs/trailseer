# Brightness flicker along the streaks: feasibility check (frozen specification, 2026-12-24)

Written before any flux series was extracted. Exploratory: the sample has been analysed for wobble, never for brightness.

## Why
- Scintillation of a point source is weighted by distance squared, so the ground layer does not contribute. All layers that
  matter are swept fast by the satellite.
- It has no outer scale, and it does not depend on measuring a position. The leading suspect for the unexplained part of
  the wobble (a centroid effect of a moving source) does not apply to it.

## Theory (`src/trailseer/scintillation.py`, `tests/test_scintillation.py`)
Weak scintillation behind frozen layers, annular 1.24 m aperture; checked against the point-aperture and large-aperture
formulae. A layer gives P(f; V) = F(f/V)/V: flat (∝ 1/V) below the knee at f ≈ 0.5 V/D, falling above it.
A faster sweep therefore gives **less** low-frequency flicker. A swept f⁻² wobble gives more.

Predictions for the 435 Starlink 2022 passes: ERA5 winds, regression with night and class fixed effects as in the
confirmation test. Ranges cover HV-5/7 and single layers at 6, 10 and 14 km.

| Quantity | Swept | Blown by the wind only | Satellite's own brightness changes |
|---|---|---|---|
| Rate exponent, 5–15 Hz | −0.90 to −1.05 | −0.07 to +0.08 | not negative for a red spectrum fixed to the satellite's rotation; 0 if unrelated |
| Rate exponent, 15–45 Hz | −0.20 to −0.85 | −0.13 to +0.05 | same |
| Airmass exponent, 5–15 Hz | +1.9 to +2.1 | +2.95 to +3.03 | 0 |
| Colour: log P(45–90) − log P(5–15) | −0.21 to −0.52 | −1.3 to −1.7 | unknown |
| Total rms | ~4% (HV-5/7) | ~4% | unknown |

## Measurement
- **Quadrants:** all usable v2 quadrants of the 435 passes (same samples, cuts and lit windows as before).
- **Flux:** image resampled (cubic) on a grid along and across the refined streak line; light summed within ±6 px; sky from
  10–20 px, smoothed over 101 bins; 5σ outliers against a 31-bin running median replaced; 40 bins trimmed at each end;
  divided by a cubic trend, minus 1.
- **Control for stars and sky:** the same sum at ±28 px beside the streak, divided by the same trend.
- **Spectrum:** the project's Welch estimator (0.2 s). White floor from 0.6–0.95 Nyquist, shaped by the resampling's own
  response to white noise. Net = on-streak minus floor, minus the floor-subtracted control. Lattice mask and along-track
  transfer correction as for the wobble. Band value = mean of net/H. Pass value = mean log over its quadrants.
- **Uncertainty:** night bootstrap, 2000 draws, duplicated nights relabelled.

## Reading (fixed)
1. **Detectable:** median net/floor ≥ 3 at 5–45 Hz, control ≤ 20% of net, and ≥ 80% of passes with a positive net.
   Otherwise stop here.
2. **Atmospheric rather than the satellite itself:** the 95% interval of the airmass exponent (5–15 Hz) lies above +0.75.
   If it contains 0, the flicker is not shown to be atmospheric: stop and move to satellite astrometry.
3. **Swept or not** (only if 1 and 2 hold):
   - *swept* if the rate exponent at 5–15 Hz has a 95% upper bound < −0.25 **and** the median colour is > −0.9;
   - *not swept* if its 95% lower bound is > −0.75 **and** the median colour is < −0.9;
   - *unclear* otherwise.
4. Reported in any case: all exponents in the three bands, colour, rms, and the C_n² scale implied by the level.

## RESULT as specified (2026-12-24, `data/ztf/flicker_check_v1.log`)
435 passes, 27 nights. Rule 1 met (net/floor 5.1, control/net 0.12, 85% of passes positive). **Rule 2 not met:** airmass
exponent at 5–15 Hz +1.44 [−0.43, +3.18], which contains 0. By the rule: not shown to be atmospheric.

## Amendment 1 (2026-12-24, AFTER seeing the result above, before the re-run)
**Fault found:** in 139 of 928 quadrants the 5–15 Hz net power is negative. Their on-streak power is normal (1.3e-5 /Hz, as
in the others), but the control strips beside the streak carry 50 times more (6e-5 against 1.3e-6), i.e. bright stars.
Subtracting them destroys the value, and dropping negative values biases what is left (only 294 of 435 passes remain).

**Repair, using only information from beside the streak:**
1. All spectra use the median over the Welch segments instead of the mean (`scipy` bias-corrected), so a star in one 0.2 s
   segment does not dominate. Applied to streak, control and noise response alike.
2. The control is the lower of the two strips at each frequency.
3. Quadrants are dropped if the control power at 5–45 Hz exceeds 1.2e-6 /Hz (20% of the typical flicker at 15–45 Hz). This
   cut does not use the streak's own flicker.

Bands, exponents, reading rules 1–3 and thresholds are unchanged. Because this was written after a first look, a positive
outcome counts as exploratory and needs confirmation on other passes.
