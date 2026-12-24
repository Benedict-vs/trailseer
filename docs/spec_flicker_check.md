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

## RESULT after amendment 1 (2026-12-24; `data/ztf/flicker_check.log`, `figures/ztf_flicker.png`) — exploratory
585 of 928 quadrants pass the control cut: 299 passes, 26 nights.

| Rule | Result | Outcome |
|---|---|---|
| 1. Detectable | net/floor 7.7, control/net 0.05, 100% of passes positive; flicker rms 2.0% (5–150 Hz) | met |
| 2. Atmospheric | airmass exponent 5–15 Hz +2.52 [+1.62, +3.35]; 15–45 Hz +2.70 [+2.14, +3.21] | met |
| 3. Swept | rate exponent 5–15 Hz −0.09 [−0.85, +0.60]; median colour −0.62 [−0.66, −0.58] | **unclear**: colour on the swept side of −0.9, rate exponent undecided |

- **Spectral shape** (not a pre-set rule): the stacked spectrum is close to the swept models (rms misfit 0.11–0.13 dex over
  5–100 Hz) and far from wind-only models (0.39–0.46 dex). It falls somewhat faster than the swept models above 30 Hz. A
  bump at 80 Hz is not explained.
- **Level:** the free-atmosphere seeing needed is 0.38″ (HV-5/7 shape), a plausible value.

**SUPERSEDED by the correction at the end of this file: the shares in the next section used the wrong flicker theory.**

## Post hoc: flicker against wobble on the same passes (`ztf_flicker_vs_wobble.py`, `ztf_flicker_robustness.py`)
- **Share of the wobble explained.** The flicker fixes the strength of the high-altitude turbulence. The swept-tilt model
  then gives 0.32 of the observed 25 Hz wobble power for HV-5/7 with L0 = 8 m, and 0.14–0.47 over all profiles (single
  layers at 4–16 km, HV-5/7; L0 = 4–25 m). Swept tilt from the air seen in the flicker is too weak by a factor of 2–7.
- **Low layers do not fill the gap.** The missing part would need 3.4–3.9″ of seeing from a layer at 1 km, more than the
  measured image size allows. From 2–3 km it would by itself produce about all of the observed flicker (95–127%).
- **The two are linked.** Within nights, after removing geometry, class, brightness and star level, flicker and wobble
  strength correlate at r = 0.55 (299 passes); night medians at r = 0.70 (20 nights, p = 6e-4).
- **Not artefacts found:** apertures of ±4 and ±9 px change the flicker by < 0.01 dex; flux and position are nearly
  incoherent (0.067 against ~0.050 for unrelated series); the correlation holds for bright and faint halves (0.60, 0.50).
- **Does the unexplained part follow the same air?** Within nights, d log wobble / d log flicker = 0.48 [0.36, 0.60], or
  0.77 [0.59, 1.01] after correcting for measurement noise (reliability of the flicker 0.63, from the scatter between
  quadrants of a pass). If only the swept share followed the flicker, it would be about that share (0.14–0.47). So part of
  the unexplained wobble probably follows the same air. Suggestive: the noise correction may be too strong.
- **Reading:** swept G-tilt of the air that causes the flicker is not enough. Candidates: the fitted streak position responds
  to more than tilt (image-shape changes at D/r0 ~ 10), the tilt model's level is wrong, or a second source is present. The
  first two can be decided by a wave-optics simulation, which the flicker now calibrates.
- **Depends on:** weak-scintillation theory, the tilt model's absolute level, and the assumed profile shapes.
- **Update, same day:** the first candidate (fit following image shape) is rejected: the plain centre of light wobbles as much
  as the fit (0.98 of its power, 647 quadrants; `docs/ztf_record.md`).

## CORRECTION: wrong quantity in the flicker theory (found by a fresh-context brainstorm agent; verified independently)
**Error.** The predictions above are for the light entering the aperture. The measurement is light per unit *streak length*.
Along-track focusing brightens the satellite but also speeds up its image by the same factor, so in static air the two cancel
(a streak is a photograph of a uniform line through a fixed screen; surface brightness is conserved). Only cross-track
focusing is left: dF/F = z d(theta_y)/dy + (w . grad) theta_x / omega.

**Independent check** (`scripts/sim_streak_waveoptics.py`, `data/ztf/sim_streak.log`): waves through a von Karman screen,
Fresnel propagation, a true speckle image for every source direction, summed into a streak; no tilt or placement formula.
- Weak lens, z/f = 0.020. Along-track: aperture light +2.04%, streak light +0.04%. Cross-track: +2.04% and +2.04%.
- Turbulence: streak light / aperture light = 0.42 ± 0.03 at 15–45 Hz (for 100 m/s).
- The wobble of the simulated streak matches `tilt_psd` to about 10% (0.94 ± 0.04 at 15–45 Hz, 0.89 ± 0.03 at 45–90 Hz).
  So the level of the tilt theory is right.

**Redone with the corrected kernel** (`scintillation.streak_flux_psd`), ERA5 winds and the same outer scale in both models
(`scripts/ztf_flicker_vs_wobble2.py`, `data/ztf/flicker_vs_wobble2.log`), 299 passes, nothing tuned:

| | Before | Corrected | Measured |
|---|---|---|---|
| Flicker spectrum, rms misfit 5–100 Hz (best profiles) | 0.11–0.13 dex | 0.05–0.06 dex | |
| Colour, log P(45–90) − log P(5–15) | −0.21 to −0.52 | −0.53 to −0.69 | −0.62 [−0.66, −0.58] |
| Airmass exponent of the flicker, 15–45 Hz | +2.1 to +2.8 | +2.6 to +2.8 | +2.70 [+2.14, +3.21] |
| Rate exponent of the flicker, 15–45 Hz | −0.20 to −0.85 | −0.2 to −0.4 | +0.11 [−0.34, +0.54] |
| **Share of the 25 Hz wobble power from swept tilt** | 0.14–0.47 | **0.73–0.96** | 1 = all |

"Corrected" lists the profiles that fit the flicker spectrum (misfit ≤ 0.06 dex: 8 and 10 km, HV-5/7; L0 = 8–25 m). Over all
profiles the share is 0.37–1.20. The misfits remove the mean level only.

**Retracted:** "swept tilt from the air seen in the flicker is too weak by a factor of 2–7" and "accounts for only about a
third of the wobble".

**Still open:**
- Above 45 Hz the same models give only 0.52–0.60 (45–90 Hz) and 0.45–0.56 (90–150 Hz) of the wobble power. The agent
  suspects noise from image-shape changes. Against that: for bright streaks the centre of light has 0.98 of the fit's power
  at 45–90 Hz.
- The wobble depends on the sweep speed more weakly than swept tilt predicts (+0.54 ± 0.16 against about 1). Unchanged; the
  lever arm within nights is small (rate and airmass correlate at −0.87).
- A small bump at 80 Hz appears in flicker and wobble at the same frequency for slow and fast satellites, so it is probably
  instrumental. The simultaneous satellites are not sensitive enough to test it (common share ≲ 0.6).
- All of this is exploratory, on data already seen. It needs a test on unseen flicker data.

## Notes after review 4 (2026-12-24)
- **Share range.** "0.73–0.96" should read **0.68–0.96**: the profile "8 km, L0 = 4 m" fits the flicker spectrum equally well (misfit
  0.06 dex) and gives 0.68. The restriction to L0 = 8–25 m was not justified.
- **Star light in the Starlink flicker.** The control strips had their own 101-bin running median removed and the streak did not, and
  the control was the lower of two strips. A reviewer measured the mean of up to eight strips on 130 sections: 0.15 of the net at
  15–45 Hz, where the frozen control removes 0.05. About a tenth of the flicker level is therefore star light, and the shares fall by
  about a tenth (not re-run here). The colour stays inside the predicted range (−0.63 to −0.68 for the three treatments).
- **Rate exponent at 5–15 Hz**, the statistic of rule 3: measured −0.09 [−0.85, +0.60]; the corrected theory predicts −0.71 to −0.88
  for the fitting profiles. At 15–45 Hz: +0.11 [−0.34, +0.54] against −0.22 to −0.40. The flicker's own speed dependence is weaker than
  predicted, at the edge of the intervals. The correction table above showed only the 15–45 Hz row.
- "It has no outer scale" (section Why) holds for the flicker above about 15 Hz. At 5–15 Hz an outer scale of 8 m lowers the light
  entering the aperture by 10–40%. The streak kernel takes the outer scale into account.
