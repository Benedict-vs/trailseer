# Pre-registration: does the flicker of OneWeb streaks follow the satellite's sweep? (2026-12-24)

Committed **before** the brightness flicker of any OneWeb streak was computed, stored or looked at. What had been looked at:
the OneWeb wobble (since 2026-12-03), and from the same OneWeb images the strips *beside* the streaks, the slow brightness
trend and the photon noise (blind files; the streak series is deleted before anything is stored).

## Question
The corrected flicker theory (`scintillation.streak_flux_psd`) was found and compared on Starlink data already seen
(`docs/spec_flicker_check.md`, CORRECTION). OneWeb flies about twice as high and sweeps the air more slowly. If the flicker
comes from swept air, its spectrum must fall more steeply for OneWeb than for Starlink on the same night, by a computable
amount. If the satellite's motion plays no role, the two spectra have the same shape.

## Data
- 65 usable OneWeb sections, 32 passes, 15 nights (pipeline v2, on disk). Primary: the 24 passes (52 sections, 8 nights) on nights
  with at least 5 Starlink passes with measured flicker.
- **The lever is smaller than the factor 2 in height suggests.** With the wind included, the air at 10 km crosses the beam at a
  median of about 80 m/s for OneWeb and 119 m/s for Starlink. The predicted extra steepening is 0.19–0.26 dex between 5–15 and
  45–90 Hz.

## Method (`scripts/ztf_oneweb_flicker.py`, fixed)
- **Model:** P(f) = a · E(f) · R(f)^m for each pass.
  - E: measured mean shape of the Starlink flicker that night.
  - R: theory, OneWeb over Starlink, for these passes and ERA5 winds; mean of the seven profiles that describe the Starlink
    flicker best (single 8, 10, 12 km, HV-5/7; L0 8–25 m). Not tuned.
  - a: free for every section, so the brightness level does not enter.
  - **m = 1: the spectrum follows the swept theory. m = 0: it ignores the satellite's speed.**
- **Pass-to-pass scatter** of the spectral slope: Gaussian, SD 0.2 in the power-law index, measured on Starlink, marginalised.
- **Fit:** Whittle likelihood, 5–90 Hz without 75–85 Hz (bump at a fixed frequency seen in Starlink). No logarithm of net
  values is taken, so faint sections are not dropped or biased.
- **Stars:** up to eight strips beside each streak, same outlier threshold as on the streak. The shape of the star-light spectrum is
  the mean over all strips; its level is that of the section's own strips. Sections with a star level above 1.2e-5 /Hz are
  dropped (chosen on the simulation below for the best separation).

## Blind simulation (`data/ztf/oneweb_flicker_sim.log`)
Synthetic flicker at the level predicted from Starlink, pass-to-pass scatter included, on top of the **real star strips** of the
OneWeb images, through the whole analysis, 100 repetitions.

| Truth put in | Mean estimate of m | SD |
|---|---|---|
| m = 0, ignores the sweep | +0.22 | 0.25 |
| m = 1, swept | +1.05 | 0.26 |
| swept, true air a single layer at 8 km (L0 25 m) | +1.14 | 0.30 |
| swept, true air HV-5/7 (L0 8 m) | +0.97 | 0.30 |
| air moved by the wind only | −0.03 | 0.25 |

47 of 52 sections (23 passes) pass the star cut. The small offset at m = 0 comes from the noise and is calibrated out:
CAL0 = 0.22, CAL1 = 1.05, simulated SD 0.26. The bootstrap SD is slightly larger (0.31–0.35), so if swept air is present the
chance of a clear verdict is about 3 in 4. Dry runs of the complete result script gave the right verdict for both truths.

## Decision rule (fixed)
SD = the largest of the bootstrap SD over passes, the bootstrap SD over nights and the simulated SD. The estimate is calibrated
with the simulation, m_c = (m − CAL0) / (CAL1 − CAL0), interval ±1.96 SD (scaled alike).

| 95% interval of m_c | Verdict |
|---|---|
| contains 1, not 0 | **follows the sweep**: first confirmed sign of swept air in these data, on unseen flicker |
| contains 0, not 1 | **ignores the sweep**: the corrected theory fails its first test |
| contains neither, 0 < m_c < 1 | **partial** |
| contains both | **undecided** |
| contains neither, m_c outside 0–1 | **outside the model**: satellite brightness changes, star residuals or an analysis fault |

**Gate:** the mean net flicker at 15–45 Hz must exceed 3 times its standard error over passes. Otherwise no verdict.
(A first draft said 5. The dry runs gave 5.1 and 5.2 at the predicted level, so that gate would have failed half the time by
construction. Changed before unblinding.)

## Secondary (reported, no verdict)
- **Level:** measured over predicted flicker at 15–45 Hz; prediction 1 (scaled from Starlink on the same night, theory for airmass
  and speed). An excess together with a steep spectrum would point to the satellite's own brightness changes.
- **Wobble:** share of the OneWeb 25 Hz wobble power given by swept tilt of the air seen in the OneWeb flicker. Starlink over all
  nights gave 0.73–0.96 for the profiles that fit.
- m for each profile, for wind-only air, without the 5 Hz bin, for 15–90 Hz only, for other star cuts and scatter values, and
  leaving out one night at a time.

## Limits stated in advance
- **Slow brightness changes of the satellite itself** (rotation, glints) would add low-frequency power and imitate m > 0. The level
  test and the fit without the lowest bins are the only guards.
- The theory for R assumes the same air for both satellites, which are up to hours and tens of degrees apart.
- On Starlink alone, comparing passes within a night, the same estimator gives m = +0.30, 95% [−0.20, +1.00]
  (nights): no clear sign of the sweep, lever 0.06 dex against 0.34 dex here. Already seen, so not part of this test.
- Only 8 nights, five of them with one or two OneWeb passes.

Code: `ztf_oneweb_flicker_extract.py` (blind by default), `ztf_oneweb_flicker.py`, `ztf_oneweb_flicker_result.py`.

---

## RESULT (2026-12-24, after commit 66f3262; `data/ztf/oneweb_flicker_result.log`, `figures/ztf_oneweb_flicker.png`)
**m = +1.60 (SD 0.41); calibrated m_c = +1.66, 95% [+0.69, +2.63]. Verdict by the fixed rule: follows the sweep.**
- 47 sections, 23 passes, 8 nights. −2 log L prefers m = 1 over m = 0 by 32.5.
- Every profile gives m = +1.1 to +1.7 and prefers m = 1 over m = 0 by 26–34. Air moved by the wind only has the wrong sign (−0.6).
- Leaving out any one night: +1.4 to +2.0. Star cut 3e-6: +1.5; no cut: +1.7. Without 5 Hz: +1.4; 15–90 Hz only: +1.0.
- The estimate is above 1 by 1.3 SD: steeper than the theory, not significantly. A single layer at 8 km comes closest (+1.1).

**Gate:** 3.3, against the fixed threshold of 3. It would have failed the 5 of the first draft (changed before unblinding; see above).

**Secondary**
- Level: measured / predicted flicker 0.97 [0.53, 1.58]. No sign of extra brightness changes of the satellite, but a weak test.
- Wobble share from swept tilt: OneWeb 0.54–0.80, Starlink on the same nights 0.73–0.98 (same profiles). The OneWeb intervals
  are wide (for example 0.64 [0.46, 1.18]) and contain the Starlink values.

## Post hoc: attempts to break it (exploratory)
| Check | Outcome |
|---|---|
| Real Starlink flicker of the same nights put through the OneWeb setting (noise, blur, star fields), 60 draws | m = −0.05 ± 0.31, highest +0.70 |
| 150 synthetic samples that ignore the sweep | m = +0.20 ± 0.28, highest +1.0 |
| White floor ±6%, blur width ±10% | +1.4 to +1.8 |
| Starlink reference matched in airmass (40 nearest, any night) | +1.3 |
| **Star level × 0.5 / × 0** | **+0.5 / 0.0: the result depends on the star correction** |
| Stars behind the streaks against beside them, bright (rows cut as outliers) | 1.01 ± 0.03 (simulation: 1.00 for equal density, 0.50 for half) |
| The same for faint stars (excess of positive rows, 2.5–5 sigma) | 0.71 ± 0.05 (simulation: 0.75 for equal density, 0.32 for half), i.e. density 0.95 ± 0.07 |
| The 7 passes on nights left out of the primary test, against the Starlink shape of all nights | +0.60 ± 0.23, lower: between the two hypotheses |

**Reading.** The flicker of OneWeb falls more steeply than that of Starlink on the same nights, in the direction and roughly by
the amount expected for air swept by the satellite. The star correction carries the result, and the direct star counts support it.

**Limits.** One telescope, 8 nights; star light is as strong as the flicker in a typical section; the excluded nights give a
lower value; the size of the effect is known to about ±50%. This shows that the sweep shapes the *flicker*. It does not remove
the open point that the *wobble* follows the sweep speed only weakly.

Scripts: `ztf_oneweb_flicker_posthoc.py`, `ztf_oneweb_star_skew.py`, `ztf_oneweb_flicker_null.py`.

---

## CORRECTION after review 4 (2026-12-24, post hoc): the star correction was not symmetric
**Fault.** Found by an independent reviewer and confirmed here (`scripts/ztf_oneweb_flicker_sym.py`, `data/ztf/oneweb_flicker_sym.log`).
- Each strip beside the streak had its own 101-bin running median removed. The streak had only the sky from its annulus and a cubic
  trend removed.
- Slow star light (5–10 Hz) under the streak was therefore kept, while the strips' was filtered out. Too little was subtracted at low
  frequencies, which makes the net spectrum look steeper and raises m.
- The blind simulation, the dry runs and the swap test could not see this: their synthetic streaks sat on the already filtered strips.

**Repair.** Every strip gets the streak's treatment (sky from its own annulus, then a cubic trend). The streak series is unchanged
(identical to the pre-registered extraction). Same estimator and rule; calibration from a new simulation on the new strips.

| | Pre-registered analysis | Strips treated like the streak |
|---|---|---|
| Star-light spectrum at 5 Hz (mean over 5–90 Hz = 1) | 1.70 | 2.80 |
| m, 5–90 Hz | +1.60 | +0.60 |
| m without the 5 Hz bin / 15–90 Hz only | +1.40 / +1.00 | +0.70 / +0.70 |
| Simulation: mean estimate for truth 0 / truth 1 (SD) | +0.22 / +1.05 (0.26) | −0.01 / +0.68 (0.28–0.31) |
| **Calibrated m, 95% interval** | **+1.66 [+0.69, +2.63]** | **+0.89 [−0.14, +1.91]** |
| Verdict by the fixed rule | follows the sweep | **undecided** |

**Reading.**
- The pre-registered verdict stands as computed, but it rested on a faulty star correction and is **withdrawn as evidence**.
- With the repair the estimate is 0.89 with an uncertainty of about 0.5. Both 0 and 1 are compatible with it. **The test is
  undecided.** It does not show that the flicker follows the sweep, and it does not show the opposite.
- The star term is 0.7 times the net flicker at 5–10 Hz, 1.6 times at 15–45 Hz and about 3 times at 45–70 Hz (pre-registered
  strips). Any result on these OneWeb streaks is a small difference of larger terms.
- The post hoc checks above (star counts behind and beside the streak, swap test, null samples) tested compact stars and equal
  treatment of streak and strips. They did not test this.
- **The Starlink reference has the same fault.** A second reviewer rebuilt it with strips treated like the streak (402 sections) and
  re-ran the calibration with 120–220 simulations: **m = +0.80, calibrated +0.99 [+0.02, +1.95]**, which is "follows the sweep" by the
  rule, with the interval's lower end at zero. With the frozen reference that reviewer gets +0.79 [−0.20, +1.78], undecided, in
  agreement with the table above (which used 40 simulations). The rebuilt-reference number has not been re-run here.
- **Overall: on the boundary between "undecided" and "follows the sweep".** Zero is 1.6 to 2.0 SD away, against 3.4 SD as first
  published. The preference for m = 1 over m = 0 in −2 log L falls from 32.5 to 3.5–8.3.
- The same reviewer found that the simulations do not capture all of the data's sensitivity to the strip treatment: the estimate
  moves by 1.0 in the data and by 0.6–0.7 in paired simulations. Something in the real star light is not modelled.

**How much the repaired value depends on the strips' slow trend** (`scripts/ztf_oneweb_flicker_trend.py`,
`data/ztf/oneweb_flicker_trend.log`). The streak series has a cubic trend removed, fitted after its outliers are replaced. Star light
under the streak takes part in that fit. Variants for the strips, before calibration:

| Trend removed from each strip | Star spectrum at 5 Hz (mean = 1) | m, 5–90 Hz | m, 15–90 Hz |
|---|---|---|---|
| none (the Opus 5.6 reviewer's re-run) | 2.39 | +1.00 | +0.80 |
| cubic, outliers replaced with the strip's own threshold (Fable reviewer; table above) | 2.79 | +0.60 | +0.70 |
| **cubic fitted as for the streak** (strip added to the streak's smooth trend, streak's threshold) | 2.79 | **+0.60** | **+0.70** |
| cubic fitted to the strip as it is (bright stars pull the fit) | 3.88 | −0.10 | +0.40 |

- The like-for-like treatment is the third row; it reproduces the value in the table above.
- The other rows show how fragile the low-frequency end is: three sections hold more than 40% of the star light at 5 Hz, and the
  estimate moves by ±0.5 or more with the handling of their slow trend. The 15–90 Hz value is steadier (+0.4 to +0.8, bootstrap SD 0.4).
