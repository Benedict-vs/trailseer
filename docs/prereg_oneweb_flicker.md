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
