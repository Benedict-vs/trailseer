# Confirmation test: does the ZTF wobble amplitude follow the frozen-flow sweep? (pre-registered 2026-12-11)

**Written and committed before any image, spectrum or crossing list of the test nights is seen.** Basis: the frozen
exploratory amplitude test (`docs/spec_amplitude_test.md`) on the Oct/Nov 2022 same-night sample, and the synthetic
calibration `scripts/ztf_amp_calibration.py` (`data/ztf/amp_calibration.log`).

## Hypotheses and statistic
Per pass, log10 A = amplitude of the cross-track wobble PSD at 25 Hz (15–45 Hz band, floor-subtracted, along-track
transfer corrected, local f^−2 law; `ztf_amplitude_test.amplitude`, unchanged). Regression over passes with night
fixed effects and satellite-class fixed effects (class = constellation × polar/inclined × northward/southward
motion; common to all nights):

    log A = β_rate log(pixel rate) + β_am log(airmass) + β_wind w + β_σ log σ_px + night + class

with w = log V_pred(10 km) − log kernel(10 km) (the ERA5 wind part of the line-of-sight-transverse sweep speed;
`kinematics.los_transverse`). Predicted (rate, airmass, wind, σ), recovered through the estimator at real geometry:

| Hypothesis | Truth | Recovered (same-night geometry, 188 passes) | **T = β_am + β_wind** |
|---|---|---|---|
| swept frozen flow | (1, 2, 1, 5/3) | (1.01, 2.01, 0.99, 1.66) ± (0.20, 0.25, 0.27, 0.20) | **3.00 ± 0.42** |
| pattern fixed along the streak, × seeing | (1, 1, 0, 5/3) | (0.93, 0.97, −0.12, 1.72) | **0.85 ± 0.35** |
| atmosphere, not swept | (0, 1, 0, 5/3) | (−0.03, 0.98, −0.01, 1.62) | **0.97 ± 0.42** |
| fixed in Hz (instrument) | (0, 0, 0, 0) | (−0.03, −0.04, −0.03, −0.02) | **−0.07 ± 0.42** |

Exploratory data (seen): T = 2.24, β_rate = 0.70.

**Primary statistic: T = β_am + β_wind**, 95% interval from a night bootstrap (resampling nights; duplicated nights
are separate fixed-effect groups). **Decision:** T ≥ 1.9 (midpoint of swept 3 and the non-swept ~0.9) with the 95%
lower bound > 0.9 → the amplitude follows the sweep ("confirmed"); T < 1.9 with the 95% upper bound < 3 → not
confirmed; otherwise inconclusive. Secondary (reported): β_rate (swept and pixel-locked 1, unswept 0), each β with
its interval, and the swept fraction F from T ≈ 0.9 + 2.1 F (linear mixture of swept and non-swept power).

## Night selection (rule fixed now; uses only ERA5 winds and orbital geometry, no ZTF image data)
- Candidate nights: UT dates in 2022 (Space-Track 2022 bulk elements are local), excluding every night already in any
  analysed sample (2019–21 stitched nights; 2022-10-14 … 2022-11-12).
- Wind leverage: β_wind is identified by how the class contrasts of w change between nights. For each candidate
  night, ERA5 u, v at 250 hPa (≈ 10.4 km) at 08 UT (one CDS request for all of 2022, tiny area around Palomar; the
  0.25° ARCO copy costs ~300 MB per hour and is not used for screening), and the class-median footprint geometry of
  the same-night sample give the predicted class-contrast vector c(n) (w of each class relative to Starlink
  inclined southward).
- Selection: greedy farthest-point sampling in c-space (start: the night with the largest |c|; seed 20261212),
  keeping a night only if the crossing screen (stage 2, `ztf_find_crossings.py`, Starlink, local elements) finds
  ≥ 10 candidate passes with ≥ 2 classes; stop at 24 nights. Fetch, in order of selection, all candidates of the
  selected nights (IRSA, one stream, supervised). Analysis uses whatever is fetched if IRSA stops; minimum to analyse:
  ≥ 15 nights and ≥ 250 passes with an amplitude. The expected SD of T at that size is ~0.35 (calibration scaled
  by passes), separating swept from non-swept by ~6 SD.

## Pipeline
v2 exactly as frozen (`docs/prereg_pipeline_v2.md` with amendments; `ztf_v2_rerun.quadrant`), lit trim, lattice
mask, empirical white level, quality cuts unchanged; amplitude band, α, F_REF unchanged. Any faster reimplementation
of the extraction must first reproduce the cached v2 spectra of the existing samples (identical centroid series
within fit tolerance and identical cut decisions); otherwise the frozen code is used.

## What is reported regardless
All four β with intervals; T and F; the per-night contrasts; the number of passes lost to each cut and to the
lattice mask; a figure of partial residuals of log A against w and log airmass. If a cut removes > 50% of the sample
for a bug, the fix and both results are reported.

## Amendment 1 (2026-12-11, before any test-night data was analysed)
State when written: the selection had finished (24 nights, 1226 candidates); the fetch had processed one candidate
(20220920516458_STARLINK-4349, files only; no spectrum computed, no manifest written). Reason: IRSA serves
~0.65 MB/s per connection (measured from the laptop and from an IWR server alike), so the full list (~270 GB) would
take about a week. Changes:
- **Nights:** the first 16 nights in selection order (824 candidates, `data/ztf/crossings_starlink_confirm16.csv`).
- **One quadrant per pass:** the fetch keeps the first usable quadrant in order of decreasing predicted chord length
  (`ztf_fetch_crossings.py --max-quadrants 1`); the analysis keeps one row per pass (longest measured track) as a guard.
  On the exploratory sample this raises the per-pass scatter from 0.133 to 0.160 dex (within-pass quadrant SD 0.107)
  while cutting the download ~3x, i.e. ~2.2x more information per byte.
- **Expected precision:** with ~420 passes (the same-night yield of 0.57 passes per candidate, ~90% with an
  amplitude), SD(T) ≈ 0.40 × (0.160/0.133) × sqrt(188/420) ≈ 0.32, so swept (3.0) vs non-swept (~0.9) is separated by
  ~6.5 SD. Minimum to analyse (15 nights, 250 passes), statistic, decision rule and analysis code are unchanged.

## RESULT (2026-12-14; `scripts/ztf_amplitude_confirmation.py`, `data/ztf/amplitude_confirmation.log`, `figures/ztf_amplitude_confirmation.png`)
Data: 16 nights (first 16 in selection order), 322 passes fetched with one quadrant each (279 on IWR, 43 on the
laptop; no overlap, all files complete); v2: 0 errors, 299 usable (cuts: SNR 7, shape 16, lit 0, edge 0); 38 quadrants
without an amplitude (lattice/artefact masks); **261 passes with an amplitude on 16 nights** (minimum 250 / 15: met).
Classes: inclined N 141, inclined S 103, polar N 12, polar S 5. ERA5: 51 hours from one CDS request.

| Coefficient (night + class FE, night bootstrap 95%) | Value | swept | pixel-locked | unswept | fixed in Hz |
|---|---|---|---|---|---|
| β_rate | +0.36 [−0.07, +0.81] | 1 | 1 | 0 | 0 |
| β_airmass | +1.39 [+0.82, +1.98] | 2 | 1 | 1 | 0 |
| β_wind | +0.41 [−0.17, +0.85] | 1 | 0 | 0 | 0 |
| β_σ | +0.80 [+0.09, +1.55] | 5/3 | 5/3 | 5/3 | 0 |
| **T = β_am + β_wind** | **+1.80 [+0.90, +2.63]** | 3.00 | 0.85 | 0.97 | −0.07 |

**Verdict (pre-registered rule): NOT CONFIRMED** (T < 1.9 and upper bound 2.63 < 3). Swept fraction
F = 0.43 [−0.00, 0.82]. The interval excludes pure frozen-flow sweep (3.0) and the instrument (fixed in Hz); its lower
edge touches the non-swept values (0.85–0.97). The realised precision is lower than planned (95% half-width ~0.87 vs
~0.63 expected): fewer passes (261 vs ~420) and few polar passes (17), so less class leverage.

Reading (no post-hoc analysis yet; corrected 2026-12-14 after review: "and with seeing" removed, see below): the
amplitude at fixed frequency scales with airmass (β_am 1.4, Kolmogorov 1 is inside), but the dependence on the sweep speed predicted for a 10 km frozen
layer is weaker than full sweep: neither the rate nor the wind term is significant on its own. Together with the
exploratory value (T = 2.24 on the seen sample), the data favour a partial dependence (F ~ 0.4–0.6) over either pure
hypothesis; the pre-registered claim "the amplitude follows the frozen-flow sweep" is not confirmed.
# Confirmation test: does the ZTF wobble amplitude follow the frozen-flow sweep? (pre-registered 2026-12-11)

**Written and committed before any image, spectrum or crossing list of the test nights is seen.** Basis: the frozen
exploratory amplitude test (`docs/spec_amplitude_test.md`) on the Oct/Nov 2022 same-night sample, and the synthetic
calibration `scripts/ztf_amp_calibration.py` (`data/ztf/amp_calibration.log`).

## Hypotheses and statistic
Per pass, log10 A = amplitude of the cross-track wobble PSD at 25 Hz (15–45 Hz band, floor-subtracted, along-track
transfer corrected, local f^−2 law; `ztf_amplitude_test.amplitude`, unchanged). Regression over passes with night
fixed effects and satellite-class fixed effects (class = constellation × polar/inclined × northward/southward
motion; common to all nights):

    log A = β_rate log(pixel rate) + β_am log(airmass) + β_wind w + β_σ log σ_px + night + class

with w = log V_pred(10 km) − log kernel(10 km) (the ERA5 wind part of the line-of-sight-transverse sweep speed;
`kinematics.los_transverse`). Predicted (rate, airmass, wind, σ), recovered through the estimator at real geometry:

| Hypothesis | Truth | Recovered (same-night geometry, 188 passes) | **T = β_am + β_wind** |
|---|---|---|---|
| swept frozen flow | (1, 2, 1, 5/3) | (1.01, 2.01, 0.99, 1.66) ± (0.20, 0.25, 0.27, 0.20) | **3.00 ± 0.42** |
| pattern fixed along the streak, × seeing | (1, 1, 0, 5/3) | (0.93, 0.97, −0.12, 1.72) | **0.85 ± 0.35** |
| atmosphere, not swept | (0, 1, 0, 5/3) | (−0.03, 0.98, −0.01, 1.62) | **0.97 ± 0.42** |
| fixed in Hz (instrument) | (0, 0, 0, 0) | (−0.03, −0.04, −0.03, −0.02) | **−0.07 ± 0.42** |

Exploratory data (seen): T = 2.24, β_rate = 0.70.

**Primary statistic: T = β_am + β_wind**, 95% interval from a night bootstrap (resampling nights; duplicated nights
are separate fixed-effect groups). **Decision:** T ≥ 1.9 (midpoint of swept 3 and the non-swept ~0.9) with the 95%
lower bound > 0.9 → the amplitude follows the sweep ("confirmed"); T < 1.9 with the 95% upper bound < 3 → not
confirmed; otherwise inconclusive. Secondary (reported): β_rate (swept and pixel-locked 1, unswept 0), each β with
its interval, and the swept fraction F from T ≈ 0.9 + 2.1 F (linear mixture of swept and non-swept power).

## Night selection (rule fixed now; uses only ERA5 winds and orbital geometry, no ZTF image data)
- Candidate nights: UT dates in 2022 (Space-Track 2022 bulk elements are local), excluding every night already in any
  analysed sample (2019–21 stitched nights; 2022-10-14 … 2022-11-12).
- Wind leverage: β_wind is identified by how the class contrasts of w change between nights. For each candidate
  night, ERA5 u, v at 250 hPa (≈ 10.4 km) at 08 UT (one CDS request for all of 2022, tiny area around Palomar; the
  0.25° ARCO copy costs ~300 MB per hour and is not used for screening), and the class-median footprint geometry of
  the same-night sample give the predicted class-contrast vector c(n) (w of each class relative to Starlink
  inclined southward).
- Selection: greedy farthest-point sampling in c-space (start: the night with the largest |c|; seed 20261212),
  keeping a night only if the crossing screen (stage 2, `ztf_find_crossings.py`, Starlink, local elements) finds
  ≥ 10 candidate passes with ≥ 2 classes; stop at 24 nights. Fetch, in order of selection, all candidates of the
  selected nights (IRSA, one stream, supervised). Analysis uses whatever is fetched if IRSA stops; minimum to analyse:
  ≥ 15 nights and ≥ 250 passes with an amplitude. The expected SD of T at that size is ~0.35 (calibration scaled
  by passes), separating swept from non-swept by ~6 SD.

## Pipeline
v2 exactly as frozen (`docs/prereg_pipeline_v2.md` with amendments; `ztf_v2_rerun.quadrant`), lit trim, lattice
mask, empirical white level, quality cuts unchanged; amplitude band, α, F_REF unchanged. Any faster reimplementation
of the extraction must first reproduce the cached v2 spectra of the existing samples (identical centroid series
within fit tolerance and identical cut decisions); otherwise the frozen code is used.

## What is reported regardless
All four β with intervals; T and F; the per-night contrasts; the number of passes lost to each cut and to the
lattice mask; a figure of partial residuals of log A against w and log airmass. If a cut removes > 50% of the sample
for a bug, the fix and both results are reported.

## Amendment 1 (2026-12-11, before any test-night data was analysed)
State when written: the selection had finished (24 nights, 1226 candidates); the fetch had processed one candidate
(20220920516458_STARLINK-4349, files only; no spectrum computed, no manifest written). Reason: IRSA serves
~0.65 MB/s per connection (measured from the laptop and from an IWR server alike), so the full list (~270 GB) would
take about a week. Changes:
- **Nights:** the first 16 nights in selection order (824 candidates, `data/ztf/crossings_starlink_confirm16.csv`).
- **One quadrant per pass:** the fetch keeps the first usable quadrant in order of decreasing predicted chord length
  (`ztf_fetch_crossings.py --max-quadrants 1`); the analysis keeps one row per pass (longest measured track) as a guard.
  On the exploratory sample this raises the per-pass scatter from 0.133 to 0.160 dex (within-pass quadrant SD 0.107)
  while cutting the download ~3x, i.e. ~2.2x more information per byte.
- **Expected precision:** with ~420 passes (the same-night yield of 0.57 passes per candidate, ~90% with an
  amplitude), SD(T) ≈ 0.40 × (0.160/0.133) × sqrt(188/420) ≈ 0.32, so swept (3.0) vs non-swept (~0.9) is separated by
  ~6.5 SD. Minimum to analyse (15 nights, 250 passes), statistic, decision rule and analysis code are unchanged.

## RESULT (2026-12-14; `scripts/ztf_amplitude_confirmation.py`, `data/ztf/amplitude_confirmation.log`, `figures/ztf_amplitude_confirmation.png`)
Data: 16 nights (first 16 in selection order), 322 passes fetched with one quadrant each (279 on IWR, 43 on the
laptop; no overlap, all files complete); v2: 0 errors, 299 usable (cuts: SNR 7, shape 16, lit 0, edge 0); 38 quadrants
without an amplitude (lattice/artefact masks); **261 passes with an amplitude on 16 nights** (minimum 250 / 15: met).
Classes: inclined N 141, inclined S 103, polar N 12, polar S 5. ERA5: 51 hours from one CDS request.

| Coefficient (night + class FE, night bootstrap 95%) | Value | swept | pixel-locked | unswept | fixed in Hz |
|---|---|---|---|---|---|
| β_rate | +0.36 [−0.07, +0.81] | 1 | 1 | 0 | 0 |
| β_airmass | +1.39 [+0.82, +1.98] | 2 | 1 | 1 | 0 |
| β_wind | +0.41 [−0.17, +0.85] | 1 | 0 | 0 | 0 |
| β_σ | +0.80 [+0.09, +1.55] | 5/3 | 5/3 | 5/3 | 0 |
| **T = β_am + β_wind** | **+1.80 [+0.90, +2.63]** | 3.00 | 0.85 | 0.97 | −0.07 |

**Verdict (pre-registered rule): NOT CONFIRMED** (T < 1.9 and upper bound 2.63 < 3). Swept fraction
F = 0.43 [−0.00, 0.82]. The interval excludes pure frozen-flow sweep (3.0) and the instrument (fixed in Hz); its lower
edge touches the non-swept values (0.85–0.97). The realised precision is lower than planned (95% half-width ~0.87 vs
~0.63 expected): fewer passes (261 vs ~420) and few polar passes (17), so less class leverage.

Reading (no post-hoc analysis yet; corrected 2026-12-14 after review: "and with seeing" removed, see below): the
amplitude at fixed frequency scales with airmass (β_am 1.4, Kolmogorov 1 is inside), but the dependence on the sweep speed predicted for a 10 km frozen
layer is weaker than full sweep: neither the rate nor the wind term is significant on its own. Together with the
exploratory value (T = 2.24 on the seen sample), the data favour a partial dependence (F ~ 0.4–0.6) over either pure
hypothesis; the pre-registered claim "the amplitude follows the frozen-flow sweep" is not confirmed.

### Per-night contrasts (promised under "What is reported regardless"; omitted from the first write-up, added 2026-12-14)
Raw medians (no covariates), inclined northward minus inclined southward passes:

| Night | passes (N/S/polar) | observed log A contrast N − S [dex] | predicted wind-part contrast N − S [dex] |
|---|---|---|---|
| 20220405 | 10/8/0 | -0.005 | +0.072 |
| 20220413 | 7/5/0 | -0.072 | +0.093 |
| 20220417 | 1/1/0 | -0.136 | +0.046 |
| 20220422 | 0/1/0 | — | — |
| 20220510 | 2/4/0 | -0.064 | -0.123 |
| 20220524 | 7/7/0 | -0.089 | +0.096 |
| 20220709 | 12/7/0 | -0.021 | -0.051 |
| 20220722 | 5/4/0 | +0.138 | -0.016 |
| 20220723 | 9/9/0 | -0.084 | -0.098 |
| 20220919 | 13/6/3 | +0.008 | -0.165 |
| 20220920 | 16/10/2 | -0.134 | -0.251 |
| 20221007 | 10/6/2 | +0.132 | +0.081 |
| 20221013 | 11/11/6 | -0.085 | -0.092 |
| 20221114 | 16/10/1 | +0.209 | +0.037 |
| 20221124 | 6/5/2 | -0.058 | +0.161 |
| 20221219 | 16/9/1 | +0.119 | +0.117 |

### Independent review (fresh-context, 2026-12-14) — post hoc, exploratory; key numbers re-checked by us
- **Computation verified**: T = 1.80 reproduced; implementation matches the pre-registration; amendment-1 guard was a
  no-op (322 rows = 322 passes); classes match the selection definition; no optional stopping.
- **The verdict is knife-edge**: bootstrap P(T ≥ 1.9) = 0.36; without night 20220919, T = 2.02 [1.14, 2.79]
  (would read CONFIRMED); jackknife t(15) interval [0.81, 2.79] (SE 0.47): swept 3.0 is out at ~2.6σ, non-swept
  ~0.9 is not excluded (~1.9σ). "NOT CONFIRMED" means "between the hypotheses", not "non-swept".
- **Effective nights**: 20220422 has 1 pass and 20220417 has 2, so ~14 nights carry the fit (minimum met on paper).
- **T mixes a well- and a poorly-determined direction**: within-night corr(log airmass, log rate) = −0.89.
  Reparametrised (same FEs): **sweep-speed exponent (log A on log V_pred, airmass, σ) 0.40 [−0.02, 0.71]**
  (swept 1, non-swept 0); **airmass exponent at fixed sweep speed 1.04 [0.74, 1.34]** (any atmosphere 1, instrument or
  pixel-locked 0); kernel-only exponent 0.38 ± 0.23 (no height or wind assumption). Exploratory Starlink: 0.61 ± 0.20.
- **The seeing statement was unsupported**: within-night slope of log σ_px on log airmass is 0.05 (seeing would give
  ~0.6), so σ_px does not track seeing (it mainly carries defocus/focus); removed from the reading above.
- **10 km wind layer**: a swept layer at 12.5–15 km would give T ≈ 2.3–2.7 with the 10 km regressor, so the swept
  benchmark 3.0 is biased high if the layer is higher; with the wind part evaluated at 12.5 km the verdict would be
  INCONCLUSIVE (T = 2.00 [0.78, 3.07]). The kernel-only exponent is immune.
- **Benchmarks** (3.00 / 0.85 / 0.97) were calibrated on the exploratory geometry, not re-run for this sample.
- **Spectral level and shape vs the analytic model**: the band level needs a layer r0 ≈ 22 cm under full sweep
  (plausible); the analytic G-tilt model predicts f²P falling 0.3–0.7 dex by 90–180 Hz where the data are flat
  (−0.03 dex): the analytic model does not describe these spectra.
- **Net**: instrument (fixed in Hz) and pixel-locking are excluded; full sweep disfavoured at ~2.5–3σ on unseen data;
  a partial dependence of about one half appears in every statistic so far (knee b ≈ 0.55, exploratory 0.6,
  confirmation 0.4). Whether the rest is a second component or missing streak-centroid physics cannot be decided
  from ZTF data. More ZTF nights of this geometry would not break the rate–airmass degeneracy.
