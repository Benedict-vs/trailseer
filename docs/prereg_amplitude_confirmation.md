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
