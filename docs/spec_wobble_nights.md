# How similar is the wobble from image to image and from night to night? (exploratory; plan of 2026-12-29)

Question from Benedict, 23 December. **Status: exploratory.** All streaks were seen before in other analyses. This plan was committed before
any number below was computed. No download; wobble series of the frozen fit only.

**Known before** (`docs/ztf_record.md`): with the first 2022 sample and the confirmation sample, the 25 Hz amplitude rises with the header's SEEING, as
SEEING^0.88 +- 0.21 within nights and with slope 1.55 between nights (rank correlation 0.53, p = 0.01, 22 nights). For the eight nights of the
wind test this was never looked at, so there it is a check on new nights.

## Data
Every usable quadrant (frozen v2 cuts) of Starlink streaks of 2022: first sample (12 nights), confirmation sample (15 nights), nights of the wind test (8).
Per quadrant, from the stored wobble series, the same code for all three samples:
- Power: Welch spectrum (0.2 s) minus the series' own white level, divided by the along-track transfer; pixel-grid lines masked. log A = log10 of the
  mean of (P - W)/H (f/25 Hz)^2 over the band (the frozen amplitude). Bands 15-45 Hz (main), 10-15 Hz and 45-75 Hz.
- Sampling error of log A: from simulated Gaussian series with the same length, sampling and white level.
- Geometry: elevation, azimuth, angular rate, direction of the streak against the vertical. Header: SEEING, wind, temperature, dome azimuth (where images are here).
  ERA5 wind of the nearest cached hour. Time since the shutter opened.

## Questions, fixed here
1. **Strength.** How much does log A differ (a) between quadrants of one exposure, (b) between exposures of one night, (c) between nights, beyond the sampling
   error? Variance components by maximum likelihood, before and after removing airmass and angular rate (coefficients fitted within nights). Also the
   rms difference of two quadrants against the time between them.
2. **Shape.** The same for the ratio of the bands (45-75 to 15-45 Hz and 10-15 to 15-45 Hz).
3. **Waveform.** Does the wobble itself repeat from one exposure to another, at the same time after the shutter opened? Correlation of pairs, on common sky axes,
   against pairs with one member reversed in time. Expected: no.
4. **What goes with the strength?** Within nights and between nights: SEEING (main), header wind speed, ERA5 wind at 30 m, 4 km and 10 km, time since the
   shutter opened. The slope on SEEING on the eight new nights is compared with 0.88 (within) and 1.55 (between). Kolmogorov air: 5/3.
5. **Horizontal against vertical.** The second signal of the wind-sign data says that image motion is stronger along the horizontal.
   - (a) Direct test without the brightness: log A against c = n_up^2 - n_right^2 (n: direction across the streak), with night, airmass and rate fitted
     along. More power along the horizontal gives a negative coefficient. The size expected from the brightness link is computed for each quadrant from
     -5.9, -3.1 and -2.9 (1e-5 arcsec^2/Hz at 20 Hz, airmass 2). The alternative axes east-west/north-south are fitted as a control.
   - (b) Night by night, the size from the brightness link against: the night's wobble power, SEEING, header wind speed, ERA5 wind at 30 m and 10 km,
     temperature. Six candidates, so a single p below 0.008 counts as a hint, not more.

## Rules of reading
- Errors come from a bootstrap of nights where nights are compared and of passes otherwise. One pass is one satellite in one exposure.
- For 5(a): "seen" if the coefficient is negative at more than 3 standard errors with all samples together and negative in each sample;
  "contradicted" if the expected size is excluded at more than 3 standard errors; otherwise "undecided".
- Air and telescope shake differ in their scaling: air follows the wobble's own power and SEEING; shake does not. A night-by-night relation of the excess with
  the wobble power supports air, a relation with wind speed at the ground supports shake.
