# Pre-registration: OneWeb vs Starlink knee test on ZTF (frozen 2026-11-25, before any OneWeb data)

## Question
Does the ~40 Hz knee in ZTF Starlink streak wobble move with the satellite's sweep speed (swept
atmospheric layers), or stay fixed in Hz (instrument)?

## Why OneWeb
The pseudo-wind kernel at 10 km is about 138 m/s for Starlink at 550 km and about 60 m/s for OneWeb at
~1200 km (docs/HANDOFF.md), a contrast of ~×2.3. The within-Starlink test had ≤ ×1.47. For the ZTF
aperture the knee f_c ≈ V/(πD) of a 10 km layer would fall from ~40 Hz (Starlink) to ~17 Hz (OneWeb).

## Sample (fixed before the search runs)
- **OneWeb passes:** found by propagating historical elements (Space-Track yearly bulk files; local
  store only) through the ZTF exposure log. Search window: the 24 UT nights of the Starlink stitched
  sample first, then nights drawn at random (seed 20261125) from 2021-01-01 to 2023-12-31 until 30
  usable passes, or until 200 nights have been searched.
- **Per-pass cuts** (same as Starlink):
  - trail-centre elevation > 30°;
  - satellite sunlit and Sun < −12°;
  - IBE `infobits` = 0;
  - measured track ≥ 1500 px;
  - streak detected (> 20 sky σ);
  - SNR_5_50 ≥ 10 per quadrant;
  - ≥ 2 usable quadrants per pass.
- **Ambiguity:** drop a quadrant if any other catalogued object predicts a line within 600 px of ours.
- **Seedless calibration:** with no Mróz seed, the cross-track TLE offset is measured on the first
  crossed quadrant whose mask has a satellite-track line within 1° of the predicted angle and within
  600 px of it. A pass with no such quadrant is dropped.
- **Pipeline:** `trailseer.pipeline`, frozen as used for Starlink. Time axis from the WCS-projected SGP4
  pixel rate.
- **Comparison sample:** the 41 stitched Starlink passes in data/ztf/stitched_passes.csv, unchanged.

## Primary statistic
- **Definition:**

  b = [median log10 V_pass(OneWeb) − median log10 V_pass(Starlink)] / [median log10 x10(OneWeb) − median log10 x10(Starlink)]

  where V_pass is the mean of quadrant log V and x10 = |v_fp(10 km)|.
- **Uncertainty:** 68% and 95% intervals from a pass bootstrap, 4000 draws, both samples resampled.
- **References:** single swept layer b ≈ 1 (injection recovered 0.96); any ground + high mix ≥ 1
  (mixed injections); fixed in Hz b = 0.
- **Verdict:**
  - "knee follows the sweep (atmospheric)" if the 95% lower bound > 0.5;
  - "knee fixed in Hz (instrument)" if the 95% upper bound < 0.5;
  - otherwise "inconclusive".

## Secondary (reported, not part of the verdict)
1. **Model-free:** the ratio of normalised, floor-subtracted PSDs (OneWeb / Starlink, medians over
   passes) at 8–150 Hz, against the LayerShape prediction for the measured kernel ratio and against a
   ratio of 1.
2. **Median frequency of the floor-subtracted spectrum.** It is a weak test: single-layer slope 0.47 by
   injection.
3. **Same-night OneWeb–Starlink pairs**, if any: per-night b.

## Known limitations, stated in advance
- **Image-space artefacts are not separated.** A knee fixed in pixels scales with the pixel rate ∝ ω,
  and for these two shells the pixel rate tracks x10 almost exactly. That hypothesis is excluded
  separately by the Starlink pixel-rate slope (0.10 ± 0.18), not by this test.
- **Brightness:** OneWeb is fainter, so its centroid-noise floor is higher. Above ~50 Hz the OneWeb
  spectra may be floor-limited. The primary statistic uses the frozen fit band (5–400 Hz) unchanged.
- **Orbit geometry:** OneWeb orbits are near-polar and Starlink's are inclined at 53°. Sweep directions
  differ, so the real-wind contribution |w − v_fp| differs too. It is small compared with the sweep at
  10 km.

## Amendment 2026-11-25 (before any OneWeb data; from validation on known Starlink passes)
Seedless calibration angle tolerance tightened from 1° to 0.2°. Validation of the seedless fetch on the 41
seeded Starlink passes: 40/41 passes and 152/154 quadrants were reproduced, with calibration offsets matching
to 0.5″ (median). All correct calibrations agreed with the predicted angle to ≤ 0.05°. The one failure
(STARLINK-1038) locked onto an unrelated line at 0.76°.
Seedless search window widened from 600 to 1000 px: the seeded Starlink offsets reach 794 px (STARLINK-1038,
orbit raising, 2019-12; 90th percentile 154 px). With the 0.2° angle check, the wider window let no wrong
line through on the validation set (re-checked below).
Re-check with the final settings (fresh run, `manifest_validation_final.csv`): 41/41 passes and 154/154 quadrants
reproduced; calibration offsets match the seeded ones to 0.5″ (median), 9.3″ (max); accepted angle
differences ≤ 0.09°.

## Amendment 2026-11-26 (before any OneWeb data): night selection and orbit source
Orbit source: Space-Track access is suspended, so historical elements come from the IAU CPS SatChecker
(get-tle-data, one request per satellite per window, paced at 1 request / 2 s, cached, stop on any non-200).
That makes requests scale with satellites × windows, so the night selection changes from scattered random
nights to blocks of 12 consecutive UT nights:
- **Fixed first block:** W1 = 2022-10-14 .. 2022-10-25, which overlaps the ZTF continuous-readout pilot
  nights (Daniels et al. 2026) for a possible later instrument cross-check.
- **Further blocks:** in seeded random order (seed 20261125, non-overlapping, 2022-01-01 .. 2023-12-26):
  W2 2022-11-01, W3 2022-09-11, W4 2022-04-03, W5 2022-01-27, W6 2023-09-11, W7 2022-08-09,
  W8 2022-07-09, W9 2023-05-04 (start dates).
- **Rule:** search W1, W2, ... in order; stop after the block in which the 30th usable pass is reached, or
  after W9.
- **Dropped:** the 24 Starlink-sample nights (2019–2021). OneWeb had at most 110 satellites then, and
  scattered nights would cost one request per satellite per night.
- **Ambiguity check:** limited to objects with local elements. These are OneWeb (same-shell neighbours,
  the main train risk) plus the cached Starlink sets. Unrelated streaks are still excluded by the mask
  band and the 0.2° angle check.

## Note 2026-11-28 (data availability, before analysis)
Science images of UT night 2022-10-19 repeatedly returned HTTP 503 from IRSA while other nights downloaded.
Its remaining candidates are deferred to the end of W1 (retried once IRSA serves them). An archive outage is
unrelated to the wobble physics, so deferring or losing the night does not bias the test.

## Result 2026-12-01 (frozen analysis, `scripts/ztf_oneweb_test.py`, unchanged since a744a07)
Sample: W1 searched and fetched. 45 OneWeb passes with a calibrated track; 30 with >= 2 quadrants in the
manifest, but only **27 usable passes** under the pre-registered definition (>= 2 quadrants with SNR_5_50 >= 10).
**The stop rule (30 usable) is therefore NOT met: W2 is required.** The deferred 2022-10-19 candidate was retried
after IRSA recovered: downloaded, too faint (no usable quadrant). 44 W1 candidates were never fetched because
their closest approach was > 5.3 deg from the field centre (off the detector).

**Protocol slip (disclosed):** the stop rule was checked on manifest counts (before the SNR cut), and the frozen
test below was run and seen on the 27-pass interim sample before this was noticed. The W2 continuation is
mandated by the rule irrespective of the result. The final pre-registered verdict is the one on W1 + W2;
the numbers below are an interim look.

Interim (W1 only, 27 usable OneWeb passes):
- Kernel: median x10 Starlink 138 m/s, OneWeb 66 m/s (ratio 2.09, as predicted).
- V: median Starlink 156 m/s, OneWeb 100 m/s.
- **PRIMARY b = 0.61; 68% [0.54, 0.81]; 95% [0.47, 1.01] -> VERDICT: inconclusive** (lower bound 0.47 < 0.5).
- Secondary 1 (normalised PSD ratio OW/SL, 20-60 Hz): 0.73 vs single swept layer 0.43 vs fixed-in-Hz 1.00.
- Secondary 2 (median frequency): Starlink 17.0 Hz, OneWeb 14.1 Hz (ratio 0.83; single layer predicts
  2.09^-0.47 = 0.71, fixed 1.00).

Post hoc (not pre-registered): night-block bootstrap 95% [0.49, 1.14]; dropping the one 775 km pass
(ONEWEB-0422, orbit raising) b = 0.59. OneWeb comes from 6 nights in 10 days of Oct 2022, Starlink from
24 nights in 2019-2021, so a night/season difference in the jet-level wind is not controlled. Within OneWeb (stitched test, `--tag _oneweb`, all 40 passes with any usable quadrant):
T1 b = -0.92 +/- 0.43 (5 nights), pooled -0.73 +/- 0.47, ERA5 r = -0.28: V does not track x10 or the ERA5
prediction inside the OneWeb sample, but x10 spans only 62-124 m/s (most 62-69), so that lever arm is tiny.
ERA5 has not predicted per-pass V in either sample. Above ~80 Hz
the OW/SL ratio rises above 1, consistent with OneWeb's lower SNR (floor residual), not physics.

## Post hoc 2026-12-01: ERA5 wind-aware comparison (`scripts/ztf_oneweb_wind.py`, committed before its first run)
Interim W1 sample (27 OneWeb / 41 Starlink passes). Headline height 10 km fixed in advance; log differences;
night-block bootstrap.
- ERA5 |w(10 km)| median: Starlink nights 16 m/s, OneWeb nights 31 m/s. Wind-aware predicted ratio OW/SL
  0.67 (kernel only 0.48); observed 0.64.
- D_obs = -0.193 dex, 95% [-0.315, -0.160] (fixed in Hz: 0). D_obs - D_pred(10 km) = -0.019 dex,
  95% [-0.133, +0.015] (atmosphere: 0). D_pred(h) is -0.15 to -0.21 dex for 1-12 km, so the agreement does not
  hinge on the height choice (diverges above 12 km).
- Tension: within each sample V does not track the same prediction. Starlink slope +0.08 +/- 0.21 (r = +0.06,
  expected ~0.5 for V proportional to V_pred with 0.15 dex noise); OneWeb -0.21 +/- 0.33 (r = -0.12, expected
  ~0.6). Starlink's total log V scatter (0.11 dex) is smaller than the predicted spread plus noise.
- Not controlled: OneWeb median SNR_5_50 is 35 vs 792 for Starlink. Within-sample V vs SNR slopes are small
  (+0.06 dex/dex OneWeb, +0.02 Starlink), bounding an SNR bias at roughly <= 0.08 dex if extrapolated; an
  SNR-matched injection (degrade Starlink spectra to OneWeb SNR, refit) is the proper control. Instrument
  changes between 2019-21 and 2022 are not controlled either.

## Post hoc 2026-12-01: SNR control (`scripts/ztf_snr_control.py`, committed before its first run)
All 154 usable Starlink quadrants degraded to OneWeb SNR (synthetic centroid noise shaped like each quadrant's
own noise control, target drawn from the 99 usable OneWeb quadrants; 3 realisations) and refitted.
Sanity: no-noise rerun reproduces stored log V exactly (max 0.000 dex). Re-measured SNR median 46-50 (target 43);
41/41 passes keep a usable quadrant.
- Median per-pass shift from SNR alone: -0.035 dex, 95% [-0.055, -0.021]. Median-of-sample shifts per
  realisation: -0.023, -0.016, -0.007 dex.
- OneWeb vs SNR-matched Starlink: D_obs = -0.178 dex (vs -0.193 unmatched). SNR explains <~20% of the
  contrast; the remainder still agrees with the ERA5 wind-aware 10 km prediction (-0.175 dex).

## Note 2026-12-02 (orbit source for W2, before any W2 data)
SatChecker returned HTTP 502 repeatedly for W2. Element sets for 2022 now come from Space-Track's yearly bulk file
(tle2022.txt, downloaded once by hand from the cloud storage linked in their API Use Guidelines, as the original
sample definition specified). OneWeb sets extracted to data/cache/orbits/tle/bulk2022_oneweb.tle (426,546 sets,
504 objects). Cross-check on W1: SatChecker and bulk sets have identical epochs and elements (only the element-set
counter column differs). All 462 W2 payloads have a set within 1 day throughout the block.

## FINAL RESULT 2026-12-03 (W1 + W2; stop rule met; frozen `ztf_oneweb_test.py`, unchanged since a744a07)
Sample: W2 searched (135 candidates, 118 within 5.3 deg) and fetched, all processed (0 failures).
OneWeb total 62 passes / 154 quadrants; 135 quadrants pass SNR_5_50 >= 10; **37 usable passes** (W1 27, W2 10)
on 12 nights. The stop rule (30) is met after W2, as the rule requires (block completed).
- Kernel: median x10 Starlink 138 m/s, OneWeb 66 m/s (ratio 2.10). V: Starlink 156 m/s, OneWeb 100 m/s.
- **PRIMARY b = 0.60; 68% [0.54, 0.80]; 95% [0.44, 0.98] -> PRE-REGISTERED VERDICT: inconclusive.**
- Secondary 1: OW/SL normalised PSD at 20-60 Hz 0.74 (single swept layer 0.43, fixed in Hz 1.00).
- Secondary 2: median frequency Starlink 17.0 Hz, OneWeb 14.1 Hz.
- Within OneWeb (stitched test): sigma_q 0.235 dex (vs ~0.15 Starlink; lower SNR); T1 b = -0.64 +/- 0.40,
  ERA5 r = -0.13 (tiny within-sample lever arm).

Post hoc on the full sample (`ztf_oneweb_wind.py`, unchanged): ERA5 |w(10 km)| median 16 (SL) vs 31 m/s (OW);
wind-aware predicted ratio 0.62, observed 0.64. D_obs = -0.193 dex, 95% [-0.319, -0.150] (fixed in Hz: 0);
D_obs - D_pred(10 km) = +0.012 dex, 95% [-0.105, +0.071] (atmosphere: 0). Within-sample slopes on V_pred(10 km):
Starlink +0.08 +/- 0.21, OneWeb +0.03 +/- 0.23 (r ~ 0; expected ~0.5-0.6 if V tracked the 10 km prediction).
SNR control on the full sample (`ztf_snr_control.py`, unchanged; target = 135 OneWeb quadrants, median SNR 36):
sanity exact (0.000 dex); per-pass shift from SNR alone -0.029 dex, 95% [-0.053, -0.016]; OneWeb vs SNR-matched
Starlink D_obs = -0.171 dex (realisations -0.180, -0.173, -0.160), vs wind-aware prediction -0.205 dex.
