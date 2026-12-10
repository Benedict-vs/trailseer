# Pipeline v2: quality fixes and rerun (pre-specified 2026-12-03, before any v2 output exists)

**Status:** a pre-specified *sensitivity analysis* on data already analysed (41 Starlink, 62 OneWeb passes). It is
not a new confirmatory test: the OneWeb verdict in `prereg_oneweb_test.md` ("inconclusive", b = 0.60) stands as the
pre-registered result. v2 asks how much of that number survives three pipeline defects found after the test
(`figures/ztf_quality_issues.png`). A confirmatory test on new data comes later, with v2 frozen.

## Defects and fixes (fixed before rerunning)
1. **Dark track sections.** Predicted tracks can run past shutter open/close (or leave the streak otherwise); the
   cross-track fit then chases noise. Fix: after the template extraction, keep only the longest contiguous *lit*
   run of 1-px bins, lit = 51-bin running median of the fitted amplitude > 0.25 × its 90th percentile. The series,
   its two noise controls and the spectra are computed on that run only (`pipeline.analyse_frame(trim_dark=True)`).
2. **Pixel-lattice lines.** The streak crosses pixel columns/rows at f_x = |cos θ|/dt and f_y = |sin θ|/dt.
   Fix: mask, analytically, all |i·f_x ± j·f_y| for 0 ≤ i, j ≤ 2 (not both 0) plus 3 f_x, 3 f_y, 4 f_x, 4 f_y,
   folded into [0, f_Nyquist], ± 2 frequency bins each, in addition to the existing artefact mask.
3. **Noise reference too low.** The synthetic-streak control lies 3–4× below the real white level. Fix: white level
   W = median PSD over unmasked bins in [0.6, 0.95] f_Nyquist of the quadrant itself; SNR_v2 = median over
   5–50 Hz of P / W. (The fit's free white floor is unchanged.)

## Quadrant cuts (all must pass)
- lit run ≥ 600 bins after the end trim;
- SNR_v2 ≥ 10;
- detrended series: rms / (1.4826 MAD) ≤ 1.5, and max |y − median| ≤ 10 × 1.4826 MAD (Gaussian tilt gives ~1.0
  and ~4);
- best-fit log V not within 2 grid points of the grid edges (0.8, 3.4).
Pass rules unchanged: V_pass = mean of quadrant log V; Starlink ≥ 1 usable quadrant, OneWeb ≥ 2.

## Reported (all sensitivity results, same estimators as before)
- b exactly as in `ztf_oneweb_test.py` (medians, kernel x10 at 10 km), with the pre-registered pass bootstrap
  **and** a bootstrap over (night, satellite) clusters, which treats repeat passes as dependent;
- the post-hoc ERA5 comparison D_obs − D_pred(10 km) (`ztf_oneweb_wind.py` estimator, night bootstrap);
- within-sample slopes of log V on log V_pred(10 km);
- counts removed by each cut, per constellation;
- the v1 → v2 change of every pass value.
No threshold above is changed after the first v2 run. If a cut turns out to be broken (e.g. removes > 50 % of a
sample for a bug), the fix and both results are reported.

## Amendment 2026-12-03 (after a 3-quadrant test, before the full v2 run)
Test on ONEWEB-0319 c7q1, c7q4, c11q1 (the diagnostic-figure quadrants): the lattice mask as specified (orders
i, j <= 2 plus 3rd/4th harmonics, ±2 bins) removed ~50 of ~80 fit-band bins, leaving V unconstrained (c7q4 ran to
the grid edge). Amended to orders i + j <= 2 (f_x, f_y, 2 f_x, 2 f_y, f_x ± f_y, folded) at ±1 bin. The lit-run trim
worked as intended (c7q4 trimmed at s = 1081 px, rms/MAD 0.98). Only these three quadrants were seen; no
thresholds other than the lattice mask changed.

## Amendment 2 (2026-12-03, after the first full v2 run)
Bug: the white level used the fit-band keep mask (5-400 Hz), so for Starlink (Nyquist ~860 Hz, white band
~520-820 Hz) no bins remained, W was undefined and all 154 Starlink quadrants failed the SNR cut (OneWeb, Nyquist
~410 Hz, unaffected). Fix: W from all bins free of control-artefact and lattice lines over [0.6, 0.95] Nyquist.
First-run output seen before the fix: Starlink 0/154 usable (the bug); OneWeb 63/154 usable, 19 passes with >= 2
quadrants (V median 107 m/s). No threshold changed.

## v2 RESULT (2026-12-03; sensitivity analysis on the same data; `scripts/ztf_v2_rerun.py`, after amendment 2)
- Usable quadrants: Starlink 153/154 (shape 1); OneWeb 65/154 (SNR_v2 < 10: 70, heavy-tailed: 22, grid edge: 3;
  lit trim made no quadrant < 600 bins). Passes: Starlink 41, OneWeb 20 with >= 2 quadrants (v1: 37).
- Lattice bins masked inside the fit band: median 12 per OneWeb quadrant, 0 per Starlink quadrant (Starlink lines
  mostly lie above 400 Hz or were already caught by the control-based mask).
- Kernel ratio 2.12; V median Starlink 160 m/s, OneWeb 107 m/s.
- **b = 0.54; pass bootstrap 95% [0.33, 0.83]; (night, satellite) cluster bootstrap 95% [0.34, 0.85]**
  (v1: 0.60 [0.44, 0.98]). Both b = 0 and b = 1 are now outside the 95% interval.
- ERA5 (post hoc estimator): D_obs = -0.175 dex vs D_pred(10 km) = -0.184 dex; difference +0.009,
  night bootstrap 95% [-0.059, +0.084] (v1: +0.012 [-0.105, +0.071]).
- Within-sample slopes on log V_pred(10 km): Starlink +0.17 +/- 0.25 (r = 0.11), OneWeb +0.62 +/- 0.77 (r = 0.19,
  N = 20). Still no clear pass-by-pass tracking.
- One OneWeb pass rises to ~1200 m/s in v2 (median estimators are insensitive to it).

## Post-hoc checks and injection (2026-12-07; `ztf_v2_checks.py`, `ztf_v2_injection.py`; scripts committed before running)
All post hoc; none changes the frozen v2 definition.

**1. SNR matching (Starlink 2019-21 degraded with white noise to the OneWeb pre-cut SNR_v2 distribution, then cut).**
37/41, 32/41, 39/41 Starlink passes survive in 3 realisations, so this is mostly a per-pass (paired) effect of the
added noise, not selection: median Starlink log V shifts by -0.105, -0.110, -0.085 dex. b against SNR-matched
Starlink: **0.23** (v2: 0.54).

**2. Robustness (same passes).** Along-track transfer width x0.7: b = 0.51; x1.3: 0.57; **fit band 5-200 Hz: 0.22.**
(Which constellation's V moves in the 5-200 Hz variant was not saved; to be checked.)

**3. Multi-layer prediction (Hufnagel-Valley 5/7 C_n² + ERA5 winds -> one-layer-equivalent V_eff).**
Median V_eff: Starlink 138 m/s (observed 160), OneWeb 83 m/s (observed 107). OneWeb - Starlink: predicted -0.220 dex,
observed -0.175 (10 km single layer: -0.184). Per pass r(obs, V_eff) = +0.09 (SL), +0.21 (OW), no better than the
10 km prediction (r(V_eff, 10 km) = 0.96/0.87). So low, weakly swept layers do NOT explain the partial scaling
under a standard profile: the multi-layer model predicts *more* contrast than a single 10 km layer, not less. (This
retracts the suggestion of 2026-12-07 15:40 that dilution by low layers could account for b ≈ 0.5.)

**4. Injection at real geometry** (61 quadrants, one per usable pass at median SNR_v2, 20 OneWeb; synthetic streak
80 px beside the real one, same brightness, profile, angle, pixel rate and lit window; one-layer PSD with amplitude
matched to the real quadrant at 20 Hz; 2 seeds; 244 injections, 0 errors):
- A, swept (V = 160 · x10/138, kernel-only b = 1): recovered **b = 0.86, 95% [0.75, 0.96]**; bias SL +0.005, OW +0.047 dex.
- B, fixed in Hz (V = 160): recovered **b = -0.06, 95% [-0.20, -0.06]**; bias SL +0.016, OW +0.036 dex.
- Usable: SL 80/82 (A and B), OW 32/40 (A), 33/40 (B).
- Scope: starts from quadrants that already passed the cuts at median SNR, so it tests fit bias at passing SNR, not
  selection. The bootstrap resamples injections individually (seeds of one quadrant not kept together), so the
  intervals are somewhat too narrow; the B interval's upper edge equals the estimate because b is a ratio of medians
  of grid-discretised log V values.
- Calibration: kernel-only, the pipeline compresses b by ~0.86 and offsets it by ~-0.06. The wind-aware atmospheric
  expectation (~0.56 in kernel-only b units) would come out of the pipeline as ~0.42; observed v2 b = 0.54 is
  compatible with that, and with b = 0 nowhere near.

**Combined reading.**
- With the frozen analysis, the OneWeb/Starlink contrast agrees with a wind-aware 10 km layer (D_obs - D_pred ≈ 0;
  injection-calibrated b compatible) and excludes a pure fixed-in-Hz source and a pixel-rate artefact.
- But b is fragile: two unrelated, reasonable variations (SNR matching; 5-200 Hz band) both give b ≈ 0.22. The
  injected single-layer spectra show no comparable SNR bias (OneWeb +0.05 dex), while adding noise to real Starlink
  spectra lowers V by ~0.1 dex. Post-hoc hypothesis (not tested): real spectra are not single-layer shaped; they
  carry extra power above the knee that is visible in Starlink (higher SNR, Nyquist ~860 Hz) and buried in OneWeb,
  so the fitted single-layer V depends on how much of the high-frequency tail is visible. Part of the contrast would
  then be an SNR/bandwidth effect, not sweep speed.
- Inside each night and constellation, V does not follow the ERA5 prediction (within-night slope 0.22, 95% upper
  0.67; injections show the pipeline would recover per-pass differences).
- Consequence for the confirmation test: match SNR and analysed bandwidth between constellations by design (common
  fit band below the lower Nyquist, SNR-matched pass selection or degradation of the brighter sample), and test the
  spectral shape (single layer vs two components) before using V.

## Review findings (2026-12-10, fresh-context review; kernel bug confirmed and fixed, others not yet re-checked)
- Kernel geometry: see `prereg_samenight_starlink.md`, "Kernel correction". Headline b unaffected (0.54 → 0.55).
- No knee is demonstrated: stacked floor-subtracted spectra fall ~f^−2 over 10–150 Hz; the apparent bend near 10 Hz
  matches the Welch estimator's response (Hann + per-segment detrend) to a featureless f^−2 spectrum, which the fit
  model does not include (`spectra.py`, `pipeline.py`). To check before any further use of V.
- First fit bin enters by rounding (f1 = 4.98–5.02 Hz vs the 5.0 Hz edge; ~49% Starlink, ~69% OneWeb quadrants).
- The SNR "shift" in check 1 above is a difference of sample medians, not a paired difference.
- V depends on SNR (~+0.1 dex per dex across Starlink-2022 passes); faint same-night Starlink vs OneWeb gives
  b ≈ 0.12–0.16 (reviewer's exploratory numbers).
- Band power scales within nights as airmass^(1.0 ± 0.2) and PSF width^(1.3–1.9) (Kolmogorov: 1 and 5/3): the
  wobble amplitude behaves atmospherically.
