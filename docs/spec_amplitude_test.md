# Wobble amplitude at fixed frequency: sweep vs fixed in Hz (frozen exploratory specification, 2026-12-11)

**Status: exploratory, specification frozen before this code was run.** Not a confirmatory pre-registration: a
fresh-context review (2026-12-10) already looked at band powers on these spectra (OneWeb − Starlink at fixed Hz,
same night and airmass: −0.05 ± 0.05 dex at 10–30 Hz). Only unseen spectra (new nights, own telescope) can confirm.

**Why amplitude, not knee speed.** The gate (`scripts/ztf_shape_gate.py`) showed that Starlink-2022 and OneWeb stacks
equal a featureless f^−2 spectrum seen through our estimator to ~0.05 dex rms over 10–150 Hz: there is no knee, so
spectral-shape statistics carry little sweep information. For a frozen screen with spatial spectral slope α swept at
speed V, the temporal PSD at fixed f is P(f) ∝ V^(α−1) f^(−α) (Taylor: f = V κ). With α = 2 (measured): **P ∝ V**.
A source fixed in Hz (vibration) has no V dependence.

**Data.** Same-night sample: Starlink 2022 (≥ 1 usable v2 quadrant per pass) and OneWeb (≥ 2), exactly the passes of
`scripts/ztf_kernel_fix.py` (`data/ztf/kernelfix_passes.csv`), cached v2 spectra; no new data, no refits.

**Per-quadrant amplitude.** Bins with 15 ≤ f ≤ 45 Hz (drops the two lowest Welch bins, distorted for red spectra),
kept by the v2 artefact mask and the lattice mask. Amplitude at 25 Hz assuming the local f^−2 law:
A = mean over bins of [(P − W) / H(f)] · (f / 25 Hz)², with W the v2 empirical white level and H the along-track
transfer (`spectra.transfer_along_track`, the frame's own σ). Pass value: log A_pass = mean of log10 A over its
quadrants. Also per pass: mean log10 σ_px (cross-track Gaussian width, a seeing proxy), log10 airmass = −log10 sin(el).

**Predictions** (OneWeb − Starlink, per night, in dex):
- Swept layer at 10 km (wind-aware, line-of-sight-transverse): D_pred,T (from `kernelfix_passes.csv`, α − 1 = 1)
  plus the airmass term D_am (path-integrated C_n² ∝ airmass).
- Atmosphere, not swept (star-like, speed set by wind only, equal for both): D_am.
- Fixed in Hz (instrument): 0.

**Primary.** Per night n with ≥ 1 OneWeb and ≥ 2 Starlink passes:
D_amp(n) = median log A(OW) − median log A(SL); D_am(n), D_pred(n) the same medians of log airmass and lpred_t.
Δ_amp = mean over nights of [D_amp − D_am − D_pred]. Swept: 0. Unswept atmosphere: −mean D_pred (≈ +0.21).
Fixed in Hz: −mean(D_am + D_pred). Interval: t-interval over nights (primary; 7 nights) and night bootstrap (reported).

**Secondary.** Within-night regression over all same-night passes (night fixed effects),
log A = β_V · lpred_t + β_am · log airmass + β_σ · log σ_px + night,
(night, satellite) cluster bootstrap. Swept: (1, 1, 5/3); unswept atmosphere: (0, 1, 5/3); fixed in Hz: (0, 0, 0).
The σ_px coefficient is only interpretable within constellation (OneWeb's narrower profile is partly defocus), so
the regression is also reported for Starlink 2022 alone.

**Sensitivity (reported, not decisive).** Slope of log A on log SNR_v2 within Starlink 2022 (physically 0; nonzero
means the floor subtraction or selection biases A); primary with the 10–15 Hz bin included; primary with α = 5/3.

**What would change the conclusion.**
- Δ_amp t-interval contains 0 and excludes the fixed-in-Hz value → amplitude supports a swept component.
- Δ_amp excludes 0 and contains the fixed-in-Hz or the unswept value → the 15–45 Hz wobble is not set by sweep speed.
- β_am ≈ 1 and β_σ ≈ 5/3 (within Starlink) → the amplitude is atmospheric even if not swept.

## RESULT (2026-12-11; `scripts/ztf_amplitude_test.py`, `data/ztf/amplitude_test.log`, `figures/ztf_amplitude_test.png`)
Passes with an amplitude: Starlink 2022 174/187, OneWeb 14/20. Losses come from the frozen lattice mask: for OneWeb
streaks at 75–80° to the pixel grid the folded line |sin θ|/dt (e.g. 928 Hz → ~24 Hz) lies in 15–45 Hz, so < 3 bins
remain (minimum of 3 bins is an implementation detail not written in the spec). Primary nights: 5 of 7.

**Primary:** Δ_amp = +0.145 dex, t 95% [−0.110, +0.400] (bootstrap [+0.015, +0.330]); swept 0 (p = 0.19), unswept
atmosphere +0.177 (p = 0.75), fixed in Hz +0.325 (p = 0.12). **Inconclusive.** The three nights with ≥ 2 OneWeb
passes (10-14, 10-15, 10-22) agree with the swept prediction to ≤ 0.04 dex; the two 1-pass nights do not.

**Secondary (within-night, night FE, (night, satellite) cluster bootstrap SD):**

| Sample | β_V (V_pred, swept 1) | β_am (airmass, 1) | β_σ (σ_px, 5/3) |
|---|---|---|---|
| all same-night (188 passes) | **+0.68 ± 0.11** | +0.86 ± 0.14 | +1.27 ± 0.24 |
| Starlink 2022 only (174) | **+0.78 ± 0.12** | +0.94 ± 0.15 | +1.47 ± 0.22 |

Fixed in Hz (0, 0, 0) and unswept atmosphere (0, 1, 5/3) are excluded on β_V (> 6 SD); swept (1, 1, 5/3) is within
~2 SD. Airmass and seeing scaling match Kolmogorov (the review's exploratory claim is reproduced).
**Sensitivity:** log A vs log SNR within Starlink +0.05 ± 0.05 (no floor/selection bias); band 10–45 Hz Δ_amp +0.177
[−0.054, +0.409]; α = 5/3 Δ_amp +0.111 [−0.160, +0.382] — same conclusion.

**Post hoc (exploratory; specifications chosen after seeing the secondary result; corrected same day after review):**
- Note: log V_pred = log pixel rate + log airmass + wind part (+ const) exactly, so fits on V_pred plus rate, or on
  kernel plus wind part, are reparametrisations of one fit. In rate terms (night FE, night bootstrap 95%):
  all A ∝ rate^0.60 [0.25, 0.81] · airmass^1.47 [0.99, 1.78] · (wind part)^0.87 [0.66, 1.31];
  Starlink A ∝ rate^0.80 [0.46, 1.22] · airmass^1.74 [1.14, 2.44] · (wind part)^0.77 [0.32, 1.33].
  Predictions: swept (1, 2, 1); pattern fixed along the streak riding on seeing (1, ≤ 1, 0); unswept atmosphere
  (0, 1, 0); fixed in Hz (0, 0, 0). The airmass exponent (> 1, CI reaching 2) and the wind part favour swept over a
  pixel-fixed pattern; the rate exponent alone cannot separate them.
- The wind part is mostly a satellite-class contrast: 62–69% of its within-night variance lies between classes
  (constellation × polar/inclined × northward/southward motion; Starlink inclined passes all move east, so almost
  none move against the jet). With class fixed effects (common to all nights) and a night bootstrap:
  all: rate +0.70 [0.38, 0.96], airmass +1.65 [1.03, 2.10], **wind part +0.59 [0.07, 1.34]**;
  Starlink: rate +0.60 [0.17, 0.99], airmass +1.47 [0.92, 2.04], **wind part +0.73 [−0.22, 1.26]**.
  The wind-specific (frozen-flow) signature is therefore weak (all) to not significant (Starlink alone).
- Controls run before the class check: wind strength log |w(10 km)| −0.32 ± 0.53; unswept transverse wind speed
  +0.04 ± 0.18; detector-axis orientation null; sky-motion-axis cos 2φ_sky +0.09 ± 0.03 (the same polar/inclined
  contrast as the class effects).
- The three nights with ≥ 2 OneWeb passes agreeing with the swept prediction (primary paragraph) is a post-hoc subset.
- Within Starlink, σ_px also carries defocus (∝ sin el), so β_σ is not clean seeing evidence; β_am is the safer
  Kolmogorov statement.

**Reading.** The spectra have no knee, so the knee speed V was the wrong statistic. In this frozen exploratory test
the 25 Hz amplitude rises within nights with the predicted sweep speed (β_V 0.7–0.8) and with airmass; the
cross-constellation primary is inconclusive (5 nights). Pass geometry (angular rate, airmass) drives the dependence;
whether it is frozen-flow sweep specifically rests on the airmass exponent (1.5–1.7, swept 2) and on a wind term that
is weak once satellite classes are controlled. Exploratory: the data were seen.
**Confirmation:** pre-register the within-night amplitude regression with class fixed effects on unseen Starlink
nights chosen by ERA5 wind direction (so class contrasts are predicted to differ between nights), with expected
coefficients for each hypothesis from synthetic series pushed through `amplitude()` at real dt, lengths and masks.
