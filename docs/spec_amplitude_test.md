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
