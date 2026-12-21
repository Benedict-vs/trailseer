# Specification: forward-model consistency scan (written 2026-12-21, before any model statistic below is computed)

**Post hoc, and not blind.** The data statistics below are known from the confirmation and the reviews. Review 3
already compared twelve raw analytic models with them, without the estimator, and none fitted
(`scripts/ztf_post_outer_scale.py`). What is new here:
- every model spectrum goes through the real estimator;
- the scan is systematic over outer scale, height and profile;
- a non-kernel-scaling term is added, and the fraction of power it needs is reported.

A match found by a free scan is weak evidence; a failure across the whole grid is informative. Time-boxed to about
one day.

## Why a non-kernel-scaling term is part of the model
For any set of swept frozen layers whose speeds all scale with the satellite's kernel, P(f; s) = Φ(f/s)/s. The
amplitude's exponent on the kernel then equals the local spectral index minus 1. The data's index in 15–90 Hz is ≈ 2,
which implies an exponent ≈ 1; the data give 0.30–0.36. A scan of swept layers alone therefore fails by construction,
whatever L0 or height. That failure says nothing about why. The informative question is: how much power must come from
a term that does **not** scale with the kernel, and what properties must it have?

## Data (fixed)
- **Sample:** Starlink 2022 passes with an amplitude. Exploratory same-night sample (174 passes, 12 nights) plus
  confirmation (261 passes, 16 nights) = 435 passes on 28 nights.
- **One quadrant per pass:** for the confirmation sample, the fetched one; for the exploratory sample, the usable
  quadrant with the most samples.
- All data quantities are recomputed from the cached v2 spectra (`framespectrum_v2_*.pkl`) of exactly that quadrant,
  with the frozen `amplitude()` (white level W from the v2 quadrant table, keep and lattice masks, transfer
  correction, f² scaling to 25 Hz).

## Statistics (fixed)
1. **S1–S3:** β_rate, β_am, β_wind of log A(15–45 Hz) on [log pixel rate, log airmass, wind part], with night and
   satellite-class fixed effects (classes: polar/inclined × northward/southward). This is the confirmation regression
   without σ_px, which a model cannot predict.
2. **S4–S5:** β_rate and β_am of log A(45–90 Hz), same regression.
3. **S6, S7:** spectral index of the stacked spectrum over 10–25 Hz and 25–60 Hz.
   - Stack: median over passes of (P − W)/(H · A(15–45)) on a common 5 Hz grid.
   - Index: least-squares log–log slope in the window.
4. **S8:** night-level slope of the night median of (log A(15–45) − log airmass) against log jet speed. Jet speed is
   the ERA5 maximum between 6 and 16 km at the pass. Nights with at least 5 passes.
5. **Level (not a fit statistic):** median over passes of log A_data − log A_model at 15–45 Hz. It sets the C_n² scale
   and so the implied seeing.

**Uncertainty:** night bootstrap of S1–S8 on the data (resample nights, 2000 replicates, seed 20261221). This gives
the covariance C. Each model gets χ² = dᵀ C⁻¹ d, with d = S_data − S_model. **Acceptable: χ² ≤ 15.5** (95th
percentile for 8 degrees of freedom). For the final acceptable models, the bootstrap of the difference (data and model
resampled together) is also reported.

## Models (fixed grid)
Every model's spectrum is pushed through the estimator as an expected periodogram per pass. The input is
S_model(f)·H(f) on a fine frequency grid. Each pass has its own response of cubic detrend plus Welch (0.2 s Hann,
50% overlap, linear segment detrend) at that pass's dt and n, computed exactly from phase-averaged sinusoids.
Masks and band averages are the data's. The model has no white floor (data are floor-subtracted).

1. **Swept part: frozen-flow G-tilt.**
   - Annular ZTF pupil. Per layer: speed |w(h) − v_fp(h)| transverse to the line of sight, with w from cached ERA5 at
     the pass.
   - The angle θ between that velocity and the streak sets the longitudinal/transverse mix.
   - Airmass factor on C_n².
   - Profiles: single layers at h = 4, 6, 8, 10, 12, 14, 16 km above the site; HV-5/7 above 1 km; full HV-5/7 with
     its ground layer.
   - Outer scale L0 = 2, 4, 8, 16, 32 m, the same at all heights.
   - 45 variants in total.
2. **Non-kernel-scaling term:** N(f) = A_N · X^γ · (f/25)^(−α_N), the same for every pass apart from airmass, then
   through H and the estimator.
   - γ ∈ {0, 1, 2}: instrument-like, path-length-like, steeper.
   - α_N ∈ {1.5, 2, 2.5}.
   - Its fraction F_N of the 25 Hz power at the sample median is 0, 0.05, …, 0.95.
3. The overall scale is set by the level. Grid: 45 × 9 × 20 = 8100 models.

**Plausibility:** the swept part's implied seeing (500 nm, zenith, from its C_n² integral) must be ≤ 1.0″. A
full-profile variant's total seeing must be ≤ 2.0″. The header stellar FWHM has a median of 2.3″ including optics, so
2.0″ is an upper bound.

## Reading (fixed)
- **R1. Swept only works:** an acceptable, plausible model with F_N = 0 exists. Frozen-flow tilt alone can describe
  the ZTF statistics through the real estimator. This is weak evidence, from a free scan.
- **R2. A non-scaling term is needed:** acceptable plausible models exist only with F_N > 0. Report:
  - the range of F_N and the properties γ, α_N that work;
  - the L0 and heights of the swept part.

  F_N becomes the scan's prediction for the star test: if the term is star-like, R_star ≈ F_N there (added to
  `docs/prereg_crm_star_test.md` before any CRM data). If F_N ≥ 0.5 in all acceptable models, the ZTF wobble is
  mostly not swept tilt.
- **R3. Nothing fits:** no acceptable plausible model. The statistics are not described by frozen-flow tilt plus one
  fixed-shape term. Centroid physics beyond G-tilt becomes the leading candidate, and only then is a phase-screen
  streak simulation at ZTF parameters justified.

**Validation before the scan:**
- The expected-periodogram response must reproduce the Monte Carlo estimator (`ztf_amp_calibration.synth_P`
  approach) for an f⁻² input within 0.02 dex over 10–150 Hz on 5 test quadrants.
- White noise must come out at its input level.

Code: `scripts/ztf_consistency_scan.py` → `data/ztf/consistency_scan.log`, `figures/ztf_consistency_scan.png`.

## RESULT (2026-12-21; `data/ztf/consistency_scan.log`, `data/ztf/consistency_scan_models.csv`, `figures/ztf_consistency_scan.png`)
**Validation passed.**
- White noise is returned at its input level (1.000).
- For an f⁻² input, the exact response agrees with Monte Carlo to ≤ 0.015 dex over 10–150 Hz on 5 passes
  (criterion 0.02).
- The check also found that the older generators (`synth_P`, `sim_psd`) produce 2× the nominal PSD. This is a
  constant factor; see `docs/ztf_record.md`.

**Data:** 435 passes on 27 nights (the spec said 28; the two samples share no night but cover 27). Night bootstrap SD
in parentheses: β_rate 0.54 (0.16), β_am 1.58 (0.21), β_wind 0.68 (0.22) at 15–45 Hz; β_rate 0.55 (0.20),
β_am 1.46 (0.22) at 45–90 Hz; spectral index −1.81 (0.05) at 10–25 Hz and −2.24 (0.03) at 25–60 Hz; night-level
jet slope +0.28 (0.16).

**Models:** 7740 distinct models, 7192 with plausible seeing.

**Verdict (pre-specified reading): R3. No plausible model is acceptable.**
- Minimum χ² = 17.3 against the 15.5 threshold. The label is marginal: the threshold ignores two opposite effects,
  the covariance resting on only 27 nights and the minimisation over ~5 grid parameters (corrected same day:
  no p-value quoted). The best model is a single 10 km layer with L0 = 8 m,
  plus a non-scaling term with γ = 1, α = 2 and F_N = 0.55.
- **Swept tilt alone is strongly excluded:** the best plausible swept-only model has χ² = 107 (full HV-5/7,
  L0 = 16 m). Swept-only models predict 45–90 Hz exponents of β_rate 1.3–1.7 and β_am 2.2–2.7; the data give 0.55
  and 1.46.
- **χ² against F_N:** 107 at F_N = 0, falling to 17–21 for F_N = 0.15–0.60 and rising steeply beyond 0.65. The
  non-scaling term is best with airmass exponent γ = 1 and spectral index α = 2.

**Post hoc (does not change the verdict):**
- The remaining misfit sits in one statistic, the night-level jet slope. Every near-fitting model predicts −0.1 to 0
  against +0.28 observed, a pull of +2.1.
- Its SE in the rule is the night-bootstrap SD (0.16). An OLS fit to the night medians gives 0.27.
- With 0.27, the minimum χ² is 11.4: 10 models are acceptable, all with F_N = 0.20–0.55, γ = 1, α = 1.5–2, single
  6–10 km layers or HV-5/7, L0 = 4–32 m.
- Without that statistic (7 stats, threshold 14.1), the minimum χ² is 5.1: 19 models are acceptable, with
  F_N = 0.20–0.60.
- The generic term has no wind dependence by construction. A wind-carried component would give the positive jet
  slope, but it is not in the grid.

**Reading:**
- Formally R3, so centroid physics beyond G-tilt is the leading candidate.
- In substance (revised same day), the ZTF statistics are nearly described by swept frozen-flow tilt plus a term
  that does not scale with the sweep. That term follows airmass¹ and roughly f⁻², and carries **at least ~20%** of the
  25 Hz power.
- The upper end is not constrained robustly. Above F_N ≈ 0.6 the misfit is driven by the 10–25 Hz spectral index,
  which reflects forcing the term to be a pure power law, and by pooling in the already-seen exploratory half. On
  the confirmation sample alone, β_rate and β_wind are each only ~1.6σ from zero. Its nature is unknown: unswept atmosphere, instrument, or a streak-specific centroid effect.
- The night-level wind dependence is the one feature neither component reproduces.
- **The star test measures this term directly.** Its prediction was added to `docs/prereg_crm_star_test.md` before
  any CRM data.
