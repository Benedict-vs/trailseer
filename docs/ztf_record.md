# ZTF pilot: frozen record (2026-12-21)

The ZTF archive pilot ran from 24 November to 21 December 2026. This file freezes what was done and found.
**No further ZTF streak regressions are planned.** Two items remain open:
- the star test on continuous-readout data, pre-registered in `docs/prereg_crm_star_test.md`, waiting for data;
- one post-hoc forward-model consistency scan on the cached data (`docs/spec_consistency_scan.md`).

Pre-registered texts in other files are not edited. Corrections and later findings are appended there with dates.

## Question and design
- **Question:** is the cross-track wobble of LEO satellite streaks set by the satellite's sweep through frozen
  turbulent layers? If it is, the wobble spectrum encodes C_n²(h) and the jet-level wind.
- **Predictions:**
  - Frozen layer at height h: the wobble scales with the sweep speed V = |w − v_fp(h)|, taken transverse to the line
    of sight.
  - Kernel: ω·h/sin el.
  - Star-like (unswept) atmosphere, instrument and pixel-locked artefacts each predict a different scaling.
- **ZTF:**
  - 1.24 m aperture (annular, ε = 0.47), 1.01″/px.
  - Starlink (~550 km) and OneWeb (~1200 km) streaks.
  - Time sampling 0.3–0.6 ms per pixel.
  - Usable band about 10–150 Hz.

## Data and pipeline
- **Samples (passes / quadrants analysed):**
  - Starlink 2019–21: 41 / 154 (stitched).
  - OneWeb 2022: 37 usable (v1), 20 usable (v2).
  - Starlink 2022 same-night: 187 / 630.
  - Confirmation (16 unseen nights of 2022): 322 fetched, 261 with an amplitude.
- **Pipeline (`pipeline.py`, `quality.py`; v2 frozen 2026-12-03):**
  - SGP4 track; per-bin cross-track template/Gaussian fit; trim to the lit run; cubic detrend; Welch PSD.
  - Empirical white floor; analytic pixel-lattice mask; along-track transfer correction.
- **Injection at real geometry:** a swept signal with b = 1 is recovered as 0.86; one fixed in Hz as −0.06
  (`docs/prereg_pipeline_v2.md`).

## Tests in order
"Pre-reg." means the statistic and decision rule were committed before the data were analysed.

| Date | Test (doc / script) | Pre-reg. | Primary result | Verdict / note |
|---|---|---|---|---|
| 11-24 | Discovery: knee speed V vs kernel, 14 frames (`ztf_scaling_test.py`) | no | slope −0.17 ± 0.63 | uninformative |
| 11-24 | Same-night pairs, LOW−HIGH (`ztf_pairs_test.py`) | yes | b = 1.33 ± 0.50 | formal PASS; a duplicated image; without it 0.96 ± 0.52 |
| 11-25 | Orientation split, replication on 30 frames (`ztf_orientation.py`) | yes | −0.05 dex, p = 0.32 | earlier split not replicated |
| 11-25 | Stitched T1, knee V vs kernel, 30 passes (`ztf_stitched_test.py`) | yes | b = 0.04 ± 0.30 | FAIL; outlier-driven (0.38 ± 0.32 without it) |
| 12-03 | OneWeb vs Starlink knee V (`prereg_oneweb_test.md`) | yes | b = 0.60, 95% [0.44, 0.98] | inconclusive; v2: 0.54 [0.34, 0.85] |
| 12-07 | Same-night Starlink control (`prereg_samenight_starlink.md`) | yes | Δ = +0.077 [−0.05, +0.18] | between hypotheses; after the kernel fix +0.035, t 95% [−0.15, +0.22] |
| 12-10 | Spectral shape gate (`ztf_shape_gate.py`) | no | stacks = featureless f⁻² through the estimator to 0.04 dex rms (10–150 Hz) | no knee: the knee speed was the wrong statistic |
| 12-11 | Amplitude at 25 Hz, OneWeb − Starlink (`spec_amplitude_test.md`) | yes | Δ_amp = +0.145, t 95% [−0.11, +0.40] | inconclusive; frozen secondary: within-night β_V = 0.68–0.78 |
| 12-14 | Confirmation, 16 unseen nights (`prereg_amplitude_confirmation.md`) | yes | T = β_am + β_wind = 1.80 [0.90, 2.63] | NOT CONFIRMED (swept 3.0 outside; rule knife-edge) |

The earlier tests used a kernel built on the horizontal piercing-point velocity. The correction to the
line-of-sight-transverse component (2026-12-10) changed the same-night statistics; both versions are reported in the
respective docs.

## Post-hoc findings
These are all exploratory. Scripts named here are committed; the numbers were re-run by us.

**Confirmation sample, reparametrised** (fresh-context review, 2026-12-14; `prereg_amplitude_confirmation.md`):
- Sweep-speed exponent of the 25 Hz amplitude: 0.40, 95% [−0.02, 0.71]. Full sweep under an f⁻² spectrum: 1.
- Airmass exponent at fixed V: 1.04 [0.74, 1.34].
- Rate and airmass correlate at −0.89 within nights.
- Dropping one night (2022-09-19) moves T to 2.02.

**Whole project** (fresh-context review 3, 2026-12-21; report and scripts in `data/reviews/review3_2026-12-21/`,
cited scripts promoted to `scripts/ztf_post_*.py`):
1. **The swept benchmark is model-dependent** (`ztf_post_outer_scale.py`).
   - The confirmation's swept T = 3 assumed a pure f⁻² law.
   - The analytic G-tilt model gives T from about 1.3 to 3.5. This depends on the outer scale L0 (2–25 m; the code
     used 25 m at every height) and on the layer height.
   - Every swept model tried has β_rate ≈ (local spectral index − 1). The data's index in 15–90 Hz is ≈ 2, which
     needs β_rate ≈ 1. Measured: 0.36 ± 0.22 (15–45 Hz) and 0.30 ± 0.29 (45–90 Hz) (`ztf_post_band_exponents.py`).
     So no single swept profile matches both the spectral shape and the sweep dependence.
2. **Wind-carried (unswept) frozen tilt is disfavoured** (`ztf_post_night_level.py`).
   - The night medians of log A − log airmass (22 nights, jet 13–62 m/s) rise with log jet speed with slope +0.28:
     OLS SE 0.27, night bootstrap SD 0.15, Spearman p = 0.21.
   - Wind-carried tilt in the analytic model predicts +2.3 to +3.0; swept predicts −0.1 to −0.2.
   - Its predicted level is 1.1–1.5 dex below the data for HV-5/7-like strengths. Matching it would need
     free-atmosphere seeing of 3–5″.
   - Caveat: this rests on the analytic model, which does not reproduce the measured spectral shape. Any wind-carried
     layer with an f⁻² band still predicts slope ≈ 1. That is 2.6 SD (OLS) to 4.7 SD (bootstrap) above +0.28, if
     the jet speed is the layer's speed.
3. **FITS-header covariates** (`ztf_post_header_covariates.py`).
   - The amplitude rises with the header's stellar SEEING: within nights +0.88 ± 0.21 (pooled 435 passes), between
     nights slope +1.55 (Spearman 0.53, p = 0.01).
   - It does not rise with outside wind speed: within nights +0.11 ± 0.17. So there is no sign of telescope wind shake.
   - With σ_px also in the regression the SEEING coefficient drops to 0.40 ± 0.20. PSF width and seeing are entangled,
     so this does not separate tilt from width-dependent centroid effects.
4. **Floor and high band.**
   - The empirical white floor is 2.4–3.1× the photon/read-noise control; this is unexplained.
   - Above 90 Hz the sweep exponent turns negative (−0.71 ± 0.26). This is consistent with a floor error that depends
     on the sampling interval.
5. **A documentation error, now fixed:** `HANDOFF.md` gave f^(−17/3) above the knee, which is the Z-tilt law. G-tilt
   falls as f^(−11/3), which the code already used.

## What the ZTF data establish, and how firmly
- **Established (pre-registered, replicated across samples):**
  - The wobble is measured at high S/N and repeats to ~0.12–0.15 dex per pass.
  - A source fixed in Hz alone and a pixel-rate-locked artefact are excluded.
- **Supported (moderate, partly post hoc):**
  - The 25 Hz amplitude scales with airmass with exponent ≈ 1 at fixed sweep speed.
  - It tracks the header seeing.
  - It shows no outside-wind dependence.
  - So it behaves like an atmospheric quantity.
- **Not established:** that the wobble is generated by the sweep.
  - Its dependence on sweep speed is 0.3–0.6 in every design, against ~1 for a swept layer with the observed
    spectrum.
  - Full sweep is disfavoured at ~2.5–3σ on unseen data.
  - Unswept is not excluded on that statistic alone, but is disfavoured by the night-level wind test.
  - No frozen-flow tilt model tried reproduces all statistics at once.
- **Not possible with ZTF:**
  - A C_n²(h) profile. There is one usable half-decade (15–60 Hz), little kernel diversity, and passes cannot be
    chosen.
  - More nights of this geometry do not break the rate–airmass degeneracy.

## Lessons for the next stage
- Validate the forward model before testing data against it. The founding plan put simulation first and ZTF last;
  the pilot reversed that order.
- Derive hypothesis benchmarks over the plausible model range (L0, layer height, wind direction), not from one
  assumed spectrum.
- Use all available metadata (FITS headers) before building proxies.
- An unswept control (stars) measured with the same instrument is the most informative single addition.

## Added 2026-12-21: consistency scan (`docs/spec_consistency_scan.md`)
- **The scan:** 7740 frozen-flow models, every model spectrum pushed through the real estimator, plus a
  non-kernel-scaling term.
- **Verdict (pre-specified): no plausible model acceptable.** The best has χ² = 17.3 against 15.5; the label is
  marginal.
- **Swept tilt alone:** excluded, χ² ≥ 107.
- **Near-fitting models:** swept tilt plus a non-scaling term that follows airmass¹ and ~f⁻² and carries at least
  ~20% of the 25 Hz power. The upper end is not robust. Post hoc, the misfit is the night-level jet slope alone. With
  its OLS SE, 10 such models are acceptable.
- **That fraction is the star test's prediction:** R_star ≳ 0.2 if the term is star-like (prereg addendum 2).
- **Bug found by the scan's validation:** the Monte Carlo generators `synth_P` and `sim_psd` produced 2× the nominal
  PSD.
  - Shape gate: unaffected, because it normalises in a band.
  - Amplitude calibration (`ztf_amp_calibration.py`): the synthetic signal sat +0.3 dex higher relative to the white
    floor. This is a constant that the fixed effects absorb. The calibration was not re-run.

## Added 2026-12-24: two satellites at the same time (`scripts/ztf_simul_build.py`, `scripts/ztf_simul_common_motion.py`)
Suggested by Benedict's question whether telescope movement could be read off a streak. Exploratory. The method was fixed
before any correlation was seen, but it was not pre-registered in a commit.
- **Idea:** telescope shake, and air within tens of metres of the telescope, moves both streaks together. Higher air does
  not, because the streaks are far apart on the sky.
- **Data:** 8 exposures (5 nights in 2022) with two satellites overlapping by 1.0–7.1 s; 54 quadrant series from the cached
  v2 analysis, put on absolute time with SGP4.
- **Statistic:** cross-correlation of the two wobble series (5–45 Hz, whitened, projected on the sky). It is maximised over
  a time offset of ±1.5 s, because orbit timing errors reach ~0.5 s per satellite. It is compared with unrelated streaks in
  the same geometry and with injected common motion.
- **Result: no common motion found.** Combined p = 0.69. A common share F of the wobble power, equal in all exposures, is
  rejected at F = 0.25 (P = 0.009) and at 0.30 and above (P < 0.001); F = 0.20 is marginal (P = 0.058).
  **So F ≲ 0.2 (95%).**
- **Sensitivity:** the limit stays at ~0.15–0.25 for time windows of ±0.6 and ±1.0 s, for 15–45 Hz, for east–west-only
  motion, and without the most sensitive exposure (2022-10-15).
- **Weak spots:**
  - 5–15 Hz alone only excludes F ≳ 0.5.
  - Most streaks measure east–west motion. North–south-only shake is tested by one exposure (2022-09-20), at F ~ 0.5.
  - The injection tests the correlation step, not the absolute timing.
- **Reading:** at most about a fifth of the wobble power is telescope shake or dome air. This disfavours the instrument as
  the main source, and leaves it at most the lower end of the ≥ ~20% non-scaling term found by the consistency scan.

## Added 2026-12-24: brightness flicker (`docs/spec_flicker_check.md`)
- As first specified, the flicker was detectable but not shown to be atmospheric. The star control was faulty (bright stars
  beside the streak). After a dated repair with unchanged rules it is atmospheric (airmass exponent +2.5 to +2.7), with a
  spectrum close to swept high-altitude air. The formal sweep reading is "unclear". Exploratory.
- On the same passes, the turbulence seen in the flicker accounts for only about a third (0.14–0.47) of the wobble power
  through swept tilt, although flicker and wobble strength are correlated (r = 0.55 within nights).
- This is independent support for the scan's result that swept tilt alone does not describe the wobble.

## Added 2026-12-24: is the position fit to blame? (`scripts/ztf_profile_*.py`, `ztf_centroid_compare.py`, `ztf_fit_selection.py`)
Question: does the fit follow the brightest part of a turbulence-distorted image instead of its centre of light, and so
inflate the wobble? The expectation (centre of light ≤ 0.6 of the fit's power) was written into the script before its run.
- **By eye:** 48 evenly spaced profiles from each of 4 streaks (90/70/50/25th brightness percentile;
  `figures/ztf_profiles_0..3.png`). The fits follow the data. The clear failures are star crossings.
- **Centre of light against fit, 647 clean quadrants:** within ±6 px the centre of light has 0.98 [0.96, 1.01] of the fit's
  wobble power at 15–45 Hz (0.94 for the brighter half) and 1.09 at 45–90 Hz (0.98 for the brighter half). The ±4 px
  window gives 0.92 and 0.95. Wider windows and fainter streaks are limited by noise and stars.
  **The fit does not inflate the wobble; this explanation is rejected.**
- The bright core alone (±1.5 px) does move more (1.32 times the power), but the fit does not follow it.
- The fit has a 3.2 times lower noise floor than the ±6 px centre of light, so it stays the better estimator.
- **Stricter fits (4 streaks):** dropping the 10–30% worst fits lowers the wobble power by 7–10%, about what dropping
  random bins can do (−9% for half of them). Selecting by brightness changes it by ~1%.
- **Consequence:** the wobble is real motion of the centre of light, the quantity the tilt model describes. Remaining
  candidates for the missing ~2/3: the level of the tilt or flicker theory, or a second source of motion.

## Added 2026-12-24: correction to the flicker result (`docs/spec_flicker_check.md`, last section)
- **Retracted:** "the turbulence seen in the flicker accounts for only about a third of the wobble". The flicker theory
  described the light entering the telescope, not the light per unit streak length. Found by an independent agent, confirmed
  by our own wave-optics simulation, which also confirms the level of the tilt theory to about 10%.
- **Corrected:** swept tilt of the same air gives 0.73–0.96 of the 25 Hz wobble power for the profiles that fit the flicker
  spectrum. The corrected theory also reproduces the flicker's spectrum, colour and airmass dependence without tuning.
- **Open:** 40–55% of the wobble power above 45 Hz, and the weak dependence on sweep speed. The scan's exclusion of swept
  tilt alone (chi2 >= 107) rests on these and is unchanged. Exploratory until tested on unseen data.

## Added 2026-12-24: OneWeb flicker, pre-registered and blind (`docs/prereg_oneweb_flicker.md`)
- **Question:** does the flicker spectrum of OneWeb (slower sweep) fall more steeply than Starlink's on the same nights, by the
  amount the corrected theory predicts? Rules and simulation committed before any OneWeb flicker was computed (e38e9b6).
- **Result: follows the sweep.** Calibrated m = 1.66 [0.69, 2.63] (0: ignores the satellite's speed; 1: swept theory);
  23 passes, 8 nights. First positive result of the project on unseen data.
- **Weak point:** star light is as strong as the flicker, and the result depends on subtracting it. Star counts behind and
  beside the streaks agree (bright 1.01 ± 0.03, faint 0.95 ± 0.07). Seven passes on other nights give a lower value.
- **It concerns the flicker.** The weak dependence of the *wobble* on the sweep speed is unchanged.

## Added 2026-12-24: theory note and three checks on the wobble (`docs/theory.md`; exploratory)
- **Flicker/wobble ratio:** turbulence strength cancels. Its level agrees with swept air to 0–40%; air moved by the wind only would be off by a
  factor of 40. But it falls with satellite speed only as −0.36 [−0.78, 0.00], where swept air predicts −1.1 to −1.7.
- **Fast wobble (45–90 Hz), about 20–40% unexplained.** Rejected as the main reason: image distortion by air near the ground (+10 ± 3%,
  simulated) and stars behind the streak (+1 ± 2%, injected streaks, 18 of 64 passes usable).
- **New clue:** above 400 Hz real streaks have 2.6 times the noise floor of synthetic ones. Origin unknown.

## Added 2026-12-24: the extra noise floor (`docs/noise_floor.md`; exploratory)
- **Origin:** the changing shape of the image, turned into jitter by the pixel grid (four times larger for diagonal streaks, in every
  satellite group). The simulation reproduces the angle trend but not the size.
- **It does not explain the fast wobble:** the 45–90 Hz power is the same at all angles and stays (−4 to −8%) when the fit follows the shape.
- **Vibration at 45–90 Hz:** no common motion of two satellites; at most ~25–30% of the power. The main candidate not excluded.
- **Correction:** the brightness noise floor is 1.4 times photon noise, not 1.04–1.15.

## Added 2026-12-24: review 4 (two independent reviewers, same brief) and what it changed
Reports: `data/reviews/review4_2026-12-24/` (local). Models: Claude Fable 5.2 and Claude Opus 5.5, and later Claude Opus 5.6 on a
snapshot of commit 1527ae9. The Opus 5.6 run saw the title of the commit that corrects the OneWeb result, so it is not independent
on that point (it says so itself). Every finding below was checked here unless marked otherwise.

| Finding | Found by | Checked here | Consequence |
|---|---|---|---|
| OneWeb flicker: star strips were filtered differently from the streak; the blind simulation could not see it | both | re-extracted: m 1.60 → 0.60 | verdict "follows the sweep" withdrawn; corrected 0.89 [−0.14, 1.91], or 0.99 [0.02, 1.95] with the reference rebuilt (reviewer's run): **on the boundary of undecided** |
| OneWeb: the subtracted star term is 1.6 to 3 times the flicker above 15 Hz | Opus 5.5 | confirmed (0.7, 1.6, 3.0 times at 5–10, 15–45, 45–70 Hz) | any result on these streaks is a small difference of larger terms |
| Two satellites: the limit is on frequency-weighted power; slow and north–south-only motion hardly tested | Fable 5.2 | confirmed from our own logs | "common share ≲ 0.2 of the wobble power" **withdrawn**; see below |
| Two satellites: the observed statistic lay below the no-signal expectation | Opus 5.5 | confirmed (60.9 against 64.5 ± 7.1) | sensitivity is a share of about 0.25–0.3, not 0.2 |
| Starlink flicker's own speed dependence is weaker than predicted | Opus 5.5 | confirmed from our logs | the weak speed dependence is not a wobble-only problem |
| Flicker/wobble ratio: the rate exponent alone mixes two directions | Opus 5.5 | confirmed (rate minus airmass −1.56 [−1.94, −1.22] against −2.0) | too weak by about 0.45, not by about 1 |
| Theory note compared band values with single-frequency predictions | Fable 5.2 | confirmed (+1.14/+1.36 and +1.40/+1.53) | table corrected; reading unchanged |
| Noise floor: origin stated as established; brightness dependence left out | Fable 5.2 | confirmed (exponent −0.37 ± 0.05) | origin downgraded to a hypothesis |
| Wobble shares: a fitting profile left out; a tenth of the Starlink flicker is star light | Fable 5.2 | first confirmed (0.68); second not re-run | "0.73–0.96" becomes about 0.6–0.9 |
| "Main source", "most of the wobble" depend on the choice of profiles | Opus 5.5 | confirmed (0.37–1.20 over all) | wording qualified |
| Satellite-body motion: airmass exponent −1.7, not −1 | Opus 5.5 | confirmed | corrected; conclusion unchanged |

**Both reviewers checked and confirmed:** the corrected flicker kernel (re-derived, and compared with the wave-optics run), the zero
flicker–wobble cross-spectrum, the closure factor, the pre-registration timeline (blind file, commit, unblinding in that order) and the
decision-rule arithmetic.

**Where the project stands after review 4**
- No test on unseen data has confirmed that the satellite's sweep shapes the wobble or the flicker. The OneWeb flicker test is
  undecided: 0.89 with an uncertainty of about 0.5, and sensitive to how the star strips' slow trend is handled.
- Exploratory, on Starlink: the corrected flicker theory fits the flicker's spectrum, colour and airmass dependence; swept tilt from
  that air gives about 0.6–0.9 of the 15–45 Hz wobble for the fitting profiles.
- Against a simple swept picture: the speed dependence is too weak in the wobble, in the flicker and in their ratio.
- **Two-satellite test, restated:** no common motion was found in 8 exposures. The test would have seen a common share of about
  0.25–0.3 of the frequency-weighted power at 5–45 Hz and at 45–90 Hz. It says little about motion below 15 Hz and nothing about
  motion along the north–south axis only.

**Added by the Opus 5.6 run** (all checked here):
- Two satellites at 45–90 Hz by direction: east–west-only motion is excluded only at a share of 0.5; north–south-only motion not at all.
- Speed exponents of the wobble: the like-for-like prediction is the scan's regression coefficient (+1.1 to +1.7 at 45–90 Hz), not the
  local exponent "about +2".
- The 45–90 Hz share for the profiles that fit the flicker is 0.52–0.65, not 0.52–0.75.
- Noise floor: the growth with angle is a factor of 1.7 in the confirmation sample, against 5–6 in the other two.
- Its repaired OneWeb value (m = +0.90 to +1.00) differs from Fable's and ours (+0.60) because it left the strips' slow trend in. With a
  cubic trend fitted as for the streak, its own strips give +0.60. A cubic fitted without replacing outliers gives −0.10, so the
  low-frequency end of this result is fragile (`docs/prereg_oneweb_flicker.md`, last table).

## Added 2026-12-24: validation of the faster position fit (`docs/spec_fit_validation.md`)
- Criteria fixed and committed before the run. **Outcome: not adopted.** The two-step version met five of six criteria; its gain at
  90–150 Hz fell by 0.045 when the wobble was made four times larger (0.03 allowed). The one-step version over-responds by 7–12%
  above 90 Hz.
- The frozen fit recovers known wobble with a gain of 0.99–1.02 from 5 to 300 Hz on real images. It stays in use.
- Partly lit streaks (3% of sections) show no problem on real data.

## Added 2026-12-24: count of exposures with two satellites (`scripts/ztf_count_pairs.py`, draft `docs/prereg_two_satellite_45_90.md`)
119 pairs not yet analysed overlap for at least 1 s on the cached nights. Expected sensitivity after losses: 6 to 8 times the present
one; reach about a common share of 0.2 at 45–90 Hz. Nothing has been fetched; the test design is a draft.

## Added 2026-12-25: the larger two-satellite test was dropped before any download (`docs/prereg_two_satellite_45_90.md`)
- The count of 2026-12-24 (119 pairs, reach about 0.2) did not survive a proper plan: 79 of 118 candidate pairs contain a satellite
  that an earlier fetch had already found unusable, the yields are lower than assumed, and most remaining pairs are not parallel.
- Simulated with the real test's machinery, the 36 remaining pairs detect a common share of 0.4 with a chance of at most 0.46, where
  the 8 analysed pairs reach 1.00. Nothing was fetched.
- Existing limit at 45–90 Hz in terms of the wobble itself: about 0.28–0.33 (noise floor 10% of the tested power). The unexplained
  25–40% of the fast wobble may or may not be vibration.

## Added 2026-12-25: an outside agent's explanations, checked, and four follow-ups (`docs/theory.md` section 9)
An agent with a fresh context (Claude Opus 5.6; report and work files kept locally in `data/reviews/ideas_2026-12-25/`) was asked to
explain two open findings: the weak dependence on satellite speed, and the unexplained part of the fast wobble. Its main claims were
checked against its own logs and then redone with our own code. Everything here is exploratory: the data had been seen.

**1. The "80 Hz bump" is a line at 81–82 Hz from north–south image motion. Confirmed.** (`scripts/ztf_line81.py`,
`figures/ztf_line81.png`)
- Wobble of east–west streaks 3.3 times the neighbouring frequencies, north–south streaks 1.4 times; brightness the reverse (2.3, 1.4).
- About 6 mas rms north–south; east–west motion has 0.18 of that power.
- The brightness excess predicted from the wobble excess, with no free parameter, is 2.5, 1.1, 0.8 against measured 2.8, 1.0,
  0.7 (10⁻⁶ /Hz). First check of the brightness theory against a motion of known size.
- Same frequency at all pixel rates, so not a pixel-grid line. Weak in April 2022. For 2019–21 the agent found no line in the
  power but a quadrature term of the same sign; not re-measured by us.
- **Bands end at 75 Hz from now on.** The pre-specified scan and the frozen results keep their 45–90 Hz band; the line is inside it.

**2. Star control of the Starlink flicker repaired, validated and adopted.** (`docs/spec_flicker_star_control.md`, criteria fixed
before the run)
- The published control removed too little star light: strips high-pass filtered, a lower outlier threshold than the streak's,
  and the lower of two strips. Repaired, the star term is 0.16 of the net flicker, not 0.05, and the flicker level is 10% lower.
- Validation on real star backgrounds (synthetic streaks on strips, 20 realisations): no flicker in gives none out (within 0.4%);
  two known speed laws are recovered to 0.03 in the rate exponent and come out 0.56 apart (0.60 put in).
- Flicker's rate exponent: −0.67 ± 0.57 at 5–15 Hz, −0.22 ± 0.25 at 15–45 Hz; airmass exponent +2.63 ± 0.35. All agree with
  swept air. The earlier values (−0.09, +0.11) were biased at 5–15 Hz by the filter and within the error at 15–45 Hz.
- **Withdrawn:** "the weak speed dependence is in the flicker too" (review 4).
- **Unchanged:** the flicker/wobble ratio at 15–45 Hz depends on the rate too weakly for layers at 6–10 km (−0.70 [−1.15, −0.31]
  against −1.3 to −1.7). The agent's "rate minus airmass = −1.9, repaired" is reproduced (−1.83), but that difference improved
  because the airmass exponent moved away from its prediction. On central values the misfit is in the wobble; the flicker's
  error (±0.25) could hide 0.3 to 0.4 of it.
- Shares of the wobble that swept tilt from the flicker's air explains: 0.54–0.91 at 15–45 Hz, 0.43–0.65 at 45–75 Hz.

**3. Simulations at the sample's real geometry.** (`scripts/sim_streak_checks.py`)
- The earlier wave-optics checks used a layer 10 km away; the sample's median is 19 km.
- **Confirmed in mechanism:** the two layers together produce image motion that neither produces alone, about 2.5e-6 arcsec²/Hz at
  45–75 Hz for the median geometry, scaling as (distance)² × (strength of each layer) / (sweep speed). In paired runs it is
  +26%, +19%, +7% of the high layer's tilt at 90, 119 and 157 m/s.
- **Too small to explain the fast wobble:** scaled to the real flicker it is about 10% of the measured wobble at 45–75 Hz.
- The fit and the ±6 px centroid agree on simulated images (1.03 ± 0.03) as on real ones (1.02).
- **End to end** (pixels, noise, fit, floor subtraction), at the strength the real flicker implies, the simulated chain returns
  1.25, 1.09, 1.04 times the tilt formula at 15–45 Hz for sweeps of 90, 119 and 157 m/s; 1.22, 1.08, 1.02 at 45–75 Hz; 2.4, 1.6,
  1.6 at 90–150 Hz.
- **Speed dependence: a trend, not established.** In these runs the chain returns more for slow sweeps (ratio ∝ speed^−0.33 ± 0.17
  at 15–45 Hz, −0.32 ± 0.18 at 45–75 Hz). The agent's runs gave −0.29 ± 0.10 and −0.42 ± 0.11 with the same pixel and fit code.
  Against it: the paired centre-of-light runs show no trend below 75 Hz (0.93, 0.90, 0.92 of the formula), so it arises in the
  pixel and fit stage alone, and real streaks show less of that stage's excess (fit over centroid 1.035 ± 0.037 for the slowest
  tenth, 1.10 simulated). If real it would supply about 0.3 of the 0.3 to 0.9 missing in the wobble's rate exponent.
- **Levels:** 1.0 to 1.1 times the formula at the median speed, so the gap of the fast wobble stays. Above 90 Hz the chain
  returns 1.6 to 2.4 times the formula; that band cannot be compared with it.
- **Open:** the simulated tilt of the high layer alone is below the formula (0.88 at 19 km, 0.97 when half as strong); cause
  not identified.

**4. A correlation between wobble and brightness whose sign follows the wind. Confirmed with our own derivation and code.**
(`trailseer.scintillation.streak_cross_psd`, `scripts/sim_streak_crosswind.py`, `scripts/ztf_wind_cross.py`)
- Prediction: air drifting across the streak makes wobble and brightness correlated in quadrature, with the sign of the wind's
  cross-track component. Wave optics reproduces sign and size (0.8 to 1.0 of the formula; nothing without drift).
- Data, 564 sections on 26 nights, ERA5 winds at a fixed height, nothing fitted: measured / predicted +0.19 ± 0.03 (layer 4 km
  above the telescope), +0.24 ± 0.04 (6 km), +0.22 ± 0.09 (10 km). None of 200 swaps of the wind profiles between nights reaches
  the true value. 21 of 26 nights have the predicted sign.
- The signal is a fifth to a third of what one frozen layer carrying all the flicker would give. Not explained.
- It links part of the wobble and of the flicker to wind-carried air. Low-level winds fit better than jet-level winds, mostly on
  the strength of two nights. It does not test the sweep speed.
- **Pre-registered on 2026-12-25** (`docs/prereg_wind_sign.md`), frozen before any image of the new nights was requested: eight
  unseen nights, 402 candidate passes, all quadrants, layer 4 km above the telescope, verdict from 2000 swaps of the nights'
  wind profiles. The fixed chain (`scripts/ztf_wind_sign_test.py`) was rehearsed on the two seen samples as if they were new:
  401 sections, +0.156 ± 0.037, 1 of 2000 swaps reaches the true value; 190 sections, +0.202 ± 0.046, 0 of 2000. Result: last section of this record.
- Unexplained by-product: a small in-phase term (coherency +0.03, positive on 24 of 26 nights).

**The agent's other claims, as they stand after checking**
- "Star light explains the flicker's weak speed dependence": the fault is real and now repaired (item 2). At 15–45 Hz the exponent
  moved by about one standard error, and only when other strips were used.
- "With the simulated pipeline one 10 km layer fits the wobble exponents": our end-to-end runs show the same trend with speed,
  but it arises in the simulated pixel stage and real streaks show less of it (item 3). The airmass part, which its fit also
  needs, is not checked. Not established.
- Faults it found, confirmed by reading the code: the star control (item 2); simulations at 10 km distance (item 3); the
  injection behind "the pipeline does not create power" shifts a profile of fixed shape; "near-zero coherence required by
  symmetry" holds only without cross-track wind; the 45–90 Hz band contains the line. All corrected in `docs/theory.md`.

## Added 2026-12-29: result of the pre-registered wind-sign test (`docs/prereg_wind_sign.md`, section RESULT)
- **Verdict: confirmed by the rule fixed before the run.** Not yet reviewed independently.
- Eight unseen nights, 174 passes, 599 quadrants, 394 sections after all cuts. Measured / predicted for a layer 4 km above
  the telescope: +0.163 ± 0.060 (night bootstrap). None of 2000 swaps of the nights' wind profiles reaches the true gain of
  +204.4 (highest +186.8; the swaps average −112). 7 of 8 nights have the predicted sign.
- All three checks that could void the test passed; the 81–82 Hz term has the predicted sign at +11.5 SD.
- **Guard against the streak fit's numerical noise.** Before the run a check on seen data showed that the last step of the
  frozen fit has no unique result: laptop and server differ, and so does one machine when an image changes by 1e-9 DN. The
  fit was left as frozen. Two further runs on image copies changed by 1e-9 DN were declared before the start, with the rule
  that a verdict stands only if all three agree. They give +0.163 and +0.165, 0 of 2000 swaps, the same verdict.
- **What it adds:** on nights chosen before any of their images was seen, the quarter-period link between wobble and
  brightness follows that night's own wind. Part of the wobble and part of the flicker come from the same wind-carried air.
- **What it does not show:** whether the satellite's sweep speed sets the spectrum; the height of the air (the 10 km layer
  gives a larger gain here, +269.5, the opposite of the seen data); why the signal is only a sixth of the single-layer
  prediction; where the in-phase term comes from (mean section z +0.46).
- Uneven between nights: +0.58 on 2022-06-10 (100 sections) and +1.16 on 2022-10-09, +0.07 to +0.18 on five nights, zero
  on one.
- **After the result (post hoc):** of all 14,833 possible exchanges of the nights' winds, 3 reach the true gain (0.02%), the
  best with +265 against +204. The best exchanges winds between nights with similar winds (at most 49° apart); the third
  gives the two nights that carry most of the result winds 92° and 84° from their own. Why it still reaches the gain is
  not examined, so it is not shown that only similar winds keep the link. Nearly half of the gain comes from one night
  (2022-06-10) and a third from another (2022-12-22); four nights add nothing. The measured size does not grow with the
  predicted one from night to night. No single height fits all nights (`docs/wind_sign_result/posthoc_*.log`).
- **Independent review (this replaces "Not yet reviewed independently" above; same day; `docs/wind_sign_result/review.md`, our check in `review_check.md`).** The verdict stands, at about 2.5 to 3 standard
  deviations. "Part of the wobble and part of the flicker come from the same wind-carried air" is the simplest explanation, not proven: the sample
  also contains a stronger quarter-period signal along the image $x$ axis that does not follow the wind. It is unexplained, a quarter as large in the
  first 2022 sample and near zero (nights disagree) in the confirmation sample. It explains most of the third exchange and of the scatter of $m$
  between nights. With it fitted, $m$ is 0.19 to 0.21 in all three samples. Two June nights used the 09 UT wind where the rule gives 10 UT;
  the verdict does not depend on it.
- **Follow-up on the second signal (same day, exploratory; `docs/wind_sign_result/second_signal.md`).** It is what image motion gives that is larger
  along the horizontal than along the vertical (about 1.2 to 1.35 times in power at 30° elevation). The sign and the axis are the same in all three
  samples; the size differs between samples and nights. The cause is open: turbulence with a preferred axis, or shaking along the
  horizontal. Ordinary turbulence, within the strength the seeing allows, is not enough with ERA5 winds; much faster winds
  near the ground, air that is not frozen, and dome air were not tested. Models of the wobble here assume turbulence without a preferred axis.

## Added 2026-12-29: satellite positions from the streaks (exploratory, `docs/spec_satellite_positions.md`)
- 495 Starlink passes of 2022. Across the motion the quadrants of a pass agree to 0.7 m, and exposures about 41 s apart to 7 m; the published elements miss by 119 m (median).
- Pre-registered test with trails of navigation satellites on 21 nights (`docs/prereg_gnss_clock.md`): ZTF's header times of 2022 are late by 0.288 s, 95% [0.259, 0.305]; 0.299 s without one image
  flagged bad (post hoc). The offset changed by 40 ms between October and November, together with the shutter. No common lag of the Starlink orbits is shown.
- **The telescope oscillates at about 4 Hz for 2 to 3 s after the shutter opens** (post hoc): the Starlink wobble has 1.29 dex more power at 2.5 to 6 Hz in the first 0.8 s, and no excess from 5 to 75 Hz.
- Fault found: `kinematics.altaz_track` gives directions wrong by 30 to 130″. Rates and footprint velocities change by less than
  0.1% (15 passes checked), so the results in this record stand; statements about streak-to-prediction offsets do not.

## Added 2026-12-29: wobble from image to image and from night to night (`docs/wobble_nights.md`; exploratory)
- 1483 sections, 35 nights of 2022. The waveform does not repeat. The spectrum keeps its shape at 15-75 Hz (8% between nights). The strength differs by typically a factor of 1.2 within a streak, 1.6 between streaks of the same hour, 2.1 between nights.
- Power rises with the header's SEEING also on the eight nights of the wind test, which had not been looked at for this (slope +1.21 +- 0.17 within, +1.16 +- 0.36 between nights).
- The horizontal excess partly follows the night's wobble power (0.04% of random deals do as well), not the wind, and is not stronger just after the shutter opened. This fits air better than shaking by wind or shutter; dome air stays possible.
- The excess is not seen in the strength of the wobble alone. That test is undecided, on the edge of contradiction, because the direction of a streak and its speed are tied together by the orbit.
- The telescope's 4 Hz oscillation after the shutter opens leaks into the 10 Hz bin of 0.2 s spectra for the first 4 to 5 s.

## Added 2026-12-30: the own-bins streak fit (`docs/spec_own_bins_validation.md`)
- A second streak fit (`streakfit.py`, mode "hard") passed a validation with criteria fixed beforehand on 65 unused sections, after a first round on 59 sections had failed.
  Noise 4-11% below the frozen fit (median; more in a quarter of the sections), response within 0.5% of it (simulated streaks at 45 degrees above 45 Hz: 1-2% higher), 22 s instead of about 10 minutes per section on compgpu10, same result on two machines.
- Recommended for new analyses of streaks with a peak of at least 24 times the pixel noise and steady brightness. All results in this record used the frozen fit and are unchanged.
- Exploratory rerun of the wind-sign data: m +0.165 +- 0.056 (registered +0.163 +- 0.060); the second signal is the same too. Same images, so no independent confirmation.

## Added 2026-12-31: second wind test, on new nights (`docs/prereg_wind_test_2.md`, pre-registered)
- **Both claims confirmed by the registered rules; an independent review (an AI process with fresh context, same data) reproduced both with own code** (`docs/wind_test_2/result/review.md`) and puts the strength at about 4 standard deviations. 16 new nights of 2022 and 2023 chosen for varied winds, 14 of them usable, 646 sections, new own-bins fit.
- Link between wobble and brightness follows the night's own wind at 6 to 10 km: m = +0.439 +- 0.040 of the prediction, positive on all 14 nights; 1 of 1,000,000 random permutations of the winds does as well (p = 2e-6). The horizontal term was fitted alongside.
- The planned second analysis with the frozen fit (2027-01-01, without weight) gives the same: m = +0.442 +- 0.042, 14 of 14 nights.
- The horizontal term is there on new nights too: more motion along the horizontal on 13 of 14 nights (p = 0.0009). Its cause is open.
- Winds at 8 to 10 km fit best (without weight), as on the seen nights.
- **Shaking driven by the wind is not a likely cause** (post hoc): its quarter-period term keeps its sign when the wind reverses, and the link does not; and the link stays with free image shaking, steady within a night, fitted on every night (m = 0.38 to 0.42).
- **Not shown:** that wind-carried air makes the link (anything that acts like a vector turning with the wind would pass; moving air is the simplest candidate), the height of the air, whether the sweep speed sets the spectrum, and why the signal is less than half of the prediction.

## Added 2027-01-01: the commit history was rewritten
- **Why:** to remove an email address of the author and the credit lines of the coding assistant. No analysis, result or decision rule changed.
- **Changed in every affected commit:** the author's address; credit and session lines in commit messages; branch names in merge messages; one credit line in the README.
- **Commit ids are new as a consequence.** Ids cited in the documents, including the pre-registrations, the reviews and one log, were replaced by the new ids of the same commits.
- **Not changed:** the author and commit dates and all other file contents. Every commit was compared with its original, file by file.
- Ids in notes, logs and copies outside this repository, and in pull requests from before this date, are the old ones. The original history and a table of old and new ids are kept privately and can be shown on request.

## Added 2027-01-02: can slower satellites decide the speed question? (`docs/slow_satellites.md`; exploratory feasibility, reviewed the same day)
- Rocket stages on high orbits cross ZTF images 3 to 10 times slower than Starlink at the same elevation. Swept air predicts 4 to 9 times less wobble at 15-25 Hz, against a factor of about 2 for OneWeb.
- 22 chance streaks of slower satellites in images on disk: the wobble falls with speed about as predicted. Only four are slower than 600 arcsec/s, and a pattern fixed on the detector is not excluded.
- Unseen passes on 39 nights with Starlink images on disk would decide whether the speed matters; whether swept air is the cause much less so (9 to 86% of simulated cases if it is). Draft, reviewed three times, not registered, nothing downloaded: `docs/draft_slow_satellites.md` (136 slow and 75 fast passes, 8 GB).
