# Own-bins streak fit: repair and validation on fresh sections (specification, 2026-12-29; committed before the evaluation)

Follows `docs/spec_joint_fit.md`, whose RESULT found the own-bins fit ("J-hard", `src/trailseer/streakfit.py`, mode "hard") not
ready: up to 21% of the bins missing in a section, and 4% less response at four times the real wobble at 90-150 Hz. That
validation set is used up. The frozen fit (`streak.py`) and every registered result stay as they are.

## What was found (development: 35 injected sections from 8 seen nights of the confirmation sample)
Development nights: 20220405, 0417, 0510, 0709, 0723, 0920, 1013, 1124. No held-out section was looked at.

1. **Lost bins: the solver threw away bins it had solved.** The bin step was Gauss-Newton. In a bin whose scale, stretch and
   background can nearly imitate one another, the term Gauss-Newton leaves out (residual times second derivative of the model)
   is larger than the term it keeps. Its steps then grow however close the bin is to the minimum, the damping goes up and down,
   and the bin never passes the convergence test. On the section examined, 98% of the lost bins had such a growing step (0.3% of
   the kept bins sampled), all were at a true minimum, and their centres were within 2e-7 px of it (90%). Stars were not the cause.
2. **Repair:** Newton steps with the exact second derivatives, Gauss-Newton only where these do not describe a minimum. A second
   small repair: a step is no longer refused for a cost rise at round-off level (this lost 14% of the bins on noise-free images).
   Lost bins on the development sections at x1: up to 31% before, at most 0.85% after, zero in the median. The final
   version (with item 4) gives the same. What is left are
   almost only bins with fewer than 10 usable pixels.
3. **The 4% at four times the wobble is not made by the fit.** It comes from the outlier rule of the frozen chain
   (`streak.centroid_series`: 5 sigma from a 31-bin running median), which replaces real fast motion when the motion is that
   large. Without noise the fit returns 1.0001 +- 0.0003 of the motion at x4 and 90-150 Hz if the rule is off, and 0.941 +- 0.018
   if it is on. At x1 the median section is
   not affected (0.9974 +- 0.0039 against 1.0003 at 45-90 Hz), but in 14 of 35 sections the rule costs more than 1% of the
   response there, 8% in the worst (without noise, which makes the rule act more easily). It is part of the frozen chain and
   acts on every fit. It is not changed here; how many sections it affects is reported.

4. **The profile had a ripple.** The RESULT of the earlier spec calls the noise of J-hard and of the smoothed profile equal. That
   holds for Test A and for streaks at 3 and 15 degrees, not at 45 degrees: there the stored results give J-hard 1.15 +- 0.06
   (15-45 Hz) and 1.14 +- 0.03 (45-90 Hz) times the smoothed profile's noise. Exchanging profile and bin step between the two
   fits on those nine streaks puts all of it in the profile. With knots every 0.25 px the profile can take up a ripple at the
   pixel spacing across the streak (0.71 px at 45 degrees), and the centres follow it. **Repair:** knots every 0.5 px in the core.
   On the same nine streaks: 0.99 +- 0.01 and 0.98 +- 0.01; nothing changes at the other angles, on 12 injected sections (noise
   0.99-1.00 of before) or in the noise-free response (1.000-1.001). Knots at 0.375 px give the same, at 0.75 px a little more
   noise above 90 Hz at 3 degrees.
5. **The two sections of the earlier validation** that lost 17.1% and 20.6% of their bins lose none now; over all 19 at x1 the
   largest loss is 0.05%.

Items 4 and 5 use the validation set of 2026-12-28, which was used up and serves as development data here.

Not repaired: the result still depends weakly on the start values (K8(b) of the earlier spec: about 1e-3 px for a start moved by
0.05 px). The start is the deterministic first pass, so this does not make runs or machines differ. It is a known limitation and
not a criterion here, because this design cannot meet it.

## Validation set
- **Test A:** 60 injected sections from the 8 held-out nights of the confirmation sample (20220413, 0422, 0524, 0722, 0919, 1007,
  1114, 1219), evenly spread over the angle to the pixel axes, without any quadrant used on 2026-12-28. Injection as in the
  earlier spec, x0, x1, x2, x4. List: `docs/spec_own_bins_sections.csv`, committed with this file.
- **Noise-free test:** the same displacements on a flat background with a fixed profile and no noise.
- **Test B:** 20 new wave-optics streaks (seeds 100-119) at 3, 15 and 45 degrees.
- No image of the eight wind-sign nights is used.

Fits: frozen (reference), smooth21 (the fallback F1) and hard. Frozen and smooth21 run at x0 and x1 only (time).

## Criteria (fixed)
Medians over sections, "SD" is their bootstrap standard deviation, bands 5-15, 15-45, 45-90, 90-150 Hz unless stated.

| | Criterion for the own-bins fit |
|---|---|
| V1 missing bins | Test A (larger of x1 and x2): mean below 0.5% and no section above 2%; Test B: mean below 0.5% |
| V2 response without noise | gain against the shift at the pixels' own positions within 0.99-1.01 at x1, x2, x4 in each band from 5 to 300 Hz with the outlier rule off; the same at x1 and 5-150 Hz with the rule on |
| V3 response on real images | gain (bin truth) minus the frozen fit's on the same image: within 0.03, and its SD at most 0.015, in Test A and at each angle of Test B |
| V4 noise | noise at equal response not above the frozen fit's by more than 2 SD and more than 2% in any band, Test A and each angle of Test B. V4b: the same against smooth21 |
| V5 linearity | Test A: gain at x2 minus gain at x1 within 0.03. x4 is reported, with and without the outlier rule |
| V6 one answer | (a) image changed by 1e-9 DN, 12 sections; (b) laptop against server, walk-through quadrant: the same bins fitted, at least 99.5% within 1e-6 px, none above 1e-3 px |
| V7 phase | noise-free: within 0.005 rad; Test A at x1: within 3 SD of zero |
| V8 pixel-grid lines | control streak: not above the frozen fit's by more than 2 SD |

The earlier absolute window on the gain in real images (0.97-1.03) is replaced by V2 and V3: its bootstrap error was as large as the
window. The absolute gains are reported.

**Choice (fixed):** if V1-V8 are met (V4b included), the own-bins fit is recommended for new analyses. If one is missed, the
smoothed-profile fit is recommended if it stays within V3 and V4 itself, and the reason is stated. An SD above 0.015 in V3 counts as
missed. No change to the fit after the evaluation has started; a crash is repaired, reported, and everything is run again.
Using the fit in any analysis is Benedict's decision and needs its own dated note.

Code: `scripts/ztf_own_bins_validation.py`.

## Amendment 1 (2026-12-29, before any fit was evaluated on the validation set)
The laptop run for V6b (commit 1bbb473) covered the walk-through quadrant and the 19 injected sections of 2026-12-28. The
walk-through quadrant met V6b (every bin within 1e-6 px), as did 18 of the 19 sections. **One section did not** (20220709212234,
c6q4: 3% of the bins within 1e-6 px, median difference 2e-5 px, largest 0.29 px). The validation run was stopped while its test
images were still being made. No fit had been run on any of them; the images do not depend on the own-bins fit and are kept.

- **Cause:** bins that hold no streak light, or a star, still took part in the profile step. Their centres have several equally
  good values, or depend on where the start happened to lie, and through the profile this reached every other bin. The first pass
  adds to it: its solver stops early, with other last digits on each machine.
- **Changes to the fit:** (1) a bin with less than 5% of the median light has no centre: it is returned as missing and stays out of
  the profile. (2) A bin with more than 3 times the median light stays out of the profile. (3) The limit on a bin's chi2 for the
  profile is 10 times the median bin's, no longer 10. (4) A bin with fewer than 75% of the usual pixels (image edge, stars taken
  out), or with its centre more than 3 px from the median, stays out of the profile. (5) Before the first profile step every bin is brought to its minimum on a
  Gaussian profile.
- **V6 is extended:** (a) and (b) must hold on every section tested, and V6b is repeated with this version on the walk-through
  quadrant and the 19 old sections. Bins without streak light now count as missing in V1.
- All other criteria, the section list and the choice rule are unchanged.
- **Checked on seen data before this commit:** last digit changed twice on 54 injected sections (35 development, 19 old): the same bins
  fitted, every bin within 1e-6 px, largest change 3e-7 px. Lost bins 0.16% in the mean, 0.88% in the worst section. Response and
  noise are those of the committed version (gain within 0.001, noise 0.996-1.002), and on the old simulated streaks the noise is
  0.97-1.00 of the smoothed profile's at every angle.
- One of the 60 sections (n = 14) has too little room beside the streak for the injection and drops out: 59 sections.

## RESULT, first round (2026-12-29, commit 05ed16d; log unedited in `docs/own_bins_validation/report_round1.log`)
59 fresh sections and 20 x 3 simulated streaks, no error in any evaluation. **Not passed: V1, V3 and V8 are missed. By the choice
rule nothing is recommended:** the own-bins fit misses three criteria, and the smoothed profile does not stay within V3 itself.
The frozen fit stays the standard, and the exploratory rerun of the wind-sign data was not started.

| | Own-bins fit |
|---|---|
| V1 missing bins | **missed**: mean 0.37% (limit 0.5%), but two sections above 2%: 8.7% (n = 45) and 5.1% (n = 59). Simulated streaks 0.000% |
| V2 response without noise | met: 1.0000-1.0010 in every band at x1, x2 and x4, rule off; 0.996-1.000 at x1 with the rule on |
| V3 gain against frozen | **missed on precision only**: differences between -0.005 and +0.018 (limit 0.03), but the SD at 45 degrees, 90-150 Hz is 0.0168 (limit 0.015) with 20 streaks. The smoothed profile misses the same entry (0.0174) |
| V4 noise | met: 0.86-0.92 of the frozen fit's on real images, 0.80-0.91 at 3 and 15 degrees, 0.57-0.68 at 45 degrees. V4b met: 0.96-1.00 of the smoothed profile's |
| V5 linearity | met: x2 minus x1 within 0.013 |
| V6 one answer | met: (a) 12 of 12 sections, largest change 5e-9 px; (b) laptop against server, 20 of 20 sections, every bin within 1e-7 px |
| V7 phase | met: noise-free within 0.0004 rad; on real images 0.004 rad or less, all within 1.1 SD of zero. The +0.02 to +0.04 rad of 2026-12-28 is not seen, for any of the three fits |
| V8 pixel-grid lines | **missed**: 1.14 +- 0.04 times the frozen fit's (smoothed profile 1.02 +- 0.01) |

Median time per streak with 24 processes: 22 s, against 244 s (smoothed profile) and 534 s (frozen).

The outlier rule of the chain costs more than 1% of the response at x1 in 17 of 59 sections at 45-90 Hz (worst 12%), without noise.

**Why the criteria were missed (examined after the result):**
- **V1, both sections: the line is off, not the bins.** `streak.refine_geometry` fits the line through all coarse bins, and stars pull
  it. In n = 45 the streak runs 6.0-6.2 px beside the line at one end, outside the limit of 6 px for a bin's centre (the frozen fit
  has the same limit and returns 0.79 of the motion at 45-90 Hz there). In n = 59 the streak drifts more than 3 px from the
  section's median centre, my start values were screened against that median, and the streak's own pixels were then taken for stars.
- **V8:** the coarser profile knots of item 4 are the suspect: with the finer knots the ratio was 1.00 +- 0.04 on 2026-12-28. I
  did not repeat that check when I changed them.

**Correction (same day): the knots are not the cause of the V8 miss.** With knots at 0.25, 0.3, 0.375 and 0.5 px the ratio on these
sections is 1.13, 1.13, 1.15 and 1.14 (+- 0.04). It comes from the test: the injected streak uses the stacked profile, a median in
0.05-px steps with point-to-point noise. Where the pixel phase drifts slowly along the streak (30 degrees, 2 degrees) that roughness
makes a line of its own; the frozen fit's rough profile copies it, a smooth profile cannot. With a smooth injected profile on 24
of the sections, among them eight with the largest deviations in either direction: own-bins fit 0.99 +- 0.03, smoothed profile 1.00 +- 0.02 times the frozen fit's.

# Second round (specification, 2026-12-29; committed before any fit is evaluated on the new sections)
**Changes to the fit** (developed on the sections of the first round, which are used up):
- Start values are screened, and the limit of 6 px for a bin's centre is taken, relative to a straight line through the first
  pass's centres (medians of blocks of 50 bins, median of all slopes), not relative to the line of the geometry or the median
  centre. Stars do not pull it.
- On the 59 sections of the first round: lost bins 0.14% in the mean, 1.5% in the worst (a star that covers 46 bins); n = 45 from 7.1%
  to 0.4%, n = 59 from 4.8% to 0.2%; noise unchanged, gain minus frozen between +0.001 and +0.018.

**Changes to the test:**
- The injected profile is smoothed with a Gaussian of 0.25 px (reason above).
- V1: a bin with fewer than 10 usable pixels (a star covers it, or the image ends) no longer counts as lost; no fit can place it. The
  share with those bins is reported.
- V3: 32 simulated streaks instead of 20, because 20 could not reach the required precision at 45 degrees.
- V6: the limit of 1e-3 px for the largest change applies to bins without a star under them (chi2 below 10 times the median). In one of
  the 54 old sections a single bin on a star has two equally good centres 0.012 px apart. Changes in such bins are reported.
- Everything else, the limits and the choice rule included, stays as in the first round.

**Validation set:** the 67 eligible quadrants of the eight held-out nights that were used neither on 2026-12-28 nor in the first
round (list: `docs/spec_own_bins_sections_round2.csv`), and wave-optics seeds 120-151. After this round the held-out nights are
used up: a third round would need other seen data.

## RESULT, second round (2026-12-29, commit afac725; log unedited in `docs/own_bins_validation/report_round2.log`)
65 fresh sections (two of the 67 have too little room beside the streak) and 32 x 3 simulated streaks, no error in any evaluation.
**Passed: V1 to V8 are met. By the choice rule the own-bins fit is recommended for new analyses.**

| | Own-bins fit |
|---|---|
| V1 missing bins | 0.15% in the mean, 0.57% in the worst section; with bins that have fewer than 10 usable pixels 0.17% and 1.4%. Simulated streaks 0.000% |
| V2 response without noise | 1.0000-1.0017 at 5-300 Hz at x1, x2 and x4, outlier rule off; 0.9987-0.9999 at x1, 5-150 Hz, with the rule on |
| V3 gain minus frozen | real images: within 0.005, SD at most 0.005; simulated streaks: between -0.006 and +0.018, SD at most 0.014 |
| V4 noise at equal response | real images 0.96 / 0.94 / 0.91 / 0.89 of the frozen fit's (5-15, 15-45, 45-90, 90-150 Hz); 0.86-0.92 at 3 and 15 degrees, 0.56-0.64 at 45 degrees. Against the smoothed profile 0.95-1.00 |
| V5 linearity | x2 minus x1 within 0.008 |
| V6 one answer | (a) 13 of 13 sections, largest change 2e-7 px; (b) laptop against server, 20 of 20 sections, largest 2e-8 px, one bin on a star 0.012 px |
| V7 phase | without noise at most 0.0003 rad; real images at most 0.014 rad, within 1.7 SD of zero |
| V8 pixel-grid lines | 1.01 +- 0.02 of the frozen fit's |

Median time per streak with 30 processes: 22 s, against 162 s (smoothed profile) and 584 s (frozen).

**How to read it.** This is the second attempt. The first missed three criteria; the fit was then changed once, and the test in the
four points listed above, before any fit was run on these sections. The gain in noise on real images is smaller than in the first
round (4-11% against 8-14%). The smoothed profile also stays within V3 and V4; what the own-bins fit adds is one answer on every
machine and speed.

**What it does not cover.** The injected wobble is a stationary Gaussian series on Starlink streaks of 2022. The result still
depends weakly on the start values (K8(b) of the earlier spec). The outlier rule of the chain is unchanged: at the real wobble size
it costs more than 1% of the response at 45-90 Hz in 18 of 65 sections (worst 14%, without noise), whatever the fit.

## Exploratory rerun of the wind-sign data (written before it was started)
Benedict agreed to it on 2026-12-29 on condition of a pass. `scripts/ztf_wind_sign_ownbins.py` runs the frozen chain with the
own-bins fit, once on the seen confirmation sample and once on the eight wind-sign nights, each in its own folder. **It has no
weight in the registered verdict**, whatever it gives: the nights have been looked at, and the fit was changed after them. Reported
for both samples: m and G at 4 km and 10 km, nights with the predicted sign, usable quadrants and sections against the frozen fit,
and the second signal (image motion larger along the horizontal than along the vertical) fitted alongside.

### Result of the exploratory rerun (2026-12-29; logs unedited in `docs/wind_sign_result/ownbins_rerun/`)
**Both signals come out the same with the new fit.** No weight in the registered verdict; the same nights and images as before, so
this shows that the result does not depend on the fit, and is no independent confirmation. The log of the new nights ends with
the frozen script's own line "VERDICT (pre-registered test)"; that wording is the script's and does not apply here.

| | Wind-sign nights, own-bins fit | registered run (frozen fit) | Confirmation sample, own-bins fit | frozen fit (server run of 2026-12-28) |
|---|---|---|---|---|
| Usable quadrants | 589 of 599 | 554 | 311 of 322 | 299 |
| Sections analysed | 415 | 394 | 201 | 190 |
| m at 4 km | +0.166 +- 0.056 | +0.163 +- 0.060 | +0.196 +- 0.049 | +0.202 +- 0.047 |
| G at 4 km | +220 | +204 | +134 | +133 |
| Random night swaps reaching G | 0 of 2000 | 0 of 2000 | 0 of 2000 | 0 of 2000 |
| All 14,833 exchanges reaching G | 2 | 3 | - | - |
| Nights with the predicted sign | 8 of 8 | 7 of 8 | 12 of 15 | 11 of 15 |
| m at 10 km | +0.402 +- 0.139 | +0.403 +- 0.147 | +0.355 +- 0.087 | +0.394 +- 0.090 |
| Second signal V_up - V_right [1e-5 arcsec^2/Hz] | -5.9 +- 0.5 | -5.9 +- 0.6 | -3.0 +- 0.8 | -2.9 +- 0.8 |
| m with the second signal fitted alongside | +0.186 +- 0.028 | +0.184 +- 0.030 | +0.209 +- 0.039 | +0.214 +- 0.040 |

- On the sections both fits share, m is the same: 0.164 against 0.163 (390 sections) and 0.202 against 0.204 (184 sections).
- The new fit's white noise level is 22% lower in the median (0.775 and 0.779 of the frozen fit's), so 36 and 18 more quadrants pass
  the quality cuts; 1 and 6 no longer do. No section is dropped at the alignment guard (11 and 8 before).
- m is not closer to 1, and no more even between nights: +0.06 to +1.15. What was open about the size stays open.
- The errors of m from the pass bootstrap in the lines on the second signal are smaller than those from the night bootstrap.

## Correction after the exploratory rerun (2026-12-29): the fit is now used on the lit part of the line
**Found by the rehearsals of the next wind test:** 2 of the 322 quadrants of the confirmation sample and 1 of the 599 of the wind-sign nights stopped with "only 40 / 48 / 0
bins fit for a profile"; the frozen fit handles them. **Cause:** in the two examined, the streak covers less than half of its line (the shutter opens or closes
inside the image). The fit compares each bin with the median bin, and there the median bin is dark. The validation had always
given the fit the lit part of the line and 60 px on either side; `streakfit.extract`, which the chain uses, gave it the whole line. So the rerun above
used the fit in a way the validation had not covered.

**Change:** `streakfit.extract` now finds the lit part from the first pass (`quality.lit_window`, as the validation did) and fits that
part with a margin of 60 px. `fit_bins`, which was validated, is unchanged. The rerun is repeated in new folders; both are reported.

### Result of the repeated rerun (2026-12-30; exploratory, no weight in the registered verdict; logs `ownbins_rerun/new_lit.log`, `conf_lit.log`)
**The result is the same, and no quadrant stops in the fit any more.** These numbers replace the ones above as the fit's result; the first ones stay for the record. The comparison section by section with the frozen fit
(common sections, white level, quadrants gained and lost) was made for the first rerun only.

| | Wind-sign nights: repeated | first rerun | Confirmation sample: repeated | first rerun |
|---|---|---|---|---|
| Usable quadrants | 590 of 599 | 589 | 316 of 322 | 311 |
| Stopped in the fit | 0 | 1 | 0 | 2 |
| Sections analysed | 417 | 415 | 204 | 201 |
| m at 4 km | +0.165 +- 0.056 | +0.166 +- 0.056 | +0.195 +- 0.049 | +0.196 +- 0.049 |
| G at 4 km | +220 | +220 | +133 | +134 |
| Random night swaps reaching G | 0 of 2000 | 0 of 2000 | 0 of 2000 | 0 of 2000 |
| All 14,833 exchanges reaching G | 2 | 2 | - | - |
| Nights with the predicted sign | 8 of 8 | 8 of 8 | 12 of 15 | 12 of 15 |
| m at 10 km | +0.401 +- 0.139 | +0.402 +- 0.139 | +0.355 +- 0.087 | +0.355 +- 0.087 |
| Second signal V_up - V_right [1e-5 arcsec^2/Hz] | -5.9 +- 0.5 | -5.9 +- 0.5 | -3.0 +- 0.7 | -3.0 +- 0.8 |
| m with the second signal fitted alongside | +0.185 +- 0.028 | +0.186 +- 0.028 | +0.208 +- 0.037 | +0.209 +- 0.039 |

All sections of the first rerun are in the second; in 383 of 415 and 169 of 201 the measured cross-spectrum is identical; in each of the others at most 97% of the line is lit (median 72% and 78%).
The scripts' line "VERDICT (pre-registered test)" does not apply here either.

## Independent review and corrections (2026-12-29)
A reviewer with fresh context (`docs/own_bins_validation/REVIEW.md`, unedited except for the line about the reviewer) found no error that changes a result, reproduced the numbers with own code and recommends
the fit "for new analyses of streaks like the validated ones", with limits this text had left out. The criteria and their outcome stand. Added or corrected:

**Limits of the recommendation**
- **Brightness.** The validated sections have a peak of 24 to 565 times the pixel noise. On a simulated straight streak at 5 times the noise the own-bins fit scatters
  8.7 +- 1.2% more than the frozen fit, at 10 times equally (0.99 +- 0.02). Below 24 it is not validated, below about 10 it should not be used without a test. Cause not examined.
  All sections of the wind-sign rerun lie inside the range (faintest 27 on the wind-sign nights, 28 in the confirmation sample).
- **Deep, short dips in brightness.** Bins below 5% of the median light are dropped. On a simulated streak with dips to 3% the frozen fit still places them, with an error
  of 0.28 px rms. Tumbling or flashing satellites are not covered.
- **Bright stars.** Wrong centres under stars are returned as valid, as by the frozen fit. On 59,820 bins of the 19 old sections 573 are wrong by more than 0.5 px (frozen
  fit 971), of these 159 without a high chi2 (frozen 132). A bin that ends at a limit of the stretch is wrong by more than 0.5 px in 87% of cases; such bins are now marked
  (`info["at_limit"]`). Returning them as missing does not help (reviewer's test).

**Spread behind the medians (V4).** At 15-45 Hz 26% of the 65 sections have more noise than with the frozen fit, 5 more than 1.2 times as much and the worst (n = 62, a star over
more than a dozen bins) 2.05 times. Seven are below 0.8, some far below, because the frozen fit fails on a star there.

**What single criteria show**
- **V2** compares with the shift at the bin's own pixels, using the fit's own rule for which pixel belongs to which bin. Any reasonable fit passes (the Gaussian first pass
  gives 1.000-1.001). It shows that profile and solver add no error; it does not test that rule, and neither does V3. Against the bin truth the same noise-free fits give
  0.996 / 0.985 / 0.963 at 45-90 / 90-150 / 150-300 Hz.
- **Absolute gains against the bin truth**, so far only in the log: real images 0.999 / 0.994 / 0.972 / 0.981 in the four bands (SD 0.004-0.009), simulated streaks 1.03-1.06.
  The frozen fit gives nearly the same, except at 45 degrees above 45 Hz, where the new fit responds 1-2% more strongly in the median (2-4% in the mean);
  which of the two is nearer the truth there is open.
- **V3** at 45 degrees and 90-150 Hz is met by the median (+0.018), which was the criterion; the mean is +0.036 +- 0.011.
- **V8** went from missed to met through the smooth injected profile, a change of the test and not of the fit (reason in the first round's correction).
- **V6b** was run on the walk-through quadrant and the 19 old sections, not on fresh ones.

**Wording.** "Held-out nights" means that no quadrant or pass of the second round was used before. The nights were: 3 of the 19 old sections and the first round's sections lie
on them. The 67 sections come from seven nights, not eight. "The result does not depend on the fit" in the rerun means profile and solver: both fits share the line, the first
pass, the pixel-to-bin rule and the outlier rule.

**Rerun.** 4 (wind-sign nights) and 2 (confirmation sample) quadrants are lost at "star control", which happened in neither frozen run (4 and 3 in the repeated rerun). The three the reviewer traced say "trend not positive"; one of them was usable with the frozen fit.

**Code.** The error `sig_mu` of bins solved in the last step belonged to earlier parameters; corrected. The centres of four
sections checked are identical to the last digit, and all 13 tests pass. No spectrum uses `sig_mu`.

### Second look at what changed after that review (2026-12-30)
A further reviewer with fresh context read only the later changes (`docs/own_bins_validation/REVIEW_second_look.md`, unedited): "I found no error that changes a result." Added from it:
- **`extract` needs a streak.** If less than about 10% of the line is lit, or nothing, `quality.lit_window` finds no edge and dark bins come back with finite centres and no error
  (simulated lines of 1000 px with 0 to 80 px lit; right from 130 px on). A faint streak (5 times the noise) brought dark bins too. Not repaired: check the peak against the noise before
  using `extract` on such images. The rerun is not affected, its analysed sections have peaks of at least 27 times the noise.
- **Only the longest lit piece is fitted.** A dark gap of 60 px costs all bins on its shorter side. The wind-sign chain cuts in the same way afterwards and loses nothing by it.
- In the faintest quarter of the validated sections (24-40 times the noise) the new fit has no less noise at 5-15 Hz (1.01).
- V1 is also met without the exemption of bins with fewer than 10 usable pixels (mean 0.17%, worst 1.37%).
- The mark `at_limit` does not reach the wind-sign chain: `scripts/ztf_wind_sign_ownbins.py` passes on the centres only.
- "The validation had always given the fit the lit part" does not hold for the walk-through quadrant of V6b, which was fitted on its whole line.
- Log of the check that the centres are unchanged: `docs/own_bins_validation/centres_after_correction.log`.
