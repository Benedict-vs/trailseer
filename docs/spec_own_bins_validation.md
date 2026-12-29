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
