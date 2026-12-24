# DRAFT pre-registration: is part of the fast wobble shared by two satellites in one exposure? (2026-12-24)

**Status: draft, not frozen. No image has been fetched for it.** It becomes the pre-registration when the items under "Still to
fix" are done and committed. Nothing is downloaded before that.

## Question
Swept air gives only about half to three quarters of the wobble power at 45–90 Hz. Stars, image shape and the pixel grid do not
supply the rest (`docs/theory.md`, `docs/noise_floor.md`). Telescope or dome vibration would move every object in the field
together. Two satellites crossing at the same time see different air, so motion they share is not atmospheric.

**What the existing test says** (8 exposures, restated after review 4): no common motion; it would have seen a share of about
0.25–0.3 of the frequency-weighted power. A share of 0.2–0.4 is what vibration would need to explain the gap.

## Data (from files on disk only: `scripts/ztf_count_pairs.py` → `data/ztf/pair_candidates.csv`)
- Candidates: exposures on the 67 nights with cached candidate lists in which two satellites are on a detector quadrant at the same
  time, from the local element sets and the focal-plane layout measured on image headers (corners repeat to 47″).
- 141 pairs in 92 exposures on 29 nights. 11 pairs lie in the 8 exposures already analysed and are **excluded from the primary
  sample**. 119 of the rest overlap for at least 1 s (median 4.3 s; 77 exposures, 26 nights).
- **Predicted against realised.** For the 8 analysed pairs the same prediction gives 39 s of sensitivity (overlap × (n₁·n₂)²); 17.7 s
  were realised (0.45), because not every quadrant of the overlap had been fetched or was usable. The overlaps on disk agree with
  the predicted geometry quadrant by quadrant (2.45, 1.45, 1.65, 7.2, 1.35, 2.75, 4.8, 3.1 s against 2.4, 1.4, 1.0, 7.1, 1.4, 2.7, 4.7,
  2.9 s in the analysis).
- The 119 new pairs have a predicted sensitivity of 444 s. **Expected after losses: roughly 100–150 s, 6 to 8 times what we have.**
  Losses: in earlier fetches 42% of such satellites were detected (19% of pairs had both; an underestimate, since not all listed
  nights were fetched), and about 90% of fetched Starlink quadrants were usable.
- **Eleven further pairs are on disk with both satellites usable but without any overlap in time** (one quadrant per pass was
  fetched). Their cross-correlation has never been computed, so they count as unseen and stay in the list.
- **Fetch list (proposal): the 60 pairs with the largest predicted sensitivity.** 82% of the total, 526 quadrants, about 30 GB, about
  13 hours on one IRSA stream. Only quadrants on which one of the two satellites lies during the overlap. The list is fixed by the
  committed table; no pair is added or dropped after a look at its images, except by the pipeline's usual quality cuts.
- The row "share of pairs usable 0.3" of the table below is the one that matches these losses.

## Design calculation (`scripts/ztf_pair_power.py`, `data/ztf/pair_power_45_90.log`)
Real wobble series placed in each candidate pair's predicted geometry, common motion injected, existing statistic.

| Share of pairs usable | Chance to detect a common share of 0.15 | of 0.2 | of 0.3 |
|---|---|---|---|
| 0.3 | 0.38 (0.81 weighted) | 0.99 | 1.00 |
| 0.5 | 0.66 (0.96 weighted) | 1.00 | 1.00 |
| 0.7 | 0.80 (0.99 weighted) | 1.00 | 1.00 |

**These numbers are optimistic.** For the 8 analysed pairs the same simulator gives a shift of +20 for a share of 0.3, where the real
test's own injection gives +12 (noise 5.7 against 8.3). Reasons: one unbroken series per satellite, and a timing error of at most
0.5 s instead of 1 s. Allowing for that and for the losses above, **the realistic reach is a common share of about 0.2**, against
0.25–0.3 now. That would cover most of the range in which vibration could explain the gap (0.2–0.4), but not all of it.

## Still to fix before freezing (review 4 named the first three)
1. **What the share means.** The existing statistic correlates the time derivative, so it weights the top of the band four times more
   than the bottom. Fix: whiten each series inside the band, and report 45–60 and 60–90 Hz separately.
2. **Direction of the motion.** The existing weights assume the same motion in all directions and are blind to north–south-only
   motion. Fix: a statistic that does not assume the direction (two-sided per pair), plus a fit of the 2×2 covariance over pairs.
3. **Sensitivity quoted in advance** from the no-signal distribution, not from where the observed value happens to fall.
4. **Position fit:** the frozen fit. The faster fit was not adopted (`docs/spec_fit_validation.md`, result).
5. **Positive control on the real geometry:** a share of 0.2 injected into the fetched series must be found in at least 80% of trials.
   Otherwise no verdict.
6. Decision rule with numbers, after 1–3 are implemented and simulated on the 8 analysed exposures (already seen, so usable for
   development).

## Decision rule (form fixed now, numbers after the simulation)
- **Common motion found** (combined statistic above the 95th percentile of its no-signal distribution): its share and interval are
  reported. If the interval lies inside 0.2–0.4, vibration can account for the missing fast wobble.
- **Not found, and a share of 0.2 excluded at 95%:** vibration is not the explanation.
- **Otherwise:** undecided.

## Limits stated in advance
- One unknown timing offset per pair (orbit elements are off by up to about 0.5 s along the track) costs sensitivity. 39 of the
  candidate pairs have both streaks starting or ending at the same shutter edge, which could fix the offset; not used in the primary
  analysis because the shutter's travel time across the field is not calibrated.
- The test cannot see motion that differs across the field (air inside the dome over one part of the mirror, for example).
- OneWeb streaks are faint: 12 of the best 40 pairs include one.
