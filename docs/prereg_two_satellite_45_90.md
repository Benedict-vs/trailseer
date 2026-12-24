# DRAFT pre-registration: is part of the fast wobble shared by two satellites in one exposure? (2026-12-24)

**Status (2026-12-25): NOT PURSUED. Nothing was fetched.** The plan below fails its own requirement: worked out properly, the
candidate pairs cannot reach a common share of 0.2. See "Why the plan was dropped" at the end. The text below is the draft as it
stood and is kept for the record; its numbers (119 pairs, 6 to 8 times the sensitivity, reach about 0.2) are superseded.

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

---

## Why the plan was dropped (2026-12-25; `scripts/ztf_pair_plan.py`, `scripts/ztf_pair_reach.py`, `data/ztf/pair_reach_45_90.log`)
Checked before any download, after the go-ahead for about 30 GB.

**1. Most candidate satellites had already been tried.** The candidate lists are the lists the earlier fetches worked through.
Of 118 pairs outside the 8 analysed exposures:

| What is known about the two satellites | Pairs |
|---|---|
| at least one was fetched before and gave no usable streak | 79 |
| both never tried | 23 |
| both usable on disk (never analysed together: their quadrants do not overlap in time) | 10 |
| one usable on disk, one never tried | 6 |

**2. Yields are lower than assumed.** From the fetch logs: 57% of Starlink passes give a usable streak, and then 55–70% of their
quadrants. For the 8 analysed pairs 49% of the predicted time together was realised. The remaining 39 pairs are together for 192 s;
expected usable: 36–52 s, against 24.8 s on disk for the 8 analysed pairs. (The fetch's ambiguity rule, which skips a quadrant when
another catalogued track lies within 600 px, removes only 17 s of that.)

**3. Their geometry is poor.** Only 39% of the remaining pairs have nearly parallel tracks (|n₁·n₂| ≥ 0.8), against 6 of the 8 analysed.

**4. Reach, with the real test's own machinery on the planned geometry** (surrogate series, unknown lag up to 1 s, sum of best Z).
The simulator is still about twice too optimistic for the analysed pairs, so these are upper bounds:

| Sample | Chance to detect a share of 0.3 | of 0.4 |
|---|---|---|
| the 8 analysed pairs | 0.89 | 1.00 |
| the 10 new pairs with both satellites known to be bright | 0.03 | 0.12 |
| all 36 planned new pairs | 0.07 | 0.46 |
| planned new pairs + the 8 analysed (plain sum) | 0.58 | 1.00 |

The new pairs alone are far weaker than the 8 we have, and adding them with equal weight dilutes the test. No selection of
pairs on the cached nights reaches 0.2.

**5. The earlier estimate was wrong in four ways:** it ignored known failures, used yields that were too high, used a simulator
with one unbroken series per satellite and a lag of at most 0.5 s, and ranked pairs by a measure that assumed parallel tracks.

**What the existing test says, in final form.** No common motion in 8 exposures. Sensitivity: a share of 0.25–0.3 of the tested
(frequency-weighted) power in each band. The noise floor is 10% of that power at 45–90 Hz (1% at 5–45 Hz), so at 45–90 Hz this is
0.28–0.33 of the wobble itself. The unexplained part of the fast wobble is 25–40%. **Vibration is neither shown nor excluded as its
cause.**

**What a decisive version would need.** Several times the present sensitivity in pairs like the 8 analysed. Those came out of 48
nights and about 1000 fetched passes, so this means on the order of 100 to 200 further nights: exposure lists for them, a screen of
the whole catalogue, and a fetch of very roughly 70–100 GB (30–40 hours on one stream), with an uncertain yield. The star test on
continuous-readout data (`docs/prereg_crm_star_test.md`) measures the same quantity directly and far more sensitively.
