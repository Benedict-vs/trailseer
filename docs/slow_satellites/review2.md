ready after the changes below

Second referee report on `docs/draft_slow_satellites.md` (commit 507404f), 2027-01-02. My scripts and logs are in `report2/work/`. Nothing was downloaded, and `repo` was not changed.

The code does what it says, and the numbers match the logs. **Claim 4 does not separate what the text says it separates.** Shaking along the wind passes claims 1, 3 and 4 together in up to 98% of simulated tests with no air swept by the satellite. Findings 1 to 3 must be fixed before registration, 4 to 6 should be, and the rest are small.

# Findings

## 1. Claims 1, 3 and 4 can all be confirmed without swept air (must change)
The draft says shaking "does not care about the angle between wind and satellite", and that no pattern plus shaking can pass all three claims. This holds only for shaking that is equally strong in all directions. A streak shows motion **across** itself only. If the wind shakes the telescope along its own direction, the measured power goes as (wind component across the streak)^2, which depends on exactly that angle.

I ran the draft's `statistics` and `verdicts` on the planned passes, with its brightness, losses and noise (`mix.py`, 250 tests per entry, about +-3 points). Unlike `testpower.py`, I work out the shared motion for each Starlink reference pass with that pass's own geometry. Shares are fractions of the mean Starlink power; the rest is a detector pattern. Entries are % confirmed for 44 / 83 streaks.

| Truth: no air swept by the satellite | Claim 3 | Claim 4 | **1, 3 and 4** |
|---|---|---|---|
| Pattern + 25% shake, same in all directions, (10 km wind)^2 | 13 / 30 | 0 / 1 | 0.4 / 0.8 |
| Pattern + 10% shake along the 10 km wind | 60 / 86 | 36 / 65 | **32 / 64** |
| Pattern + 25% shake along the 10 km wind | 90 / 100 | 79 / 98 | **75 / 98** |
| Pattern + 25%, half of it along the 10 km wind, half in all directions | 66 / 90 | 19 / 27 | **17 / 27** |
| Pattern + 10% shake along the surface wind | 10 / 27 | 9 / 24 | 3 / **16** |
| Pattern + 25% shake along the surface wind | 40 / 71 | 29 / 48 | **23 / 45** |
| Pattern + 50% shake along the surface wind | 56 / 88 | 41 / 70 | **20 / 64** |
| Pattern + 25% air moved by the wind only | 54 / 83 | 11 / 18 | **11 / 18** (draft: 2.9 / 5.9) |
| Pattern + 50% air moved by the wind only | 69 / 95 | 19 / 28 | **10 / 24** (log: 2.2 / 1.4) |
| Pattern + 25% shake across the 10 km wind | 0 / 0 | 0 / 0 | 0 / 0 |

- **The first row agrees with the draft** (13 / 24, 0 / 0), so the difference comes from the truths, not from my code.
- **The "air moved by the wind only" rows are too low in the draft.** `testpower.py` gives the Starlink reference the same shared power as the slow pass (`gx` above and below the fraction line). The reference streaks have other directions, so this removes part of the dependence on angle.
- **How plausible is it?**
  - For: the repository has already confirmed motion that is stronger along one axis (the horizontal), and its cause is open.
  - Against: `docs/ztf_record.md` finds no rise of the wobble with the surface wind, and puts shake plus dome air at no more than about a fifth of the power. The 10 km rows are therefore an upper bound for shake. The 10 to 25% surface rows and the air rows are the relevant ones.
- **Certainty:** high that the rule can be passed this way; the probability that ZTF behaves so is unknown.

**Change A (the minimum, text only):**
- *Under "Claims":* replace "but not claim 4, because shaking does not care about the angle between wind and satellite" with "and, if it is the same in all directions, not claim 4. Shaking **along the wind** can pass claim 4 too, because a streak shows only the motion across itself."
- *First row, "Shows":* "The strength depends on the satellite's speed (or distance, see finding 2), on the night's wind and on the angle between wind and streak. A detector pattern, alone or with shaking that is the same in all directions, does not do that. **Swept air is the simplest explanation, not the only one:** a detector pattern together with motion along the wind, or with air that only the wind moves, can do the same."
- *Power section:* add the rows above, and compute the reference with its own geometry.

**Change B (better, if "air swept by the satellite" is to be said at all):** add a test of the **sign** of the wind. Reversing the wind changes swept air (headwind against tailwind), but leaves the power of any shake or unswept air exactly the same. `Setup.turned[:, 8]` already holds the reversed wind.
- *Statistic:* D = half the difference of the predictions for true and reversed wind. Regress y on D after removing an offset, log speed, the mean of both predictions, and two terms for shake along the 10 km and the surface wind. Compare with random reversals per night.

| Truth | Passes at p <= 0.01 | Passes at p <= 0.05 |
|---|---|---|
| Swept, 10 km, ERA5 wrong | 22 / 30 | 44 / 62 |
| Swept, 10 km, ERA5 wrong, a quarter shared | 11 / 13 | 30 / 36 |
| Pattern alone | 0.4 / 1.6 | 5 / 6 |
| Pattern + 25% shake along the 10 km wind | 0.8 / 0.4 | 7 / 6 |
| Pattern + 50% shake along the surface wind | 1.2 / 4.4 | not run |

- Without the two shake terms the false passes rise to as much as 13%, so they are needed.
- The test is weak. I suggest making it the condition for the words "air swept by the satellite", and keeping claims 1, 3 and 4 as they are.

## 2. "Depends on the satellite's speed" could equally be "on its distance" (must change)
- **Evidence:** over the planned passes, log speed (relative to Starlink) and log range correlate at **-0.96**. Within the slow group it is -0.88. The control group does not break this: its median range is 1,178 km against 4,133 km for the slow group.
- **The rival:** motion of the light's centre on the satellite itself (glints, vibration) has power proportional to 1/range^2. In my simulation it confirms claim 1 and gives claim 2 "follows the satellite" in 100% of tests, with claims 3 and 4 at 1 to 2%. With 25% shake along the 10 km wind, all three claims pass in 94 / 100%.
- **Plausibility:** low. Starlink's wobble at 15-25 Hz is about 0.04 arcsec rms, which is about 0.2 m at 1,000 km. That is a lot for a steady body at 20 Hz. The link with airmass and wind also speaks against it.
- **Certainty:** high for the correlation, high that the test cannot separate the two.
- **Change:** add to the "Does not show" column of rows 1 to 3: "That it is the speed and not the distance: the two are tied in this sample (correlation -0.96). Motion of the light on the satellite itself would give claim 1 too; it would have to be about 0.2 m at 20 Hz."

## 3. The bold row, claim 1 confirmed without the wind claims (must change)
- **"It does not count against swept air either" is too strong.** By the draft's own table, air swept at 10 km with nothing shared misses the full set in only 9% of cases at 44 streaks and 0% at 83. With another model every night it is 29 and 5%. Missing both wind claims with 83 streaks therefore *does* count against wobble that is nearly all swept at 6 to 10 km.
  - *Change:* "With about 80 streaks it counts against wobble that is almost all swept at 6 to 10 km (missed in 0 to 5% of cases). It does not count against air at 14 km (36 to 72%) or a quarter shared (53 to 78%)."
- **The rest of the row is right.** "Part of the wobble", "a detector pattern gives this same result nearly every time" and "cause open" all follow from the log.
- **Certainty:** high.

## 4. Claim 2 does not say how much is swept (should change)
Row 1 says "claim 2 says how much". Claim 2 measures the share that does *not* fall with speed. A pure detector pattern gives "most of the power follows the satellite" in 100% of tests.
- **Certainty:** high (`test_power.log`).
- **Change:** "claim 2 gives an upper limit for the swept part: a detector pattern counts as following the satellite".

## 5. The rule for lost images does not fit the supervisor (should change)
I ran `fetch_supervised.py` with `ztf_slow_fetch.py` offline, with a fake download and one image that always returns 404 (`fetch_sim.py`).
- **What works:** identifiers, log lines, the manifest, resuming, and going on past the bad image. No two passes share an identifier. All 2,041 science images on disk that I looked at have the expected size of 37,872,000 bytes.
- **What does not:** the supervisor halts after **two** failed attempts. The third attempt "on each of two days" happens only if someone writes `=== cleared` into the log by hand.
- **Certainty:** high (run).
- **Change:** "an image on which the supervisor halts (two failed attempts) on each of two different days is declared lost; the count is cleared by hand once, on the second day".

## 6. `measure` accepts a wrong use of `--lost` without a word (should change)
Tried on five rehearsal passes. Missing images become errors, a lost one gets its own cut, and a repeat leaves the finished ones alone. Two gaps:
- **A pass already measured and then declared lost is ignored silently.** It is printed as "declared lost" but stays in the test.
- **Any error can be declared lost,** also a crash of the fit on an image that exists (read, not run).
- **A saved file from another list is not noticed** (read, not run).
- **Change:** stop if a lost pass has an image on disk or is already measured, and check that the saved rows belong to the list.

## 7. Gaps in the table of outcomes (small)
- **Missing:** claim 1 not confirmed, no wind claim, claim 2 "follows the satellite". Proposed text: "Contradictory; no conclusion."
- **"Undecided: nothing firm"** hides a firm claim 2. Add "claim 2 is reported as it stands".

## 8. Predicted positions are already on the remote (owner's decision)
The new public tables leave out positions, ranges and motions. The earlier `passes.csv` with `ra0 ... ny` and `rho_km` is in commit a1bbe7b, which is on `origin/claude/project-thread-2hsvgj`. Leaving the columns out now does not withdraw them.
- **Certainty:** high that it is on that branch, according to the local copy of the remote's state. I did not check whether the remote is public.
- **Change:** decide whether the Space-Track terms require removing it from the history. If not, say in the draft that the earlier version remains visible.

## 9. Small points
1. **Speed limits in the text.** With the speed inside the image the slow group reaches 602 arcsec/s and the control group runs from 889 to 1,814, not "900 to 1700". *Change:* say that the limits apply to the median speed over the exposure.
2. **Free frequencies.** Recounted from the listed speed and angle, 4 of 211 passes differ from the `bins` column. I did not trace the cause; rounding is likely. The measurement counts again, so no change is needed.
3. **"11 passes had too few free frequencies".** I could not trace this number to a log. Comparing the lists, 12 of the 130 old slow images are gone, 7 of them with their satellite and night. *Change:* keep a log line for it.
4. **Recovery "0.98 to 1.04 from 350 on" and "1.02 to 1.11"** in the feasibility note: `known_wobble_angles.log` has 0.99 to 1.01 and 1.06 to 1.11 at 350. The wider ranges probably come from `inj.py`, which has no log in the folder. *Change:* add that log.

# The first review, point by point
| Finding | Answered? |
|---|---|
| 1 Mixtures pass claims 1 and 3 | Claim 4 added as proposed, **but not sufficient**: finding 1 above |
| 2 "Most" of the wobble | Yes |
| 3 Gaps in the table | Yes, apart from finding 7 |
| 4 Lost images, repeats | Yes in principle; details in findings 5 and 6 |
| 5 Power too favourable | Yes for swept air; the "air moved by the wind only" rows are too low |
| 6.1 to 6.8 Small points | Yes. Speed inside the image, apogee limit, noise cut, floor, blur, missing reference, INFOBITS bit 25 and offsets are all in the code or text |
| 7 Feasibility note | Yes; the corrected numbers match the logs |
| 8 Public content | For the current files; see finding 8 |

# Checked and in order
- **`Setup.turned` and `tab_night`.** Column 0 equals the night's own prediction exactly. For a turn of 67.5 degrees, 12 passes recomputed through `Air` with my own reference medians agree to 0.006 in log10.
- **Claim 4 as a statistical test.** One turn per night for evening and morning together, true direction included, (1 + count) / (1 + N): correct. False alarms are 0 to 3% for a pattern alone, with steady horizontal shake, or with shake that is equal in all directions or horizontal and grows with the wind. The p-value is right for "the direction does not matter"; the fault is in what is concluded from it.
- **`verdicts`** agrees with the decision rules, including void and the control-group case.
- **Speed inside the image.** It equals track length over duration for all 211 passes. It differs from the old value by at most 4% (slow) and 9% (control), as the first review found.
- **Checksums** of the three private tables agree, and the public columns equal the private ones.
- **Numbers in the draft.** Sample sizes, nights, median speed and range, 1,879 quadrants, 8 GB, yield, drawn streaks, rehearsal and every entry of the power table match files and logs. "36 to 72%" and "53 to 78%" follow from the last column.
- **Numbers in the feasibility note.** Slopes, exponents, OneWeb range, the table of chance streaks, chi-squared, shares and the power table match, apart from 9.4.

# Not checked
- The orbit search, `streakfit.py`, and ERA5 against its source.
- `inputs.py` was read, not rerun. `test` was not run from start to end on new measurements; I used the saved rehearsal log.
- The real archive: whether the 211 images exist there, and the download rate.
- The crash and wrong-list cases of finding 6, and the reversal test for other layer heights with the shake terms at p <= 0.05.
- My swept rows use one or two of the six wind errors, so they scatter more than the draft's: all three claims pass in 74 / 98% for 10 km, against the draft's 91 / 100%.
- The first review's own simulations, the figure, and the yield paragraph and laptop section of the feasibility note.
