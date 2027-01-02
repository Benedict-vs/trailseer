ready after the changes below

Referee report on `docs/draft_slow_satellites.md` and `docs/slow_satellites.md`, 2027-01-02. Simulations and checks are my own scripts in `report/work/`. Nothing was downloaded and `repo` was not changed.

The sample, the swept prediction and the statistics code are sound. The problem is what the results may be taken to mean. Findings 1 and 2 must be fixed before registration, 3 to 5 should be, and the rest are small.

# Findings

## 1. Claims 1 and 3 can both be confirmed without swept air (must change)
The draft says "A detector pattern alone is excluded" and calls swept air the simplest explanation. It simulates the pattern alone. It does not simulate a pattern **plus a motion shared by all objects that grows with the wind**, such as telescope shake. Such a mixture passes both claims: the pattern gives the speed dependence, the shared part gives the wind dependence. Claim 3 needs only the night's wind *strength*. It does not test "along the right direction", as its text says.

I ran the draft's `statistics` and decision rules on the planned passes (400 tests per entry, same scatter as `testpower.py`, `work/s4.py`):

| Truth (no air swept by the satellite) | Claim 1 confirmed, 32 / 64 streaks | Claim 3 confirmed, 32 / 64 streaks |
|---|---|---|
| Pattern alone | 100 / 100% | 1.5 / 1.2% |
| Pattern + 25% shake, growing as (wind at 10 km)^2 | 94 / 100% | **11 / 25%** |
| Pattern + 50% of the same shake | 36 / 85% | **11 / 24%** |
| Pattern + 25% air at 6-10 km that only the wind moves | 94 / 100% | **31 / 64%** |
| Pattern + 50% of the same air | 40 / 80% | **42 / 81%** |
| Pattern + 25 or 50% shake, growing as (surface wind)^2 | 27 to 100% | 2 / 2% |

- **Certainty:** high that the rule can be passed this way. How likely such a mixture is in ZTF is unknown. The rows with unswept air at 6-10 km are an upper bound, because a real satellite does sweep that air. The shake rows are the realistic ones.
- **Change A (recommended):** add a direction test. Keep each night's wind speed, turn its direction by a random angle per night (evening and morning together), and compare the gain of claim 3 with the gain for the true direction. I tried it with 16 angles (`work/s9.py`, 400 tests per entry, p <= 0.01):

| Truth | Passes the direction test, 32 / 64 streaks |
|---|---|
| Swept, 10 km | 95 / 100% |
| Swept, 10 km, ERA5 wrong by 5 m/s | 84 / 100% |
| Swept, HV-5/7, outer scale 8 m | 83 / 100% |
| Swept, 14 km | 42 / 82% |
| Swept, 10 km, a quarter shared | 26 / 51% |
| Pattern + shake with the 10 km wind | at most 1.5% |
| Pattern + constant or surface-wind shake | at most 2.8% |
| Pattern alone | 1.8 / 2.0% |
| Pattern + unswept air at 6-10 km | 10 to 24% |

  Allow "swept air" only if claims 1, 3 and this test all pass at p <= 0.01. The false-alarm rate is slightly above nominal for some truths, so put these numbers in the draft.
- **Change B (the minimum):** replace the first row's text with: "The strength depends on the speed and on the strength of the night's wind. A detector pattern alone is excluded; a pattern together with a wind-driven motion shared by all objects is not." Delete "along the right direction" from claim 3.

## 2. "Claim 1 confirmed" does not show that *most* of the wobble follows the speed (must change)
This is the row in bold, claim 1 confirmed with claim 3 unclear. It concludes: "So most of the wobble is not motion that every object in the image shares". Claim 1 only shows that the mean is below zero. With swept air plus a shared part, claim 1 is confirmed this often (`work/s7.py`, 360 tests per entry):

| True shared part | 32 streaks | 64 streaks |
|---|---|---|
| 50% | 63% | 83% |
| 60% | 34% | 54% |
| 70% | 12% | 22% |

The draft's own `test_power.log` shows the same: at one half, claim 1 is confirmed in 59 and 80% of cases and claim 2 says "follows" in 1%.
- **Certainty:** high.
- **Change:** write "**part** of the wobble depends on the speed and is not shared by every object". Allow "most" only if claim 2 gives "most of the power follows the satellite". Split the row by the result of claim 2.
- The rest of the row is right. A detector pattern stays possible, a missed claim 3 does not count against swept air, and "40 to 75%" agrees with the log.

## 3. The table of outcomes has gaps (should change)
- **No row** for claim 1 not confirmed with claim 3 undecided, for both not confirmed when claim 2 is *not* above 0.5, or for "void".
- "Undecided" for claim 1 mixes two cases: 0.001 < p <= 0.05, and slow satellites clearly low but not lower than the control group. The second means old satellites differ from Starlink, which is a finding of its own.
- **Certainty:** high (read from `verdicts`).
- **Change:** add the rows. "Claims 1 and 3 not confirmed, claim 2 undecided: no conclusion." Report the control-group case separately.

## 4. Images that cannot be had block the test (should change)
`test` stops if any row of the measurement has an error, and a missing image is an error. If IRSA cannot deliver one of the 205 files, the test cannot run without an unregistered decision. `measure` also refuses to run again while its output file exists, so a repair means deleting a result by hand.
- **Certainty:** high (read from the code, not triggered).
- **Change:** register a rule, for example "an image not delivered after N tries on two days is left out and listed", and give it its own cut. State how a repaired measurement replaces the old one.

## 5. The power table is somewhat too favourable (should change)
- **Same shapes in truth and statistic.** The simulated air uses the layer models that claims 2 and 3 fit. With another of the eight models drawn each night and ERA5 wrong by 5 m/s, claim 3 is confirmed in 69 / 95% of cases (32 / 64 streaks), against 92 / 100% in the draft's row for one layer with the same wind error. Claim 1 is not hurt (100%); I did not evaluate claim 2 here.
- **Streaks are lost at random.** In reality faint ones are lost, and light per pixel falls with range^2 and speed. I did not simulate this.
- **Measurement noise is fixed at 18%.** The noise cut admits streaks with noise up to half the Starlink level, where it is larger.
- **Certainty:** high for the first point, moderate for the size of the other two.
- **Change:** add the "different air each night" row, and draw the surviving streaks with the brightness model of `yield.py`.

## 6. Small points in the draft and the code
1. **Speed used for the control group.** `rate` is the median over 30 s, not the speed while the satellite is in the image. Slow group: at most 4% off. Control group: up to 9%, above 5% for 20 of 75. That moves log power by up to about 0.07, with a median of -0.01. *Change:* compute `rate` at `jd` in `inputs.py`. Certainty high.
2. **Undocumented filter on the control group.** It comes from a search limited to apogees up to 1300 km. The general search found 58 more control passes that were never eligible. *Change:* state the limit in the draft. Certainty high.
3. **"None of the cuts uses the wobble strength" is not quite exact.** The noise cut compares with the *Starlink* level, which is also the denominator of y. Streaks near the limit survive more often when that level came out too high, which lowers y. The estimated bias is -0.004 to -0.01 for typical reference errors and -0.02 for poor ones, in favour of claim 1 but far below the expected -0.7. The streak's own wobble does not matter: it adds less than 0.1% to the white band. *Change:* say so. Certainty moderate (simplified simulation).
4. **"This can only weaken claim 1" (floor at 0.05) is too strong.** The logarithm of a noisy ratio is low on average, and a true ratio of 0.3 measured below zero becomes 0.05. The effect is about -0.01 in the simulations without influence of speed. *Change:* "has little effect on claim 1".
5. **Blur correction at the slow end.** At 160 arcsec/s it returns too much power: 1.20 for a wider image (sigma 1.2 px, my run), 1.02 to 1.26 in the draft's log. At 200 it is 1.14, at 300 it is 0.96 to 1.02. This works against claim 1, as the draft says. *Change:* none needed; quote the 1.2 px case.
6. **One slow pass has no reference.** COSMOS 1783 on 20231010 has only 2 usable Starlink passes, so 129 passes count. *Change:* state it.
7. **`INFOBITS` is stored but never used.** *Change:* say that image quality flags are not a cut, or make them one before registration.
8. **Another satellite could be fitted by mistake.** Any streak within 150 px and 0.6 degrees is accepted. *Change:* list the offsets and turns with the result. Certainty low that it happens.

## 7. Feasibility note
Most numbers match the logs. To correct:
1. **"Starlink among themselves", exponents +0.13 and +0.76 (2510 quadrants):** in `exponents.log` these two values come from the fit *with* the chance streaks (n 2533). The Starlink-only rows have no fixed airmass exponent. *Change:* rerun without them or correct the label. Certainty high.
2. **OneWeb "0.4 to 0.66":** the log goes down to 0.37 (6 km, outer scale 25 m). *Change:* "0.37 to 0.66".
3. **The chance streaks are described too cautiously on one point and too firmly on another.**
   - "The lead is carried by a few of them" is not right. The slope of log(power/airmass) against log speed is +0.87 +- 0.17 (bootstrap over 11 nights), and +0.78 without the four streaks below 600 arcsec/s. The rank correlation is 0.77.
   - "Chi-squared 31 if speed has no influence. So speed matters" does not follow. 31 for 22 streaks has p = 0.09 with the assumed scatter.
   - *Change:* replace the chi-squared argument by the slope. Keep that it is exploratory, chosen after the fact, and does not exclude a detector pattern, whose slope would be near +1.
4. **Claim 3 "in at least 96% of cases":** `detector_pattern.log` has 95% in one row. *Change:* "at least 95%". The draft's table now replaces this number.
5. **Correlation -0.89** comes from `docs/ztf_record.md`, not from a log of this study. *Change:* cite it.

## 8. Public content
No orbital elements, passwords, tokens or private e-mail addresses in the tracked files I searched. `passes.csv` holds catalogue numbers, predicted sky positions, ranges and angular rates derived from Space-Track orbits. These are not elements, but check that the Space-Track terms allow publishing them. Several scripts show `/export/data/bschuber` paths, which is harmless but reveals the account name.

# Checked and in order
- **Swept prediction.** I derived beam velocity, airmass, wind projection and the two tilt components from my own orbit-to-horizon conversion and my own tilt integral, for 14 random passes (layer at 10 km, outer scale 25 m). Geometry agrees to 0.3%, power to 0.5-1% in most cases and 2.4% at worst.
- **Band power.** My own Welch code gives the same values as the table for 98 Starlink quadrants of the old fit.
- **Statistics.** Claim 1 uses nights as units with cautious degrees of freedom. By reading, the share fit, night bootstrap and exchange of winds do what the draft says.
- **False alarms.** Without influence of speed: claim 1 in 0.07%, claim 3 in 0.8 to 1.0% (1440 tests each). For a pattern proportional to speed: claim 3 in 0.9 to 1.0%.
- **Airmass as confounder.** Slow passes are at lower airmass than their Starlink reference (median -0.07 in log10, control group -0.05). If the true power rose as airmass^2.5 instead of airmass, p <= 0.001 alone would be reached in 6-7% of cases. The control group brings this down to 0.2-1.2%, so it does its job.
- **Direction of motion.** Slow satellites and Starlink differ in how much of the measured motion is vertical (median 0.22 against 0.49 of the square). Within the Starlink sample this has no clear effect once airmass and speed are included (+0.01 +- 0.08).
- **Two kinds of fit.** On 110 quadrants measured with both, old minus new is +0.003 with a scatter of 0.026 in log10. The 16 slow passes on the 6 old-fit nights are safe.
- **Sample.** My own code rebuilds exactly the 130 + 75 passes from the search files. None is on disk or in the list of chance crossings. All 205 tracks lie in the named quadrant, positions agree with mine (median 12 arcsec, largest 72, search range 150 px), and exposure, field and filter match the log. The selection uses no wobble value.
- **Blur and noise** on drawn streaks: see 6.5.
- **Draft numbers** for sample size, speeds, range and the quoted power and recovery values match the files and logs.

# Not checked
- The orbit search itself (`sample.py find`) was not rerun; I started from its saved output.
- The own-bins fit (`streakfit.py`) was used, not reviewed.
- The share fit, bootstrap and claim 2 rates were read but not recomputed independently. My mixed-source runs did not evaluate claim 2.
- The code path `measure` then `test` was not run from start to end; I used the saved rehearsal.
- ERA5 profiles against their source, and the choice of hour.
- In the feasibility note: the yield paragraph (8 of 8 stages, 2 of 10 SL-8, 70 of 106 on elongated orbits), the laptop-data section and the +-0.1 from the choice of model.
- The earlier tests cited as evidence against a detector pattern.
- The figure, apart from a look at it, and binary files for private content.
