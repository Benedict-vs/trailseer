> **Independent review of 2026-12-29, as written by the reviewer** (an AI reviewer with fresh context, on a clean clone at commit f9b947c and
> without the project's working notes; how it was made: `review_check.md`). Only this box was added and the closing line with the model's name left
> out. The scripts and logs it cites (`cNN_*`) are kept outside the repository. `review_check.md` lists where it was reproduced and three points
> where it goes too far: the constant vector is **not** shown to be the same on all nights, nor absent from the seen samples.

# Independent review of the wind-sign test

Everything computed here is post hoc and changes neither the registered verdict nor the frozen analysis. Scripts and logs are in `report/` (`cNN_*.py`, `cNN_*.log`). m = measured / predicted, G = signed chi-squared gain, "exchange" = one of the 14,833 arrangements in which no night keeps its own wind.

## Judgement
1. The verdict "CONFIRMED" is correct under the registered rule. My own prediction, statistic and enumeration reproduce it, and I found no error of sign, geometry or code.
2. The evidence for a part that follows each night's own wind is good but moderate, about 2.5 to 3 standard deviations. The seen sample supports it with the same size.
3. The new sample contains a second signal that the texts do not mention. It is one constant vector along the image x axis (east-west), the same on all nights, and it fits the data better than the nights' own winds do. It is absent from the seen confirmation sample. I do not know its cause.
4. This vector does not produce the verdict; it works slightly against it. It is a main reason for both question A and question B.
5. "Part of the wobble and part of the flicker come from the same wind-carried air" is the best explanation of the night-dependent part. It should be stated with the unexplained vector beside it. No height, and no physical meaning of m = 0.16, is supported.

## Findings, by importance

### 1. A signal that does not depend on the night, larger than the wind signal
**What.** I fitted, next to the wind prediction, one vector fixed in the image for all eight nights, with a free spectrum. It acts like a constant extra drift of the air across the streak.

**Evidence.**
- Its gain is 563 for 26 free terms. Random signs per pass give 69 +- 34, at most 218 in 200 trials (`c13`). The own winds alone have G = 204.
- With only two free terms (spectrum f^-1.5) it predicts nights that were left out of the fit: chi-squared improves by 255 for the vector alone, 157 for the own winds alone, and 558 for both (`c17`).
- The direction is the same at every frequency from 10 to 70 Hz, 251 to 286 degrees east of north, errors 9 to 31 degrees (`c17`). In image axes it is (1.00, 0.07): the image x axis, sky west (`c20`).
- It is the same in all four quadrant positions, both halves of the camera, bright and faint sections, fast and slow streaks (`c20`), and evening and morning (`c14`).
- It is in the images. My own moment centroid and aperture sum give 0.87 +- 0.12, against 1.22 +- 0.14 from the stored series on the same 367 sections (`c25`, `c27`). The guard runs give 1.26 and 1.25 (`c23`).
- **It is not in the seen confirmation sample:** 0.11 +- 0.17 there against 1.25 +- 0.13 here, same units and code (`c23`).

**What it is not, and what is open.**
- Telescope shake with different north-south and east-west power would be a second harmonic of the direction of motion. That fits worse (387 against 563) and adds only 39 to a fit that already has the vector, about what noise gives (`c13`).
- A charge-transfer effect that mirrors with the amplifier side is unlikely, because all four quadrants agree.
- A constant horizontal wind fits less well than an image-fixed vector (484 against 567, `c14`), but I do not regard that as excluded.
- My first scripts (`c07`, `c10`, `c11`, and the shake lines of `c04` and `c08`) treated the term as shake. `c13` corrected this; use `c13` to `c28` for the vector.

**Effect on the reading.** Something other than the night's own wind makes a quadrature link between wobble and brightness. "Quadrature" alone is therefore no proof of wind-carried air; only the part that changes with the night's wind is.

**Certainty.** Very high that it exists in this sample; high that it differs from the seen sample (about 5 SD); its origin is unknown.

### 2. The wind-following part survives this and other controls
- **With the vector fitted alongside:** m = +0.188, G = +267 at 4 km. 22 exchanges reach G; the true winds rank 176 of all 40,320 arrangements (0.44%). At 10 km no exchange reaches G, and the rank is 4 (`c16`).
- **With a shake of free size, axis and spectrum on every night,** which also covers shake driven by the wind: m = +0.21, no exchange reaches G, 0.05% of 40,320 (`c11`).
- **From my own image measurement:** m = +0.163, against +0.169 from the stored series on the same sections (`c27`).
- **Same size in two samples:** m = +0.187 +- 0.037 here and +0.208 +- 0.041 in the seen sample, vector included (`c23`).
- **Without any exchange:** the wind direction each night's data prefer lies nearer the ERA5 direction than chance, p = 0.008 here and p = 0.010 in the seen sample (`c05`, `c09`).

**Certainty.** High that the data contain a part that follows the nights' winds. A disturbance that is itself a vector and turns with the wind from night to night cannot be separated from wind-carried air by this design.

### 3. How strong the result is
- "0 of 2000" and "3 of 14,833" are counts, not calibrated probabilities. I simulated the registered rule (`c09`, `c16`):

| Simulated situation without a link to the night's wind | Rule says "confirmed" | At most 3 exchanges reach G | G at least 204 |
|---|---|---|---|
| Noise only, random sign per pass | 1.6 to 1.8% | 0.1 to 0.2% | none in 2700 |
| Noise and the common vector | 3.4% | 0.1% | none in 1200 |
| Each night keeps its full signal, with a random sign | 7.7% | 2.5% | 0.4% |

- The last row is the severe test, because it treats the night as the unit. It is why I put the strength at 2.5 to 3 standard deviations and not 3.5.
- If the wind signal is real and as large as fitted, a median of 3 exchanges reach G, 16-84% range 0 to 20 (`c16`). Three is what one should expect.

### 4. Derivation, code and inputs are sound
- **Sign.** I re-derived the sign by hand. Four new runs of the project's wave-optics simulation give the predicted sign for both drift directions above 0.15 cycles/m, with simulated / predicted between 0.64 and 1.83 and errors of 0.09 to 0.37 (`c12`).
- **Prediction.** My integral and projection agree with the frozen prediction to 0.1% (`c02`).
- **Measured series.** The centroid correlates with the stored wobble with a positive sign, +0.93 in the median. The best lag is zero in all 24 sections tested (`c22`, `c25`).
- **Winds.** I decoded the raw ERA5 file. For the registered hours of the eight nights the profiles are identical (`c19`, `c21`). Differences up to 1.4 m/s occur only on 2022-10-21, 10-22 and 10-24, which are not in this test.
- **Limit of the 81-82 Hz check.** It tests wobble against brightness and the image orientation. It does not test the wind's sign or the time reversal.

### 5. One wind hour per night is a weak choice but not a decisive one
- 24% of the sections lie more than 5 hours from the hour of their wind profile (`c24`).
- The hour nearest each pass lowers G from 204 to 140 (m = +0.139, 22 exchanges reach it). With the vector alongside, G = 286 and 15 exchanges reach it (`c28`). The conclusion holds; the count of 3 does not.

### 6. No height can be claimed
- 10 km gives the larger G and the better rank. But with the vector included, 8 to 12 km give night values of m that contradict each other (chi-squared 26 to 59 for 7), while 2 and 4 km are consistent (7.4 and 9.3) (`c23`). The two criteria disagree.

## Question A: why the third exchange reaches G
**Short answer.** The angle between a night's own wind and the donor's wind is the wrong measure. G asks whether the donor's prediction matches the data, and the data are not only the own-wind signal. The third exchange loses much of the wind signal, but it gives winds with a westward part to the nights where the common westward vector is strong, and it gains from one pass on 04-24.

G is (sum of numerators) squared over (sum of denominators). The split below is from `c18`:

| | Total numerator | Common vector | Own-wind signal | Rest | Denominator | G | G without the vector |
|---|---|---|---|---|---|---|---|
| True winds | 1252 | -189 | 1441 | 0 | 7663 | 204.4 | 271 |
| Third exchange | 1161 | +184 | 871 | 106 | 6566 | 205.4 | 146 |

1. **The common vector, the largest part.** The donors of 06-10, 12-22 and 10-09 are 10-06, 10-09 and 06-10, the only three nights whose wind has a westward part (small on 10-06, which blows mostly south). The vector contributes +98, +159 and +90 there. On 12-22 it opposes the true wind (-198) and supports the donor's (+159). Without it, the third exchange falls far below the true winds; fitted alongside, it drops to rank 1777 of 40,320 (`c16`).
2. **The two big nights lose less than their angles suggest.** 06-10 keeps 234 of 368 and 12-22 keeps 184 of 415 (`c03`). On 12-22 the donor's wind fits the data better than the own wind (gain 134 against 75).
3. **One pass on 04-24.** With the wind of 05-09 this night's numerator rises from 63 to 305. Pass 20220424472106 (5 sections) gives 228 of that (`c10`). With 04-24 back on its own wind the exchange has G = 149 (`c03`). Without 04-24, none of the 1,854 exchanges of the other seven nights reaches G (`c10`).
4. **The project's own candidate is a minor part.** Weak winds do cut the denominator of 12-22 from 2295 to 254, but 04-24 rises from 350 to 1248. In total it falls by 14%. With the true denominator the third exchange would still have G = 176 (`c03`).

**How much this matters.** The tie is within noise. When passes are resampled, G(true) minus G(third) scatters by 71, and the third is ahead in 52% of the trials (`c10`). The split into parts depends on the fitted vector and m; its direction is certain, the exact numbers are not. The vector does not explain every such exchange: with it fitted, 22 others reach G at 4 km, and 21 of them give 04-24 the wind of 05-09, 06-17 or 09-21 (`c23`).

## Question B: why m differs from night to night
**What the data decide**
1. **The scatter is real in the raw numbers.** With pass-to-pass errors, chi-squared is 22.7 for 7, p = 0.002 (`c18`).
2. **Most of it comes from the common vector.** It adds a signal that does not scale with the predicted one, so it changes the ratio most where the prediction is small. It raises m where the wind blows westward and lowers it where the wind blows eastward.

| Night | 04-24 | 05-09 | 06-10 | 06-17 | 09-21 | 10-06 | 10-09 | 12-22 |
|---|---|---|---|---|---|---|---|---|
| m, raw | +0.18 | +0.07 | +0.58 | +0.07 | +0.08 | -0.00 | +1.16 | +0.18 |
| m, vector removed | +0.26 | +0.13 | +0.36 | +0.09 | +0.13 | +0.03 | +0.32 | +0.27 |
| pass error of the second row | 0.08 | 0.10 | 0.07 | 0.06 | 0.06 | 0.23 | 0.34 | 0.04 |

   The error for 04-24 is not reliable with 5 passes; resampling gives 0.6. In a joint fit one common m = 0.19 is acceptable (chi-squared 10.1 for 7, p = 0.18). With the vector held fixed it is borderline (p = 0.047).
3. **The measured size then does follow the predicted size,** except at the top. In six bins of rising prediction the raw signal is flat and then drops (0.38, 0.33, 0.46, 0.50, 0.43, 0.09). With the vector removed it is 0.19, 0.13, 0.20, 0.31, 0.44, 0.29, errors 0.07 to 0.08 (`c18`).
4. **What does not explain the scatter:**
   - noise in the sections' brightness power: pass means leave m at +0.166 (`c08`);
   - the wind hour (`c28`);
   - a fixed mixture of heights with the ERA5 winds: it predicts night values between 0.08 and 0.27 and cannot give 0.58 or 1.16 (`c08`).

**What the data cannot decide**
- Why 06-17 and 09-21, strong predictions on bright nights, stay low (about 0.1). Chance, another height, errors of ERA5 and turbulence that differs between nights all remain possible.
- Why m is about 0.2 at all. One layer carrying all the flicker at 4 km is a scale, not a model. Mixing heights raises the wind-following share of the flicker to about 0.4 (`c08`); the rest is open.
- The values for 04-24, 05-09, 10-06 and 10-09, which are too uncertain to interpret (5, 7, 12 and 16 passes).

## The verdict and each sentence, checked
| Statement | Supported? |
|---|---|
| "Verdict: CONFIRMED, by the rule fixed before the run" | Yes. The guard runs agree. |
| "0 of 2000 ... is not a significance" | Yes. |
| Swaps average -112 because the winds point in different directions | Yes. In noise without a link to the wind, G averages near zero (`c09`). |
| Shows (1a): linked with a quarter-period shift whose sign follows the night's own wind | Partly. True for the night-dependent part; a larger night-independent quadrature link exists as well. |
| Shows (1b): "does not follow another night's wind" | No. It was rightly corrected, and one constant wind for all nights even gives G = 300 at the best of 72 tried direction-speed pairs (`c14`). |
| Shows (2): part of the wobble and flicker "therefore come from the same wind-carried air" | Likely, not proven. "Therefore" is too strong while the vector is unexplained. |
| Does not show: sweep speed, height, why only a sixth | Yes. The unexplained vector must be added to the list. |
| Item 1, withdrawal of "follows the direction of the wind" | The withdrawal was correct for the reason given. A direct test does support a link to the direction (p = 0.008). |
| Item 1, "larger gain than 99.98% of all exchanges" | Yes, as a count. |
| "corresponds to about 3.5" and "3.0" standard deviations | The arithmetic is right, the meaning is not: exchanges are not independent trials. |
| Candidate explanation of the third exchange | A minor part (question A). |
| Item 2, nights that carry G | The numbers are right. On 06-10 about a third of the numerator is the common vector (137 of 368). |
| Item 3, "the sign follows the wind, but the measured size does not grow with the predicted one" | True of the raw data; largely an effect of the vector. |
| Item 4, 10-09 follows 4 km and contradicts 10 km; 04-24 fits 10 km far better | Weak. With the vector, 10-09 has m = 0.37 +- 0.47 at 4 km and -1.39 +- 0.62 at 10 km. 04-24 rests on 5 passes. |
| In-phase term, "about 5 standard errors" | Right for independent sections; about 3.5 with passes as the unit (`c24`). |
| "Star light, photon noise and telescope shake carry no wind sign" (registration) | Correct, but it reads as if nothing else could make a quadrature term. Something does. |

## What I did, in order
1. Read the registration up to RESULT and the code; checked the wind hours; wrote `01_before_the_result.md`.
2. Read the results. Recomputed the prediction, m, G and all 40,320 arrangements for the three runs (`c02`) and split the exchanges (`c03`).
3. Tested templates, preferred directions and splits by time, band and streak angle (`c04` to `c06`). m is positive in every split.
4. Found the common term, first took it for shake, then found its true form (`c07` to `c14`). Excluded a time offset between the series as its cause (`c15`).
5. Repeated the permutations, false-alarm rates, left-out nights and questions A and B with the correct form (`c16` to `c18`, `c23`).
6. Checked the raw ERA5 file, the origin of the vector and the images (`c19` to `c22`, `c25` to `c27`), the numbers in the text (`c24`) and hourly winds (`c28`).

## What I did not check
- The first Starlink 2022 sample (11 nights) is not on this machine. **Whether it contains the common vector is the most useful next check**, since it also used all quadrants of a pass.
- I did not refit any streak. My image measurement uses my own centroid and brightness, but the repository's code for finding the streak line.
- I did not verify the star cut, the 11 sections dropped for unaligned series, the download history, machine comparison, checksums, run times, or the 5 to 8 changed quality flags (the guard runs' quadrant tables were not supplied).
- I did not test ERA5 against other wind data.
- I looked at many alternatives after seeing the data. The common vector is far beyond that; differences of one or two standard deviations between my variants are not.

## Recommended wording
1. **"Shows", first sentence.** Replace by: "On eight nights chosen before any of their images was seen, the wobble and the brightness of the streaks have a quarter-period link, and part of it follows that night's own ERA5 wind across the streak: the true winds give a larger gain than all but 3 of the 14,833 exchanges."
2. **Delete** "and does not follow another night's wind".
3. **"Shows", second sentence.** Replace by: "The simplest explanation of this part is that some of the wobble and some of the flicker come from the same wind-carried air."
4. **Add to "Does not show":** "The sample also contains a quarter-period link that is the same on all nights and points along the image x axis. It is larger than the wind-following part, is absent from the seen confirmation sample, and is not explained."
5. **"Size".** Replace "about a sixth of what one frozen layer ... would give" by "about 0.16 of the single-layer prediction, 0.19 when the night-independent term is fitted as well; the number depends on the assumed height".
6. **Item 1, strength.** Replace the "3.5" and "3.0" standard deviations by: "If each night's signal had a random sign, 2.5% of simulated samples would do as well in the count of exchanges; the evidence is about 2.5 to 3 standard deviations."
7. **Item 1, the open question.** Replace the candidate by: "The third exchange reaches G mainly because its donor winds on three nights have a westward part, along the night-independent term, and because of one pass on 04-24. The weaker predicted power is a minor part."
8. **Item 3.** Add: "Most of this scatter disappears when the night-independent term is fitted (chi-squared 22.7 before, 10.1 after, for 7)."
9. **Item 4.** Replace "the data follow the 4 km wind and contradict the 10 km wind" by "the data fit the 4 km wind better than the 10 km wind; with 16 passes this is weak evidence".
10. **"What is tested" (a later note, not an edit of the frozen text).** "The statement that star light, photon noise and shake carry no wind sign does not exclude other quadrature terms; one was found."
