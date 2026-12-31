*Report of an independent reviewer with fresh context, 2026-12-31. Unedited, except that finding 9 (housekeeping: names and paths in older files, nothing about this test) is left out here and was passed to the project owner.*

# Independent review of the result of the second wind test

Reviewer with fresh context, 2026-12-31. State reviewed: `../repo` at ac225c8; the test ran at 8d89657. My scripts and logs are in `w/`.
**Everything below that is not the registered statistic is post hoc**: I chose it after seeing the data and the result. m = measured / predicted, G = signed chi-squared gain, "arrangement" = one permutation of the nights' winds.

## Judgement
1. The test was run as registered. Both verdicts are correct, and I reproduce them with my own geometry, prediction and permutations (m +0.438, G 781.5, 13 of 14 nights).
2. The wobble-brightness link turns with each night's own upper-air wind. I found no fixed instrumental, pointing, seasonal or selection effect that produces it.
3. My strength: about 4 standard deviations (chance 1e-5 to 1e-4), from this sample alone. p = 2e-6 is right for the registered null, but is not the figure I would quote as the evidence.
4. The texts are honest but too cautious in one place: shaking driven by the wind does not explain the link, and these data say so.
5. They lack errors per night, and they give two p-values as numbers that are only upper limits. No finding changes a verdict.

## Findings, by importance

### 1. Shaking driven by the wind is a poor explanation, and the data can say so (texts too cautious)
**Why (derivation).** If the whole image moves, F = -(1/omega) d(xi)/dt and Im<W* F> = -(2 pi f/omega) x.Re(S).y, with S the power tensor of the motion. This is the project's own formula from `second_signal.md`. Re(S) is symmetric. The term therefore does not change when the shaking force reverses, and it changes sign when the satellite crosses the other way. The wind term does the opposite in both respects. Elliptical shaking goes into the in-phase part, not the quadrature part.

**Evidence (post hoc; `a1`, `a5`).**

| Fitted next to, or in place of, the own wind | m | G of the own wind | p |
|---|---|---|---|
| Registered (horizontal term per night) | +0.438 | 782 | 6e-7 |
| Shaking with free size, axis and spectrum on every night (22 numbers per night) | +0.38 +- 0.05 | 500 | 1.2e-5 |
| Same, plus a part growing with airmass (44) | +0.42 +- 0.06 | 457 | 9e-6 |
| Same, free for evening and morning separately | +0.40 +- 0.05 | 493 | 2.4e-5 |
| One tensor in alt-azimuth and one in north-east axes, free per night (44) | +0.39 +- 0.06 | 393 | 2.6e-4 (12 of 14 nights positive) |

- Shaking along the own upper wind, in place of the wind term, gains 40 against 782. Next to the wind term it gains 2.5. Along the header's ground wind: 41 and 7.
- Data simulated with such shaking, at the chi-squared size of the seen signal, passed the registered rule in 0 of 300 trials.
- The ground wind in the headers does not point along the fitted wind (mean cosine -0.17) nor along the ERA5 upper wind (-0.12). I did not check how reliable the header direction is.

**Certainty.** High for shaking that moves the whole image and is steady within a night. Not covered: disturbances that are themselves a vector turning with the wind. That mainly means moving air, including air not at the assumed height.

**Change.** In `prereg_wind_test_2.md`, "What it does not show", replace "Anything else that turns with the wind from night to night would pass as well, such as shaking driven by the wind." with:
> "Anything else that acts like a vector turning with the night's wind would pass as well. Shaking of the telescope driven by the wind is not of this kind: its quadrature term keeps its sign when the wind reverses. With shaking of free size, axis and spectrum fitted on every night the link stays (post hoc, reviewer: m = 0.38 to 0.42, p = 9e-6 to 3e-4)."

Leave the registered section "What 'confirmed' would mean" as it is. In `README.md` and `ztf_record.md`, write "anything else that acts like a vector turning with the wind would pass too".

### 2. Strength: about 4 standard deviations
| Method (all but the first post hoc) | Chance |
|---|---|
| Registered null: project's tables, 13 of 20,000,000 arrangements; my tables, 2 of 5,000,000 | 6e-7 |
| Permuted within half-years | 4.8e-5 |
| Permuted only among nights with the same east-west sign of the wind | 5.4e-4 |
| Permuted only within Jan-Mar, Jul-Aug, Oct-Dec | 5.5e-4 |
| One constant wind per half-year removed, permuted within half-years | 1.3e-4 |
| **Every night keeps a wind-like signal of full size in a random direction: how often G reaches 781** | **6.4e-5** (127 of 2,000,000) |
| Wind direction fitted per night without ERA5, against ERA5; permuted | about 1e-6 (none of 1,000,000) |
| The same angles, if every direction were equally likely | 2e-8 |

- I trust the bold row most. It treats the night as the unit and grants every night a real but unrelated signal. It corresponds to 3.8 SD.
- The restricted permutations are weaker partly because they only exchange similar winds. In Oct-Dec 2023 the true order ranks 2nd of 120, behind one that exchanges Oct 10, Oct 24 and Dec 13, whose winds are alike.
- The angle rows are stronger, but I chose that statistic after seeing the data.
- G rests on about 7 effective nights, not 14: 2023-10-10, 10-24 and 12-13 hold 56% of its denominator.
- The registered p is well calibrated in my simulations: p <= 0.001 occurs in 0.1 to 0.2% of 3000 trials without a link.

**Change.** Add after the primary claim:
> "p refers to the registered null. If every night is granted a signal of full size in a random direction, G is reached in 6e-5 of simulated samples (post hoc, reviewer), about 4 standard deviations."

### 3. The clearest demonstration is missing: the data find the wind direction by themselves
I fitted a free horizontal wind vector to each night, with no ERA5 input (`a2`). Fitted minus ERA5 direction, in the order of the result table:

-44, 3, 10, -4, 31, 27, -55, 11, 36, -10, 48, -6, -9, 8 degrees.

- All 14 lie within 55 degrees, although the ERA5 winds blow towards west, south, north-east and south-east.
- After removing the mean of both sets, the vector correlation is 0.82 (permutation p = 5e-6) and the mean rotation is -2 degrees. This also supports the sign convention of the winds.
- Single vectors are uncertain. For 01-25, 02-19 and 02-21 (4 to 8 passes) the pass errors exceed the vectors themselves.

**Certainty.** High; post hoc. **Change.** Optional: add this as a figure or table marked post hoc.

### 4. The table needs errors, and the size m needs a caveat
Errors are 68% half-widths from resampling passes (`a7_night`). The excess here is fitted with m free, so it differs slightly from the table in the text.

| Night | Passes | m | Horizontal excess |
|---|---|---|---|
| 2022-02-15 | 14 | 0.44 +- 0.22 | 6.8 +- 4.1 |
| 2022-07-18 | 18 | 0.33 +- 0.11 | 4.3 +- 1.7 |
| 2022-08-05 | 11 | 0.66 +- 0.37 | 4.2 +- 2.5 |
| 2022-12-24 | 19 | 0.28 +- 0.06 | 2.1 +- 1.3 |
| 2023-01-25 | 8 | 0.38 +- 0.25 | 1.2 +- 8.7 |
| 2023-02-19 | 4 | 0.74 +- 0.21 | 28.5 +- 11.3 |
| 2023-02-21 | 4 | 0.32 +- 0.15 | 30.5 +- 19.5 |
| 2023-03-26 | 12 | 0.27 +- 0.04 | 2.8 +- 1.1 |
| 2023-07-22 | 19 | 0.40 +- 0.23 | 5.9 +- 1.7 |
| 2023-10-10 | 24 | 0.54 +- 0.11 | 10.3 +- 5.4 |
| 2023-10-19 | 23 | 0.60 +- 0.27 | 10.9 +- 2.6 |
| 2023-10-24 | 16 | 0.34 +- 0.07 | -1.4 +- 6.2 |
| 2023-11-15 | 16 | 0.53 +- 0.26 | 3.4 +- 2.2 |
| 2023-12-13 | 16 | 0.56 +- 0.14 | 10.9 +- 5.2 |

- The two largest excesses (02-19, 02-21) rest on 4 passes each. The one night with the other sign (10-24) is compatible with the common sign.
- One common m fits all nights (chi-squared 15.9 for 13).
- **+-0.040 is the scatter for one fixed weighting, not the uncertainty of the size.** The unweighted night mean is 0.46 and the inverse-variance mean 0.33. With the night's typical brightness power in place of each section's own, m = 0.16 (G 415, p 4.5e-5). With one value for all sections, m = 0.10 (G 244, p 1.3e-4). These scalings fit worse, so the registered one is preferable. The link survives all of them; the number 0.44 does not.

**Certainty.** High. **Change.** Add pass counts and errors to the table. After "The signal is 0.44 of what frozen layers ... predict" add "(this number depends on how the prediction is scaled and weighted; the error covers only the scatter between nights)".

### 5. Two p-values are limits
"With the 10 Hz bin p = 1e-5; without the 81 sections ... p = 1e-5" means that none of 100,000 arrangements reached G. With 5,000,000 arrangements I get 6e-7 and 1.4e-6 (`a7_floor`).

**Certainty.** Certain. **Change.** "none of 100,000 permutations reaches G (p <= 1e-5) in either case".

### 6. The second claim holds, and its axis is really the horizontal
- With my prediction: 13 of 14 nights, p = 0.0009. With m free on each night 13 of 14; with a free wind vector on each night 12 of 14.
- Post hoc: with a free axis the fit returns vertical/horizontal (-6.15, and +0.13 for the 45-degree part). An axis fixed to north-east gains 84 against 400 (`a5`). The telescope mount is equatorial, so an alt-azimuth axis speaks for air rather than the mount. It does not prove it.

**Change.** Optional: one sentence with the free-axis result, marked post hoc.

### 7. Season: very unlikely to be the cause
- If every night followed its half-year's mean wind at full size, the registered rule would confirm in 4% of 150 trials (the text says about 2%). The largest G was 617, below 782.
- With a constant wind per half-year removed, G = 309 and p = 5e-6 (1.3e-4 when permuted within half-years).

**Change.** None needed. The sentence on season in the registration may be answered with this, marked post hoc.

### 8. Height wording
My single layers agree with the log: G = 361, 618, 780 and 797 at 4, 6, 8 and 10 km, and 10 km beats 4 km in 99.4% of night bootstraps (`a8`). "Follows each night's own wind at 6-10 km" is correct as the tested layer. It should not be read as a measured height, because winds at neighbouring heights are similar. **Change.** In `README.md`: "the ERA5 wind at 6-10 km, the layers chosen in advance".

## What I checked, in order
1. **Order of events** (`git log`, file times, logs): registration 00:56:30 UT on 30 Dec; download log starts 00:57 and the oldest image is from 00:59; download complete 20:57 UT on 31 Dec; fix committed 21:03:44; sections 21:03 to 22:01; test 22:03. Consistent. These are local times; I did not check when the commits were pushed.
2. **Code.** Between d13235d and 8d89657 one line of `check_files` (and its import) and the notes changed. It cannot affect a number. All 31 checksums of the inputs match, and both logs in the repository are identical to those in the clone.
3. **Deviations.** (a) Two wrong download numbers, noted. (b) The repaired file check, noted. (c) A note dated 21:10 instead of 21:04, noted. (d) 648 sections instead of 868 expected, stated. None matters.
4. **Number.** Own satellite positions, sidereal time, image orientation from the header matrix, own reading of the wind files and own integral. My prediction agrees with the project's to 0.2 to 0.3% in the cases compared. The registered tables agree to 0.4% in the median, 3% at most. My first version differed by up to 27% in single table entries (m 0.436, G 778), because I had left out precession and the small sideways motion of the beam. The project's formula was right.
5. **Sign.** Re-derived by hand; same result. I also measured wobble and brightness from the images myself (moment centroid, aperture sum, read directly in the direction of motion). On the 574 of 646 sections where my wobble power is within a factor of 2 of the stored one: m = +0.41, G = 639, positive on 14 of 14 nights; the stored series on the same sections give +0.43 and 711.
6. **In-phase part as a control:** m = -0.03 +- 0.07, p = 0.8. Nothing there, as expected.
7. **Fixed effects.** Simulated at the size of the signal, 150 trials per sign: the same wind on all nights, a vector along the image x axis, a vector along the horizontal, a constant sign, the sign of the motion. None was confirmed once; the highest G was 312. So a fixed effect does not survive the permutation. Fitted alongside in the real data, such terms leave m at 0.40 to 0.44, and none of 400,000 arrangements reaches G.
8. **Subsets.** m is positive in all 34 halves: evening/morning 0.42/0.44, motion north/south 0.44/0.44, 2022/2023 0.35/0.46, April-September/rest 0.38/0.44, high/low airmass 0.50/0.40, bright/faint flicker 0.47/0.38, left/right camera 0.43/0.42. The lowest is filter g, 0.25 +- 0.06 on 85 sections, against r 0.45 +- 0.04. That is one low value among 34, and I do not read anything into it.
9. **Dependence.** One section per pass (204 sections): m = +0.47 +- 0.06, p = 1e-6.
10. **"Positive on all 14 nights" is informative.** With permuted winds the median is 7 of 14, and 14 of 14 occurs in 1e-4 of arrangements.

## What I did not check
- The star control, the star cut, each section's brightness power and the weights: I used the stored values. My image measurement also uses the stored streak angle and a similar outlier rule.
- The night selection and the candidate list (beyond their checksums), and the fetch's rules for a usable pass.
- The ERA5 files against the original data. Their sign is supported only by the winter jets being westerly and by finding 3.
- A new wave-optics simulation; the first review did one.
- Single layers at 2, 12, 14 and 16 km. (`a8` covers 4, 6, 8 and 10 km.)
- The second analysis with the frozen fit, which is not finished.
- Whether the seen samples show the same under finding 1, beyond what the first review reports.
