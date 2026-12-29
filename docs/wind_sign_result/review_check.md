# Check of the independent review of the wind-sign test (2026-12-29)

Post hoc; no weight in the verdict. The check was made by the side that commissioned the review and is **not** independent. The predictions come from the project's own function; the fits below were written for this check (scripts kept outside the repository).

## How the review was made
- A separate AI process, started fresh in a sandbox. Visible to it: a clean clone at commit f9b947c, read-only data, a Python environment. Not visible: the project's working notes, earlier sessions, the working folder. A test session in the same sandbox knew nothing of the project except the recent commit messages; the review was therefore started outside the repository, so that these were not shown either.
- It wrote its view of the design (`01_before_the_result.md`) before it opened the RESULT section.
- It ran for 21 minutes. It belongs to the same family of AI models that helped to write the analysis: fresh context, not a different mind.

## Reproduced
| Quantity | Review | This check |
|---|---|---|
| m, G, exchanges that reach G | +0.163, 204.4, 3 | the same |
| Gain of wind and constant vector together (2 terms, f^-1.5) | 714 | 718 |
| m with the vector fitted alongside | +0.187 +- 0.037 | +0.187 +- 0.034 |
| Direction of the vector | image x, sky west | sky east-west; north part 0.15 +- 0.32 against 2.08 +- 0.21 |
| Registered rule says "confirmed" when each night's signal has a random sign | 7.7% | 7.0% (all 256 sign patterns) |
| True winds: G without the vector | 271 | 268 |
| Third exchange: G without the vector | 146 | 142 |
| Vector's share of the numerator, true / third exchange | -189 / +184 | -181 / +195 |
| Pass 20220424472106 in the third exchange | +228 | +228 |

## Where this check differs from the review
1. **"The same on all nights" is too strong.** Fitted night by night, the vector is above 2 standard deviations on four nights (06-10, 09-21, 10-09, 12-22); the other four cannot tell. All eight have scatter beyond their errors: chi-squared 16.2 for 7, p = 0.02. No night contradicts the sign significantly (05-09: -1.8 +- 1.6).
2. **"Absent from the seen sample" is too strong.** Pooled over sections it is +0.19 +- 0.24 there (against +2.08 +- 0.21), as the review says. But the nights of that sample disagree with each other (chi-squared 35 for 9, ten nights with at least 8 sections). It is +3.2 +- 0.8 on 2022-10-07 and -0.5 +- 0.35 on 2022-12-19, and the latter carries most weight. The mean over nights is +1.2 +- 0.6 there and +2.2 +- 0.4 here. So the vector may be in both samples on some nights.
3. **High winds do not explain it.** Adding the nights' own ERA5 winds at 10, 14, 16, 18 or 19 km to the 4 km wind raises the gain from 204 to at most 275; the vector raises it to 718.

## Found in this check, not in the review
**The wind hour on two nights does not follow the registered rule.** The rule is "the full hour nearest the median time of the candidate passes". For 2022-06-10 and 06-17 the code gets 09:59:59.999987, and the file name keeps only the hour, so 09 UT was used instead of 10 UT. The registration's table lists 09 for both nights, so the run did what the table says; table and code share the rounding error. The 10 UT profile is not on disk. With the mean of the 09 and 11 UT profiles on both nights, m = +0.155, G = 182.8, and 5 of the 14,833 exchanges (0.03%) reach G. The rule's 1% is far away, so the verdict would not have changed.

## The constant vector in the first Starlink 2022 sample (seen data)
Done after the review, on the rehearsal's result file (401 sections, 122 passes, 11 nights, eight of them with at least 8 sections). The fit and its
reading were written down before the file was opened: the vector "recurs" if its east part is above zero by more than 2 standard errors both pooled
over sections and as a mean over nights.

| East part of the vector [1e-6 arcsec/Hz at 20 Hz] | New sample | First 2022 sample | Confirmation sample |
|---|---|---|---|
| Pooled over sections | +2.08 +- 0.21 | +0.49 +- 0.19 | +0.19 +- 0.24 |
| Mean over nights, night scatter included | +2.23 +- 0.42 | +0.67 +- 0.29 | +1.17 +- 0.58 |
| North part, pooled | +0.15 +- 0.32 | +0.74 +- 0.33 | +0.05 +- 0.30 |
| m of the own wind alongside | +0.187 +- 0.034 | +0.205 +- 0.049 | +0.208 +- 0.040 |

- **By the rule written beforehand it recurs, but barely.** 2.5 and 2.3 standard errors; in 1 of 400 trials with random signs per pass the gain of the
  vector (72, both parts together) is as large.
- **One night carries it.** Only 2022-10-14 (103 sections) is above zero by itself (+0.98 +- 0.27). Without it the values are +0.21 +- 0.27 and
  +0.56 +- 0.37, compatible with zero.
- **It is not a constant.** It is about a quarter of the size in the new sample, and here the north part is as large as the east part.
- **The wind-following part is stable:** with the vector fitted alongside, m is +0.19 to +0.21 in all three samples.
