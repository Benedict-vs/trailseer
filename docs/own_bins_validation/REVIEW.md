# Review of the own-bins streak fit and its validation

Reviewer: an independent AI reviewer with fresh context. 2026-12-29, about 21 minutes, at most 8 processes. Repository at 657a0b6.

## Verdict
Yes, this may be merged: I found no error in the fit that changes a result, and the second validation was fixed before it was run and reproduces from the stored files. It can be recommended for new analyses of streaks like the validated ones (peak at least about 24 times the pixel noise, steady brightness), but the text must first state three limits it leaves out: more noise than the frozen fit on faint streaks, bins dropped where the light falls below 5% of the median, and wrong centres under bright stars that are returned without a mark.

## Findings, by weight

### 1. On faint streaks the own-bins fit is noisier than the frozen fit (missing test; affects the recommendation)
- **Claimed:** noise at equal response is 4-11% lower on real images and lower still on simulated streaks; recommended for new analyses without a brightness limit.
- **Found:** on a simulated straight streak with a peak of 80 DN on a sky of 1375 DN (peak 5 times the pixel noise), the scatter of the centres is **8.7 ± 1.2% larger** than the frozen fit's (rms; 11.9 ± 1.7% by the median deviation). It is larger in all 7 seeds. At 160 DN (10 times) the two are equal: ratio 0.99 ± 0.02, 4 seeds.
- The validation cannot show this. Its 65 sections have peaks of 24 to 565 times the pixel noise. In the faintest quarter (24-40) the median noise ratio at 5-15 Hz is already 1.01.
- **Scripts:** `r8_faint.py`, `r9_snr.py`.
- **Change:** state the validated brightness range. Do not use the fit below about 10 times the pixel noise without a test there.
- **How sure:** high that the effect exists in my simulation, which has one angle and one profile. I did not look for the cause.

### 2. Under bright stars, wrong centres are returned as valid (weakness of the fit; the frozen fit shares it)
- **Claimed:** bins that did not converge, or have no light, are returned as missing. The text does not say that a bin whose stretch ran into its limit (0.5 or 2.0) is returned as a normal centre. Only the count `info["held"]` shows it.
- **Found** on the 19 sections of 2026-12-28 (59,820 bins, x1), where the real frozen fits are stored:

| Bins | Own-bins | Frozen |
|---|---|---|
| Centre wrong by more than 0.5 px | 573 | 971 |
| of these, chi2 below 10 times the median (no sign of trouble) | 159 | 132 |
| the same, for errors above 1 px | 54 | 67 |

- So the own-bins fit is wrong less often. Wrong **without a sign** is about as frequent in both fits.
- 213 bins came back with a parameter at its limit, 212 of them the stretch. **186 of the 213 (87%) are wrong by more than 0.5 px**, against 0.7% of the other bins.
- **Consequence in one section** (round 2, `case_A_62`): a star spoils more than a dozen neighbouring bins, most of them at the limit. The 31-bin running median of the outlier rule is then itself pulled off by 0.45 px. The noise at 15-45 Hz is 2.05 times the frozen fit's; the smoothed profile has 1.03 there.
- **Scripts:** `r5_bins.py` with `r5_sum.py`, `r11_case62.py` (its label "smooth" means the Gaussian first pass there).
- **Change:** return the held state per bin and document it. **Do not simply return these bins as missing:** I tried that on 14 sections (`r13_heldnan.py`). It changes the median noise by about 1%, makes `case_A_62` worse (2.42) and another section 1.6 times noisier.
- **How sure:** high.

### 3. The medians hide sections in which the new fit is clearly worse (incomplete reporting)
- **Claimed:** 0.96 / 0.94 / 0.91 / 0.89 of the frozen fit's noise on real images.
- **Found:** the medians are right. At 15-45 Hz, 26% of the 65 sections have more noise than with the frozen fit, 5 have more than 1.2 times as much, and the worst has 2.05 times. In the other direction 7 sections are below 0.8, some by a factor of 100, because the frozen fit fails on a star there. The average over sections therefore favours the new fit more than the median does.
- **Scripts:** `r9_snr.py`, `r10_tail.py`.
- **Change:** add the spread and the worst sections to the RESULT.
- **How sure:** high.

### 4. Bins below 5% of the median light are dropped although they can be measured (missing test)
- **Claimed:** such a bin "holds no streak: it has no centre".
- **Found:** on a simulated streak of 2200 DN with short dips to 70 DN (3%), the own-bins fit returns 126 of 639 bins as missing. The frozen fit places them with an rms error of 0.28 px, 72% of them within 0.3 px.
- The injected streaks of Test A have constant brightness, so Test A cannot show this. Slower brightness changes by a factor of 10 or 33 cost no bins.
- In the validation sections the rule does no harm: where the own-bins fit gives nothing, the frozen centre is off by 1.8 px in the median.
- **Scripts:** `r3_stress.py fade` (also `tumble`, `tumble5`), `r5_sum.py`.
- **Change:** say that streaks with deep, short dips (tumbling or flashing satellites) are not covered, or set the limit by signal-to-noise instead of a share of the median.
- **How sure:** high for the behaviour (one image); I do not know how often real streaks do this.

### 5. The noise-free test V2 is close to circular (overstated)
- **Claimed:** "response without noise 1.0000-1.0017" as evidence for the response.
- **Found:** the truth is the shift averaged over the bin's own pixels, with the same pixel-to-bin rule as the fit. Any reasonable fit passes: the plain Gaussian first pass gives 1.0002 / 1.0008 / 1.0009 at 15-45 / 45-90 / 90-150 Hz on 11 of the sections.
- Against the bin truth, the series the spectrum assumes, the same noise-free own-bins fits give **0.996 / 0.985 / 0.963** at 45-90 / 90-150 / 150-300 Hz.
- V2 does show that the solver and profile add no error of their own. It does not test the pixel-to-bin rule. V3 does not either, because the frozen fit uses the same rule.
- **Script:** `r7_circular.py`.
- **Change:** say what V2 tests and give the bin-truth numbers next to it.
- **How sure:** high.

### 6. The absolute gains are missing from the RESULT text (incomplete reporting)
- **Claimed:** "The absolute gains are reported." They are in the log only.
- **Found:** Test A gives 0.972 ± 0.009 at 45-90 Hz and 0.981 ± 0.007 at 90-150 Hz. Test B, averaged over the angles, gives 1.03-1.05 in every band, 6 or more standard errors above 1. The frozen fit is similar; `spec_fit_validation.md` already names 2-5% for Test B.
- **Scripts:** `r1_tables.py`, `r12_misc.py`.
- **Change:** one line in the RESULT.
- **How sure:** high.

### 7. V3 is met on the median only, at 45 degrees and 90-150 Hz (narrow pass)
- **Claimed:** gain minus frozen between -0.006 and +0.018, SD at most 0.014.
- **Found:** correct, and the median was the fixed criterion. The mean difference in that entry is **+0.036 ± 0.011**, above the limit of 0.03. The SD is stable: with 200 other bootstrap seeds it is 0.0139 in the median and above 0.015 in 1% of them.
- **Script:** `r1_tables.py`.
- **Change:** mention it. At 45 degrees the new fit responds 2-4% more strongly than the frozen one above 45 Hz.
- **How sure:** high for the number. Which of the two fits is nearer the truth there is open.

### 8. What the changes between the rounds did
- **V1, exemption of bins with fewer than 10 usable pixels:** the fit's own star mask decides which bins are exempt, so a wrong mask could excuse itself. It did not matter: without the exemption V1 is also met (mean 0.172%, worst 1.37%), and by the text's own numbers the two failed sections of round 1 still fail with it.
- **V3, 32 streaks instead of 20:** needed for the precision, and stated.
- **V8, smooth injected profile:** V8 went from missed (1.14) to met (1.01) through the change of the test, not of the fit. The text gives the reason in the correction, but the RESULT should repeat it. The reason is sound: a profile averaged over pixels cannot be that rough. V4 became less favourable in round 2, not more.
- **Script:** `r1_tables.py`. **How sure:** high for V1 and V3. For V8 I rely on the author's comparison on 24 sections and did not repeat it.

### 9. "Held-out nights, never used in development" is too strong (wording)
- **Found:** no quadrant and no satellite pass of round 2 was used before; the lists are disjoint. The nights were used: 3 of the 19 sections that served as development data lie on held-out nights (20220413, 20220919, 20221219), and the second version was developed on round-1 sections from the same nights.
- The 67 sections come from seven nights, not eight: 20220422 has none.
- V6b was run on the 19 old sections and the walk-through quadrant. The RESULT row reads as if they were fresh.
- **Scripts:** `r1_tables.py`, `r12_misc.py`. **Change:** wording, also in the comment at `HELD_OUT`. **How sure:** high.

### 10. Rerun: a new kind of loss is not mentioned (omission)
- **Claimed:** no section is dropped at the alignment guard (11 and 8 before).
- **Found:** true. But 4 and 2 quadrants now drop out at "star control" with a ValueError, which happened in neither frozen run. I traced three; all say "trend not positive". One of them was usable with the frozen fit. My search over the other quadrants did not finish.
- **Scripts:** `r6_star.py`, `r6b_star.py`. **Change:** one sentence. It cannot move m noticeably (6 quadrants against 415 and 201 sections). **How sure:** high for the counts, partial for the cause.

### 11. "The result does not depend on the fit" (wording)
The two fits share the line, the Gaussian first pass, the pixel-to-bin rule and the outlier rule. The rerun shows that the result does not depend on the **profile and solver**. How sure: high.

### 12. Small error in the code
`_solve_rest` updates the parameters but not the normal matrix `N`, so `sig_mu` of those bins belongs to the earlier parameters. Of 84 such bins one is off by more than 20% (`r5_sum.py`). The spectra do not use `sig_mu`. Recompute `N` after that step.

## Checked and found right
- **Derivatives:** gradient and all second derivatives agree with numerical ones (relative differences up to 2e-6 and 2e-5, 99th percentile of the worst section; `r2_fit.py`). I also derived them by hand.
- **End states:** in 59,820 bins no returned bin sits at a saddle, and none is held at a limit that the gradient would leave.
- **Straight line and limits:** a bent streak (8 px), a jump of 4.5 px, a sharp profile (sigma 0.55 px), a crowded field and a bright flare lose no bins. On the bent streak the frozen fit puts 45 bins wrong by more than 0.5 px, the new fit none (`r3_stress.py`, one image each).
- **Dates:** criteria and section list were committed at 20:21:54. The run started at 20:21:58, the first test image is from 20:32:40 and the own-bins results from 21:01. The evaluated clone is at that commit, with the same fit and script as the pull request. These are local dates; I could not check when they were pushed.
- **Report:** V1, V3, V4, V6b and V8 recomputed with my own code agree with the log. The criteria for V1-V8 are coded as written.
- **Rerun table:** m, G, nights with the predicted sign, usable quadrants, common sections, white level and the second signal all reproduce (`r4_wind.py`, and the repository's `ztf_image_motion_axis.py`). Leaving out any one night, m stays between 0.13 and 0.20 (new nights) and 0.18 and 0.23 (confirmation sample).
- **Tests:** the three tests in `tests/test_streakfit.py` pass. pytest is not installed in that environment, so I called them directly.

## Not checked
The count over all 14,833 exchanges, the smoothed-profile fit itself, the "lin" and "area" modes, V8 with the old rough profile, and the round-1 development numbers.
