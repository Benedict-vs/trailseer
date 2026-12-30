**May it be merged: yes.** I found no error that changes a result. Findings 1 to 3 deserve a few lines each, before or after the merge.

Checked: 657a0b6..c786261, 2026-12-30, about 7 minutes. Scripts: `report/scripts/`.

## Findings, by weight
**1. A very short or missing streak returns noise as valid centres, without an error** (`src/trailseer/streakfit.py:421-433`).
If less than about 10% of the line is lit, the threshold in `quality.lit_window` is itself noise and the whole line counts as lit. On simulated 1000 px lines with 0, 40, 60 and 80 px lit, `extract` returned 725-803 dark bins as finite centres. With 100 px it stopped with an error; from 130 px on it was right. A streak with a peak of 5 times the noise (340 px lit) also brought 499 dark bins. The rerun is not affected: its analysed sections have peaks of at least 27 times the noise. *Sure: high; one image per case.*
*Change:* stop with an error if the median peak in the window is below about 10 times the noise; add a test without light.

**2. A break in the light costs everything beyond it** (same function).
Only the longest lit run is kept: a dark gap of 60 px in a fully lit 1000 px streak left 537 lit bins. The wind chain loses nothing, since `pipeline.py:54` applies the same rule afterwards; direct users of `extract` do. *Sure: high.*
*Change:* say so in the docstring and in the spec under "Deep, short dips".

**3. Parts of the review are missing** (`docs/spec_own_bins_validation.md`, "Independent review and corrections"). *Sure: high.*
- Its finding 7: at 45 degrees the new fit responds more strongly than the frozen one above 45 Hz. The spec calls the frozen gains "nearly the same", `docs/ztf_record.md` (last section) says "same response".
- Its finding 1: in the faintest quarter of the sections (24-40 times the noise) there is no gain in noise at 5-15 Hz (1.01).
- Its findings 8 and 10: V1 is also met without the exempted bins; one lost quadrant was usable with the frozen fit.

*Change:* one line each.

**4. Outdated bullets** (same file, end of "Result of the exploratory rerun").
The new numbers "replace the ones above", but the comparison with the frozen fit (common sections, white level, "36 and 18 more quadrants") exists for the first rerun only. *Sure: high. Change:* say so, or recompute.

**5. Small points**
- `scripts/ztf_wind_sign_ownbins.py`, `extract`, discards `info`, so `at_limit` never reaches the wind chain. Say so.
- "The validation had always given the fit the lit part": not for the walk-through quadrant of V6b (`scripts/ztf_own_bins_validation.py`, `job_machine`).
- `README.md` gives the 4-11% without the brightness limit.
- The new test does not check the centres; `at_limit` and `sig_mu` have no test.
- "The centres of four sections checked are identical" has no log. It is plausible, since the new line changes only `N`.

## Checked and right
- **Window:** margin and bin edges match the validation. Streaks of 130 and 200 px, and of 340 px at either image edge, lose only end bins (rms error 0.02 px). Stars on the dark part do no harm.
- **Bins outside:** the chain cuts by position, so the shorter output is safe. Missing bins inside the window are filled as before (at most 0.9% of a window).
- **`_solve_rest`, `at_limit`:** the new errors agree with the separate solution; in 8 simulated fits every returned bin at a stretch limit was marked.
- **Rerun:** it used this `streakfit.py`, and the committed logs equal the `run.log` files. All rows of the table agree with the logs or my recomputation, as do the counts of identical sections, the lit shares and the faintest sections (27 and 28).
- **Tests:** the four in `tests/test_streakfit.py` pass.

## Not checked
The other 9 tests, the frozen fit on my simulated cases, mode "lin", the cause of the "star control" losses, and the review's own numbers beyond comparing them with the text and the round-2 log.
