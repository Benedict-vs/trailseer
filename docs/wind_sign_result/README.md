# Output of the pre-registered wind-sign test

The three files are the output of `scripts/ztf_wind_sign_test.py new` as written on the university server, unedited
(`docs/prereg_wind_sign.md`, sections "Notes after the freeze" and "RESULT").

| File | Run | Images |
|---|---|---|
| `run0.log` | the registered test | as downloaded |
| `run1.log` | guard run | every pixel value changed by Gaussian noise of 1e-9 DN, seed 1 |
| `run2.log` | guard run | the same with seed 2 |

All three were started on 2026-12-28 at 20:34:34 UT at commit 5def4d8 and ended on 2026-12-29 between 09:33 and 09:42 UT.

Made after the result, with no weight in the verdict (`scripts/ztf_wind_sign_posthoc.py` on the result file of run 0):

| File | Content |
|---|---|
| `posthoc_swaps.log` | the statistic for every possible exchange of the nights' wind profiles; one night left out at a time |
| `posthoc_heights.log` | the 4 km and the 10 km prediction compared, night by night |
| `posthoc_dropped.log` | the error of the sections the chain dropped in the cross-spectrum step |
| `posthoc_donors.log` | each night's own prediction against the prediction from every other night's wind, with the angle between the winds |

The independent review of 2026-12-29 (post hoc):

| File | Content |
|---|---|
| `review.md` | the reviewer's report |
| `review_check.md` | how the review was made, which numbers were reproduced, where it goes too far, and the second signal in the first 2022 sample |
| `second_signal.md` | follow-up: what the second signal is (exploratory) |
