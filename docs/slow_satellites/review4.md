ready after the changes below

Fourth referee report on `docs/draft_slow_satellites.md` (commit 065bce4), 2027-01-02. Scripts and logs are in `report4/work/`. `repo` was not changed and nothing was downloaded.

The new claim 5 is coded correctly and the chain runs through to a stored verdict. **One number in the decisive row of the outcome table is too favourable:** the third reviewer's own mixture still passes all four claims in up to 12% of cases, not 6% (finding 1). Claim 5 also gives too many false alarms if the control satellites follow another speed law (finding 2).

- Finding 1 must be settled before registration.
- Finding 2 needs a decision by the owner.
- Finding 3 should be done, because the test runs once.
- The rest is small.

"44 / 83" means about 44 and 83 usable slow streaks, as in the draft. Entries are % of simulated tests.

# Findings

## 1. "6%" and "about 40% and 100%" understate the third reviewer's case (must change; text)

**What is wrong.** The draft says the reviewer's 10% and 25% (averages over all nights) mean about 40% and 100% on east-wind nights. That conversion is right: 25.2% of the Starlink quadrants have easterly wind, which gives 40% and 99%. But the mixtures are not the same:
- The reviewer's shares add up to 1, so the detector pattern falls to 0.65 and 0.50.
- `testpower.py` leaves the pattern at 0.75 and adds the shared part on top.

At "100%" the shared part is therefore weaker relative to the rest than in the reviewer's case. The draft's row doubles the wobble on east-wind nights; the reviewer's raises it 2.3 times.

**Evidence** (`work/h2.py`; the draft's own `sim` and `statistics`, 600 tests per entry, error at most 1.4 points):

| Truth without swept air (all with 25% shake along the 10 km wind) | Claims 1, 3, 4 | All four |
|---|---|---|
| Draft's row, +100% on east-wind nights | 78 / 99 | 4 / 4 (draft: 4 / 6) |
| Reviewer's 10%, pattern 0.65 | 81 / 100 | 3 / 5 |
| **Reviewer's 25%, pattern 0.50** | 66 / 99 | **7 / 12** |

The third reviewer gave 4 / 13 for the last mixture, so the two reports agree.

**How much it matters.** This mixture would raise the level of east-wind nights by 0.37 in log10. The draft's measured difference, which I reproduced, is +0.04 +- 0.10. The case is therefore unlikely, but the draft should not say 6%.

**Certainty:** high.

**Change** (alters the wording of an outcome, not a decision rule or the code):
- *Outcome table, first row:* "... and in 6% if shared motion doubles the wobble on all nights with easterly wind, **and in 12% if it raises it 2.3 times**."
- *First bullet under the power table:* the same addition after "the highest row has 6%".
- *Third-review section:* "... they mean about 40% and 100%. **In the reviewer's mixtures the detector pattern is also smaller (0.65 and 0.50 instead of 0.75); with that, all four claims pass in 3 / 5% and 7 / 12%.**"
- *Better still:* add the second mixture as a row of `testpower.py`.

## 2. Claim 5 gives too many false alarms if the control satellites follow another speed law (owner must decide)

**What is wrong.** All streaks share one power law in the speed; only the offset is separate for each group. The control group exists because old satellites may differ from Starlink. A different level or scatter is harmless, but a different dependence on speed leaks into the sign term.

**Evidence, claim 5 alone** (`work/d.py`, `work/d2.py`; truth is a detector pattern, 1,000 tests per entry). Nominal is 1%:

| Control group | Now | With its own speed law |
|---|---|---|
| Same as the slow group | 1.3 / 0.7 | 1.2 / 0.8 |
| Level +0.3 or -0.3 dex | 0.8 to 1.1 | 0.6 to 0.9 |
| Scatter 0.05 or 0.5 | 0.5 to 1.4 | 0.6 to 1.2 |
| Extra night scatter 0.25 | 1.2 / 1.6 | 1.2 / 1.6 |
| Power one exponent steeper | 0.4 / 0.2 | 0.7 / 0.6 |
| **Power independent of speed** | **1.9 / 2.6** | 1.4 / 0.9 |
| **Power falling with speed** | **3.5 / 3.5** | 1.0 / 1.0 |

**Evidence, all four claims** (`work/h2.py`, 600 tests per entry, both versions on the same data):

| Truth | Now | With its own speed law |
|---|---|---|
| Pattern; control independent of speed | 0.2 / 0 | 0 / 0 |
| Pattern + 25% shake along the 10 km wind; control independent of speed | 2 / 2 | 1 / 0.3 |
| The same, +40% shared on east-wind nights | **4 / 8** | 2 / 3 |
| The same, +100% shared on east-wind nights | **6 / 13** | 3 / 7 |
| Swept, 10 km, ERA5 wrong | 57 / 83 | 54 / 81 |
| Swept, HV-5/7, outer scale 8 m, ERA5 wrong | 39 / 71 | 35 / 68 |
| Swept, 14 km | 10 / 39 | 8 / 31 |

**Certainty:** high for the effect. Whether old satellites really behave so is unknown.

**Recommended change** (alters claim 5, so the owner must decide again): one more removed column, `~slow * S.lrate`, in `statistics`. The exact line is in `work/proposed.diff`.
- It costs 2 to 4 points of power, and up to 8 for air at 14 km.
- It does not cure finding 1: the reviewer's 25% mixture stays at 7 / 11.
- *Text under "Statistics":* "an offset **and a power law in the speed** for each group".
- The power table and `sign_variants.log` must then be run again.

**If the owner keeps the present form** (alters text only), add to "Two things limit claim 5": "If the control satellites follow another speed law than the slow ones, false alarms of claim 5 rise from 1% to as much as 4%. Together with a detector pattern, shaking along the wind and a shared part on east-wind nights, all four claims then pass in up to 13% of cases."

## 3. `test` accepts wrong or broken measurements without a word (should change; robustness only)

`measure` checks that the saved file belongs to the list; `test` does not. I tried both cases on invented measurements:
- **Rows shifted by one place.** The test ran to the end, turned claims 3, 4 and 5 from "confirmed" to "not shown" and stored that as the one result.
- **One error value that is not a number.** Claims 3, 4 and 5 came out "undecided" with p = 1e-05, because no random draw compares as larger. The result was stored, so the test was used up.

Neither should occur in a normal run. I found no way for `measure` to produce such a value in a kept streak.

**Certainty:** high (both run).

**Change:** two assertions before `statistics`, in `work/proposed.diff`. A correct file still passes, and both faults stop before a result is written. The identity check must not compare all columns, because the fit overwrites `angle` and `bins`; my first version made that mistake.

## 4. The rule for lost images does not cover an image that always returns a server error (should change)

A 404 or a wrong size is counted, and the supervisor halts after two failures as the draft says. An HTTP 503 is not counted. It stops the run at that image, and every later run stops there again. With a fake archive, 7 of 12 images arrived and the 4 after the faulty one were never requested. An image that fails only with network errors is never counted either.

**Certainty:** high for the behaviour. Whether IRSA does this for a single file for long is unknown.

**Change** (alters the rule for lost images, so the owner must decide): "An image that on two different days still gives a server or network error, while other images load, is treated in the same way." To fetch the rest, that line is taken out of a copy of the candidate list by hand. No code change is needed.

## 5. Ambiguities in the rules (small)

1. **Slope of claim 4.** "Each: confirmed with a positive slope" does not say which slope. The code uses the slope of claim 3, since the true winds are the same. *Change (text only):* "claim 4 uses the slope of claim 3".
2. **Bold row, number of streaks.** It says what the row means "with about 80 streaks" and gives figures for 44, but the test may end with 60. Two readers could then differ on whether the result counts against swept air at 6 to 10 km. *Change (alters the wording of an outcome):* "With fewer than 65 usable slow streaks it is not counted against any of them."
3. **`--out` and `--list`.** "Once" is enforced per output folder, and `--list` skips the checksums. *Change (text only):* name the exact command in the registration, without `--list`.

I found no other combination of results that leads to two rows. "Undecided" counts as not confirmed, and "void" comes first in both text and code.

## 6. Weight of single nights is out of date (small; text only)

"About 11 effective nights, 2023-07-22 with a fifth of the weight" describes the earlier version with slow streaks only. With all streaks it is about 12 / 14 effective nights, and that night has 9 / 17% (`work/w.py`, medians of 300 draws, equal weights per streak).

**Change:** "about 12 to 14 effective nights, 2023-07-22 with up to a sixth of the weight".

# Answers to the four questions

1. **Claim 5:** coded correctly. False alarms are nominal for another level or scatter of the control group, but not for another speed law (finding 2).
2. **Simulations:** they do what the text says, except that the east-wind rows are not the third reviewer's mixtures (finding 1). All 27 rows of the power table match the log. The conversion from averages to shares on east-wind nights is right.
3. **Run:** no fault that spoils a normal run. Findings 3 and 4 cover abnormal ones.
4. **Rules:** three small ambiguities (finding 5) and the gap for lost images (finding 4).

# Checked

- **Third column of `Setup.shake`:** recomputed from the winds and passes with my own code; largest difference 2e-16.
- **Gain, slope and p of claim 5:** five simulated data sets by ordinary least squares with and without the sign term. Gain and slope agree to all printed digits, p within its random error. This covers all kept streaks, group offset, weights and reversal per night.
- **Stored predictions:** `setups.pkl` equals a fresh `Setup` exactly.
- **`signvariants.py`:** read; three truths rerun with new seeds for three versions (300 tests per entry). All entries agree with the log within 2 standard errors. "Lowest worst case" and "nearly the highest power" hold.
- **Sentences of the draft:** "22 to 100%" and "9 to 86%", the ranges in the bold row, 10 of 39 nights with easterly wind, and +0.04 +- 0.10 all agree with the logs or my own calculation.
- **Lists:** 211 different images and pass names, checksums right, public and private lists agree.
- **Download:** supervisor and fetch script run in a private copy with a fake archive and shortened waits: a 404, a wrong size, a single 503, clearing by hand on the second day. All behave as the draft says. All 211 names are read back correctly from the log.
- **Image format:** all 2,362 rehearsal images have the size that the script demands. In 394 of them I found the expected header entries and no undefined pixels.
- **`measure`:** seven rehearsal streaks, with one image missing, one flagged and one with undefined pixels added. The missing one is an error and blocks `test`; declared lost, it is accepted; a repeat leaves the others unchanged. Scattered undefined pixels (0.02%) made that streak "too short or dark", so it was lost, not measured wrongly (one case).
- **`test`:** run in full on invented measurements of the 211 passes (45 s). The result is written before it is printed, and a second run is refused.
- **Edge cases of the statistics:** one streak per night, no or one control streak, 10 control streaks on 5 nights, control streaks without scatter, no east-wind night, too few nights, infinite error. All give a sensible verdict or "void". With no slow streaks, or with every streak at the floor, the script stops before writing a result.
- **`proposed.diff`:** applies cleanly and was run on the full chain.

# Not checked

- Claims 1 to 4 and the measurement beyond the runs above; sample, ERA5 and feasibility note.
- The real archive. Nothing was requested.
- The full `testpower.py` and `signvariants.py` runs were not repeated. My rates come from 600 to 1,000 tests per entry.
- The third reviewer's code was not available. I rebuilt the mixtures from the description in `review3.md`.
- Whether the speed law of old satellites differs from that of Starlink.
- The 65 streaks in finding 5 are the middle between the two simulated cases, not a simulated limit.
