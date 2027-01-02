ready after the changes below

Third referee report: claim 5 in `docs/draft_slow_satellites.md` (commit f6b0905), 2027-01-02. My scripts and logs are in `report3/work/`. `repo` was not changed and nothing was downloaded.

Claim 5 is coded correctly, and its false alarm rate is right when the sign of the wind plays no role. **But it can be passed without swept air, far more often than the draft's 4%.** This happens if the part of the wobble shared by all objects is somewhat larger on nights with easterly wind at 10 km, which are mostly summer nights. A small change to the test closes most of this gap and also makes the test stronger (finding 1). Findings 1 to 3 must be settled before registration, finding 4 should be, and the rest are small.

"44 / 83" below means 44 and 83 usable slow streaks, as in the draft. Entries are % of simulated tests.

# Findings

## 1. All four claims can pass without swept air in up to 58% of cases (must change)

**Why.** Claim 5 compares the nights' true wind signs with random ones. Reversal is therefore not a neutral label: anything that differs between west-wind and east-wind nights counts too.
- The 10 km wind comes from the east on 10 of the 39 nights. Seven of these are between 10 June and 5 August.
- After removal of the other terms, the sign term correlates at -0.48 with the sign of the east-west wind (slow group).
- Few nights carry the test: about 11 effective nights. 2023-07-22 alone has 21% of the weight, 2022-04-05 another 13%.
- The satellites' preferred direction matters less. 85% of the slow ones move east, but so do 93% of the Starlink passes, so most of it cancels (correlation -0.10).

**Evidence.** I used the draft's own `statistics` and `verdicts`, its brightness, losses and noise, and 600 tests per entry (`t9.py`, error at most 2 points). Shares are fractions of the mean Starlink power; the rest is a detector pattern.

| Truth without swept air | Claims 1, 3, 4 | Draft: all four | With the change below: all four |
|---|---|---|---|
| 25% shake along the 10 km wind + 10% shared, only on east-wind nights | 84 / 100 | **14 / 32** | 3 / 6 |
| The same with 25% shared | 63 / 98 | **17 / 58** | 4 / 13 |
| 25% shake along the surface wind + 10% shared, only on east-wind nights | 37 / 74 | **10 / 24** | 2 / 3 |
| 25% shake along the 10 km wind + 10% shared, only June to September | 81 / 100 | **7 / 17** | 4 / 6 |
| The same with 25% shared | 62 / 99 | **10 / 32** | 3 / 9 |
| 25% shake along the 10 km wind + up to 25% shared, random by night | 24 / 63 | 0.3 / 1 | 0.3 / 1 |

**How plausible.** These mixtures need three ingredients at once: a detector pattern, shaking along the wind, and a shared part that depends on season or weather. The third is ordinary; dome air and air near the ground may well differ between summer and winter. An extra 10% would change a night's level by only about 0.04 dex. The Starlink levels of the two kinds of night differ by 0.03 dex (medians), so they do not decide it.

**Certainty.** High that the rule can be passed this way. Unknown whether ZTF behaves so.

**Change to the code** (`scripts/ztf_slow_test.py`; exact lines in `work/proposed.diff`, without its `ROOT` line, which only serves my copy):
1. `Setup.shake` gets a third column: the same mixture formula, with a shared part that is 1 when the 10 km wind has an easterly component and 0 otherwise.
2. Claim 5 uses **all kept streaks, slow and control**, with one more removed column for the group. The control streaks are downloaded anyway, and the group column absorbs a constant difference between old satellites and Starlink.

| Truth | Draft: all four | With the change: all four |
|---|---|---|
| Swept, 10 km, ERA5 wrong | 40 / 73 | **49 / 85** |
| Swept, HV-5/7, L0 8 m, ERA5 wrong | 25 / 43 | **42 / 68** |
| Swept, 14 km | 9 / 39 | 9 / 42 |
| Swept, 10 km, a quarter shared, ERA5 wrong | 4 / 10 | 6 / **20** |
| Pattern alone | 0.2 / 0 | 0 / 0 |
| Pattern + 50% shake along the surface wind | 0.5 / 3 | 0.3 / 2 |
| Pattern + 50% shake along the 10 km wind | 1 / 2 | 1 / 1 |
| Pattern + 25% shake along the 10 km wind, power ~ wind | 3 / 4 | 2 / 2 |

- Both parts are needed. The control streaks alone raise the power but leave the gap open (28% for claim 5 in the first mixture at 83 streaks). The third column alone closes it but costs power (71 to 60% for swept air at 10 km).
- Removing an offset for every night instead is no better: 32 / 81% power and 14% false passes in that mixture (`t8.py`).

**Change to the text:**
- *Claim 5 under "Statistics":* "y of all kept streaks, slow and control, against half the difference ..., after removing an offset for each group, the power law in the speed, the mean of the two predictions, the shape of shaking along the 10 km wind and along the surface wind, and the shape of a shared part that is present only when the 10 km wind has an easterly component."
- *Power table:* rerun it, and add the east-wind and June-September rows.
- *First row of the outcomes, "Does not show":* add "that no mixture can imitate it: a shared part that is much stronger on east-wind nights, together with a detector pattern and shaking along the wind, still passes in up to about 13% of cases."

**If the code is not changed,** the sentence "No mixture without swept air that was tried passes all four in more than 4% of cases" and the words "Only here may the result be called air swept by the satellite" cannot stay.

## 2. "No shaking changes its power when the wind is reversed" is not true (must change)
It holds for a force that depends only on the wind's speed and axis, and for air moved by the wind alone. It does not hold for a telescope in a dome. Wind blowing into the open slit shakes the telescope and flushes the dome; the same wind from behind does not.

**This did not open a new gap in the cases I tried.** I simulated 24 kinds of shake that depend on whether the wind blows into the slit or from behind it, with the surface and the 10 km wind:
- equal in all directions, along the wind, in elevation and in azimuth, at 25% and partly 50% (`t2.py`, `t4.py`; 400 tests each);
- all four claims pass in at most 3%. Dome air flushed by head or tail wind: 0% (`t3.py`).

**Certainty:** high for the physics, high for these cases.

**Change** (section "Claims"): "But shaking that depends only on the wind's speed and axis, and air that only the wind moves, keep their power when the wind is reversed. Shaking that depends on whether the wind blows into the dome's slit does not; in simulations it passes all claims in at most 3% of cases. The test also assumes that nights with easterly and westerly wind do not differ in another way."

## 3. The draft relies on a limit that the project has withdrawn (must change)
The power section says that earlier results "put shake and dome air at no more than about a fifth of the power (`docs/ztf_record.md`)". Line 158 of that file says so, but line 226 marks this limit **withdrawn** after review 4. The restated result is:
- no common motion found in 8 exposures, with a sensitivity of about 0.25 to 0.3 of the frequency-weighted power;
- little said about motion below 15 Hz, nothing about motion along the north-south axis only.

So the rows with 25% shake are not excluded by earlier data. The other half of the sentence, no rise with the wind, agrees with line 85 (+0.11 +- 0.17 within nights).

**Certainty:** high (read in the record).

**Change:** "earlier results find no rise of the wobble with the outside wind, and no motion common to two satellites; that test would have seen a common share of about 0.25 to 0.3, but not motion along the north-south axis only. The rows with 25% are therefore not excluded."

## 4. The comparison of seven variants is not documented (should change)
- **Not misleading.** It used simulations only, no measured wobble, so it cannot have raised the false alarm rate.
- **"Up to a third" is right.** My rerun of their `ex.py` (250 tests per entry) gives at most 30% at p <= 0.01 for the variants without shaking terms.
- **No log exists**, neither in `docs/slow_satellites/` nor in `data/work/test/sign/`.
- **A favourable choice of truths.** The removed shaking terms have exactly the shape of the truths they were tested on. I tried truths that do not match: real wind off by 5 m/s, power as the 4th power of the wind, other airmass laws, evening or morning only, and other speed laws of the pattern. All four claims pass in at most 2%, so the choice holds.
- **The stronger variant was not among the seven:** all of them use only the slow streaks (finding 1).

**Change:** store the log of `ex.py`, including the variant of finding 1, and cite it.

## 5. Small points
1. **"No row exceeds 4%"** depends on the random numbers. The stored table has 3.8% at most; an earlier run of the same table (`data/work/test/sign/power.log`) has 4.8% for 50% shake along the surface wind. *Change:* "about 5%".
2. **Bold row of the outcomes.** "With about 80 streaks" is followed by ranges that mix 44 and 83 streaks: "5 to 35%" and "28 to 56%" are the values at 83 and at 44 streaks. At 44 streaks the first figure would be 2 to 12%, not 0 to 1%. *Change:* give both numbers for all three: "(44 / 83 streaks: 2 to 12 / 0%; 14 km 35 / 5%; a quarter shared 56 / 28%)".
3. **Averaging.** The prediction for claims 3 to 5 averages the two outer scales in the logarithm, while the comment in `Setup` says "mean power". The effect is about 0.004 dex. *Change:* the comment only.
4. **Header of `testpower.py`** still says "the four claims". *Change:* five.

# Answers to the five questions
1. **Code:** correct.
2. **Validity:** the direction of the one-sided test is right, and false alarms are about 1% at p <= 0.01 and 5 to 8% at p <= 0.05 for a pattern alone. The null is narrower than the text says: it also assumes that east-wind and west-wind nights are alike (finding 1).
3. **Physical statement:** not true in general (finding 2). The damaging rival is not the slit but a shared part that differs between east-wind and west-wind nights (finding 1).
4. **Variants:** not misleading, but undocumented; a clearly stronger version exists (findings 1 and 4).
5. **Tables and rules:** the rules match the code, and all 22 rows of the power table match the log. Not shown or wrong: the statement on reversal, the "fifth", and "no mixture above 4%" as soon as the nights differ by wind direction.

# Checked
- **Predictions for true and reversed wind:** 24 passes recomputed with my own geometry and reference medians. They agree to rounding once the averaging of 5.3 is copied.
- **Shake terms:** all passes, equal to rounding.
- **Gain, slope and p-value:** six simulated data sets, by an ordinary least-squares fit with and without the sign term. Gain and slope agree to all printed digits, p within its random error.
- **Signs:** the listed motion agrees with the sky positions for all 211 passes. A tail wind lowers the predicted power, as it should.
- **Other rivals, all four claims in at most 2%, or 3% where marked:** pattern depending on the satellite's direction of motion (3%); wobble not scaling with airmass; shake growing or falling with elevation, or confined to evening or morning. A shared part that depends on the pointing azimuth, together with shake along the wind, gives up to 5%, and up to 8% if the shake also depends on the slit.
- **Claim 5 with control satellites 0.15 dex above or below Starlink:** false alarms stay at 0 to 2% with the group column.
- **`proposed.diff`:** run as a patched copy; the new column equals my own calculation, and the other terms are unchanged.
- **Decision rules, `verdicts`, `report`:** read against the text; they agree, including "void".

# Not checked
- The new checks for `--lost` and for a saved file from another list: read only, no fault seen, not run.
- Claims 1 to 4, the sample, the measurement and the feasibility note, beyond what claim 5 needs.
- ERA5 itself. I took the sign convention (u towards the east) from the prevailing west wind.
- Whether the shared part really differs between summer and winter or with wind direction. The Starlink data on disk might show it; I did not try.
- The pointing of 355 of the 1,879 Starlink quadrants was not found in the image list. They were treated as neutral in the slit and azimuth simulations.
- My rates for the changed test come from 400 to 600 tests per entry with 1,000 random draws each, not from the draft's `testpower.py`. The final table must come from that script.
