# Wind-signed link between wobble and brightness: pre-registration

**Status: FROZEN on 2026-12-25 by the commit that adds this sentence, before any image of the new nights was requested.**
Benedict approved the download of all quadrants and the layer height of 4 km on 2026-12-25. Winds for the new nights were
fetched before the freeze; they are an input of the prediction and of the power calculation below, not data of the test.

## What is tested
A frozen layer of air that drifts **across** a streak makes the streak's position (wobble $W$) and its brightness ($F$) correlated
with a quarter-period shift. The sign of that correlation is set by the direction of the drift, so by the wind:

- frame: $x$ along the streak in the direction of motion, $y$ the positive direction of the wobble;
- path of the line of sight through the layer: $\mathbf v_{\rm rel} = \omega z\,\hat x - \mathbf w$;
- prediction: $\mathrm{Im}\,\langle W^* F\rangle$ at $f > 0$ has the sign of the $y$ component of $\mathbf v_{\rm rel}$, which is the
  sign of minus the wind's cross-track component. Without cross-track wind it is zero (the wobble is odd in $\kappa_y$, the
  brightness even).

Formula: `trailseer.scintillation.streak_cross_psd` (derivation in its docstring). Wave optics reproduces sign and size to
about 15% (`scripts/sim_streak_crosswind.py`: simulated / predicted 1.02 ± 0.16, 0.83 ± 0.11, 0.97 ± 0.07 in three bands; the
sign flips with the drift; nothing without drift).

Star light, photon noise and telescope shake carry no wind sign. A positive result therefore shows that part of the wobble
and part of the flicker come from the same wind-carried air, and at which height the wind fits. It does **not** test whether
the satellite's sweep speed sets the spectrum.

## What the seen data show (exploratory, `scripts/ztf_wind_cross.py`, `data/ztf/wind_cross.log`)
Starlink 2022, 564 sections, 26 nights. Prediction: one layer at a fixed height with the ERA5 wind, strength from each section's
own net brightness power at 15–45 Hz. No fitted profile, no free amplitude. $m$ = measured / predicted, 10–70 Hz.

| Layer height above the telescope | $m$ (night bootstrap) | χ² gain |
|---|---|---|
| 2 km | +0.09 ± 0.01 | 205 |
| 4 km | +0.19 ± 0.03 | 234 |
| 6 km | +0.24 ± 0.04 | 185 |
| 10 km | +0.22 ± 0.09 | 92 |
| 14 km | +0.24 ± 0.22 | 22 |

- **Null:** the same sections with the wind profile of another night. For the 4 km layer the true winds give a gain of 264; 200
  night swaps give −10 ± 19, at most 43. None reaches the true value (6 km: 206 against at most 67; 10 km: 105 against 19).
- **Night by night (4 km):** 21 of 26 nights have the predicted sign (sign test p = 0.0025); mean +0.22 ± 0.03 with the scatter
  between nights (0.15) included.
- **Both samples show it.** They were fetched separately: the first Starlink 2022 sample (11 nights, 394 sections) gives
  +0.15 ± 0.05, the confirmation sample (15 nights, 170 sections) +0.27 ± 0.04.
- **Size:** the signal is only a fifth to a third of what one frozen layer carrying all of the flicker would give. Not explained.
- **Height:** on 2022-10-14 and 10-15 (185 sections) the winds at 4 km and at 10 km point differently; the data follow the
  4 km wind (+0.11 ± 0.04, +0.13 ± 0.04) and contradict the 10 km wind (−0.36 ± 0.07, −0.39 ± 0.11). Low-level winds therefore
  fit better than jet-level winds, mostly on these two nights. Heights of 2, 4 and 6 km are not told apart.
- **Checks of the sign conventions:** the direction of motion from the orbit agrees with the streak in the image (|cos| median
  1.0000, 1st percentile 0.998); the 81–82 Hz line has the predicted quadrature term (north–south minus east–west motion
  2.2e-5 arcsec²/Hz against 1.5e-5 from the powers; sign right in 76% of sections).
- **Not understood:** a small in-phase term (coherency +0.03, positive on 24 of 26 nights), which frozen air does not predict. It
  does not enter the test. The formal errors are too small by a factor of about 1.9, so no significance is taken from them.

The agent that proposed this observable found the same with its own code (`data/reviews/ideas_2026-12-25/`).

## New data
- **Nights:** the eight nights selected on 2026-12-12 for the amplitude confirmation and never fetched: 2022-04-24, 05-09, 06-10,
  06-17, 09-21, 10-06, 10-09, 12-22. They were chosen from 250 hPa winds and orbit geometry alone, before any image was seen, and
  for another purpose. No image of these nights is on disk and none of their passes is in any manifest (checked by
  `scripts/ztf_wind_sign_prepare.py candidates`).
- **Passes:** all 402 candidate Starlink passes listed for these nights on 2026-12-12 (`data/ztf/crossings_starlink_wind.csv`,
  the rows of `crossings_starlink_confirm.csv` that were not in the 16-night fetch).
- **Quadrants:** every quadrant the streak crosses (Benedict's decision of 2026-12-25).
- **Fetch:** `scripts/fetch_supervised.py`, one stream, tag `windsign`, with the fetch's usual rules.
- **Expected size**, from the two earlier fetches: 160 to 200 passes with a usable quadrant, 33 to 42 GB on disk, about 45 to
  55 GB transferred, 19 to 24 hours.

## Analysis, fixed
One script runs the whole chain, `scripts/ztf_wind_sign_test.py new`, at the commit that freezes this text. It is run once,
after the fetch has finished.

1. Quadrant analysis as for every earlier sample (`ztf_v2_rerun.quadrant`); only quadrants it calls usable.
2. Brightness series and the primary star control of `docs/spec_flicker_star_control.md`. A section is kept if its star term
   is at most 2.65e-6 /Hz (the value of the seen sample) and its net brightness power at 15–45 Hz is positive.
3. Cross-spectrum of wobble and brightness in time order, 0.2 s segments, at least three. Geometry from the orbit elements in
   the manifest, at the quadrant's mid-time.
4. Prediction: one frozen layer **4 km above the telescope**, outer scale 8 m, strength from the section's own net brightness
   power at 15–45 Hz. **One ERA5 profile per night**, at the full hour nearest the median time of the night's candidate passes:

   | Night | Hour (UT) | Wind at 4 km above the telescope (east, north) [m/s] | Wind at 10 km |
   |---|---|---|---|
   | 2022-04-24 | 12 | (+15.9, −13.7) | (+34.6, −7.2) |
   | 2022-05-09 | 11 | (+30.6, +2.9) | (+34.0, +12.8) |
   | 2022-06-10 | 09 | (−9.5, +1.8) | (−14.4, −9.4) |
   | 2022-06-17 | 09 | (+8.0, +14.8) | (+14.6, +32.2) |
   | 2022-09-21 | 12 | (+13.3, +20.2) | (+23.0, +30.1) |
   | 2022-10-06 | 12 | (−1.1, −7.5) | (+9.1, −18.9) |
   | 2022-10-09 | 12 | (−4.3, −3.4) | (+5.0, −7.0) |
   | 2022-12-22 | 02 | (+8.3, −13.1) | (+15.8, −24.8) |

   ERA5 on pressure levels from the Copernicus Climate Data Store, interpolated to the site, as for the confirmation sample
   (`scripts/ztf_wind_sign_prepare.py winds`).

5. Band 10–70 Hz in 5 Hz bins; bins on pixel-grid lines are left out as in all analyses.
6. Statistic: signed χ² gain $G$ of the prediction, with weights from the measured spectra. Null: 2000 swaps of the nights'
   wind profiles, no night left in place.

## Decision rule
- **Confirmed:** $m > 0$ and at most 1% of the night swaps reach $G$.
- **Not confirmed:** more than 5% reach it.
- Between the two: undecided.
- **Void:** fewer than 150 sections or fewer than 6 nights after all cuts; or the direction of motion from the orbit disagrees
  with the streak (median |cos| below 0.99); or the 81–82 Hz quadrature term, with the neighbouring bins subtracted, has the
  wrong sign by at least 2 SD. The script prints these checks before the statistic. The cause is then reported instead of a
  verdict.

Reported as well, without weight in the verdict: $m$ with its night bootstrap; the share of nights with the predicted sign; the
same for a layer at 10 km; the in-phase term.

## Rehearsal of the fixed chain on the seen samples
The chain has no access to the pass tables of earlier analyses, so it was run on each seen sample as if it were new
(`data/ztf/wind_sign_expl.log`, `wind_sign_conf.log`). For these nights only the passes' own hours of ERA5 are on disk, so the
cached hour nearest to the rule's hour was used.

| Seen sample | Sections, nights | $m$ at 4 km | $G$ | Night swaps reaching $G$ | Nights with the predicted sign |
|---|---|---|---|---|---|
| First Starlink 2022 sample (all quadrants) | 401, 11 | +0.156 ± 0.037 | 84 | 1 of 2000 | 9 of 11 |
| Confirmation sample (one quadrant per pass) | 190, 15 | +0.202 ± 0.046 | 133 | 0 of 2000 | 11 of 15 |

Both checks of the sign conventions hold in both samples (median |cos| 1.0000; 81–82 Hz term +9.0 and +6.4 SD).

## Power on the planned nights
Two estimates, both made before the freeze and without any image of the new nights.

- **On the planned geometry** (`scripts/ztf_wind_sign_prepare.py power`, `data/ztf/wind_sign_power.log`): every candidate's
  predicted signal for its own night's wind and for the other nights' winds; noise from the seen sections (their measured
  cross-spectra minus their own fitted signal, with their weights). For a true $m$ of 0.20, 0.15 and 0.10 the test confirms in
  100%, 100% and 97 to 100% of 300 simulated samples of 310 to 580 sections. With no signal it confirms in 1 to 3% and at most
  5% of the swaps reach $G$ in 6 to 7%.
- This is optimistic: each section's noise is drawn independently, while in the seen data $m$ scatters from night to night by
  0.15.
- **On seen nights** (`scripts/ztf_wind_cross.py`): the same procedure on eight nights drawn at random from the 26 seen ones
  (median 173 sections) confirms in 91% of 300 draws. This contains the real scatter between nights, but the effect was found in
  these data.
- **The eight wind profiles differ enough for the swaps.** The predicted signals of different nights correlate between −0.97 and
  +0.99. Two pairs of nights have nearly the same wind direction (06-17 with 09-21, 04-24 with 12-22) and do not discriminate
  between each other.
- On 10-06 and 10-09 the wind at 4 km is weak (6 to 8 m/s), so these nights carry little weight.

## Candidate list
`docs/prereg_wind_sign_candidates.csv` lists the 402 candidate passes (night, exposure, satellite), committed with this text.

## Notes after the freeze (fetch only; no new image analysed)
- **2026-12-26, 12:25 UT.** IRSA's metadata search answers correctly but slowly (30 to 130 s per query instead of under one
  second), and image transfers ran at 0.1 to 0.25 MB/s on the evening of 12-25 (usual 0.65 MB/s). One candidate pass had been
  started (four quadrants read) when the supervisor's ten-minute stall rule stopped the run; after that its health check, which
  allowed the search 60 s, failed 24 times in a row. Change: the health check now allows 120 s, the limit of one try of the
  fetch's own search (`scripts/fetch_supervised.py`). Candidate list, quadrant selection and the analysis chain are unchanged.
- **2026-12-27, 01:45 UT.** 132 of 402 candidates done (60 passes with a usable quadrant). IRSA's transfer rate changes by
  the hour: 0.2 MB/s until midday on 12-26, 0.6 to 0.7 MB/s in the afternoon and evening, 0.13 MB/s since midnight. At
  0.13 MB/s the calibration of one pass reads up to eight masks without writing a log line (19 minutes), and at 01:36 UT the
  ten-minute stall rule stopped a working run. Change: stall limit 30 minutes, and the supervisor may run 1000 cycles instead
  of 100 (`scripts/fetch_supervised.py`, option `--max-cycles`). Nothing else changes. The transfer is heading for about 64 GB
  (45 to 55 GB expected above).
- **2026-12-27, 09:50 UT.** Since 07:05 UT IRSA resets every image transfer after about 0.2 MB; searches and header
  requests still answer. The fetch failed 17 candidates one after the other until I stopped it at 09:42 UT. None of them is
  counted as fetched. State: 145 of 402 candidates done, 68 passes with a usable quadrant, 243 quadrants. Changes to the
  supervisor (`scripts/fetch_supervised.py`):
  1. A candidate that fails with a network error is retried until it completes. Before, the supervisor ended with "fetch
     finished" after one pass through its list, with the failed candidates missing. It now ends only when every candidate is
     done, or halts for inspection when a candidate fails twice with another kind of error.
  2. Three candidates failing in a row stop the run and start the 30-minute back-off.
  3. The health check reads the first 2 MB of an image instead of asking for its header.

  The test is run only after the log line "all candidates completed", a recount of 402 of 402 and a check that every file
  in the pass table is on disk at full size. A candidate that cannot be fetched for a reason of its own is reported with
  the result. Candidate list, quadrant selection and the analysis chain are unchanged.
- **2026-12-27, 12:30 UT.** The download moves from the laptop to a university server (compgpu10, IWR Heidelberg), with
  Benedict's agreement. Reason: the laptop's own connection is the slow part. In the same minute the server read an IRSA
  image at 0.60 MB/s and the laptop at 0.02 MB/s; from an unrelated server (a Berkeley mirror) the laptop got 0.10 to
  0.23 MB/s against 7.0 MB/s, and 5% of its pings were lost. IRSA's slow search (30 to 40 s per query) is the same from
  both machines. The slow and cut transfers of the two notes above were therefore probably the laptop's connection and not
  IRSA; this was measured at 12:10 UT only, not for the earlier hours.
  - **Unchanged:** the code (same commit), the candidate list, the tag and the pass table. The server continues the
    laptop's log and pass table (145 of 402 candidates done). The laptop's fetch is stopped for good, so there is one stream.
  - **Checks before the start:** Python 3.13 on both, identical versions of numpy, scipy, astropy with its Earth-rotation
    tables, erfa, sgp4 and matplotlib. The orbit files are a full copy, and the store picks the same element set for all 402
    candidates. Predicted tracks agree to 2e-5 arcsec. One completed pass (20220610172581_STARLINK-3204) fetched again on
    the server gives the laptop's pass-table rows: every column identical except the two calibration offsets, which differ
    by 1e-6 arcsec.
  - **At the end** the images are brought together on one machine and every file is checked against the pass table before
    the test is run.
- **2026-12-28, 20:25 UT. Before the run: the machine, a weakness found in the streak fit, and two further runs that
  guard against it.** Up to this note no image of the eight nights has been analysed: the files were fetched, counted,
  and checked by size and checksum.
  - **Decision.** Benedict, 2026-12-28: the test is run now, on the university server (compgpu10), with the streak fit
    as frozen. The server and not the laptop of the rehearsals, because most images were fetched there and the laptop
    cannot stay connected for the hours a copy-back and the run would take. The laptop's files of the pass table (243
    quadrants, 486 files, 13.8 GB) were copied to the server and match by sha256.
  - **Download.** Finished 2026-12-28, 04:29 UT: 402 of 402 candidates, 174 passes with a usable quadrant (160 to 200
    expected), 599 pass-table rows in 598 quadrants on all 8 nights (one quadrant holds two satellites), 34.0 GB (33 to
    42 expected), about 60 GB transferred (45 to 55 expected). All 1196 files of the pass table are on disk at full
    size.
  - **Check on seen data.** The frozen script was run on the server on the whole seen confirmation sample (322
    quadrants), with quadrant table and streak fits computed afresh, and compared with the laptop's rehearsal of
    2026-12-25. Four criteria were fixed beforehand: (1) the same quality flags for every quadrant, (2) the same
    sections kept, (3) the same wind hours and check outcomes, (4) m, G, the number of swaps reaching G and the verdict
    equal as printed. **Criteria 1, 2 and 4 failed:** 2 of 322 "usable" flags differ, 188 of 190 sections are common,
    m is +0.202 on both, G is +132.8 on the laptop and +133.2 on the server, 0 of 2000 swaps reach G on both, and the
    10 km layer gives m +0.386 and +0.394. Criterion 3 held, and the verdict line is the same.
  - **Cause: the last step of the frozen streak fit has no unique result** (`streak.fit_bins_template`;
    `scripts/ztf_machine_check.py`, `docs/spec_joint_fit.md`). On one seen quadrant, stage by stage: track mask
    identical, line geometry equal to 1e-11, first-pass positions equal to 2e-9 px. In the last step 27% of the
    per-sample fits stop at the optimiser's evaluation limit, and the cost they search has several separate dips, made
    by noise in the stacked streak profile. Laptop and server then differ by more than 0.001 px in 39% of the positions
    and by more than 0.01 px in 12% (photon noise per position 0.022 px; wobble 0.44 px rms). **The same happens on one
    machine** when the image is changed by 1e-9 DN: 39% and 12% on the laptop, 26% and 9% on the server. Each machine
    repeats itself bit for bit. Neither result is wrong: a synthetic streak with a known wobble is recovered with the
    same error (0.019 px rms) and gain (0.997) on both. So the fit adds numerical noise of about 0.011 px rms to real
    streaks on any machine, and the two machines are two draws of it.
  - **Not changed.** The streak fit stays as frozen. Other fits were built and tested on seen data on 2026-12-28
    (`docs/spec_joint_fit.md`); none met the criteria set for it, none is used here, and none was run on an image of
    the eight nights.
  - **What is run.** Three runs of the frozen script, `scripts/ztf_wind_sign_test.py new`, at the commit of this note,
    on the same machine and in the same environment, started together:
    - **Run 0, the registered test:** the images as downloaded.
    - **Runs 1 and 2:** copies of the science images in which every pixel value has Gaussian noise of 1e-9 DN added,
      billions of times less than the noise of a pixel, with seeds 1 and 2 (`scripts/ztf_wind_sign_realisation.py`;
      the copies are 64-bit files, because a 32-bit file cannot hold so small a change and the chain converts to
      64 bits on reading). Each run has its own folders, so every streak fit is computed afresh. Masks, pass table,
      candidate list, wind profiles and code are the same.
  - **Rule for the three runs, fixed now.** The verdict of the registered test is that of run 0 under the decision
    rule above, and the reported numbers are those of run 0. "Confirmed" or "not confirmed" is stated as the result
    only if runs 1 and 2 return the same verdict. If one of them does not, the result is "undecided: the verdict
    depends on the numerical noise of the streak fit". A void run 0 stays void. The numbers of all three runs are
    reported. This addition can only weaken a verdict; it cannot produce one.
  - **Night swaps.** The 2000 swaps use a fixed seed, but the same random stream first serves the check of the
    81–82 Hz term, which draws according to the number of sections. Runs that keep a different number of sections
    therefore draw different swaps. This was seen in the check above and is left as frozen.
  - **No look in between.** The three runs are started together and detached. Until all three have ended, only the
    process list, the number of fit files and the last line of each log are read.
  - **Trial of the copy tool on seen data** (four quadrants of the confirmation sample on two nights, same frozen
    script, on the server): 99.995% of the pixels changed, by at most
    5.5e-9 DN; header values equal. The script ran through to its verdict line. Against the server's own fits of the
    unchanged images, the wobble series differ by more than 0.001 of their rms in 47 to 86% of the samples and by more
    than 0.1 rms in 0.2 to 5% (correlation 0.9988 to 0.9999; one series is one sample longer); the spectrum at 5–150 Hz
    changes by 0.3 to 1.4% per bin in the median and the quadrants' signal-to-noise values by 1 to 7%. For the quadrant
    that was compared between the machines the correlation is 0.9988 (laptop against server: 0.9984). All quality
    flags and the four kept sections are the same. So a copy gives a fresh draw of the fit's numerical noise, of the
    size seen between the machines.
  - **Code and environment.** The files the chain runs are identical to the freeze commit b079f97
    (`scripts/ztf_wind_sign_test.py`, `ztf_wind_cross.py`, `ztf_flicker_extract2.py`, `ztf_flicker_stars.py`,
    `ztf_v2_rerun.py` and the modules they import). Added since and not imported by the chain:
    `src/trailseer/streakfit.py`, the scripts of the fit study, and the copy tool. Python 3.13.18 (laptop 3.13.0) with
    the 18 imported packages at the laptop's versions; 14 worker processes per run, one linear-algebra thread each (the
    worker count does not enter any number). ERA5 profiles: 171 files equal to the laptop's by sha256; the eight night
    hours and winds of the table above are reproduced on the server.
  - **If a run dies before its verdict is printed:** its partial log and error file are kept, and the same command is
    repeated unchanged in the same folder (fixed seed; streak fits already written are reused). Nothing else may
    change, and the crash is reported with the result.

## RESULT (2026-12-29)

**Verdict: CONFIRMED, by the rule fixed before the run.** The registered run returns "confirmed" under the decision rule
above, and the two further runs on changed image copies return the same verdict, as the note of 2026-12-28 requires. The
result has not yet been reviewed by anyone independent.

All numbers below are taken from the three logs, which are in `docs/wind_sign_result/` as written by the frozen script.

| | Run 0: the registered test | Run 1 (copy, seed 1) | Run 2 (copy, seed 2) |
|---|---|---|---|
| Quadrants in the pass table / usable | 599 / 554 | 599 / 557 | 599 / 556 |
| Sections analysed, passes, nights | 394, 129, 8 | 396, 128, 8 | 395, 129, 8 |
| $m$ = measured / predicted at 4 km (night bootstrap) | **+0.163 ± 0.060** | +0.163 ± 0.061 | +0.165 ± 0.061 |
| $G$ | **+204.4** | +206.3 | +209.2 |
| Night swaps reaching $G$ | **0 of 2000** | 0 of 2000 | 0 of 2000 |
| Night swaps: mean ± SD, highest | −111.7 ± 135.8, +186.8 | −110.3 ± 134.8, +187.1 | −110.9 ± 135.8, +189.6 |
| Nights with the predicted sign | 7 of 8 | 8 of 8 | 8 of 8 |
| Verdict | CONFIRMED | CONFIRMED | CONFIRMED |

**The registered run in detail (run 0)**
- **Checks that could void the test, all passed:** 394 sections (at least 150) on 8 nights (at least 6); direction of
  motion from the orbit against the streak, median |cos| 1.0000, 1st percentile 0.9997, predicted over measured rate 0.996;
  81–82 Hz quadrature term +2.48e-5 ± 0.22e-5 arcsec²/Hz, which is +11.5 SD with the predicted sign (288 sections).
- **From quadrants to sections:** 45 of the 599 quadrants were not usable in the quadrant analysis (38 by the shape cut, 4 by
  signal-to-noise, 2 at the chip edge, 1 by the lit length). Of the 554 usable ones, 122 had a star term above the cut, 27
  had no positive net brightness power at 15–45 Hz, and 11 were dropped by an error in the cross-spectrum step. The
  rehearsal on the seen confirmation sample had dropped 8 of 299 in the same way; the cause had not been looked at before
  the run.
- **Night by night**, sections and $m$ at 4 km: 04-24: 12, +0.18; 05-09: 9, +0.07; 06-10: 100, +0.58; 06-17: 47, +0.07;
  09-21: 56, +0.08; 10-06: 31, −0.00; 10-09: 49, +1.16; 12-22: 90, +0.18.
- **Wind profiles used:** the registered hours (12, 11, 09, 09, 12, 12, 12 and 02 UT).

**Reported as well, without weight in the verdict (run 0)**
- **Layer at 10 km:** $m$ = +0.403 ± 0.147, $G$ = +269.5, 0 of 500 swaps reach it (highest +145.4), 6 of 8 nights with the
  predicted sign. Night by night: +0.94, +0.37, +1.35, +0.17, +0.21, −0.17, −2.79, +0.43.
- **In-phase term:** mean section z +0.46 with a scatter of 1.76 between sections.

**How strong the result is, and what it leaves open**
- **Strength.** By the night bootstrap $m$ lies 2.7 standard deviations above zero. "0 of 2000" is the count the rule
  asks for; it is not a significance. The highest of the 2000 swaps gives +186.8 against $G$ = +204.4, and 99% of the swaps
  lie below +74.
- **The swaps are not centred on zero.** They average −112: with another night's wind the prediction is on average worse
  than no prediction, because the eight nights' winds point in different directions.
- **Uneven between nights.** Two nights carry large values (06-10 with 100 sections and +0.58; 10-09 with +1.16), five
  lie between +0.07 and +0.18, one at zero. The night bootstrap contains this scatter.
- **Size.** The signal is about a sixth of what one frozen layer carrying all of the flicker would give, as in the seen
  data (+0.16 and +0.20 in the two rehearsals). Not explained.
- **Height.** No height is claimed. Here the 10 km layer gives a larger $G$ than the registered 4 km layer; in the seen data
  it was the other way round.
- **In-phase term.** Frozen air does not predict one. Its mean is above zero here as in the seen data: about 5 standard
  errors if the 394 sections were independent, which sections of one night are not. Open, like the phase of 0.02 to
  0.04 rad that every fit showed on injected signals (`docs/spec_joint_fit.md`).
- **The three runs.** 390 sections are common to all three; between two runs 5 to 8 of the 599 quadrants change a quality
  flag (laptop against server on the seen sample: 2 of 322), and $G$ differs by up to 2%. Three agreeing verdicts show
  that the verdict does not depend on these two draws of the fit's numerical noise. They are not a bound on it.

**What the result shows and does not show**
- **Shows:** on eight nights chosen before any of their images was seen, the wobble and the brightness of the streaks are
  linked with a quarter-period shift whose sign follows that night's own ERA5 wind across the streak, and does not follow
  another night's wind. Part of the wobble and part of the flicker therefore come from the same wind-carried air.
- **Does not show:** whether the satellite's sweep speed sets the spectrum, which is the open question of the project; at
  which height the air sits; why the signal is only a sixth of the single-layer prediction.

**Deviations from the frozen text**
1. **Six dated notes** above: three changes to the download supervisor, the move of the download to the server, and the
   note before the run.
2. **Machine.** The test ran on the university server, not on the laptop of the rehearsals. The check on seen data failed
   three of its four criteria, because the last step of the frozen streak fit has no unique result (note of 2026-12-28).
3. **"Run once".** The frozen script ran three times, started in the same second (2026-12-28, 20:34:34 UT): once on the
   images as downloaded, which is the test, and twice on changed copies, under the rule fixed in the note. No run was
   repeated and none crashed. Run 1 ended at 09:33 UT, run 2 at 09:40 UT and run 0 at 09:42 UT on 2026-12-29.
4. **No look in between,** stricter than the note: until all three had ended, only the process state, the number of fit
   files and the sizes and times of files were read, and no line of a log.
5. **Download.** About 60 GB were transferred (45 to 55 GB expected) over 54 hours (19 to 24 expected), because the
   laptop's connection was slow before the move to the server. Yield as expected: 174 passes with a usable quadrant (160
   to 200 expected), 394 sections (330 to 410 expected).
6. **Code.** Run at commit f88c395. The 22 files of the repository that the test loads are identical to the freeze commit
   b079f97 (checked on the server by an import trace before the start).

**Files.** `docs/wind_sign_result/run0.log`, `run1.log`, `run2.log`: the scripts' output, unedited. The result files and
quadrant tables of the three runs are kept outside the repository.

## After the result (post hoc, 2026-12-29; no weight in the verdict)
Made after the RESULT section above was committed (97da589). Script `scripts/ztf_wind_sign_posthoc.py`, run on the result
file of the registered run; its output is in `docs/wind_sign_result/posthoc_swaps.log`, `posthoc_heights.log` and
`posthoc_dropped.log`.

1. **Every possible exchange of the nights' winds, and a correction.** The registered test drew 2000 exchanges at random.
   Of all 14,833 exchanges that leave no night its own wind, **3 reach $G$ (0.02%)**, and the best of them gives +265.1,
   more than the true winds (+204.4). All three exchange winds only between nights whose winds point within about 50° of
   each other (04-24 with 05-09, 06-10 with 10-09, 06-17 with 09-21, 10-06 with 12-22, or close variants). If nights may
   also keep their own wind, 62 of the 40,319 other arrangements reach $G$ (0.15%).
   - **Correction.** The sentence above that the link "does not follow another night's wind" is too strong. What the test
     shows is that the link follows the **direction** of the wind: it is lost when nights with different wind directions
     are exchanged, and kept when nights with similar winds are. The pre-registration had named two such pairs of nights.
   - The verdict is unchanged: 0.02% is far below the rule's 1%. As a strength this corresponds to about three standard
     deviations, like the night bootstrap (2.7).
2. **Which nights carry the result** (the 4 km layer with one night removed): without 06-10 $m$ = +0.126 and $G$ = +111;
   without 12-22 +0.156 and +130; without 10-09 +0.154 and +181; without any other night $G$ stays between +193 and +213.
   Nearly half of $G$ comes from 06-10 and a third from 12-22. Four nights with 143 sections (05-09, 06-17, 09-21, 10-06)
   add nothing to it.
3. **The size does not follow the prediction from night to night.** The three nights with the strongest predicted signal
   (09-21, 12-22, 06-17: 31%, 30% and 20% of the summed predicted power) have $m$ of +0.08, +0.18 and +0.07. The two
   nights with the weakest (06-10 with 8%, 10-09 with 1%) have +0.58 and +1.16. So the sign follows the wind, but the
   measured size does not grow with the predicted one.
4. **Height: no single height fits all nights.** The predictions for 4 km and 10 km correlate +0.84 over all sections.
   Gain night by night, each with its own $m$, 4 km / 10 km: 04-24 +11 / +101; 05-09 +2 / +5; 06-10 +213 / +292; 06-17
   +8 / +10; 09-21 +16 / +17; 10-06 0 / −1; 10-09 +92 / −94; 12-22 +75 / +100. On 10-09, where the two winds differ in
   direction, the data follow the 4 km wind and contradict the 10 km wind; on 04-24 the 10 km wind fits far better. For
   the 10 km layer none of the 14,833 exchanges reaches $G$ (highest +169.1 against +269.5).
5. **The 11 sections dropped in the cross-spectrum step** were stopped by the chain's own guard, "wobble and brightness
   series not aligned": the two series of a section could not be matched sample for sample. They lie on six nights; three
   belong to one pass. The rehearsal on seen data lost 8 of 299 the same way.

**Correction of 2026-12-29, 11:15 UT, to the two sections above.** Nothing above is edited; what is wrong is listed here.
`docs/wind_sign_result/posthoc_donors.log` (`scripts/ztf_wind_sign_posthoc.py donors`) compares, for every night, the
prediction from its own wind with the prediction from each other night's wind.

- **Item 1 above is wrong about the three exchanges that reach $G$.** I had written that all three exchange winds only
  between nights whose winds point within about 50° of each other, without computing it for all three. Computed:

  | Exchange | Largest angle between a night's own wind and the wind it receives | Correlation of each night's prediction with its own-wind prediction |
  |---|---|---|
  | $G$ = +265.1 | 49° | +0.53 to +0.99 |
  | $G$ = +242.9 | 63° | +0.22 to +0.99 |
  | $G$ = +205.5 | 92° | +0.13 to +0.99 |

  In the third, the two nights that carry most of the result receive winds far from their own: 06-10 gets the wind of
  10-06 (92° away, correlation of the predictions +0.13) and 12-22 that of 10-09 (84°, +0.28).
- **The "Correction" under item 1 is therefore withdrawn.** It is not shown that the link "follows the direction of the
  wind" in the sense that only exchanges between similar winds keep it. What stands: the true winds give a larger gain
  than 99.98% of all exchanges that leave no night its own wind, and three specific exchanges reach or exceed it. Why
  the third does is not examined. One candidate: $G$ is normalised by the predicted power, so an exchange that gives weak
  winds to nights with a strong predicted but weak measured signal can raise it (item 3). This is a question for an
  independent review.
- **The sentence in RESULT** that the link "does not follow another night's wind" stays too strong, for the reason just
  given: with three specific exchanges it does as well or better.
- **"The pre-registration had named two such pairs":** it named 06-17 with 09-21 and 04-24 with 12-22. Only the first is
  among these exchanges.
- **"About three standard deviations":** 3 of 14,833 corresponds to about 3.5 for a one-sided test, and the 0.15% with
  nights left in place to about 3.0.
- **"Six dated notes"** in the list of deviations: there are five (three changes to the download supervisor, the move of
  the download, the note before the run).

The verdict is not affected by any of this: it is fixed by the rule and the 2000 registered swaps.

## Independent review (2026-12-29, 15:58 UT; post hoc, no weight in the verdict)
A reviewer with fresh context (an AI process on a clean clone, without the project's working notes) examined the test. Its report is
`docs/wind_sign_result/review.md`; our check of it, with three corrections to it, is `docs/wind_sign_result/review_check.md`. Nothing above is
edited, and the frozen analysis and the verdict stay as they are. This replaces "The result has not yet been reviewed by anyone independent".

**Outcome.** The verdict is right under the registered rule. The reviewer found no error in sign, geometry or code. It puts the evidence for a link
to the nights' own winds at about 2.5 to 3 standard deviations: if each night's signal had a random sign, the registered rule would say "confirmed"
in 7 to 8% of cases, and as few as 3 exchanges would reach $G$ in 2 to 2.5%.

**A second signal, not known before.** The new sample also contains a quarter-period link that does not follow the night's wind. It is described by
one vector along the image $x$ axis (sky east-west) and improves the fit more than the nights' own winds do: gain 453 for the vector alone, 204 for
the wind alone, 718 for both. Its cause is unknown. Anisotropic telescope shake fits worse, and ERA5 winds at 10 to 19 km do not explain it. It is
above 2 standard deviations on four of the eight nights. In the first 2022 sample it is a quarter as large and rests on one night; in the
confirmation sample it is zero when pooled, with nights that disagree. With the vector fitted alongside, $m$ = +0.187 ± 0.034 at 4 km.

**Corrections to the sections above**
1. **"Therefore come from the same wind-carried air"** (What the result shows) is too strong. A quarter-period link alone is no proof of wind-carried
   air, because the second signal has one too. The part that follows the nights' winds is most simply explained by wind-carried air; this is not proven.
2. **"Does not show"** must also list the second signal, which is not explained.
3. **Why the third exchange reaches $G$** (left open above). Mainly because the winds it gives to 06-10, 10-09 and 12-22 have a westward part, along
   the second signal: without that signal the exchange falls from 205 to 142, and the true winds rise from 204 to 268. One pass on 04-24 adds 228 to
   its numerator of 1161. The candidate named above, weaker predicted power, is a minor part.
4. **Why $m$ differs between nights** (item 3 above). Mostly the same signal: it does not scale with the prediction, so it changes the ratio most
   where the prediction is small. With it fitted, one $m$ of 0.19 is compatible with all nights (chi-squared 10.1 for 7; 22.7 without it). Why $m$ is
   about 0.2 and not 1 stays open.
5. **"About 3.5" and "about 3.0" standard deviations** for the counts of exchanges: the exchanges are not independent trials. Read 2.5 to 3.
6. **10-09 "contradicts the 10 km wind"** (item 4 above) is weak evidence: 16 passes.
7. **The wind hour of 06-10 and 06-17** (found in our check, not by the reviewer). The registered rule, the full hour nearest the median pass time,
   gives 10 UT. The median is stored as 09:59:59.999987, and the script kept only the hour, so 09 UT was used. The table of hours in the
   registration has the same error, so the run did what the table says. With the mean of the 09 and 11 UT profiles for both nights, $m$ = +0.155,
   $G$ = 182.8 and 5 of the 14,833 exchanges (0.03%) reach $G$; the verdict would be the same.

**Follow-up on the second signal (2026-12-29, 16:08 UT; exploratory).** `docs/wind_sign_result/second_signal.md`. The vector along the image $x$ axis is
the wrong description. Image motion that is larger along the horizontal than along the vertical fits better and has the same sign in all three
samples (gains 669, 204 and 90), including the confirmation sample, where the vector was zero when pooled. Its size differs by a factor of two between
samples, and between nights. The cause of the unequal motion is open. The
wind-following part stays ($m$ = 0.17 to 0.21), its evidence does not get stronger, and the verdict is unchanged.

## Shutter oscillation (2026-12-29, 17:27 UT; post hoc, no weight in the verdict)
For some seconds after the shutter opens the telescope swings at about 4 Hz, and with segments of 0.2 s this leaks into the 10 Hz bin of the wobble (`docs/wobble_nights.md`, section 5). The test used 10 to 70 Hz and all sections. Repeated with the
frozen statistic at 4 km on run 0 (65 of 394 sections begin less than 5 s after the true opening, header time minus 0.29 s):

| | Sections | m | G | Of 2000 random swaps | Of all 14,833 exchanges | Nights with m > 0 |
|---|---|---|---|---|---|---|
| As registered | 394 | +0.163 +- 0.061 | 204.4 | 0 | 3 | 7 of 8 |
| Without sections beginning in the first 5 s | 329 | +0.165 +- 0.057 | 186.0 | 1 | 4 | 7 of 8 |
| Without the 10 Hz bin | 394 | +0.175 +- 0.065 | 205.1 | 0 | 4 | 8 of 8 |
| Without both | 329 | +0.177 +- 0.060 | 187.1 | 0 | 4 | 8 of 8 |

The registered rule would give the same verdict in every row. The lower G without the first 5 s is what fewer sections give: with 65 sections removed at random it is 172 +- 21. The random swaps were drawn anew for this table.
So the oscillation does not make the result. This says nothing about the second signal or about the other limits listed above.
