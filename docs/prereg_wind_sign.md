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
  - **Code and environment.** The files the chain runs are identical to the freeze commit 7f1acdb
    (`scripts/ztf_wind_sign_test.py`, `ztf_wind_cross.py`, `ztf_flicker_extract2.py`, `ztf_flicker_stars.py`,
    `ztf_v2_rerun.py` and the modules they import). Added since and not imported by the chain:
    `src/trailseer/streakfit.py`, the scripts of the fit study, and the copy tool. Python 3.13.18 (laptop 3.13.0) with
    the 18 imported packages at the laptop's versions; 14 worker processes per run, one linear-algebra thread each (the
    worker count does not enter any number). ERA5 profiles: 171 files equal to the laptop's by sha256; the eight night
    hours and winds of the table above are reproduced on the server.
  - **If a run dies before its verdict is printed:** its partial log and error file are kept, and the same command is
    repeated unchanged in the same folder (fixed seed; streak fits already written are reused). Nothing else may
    change, and the crash is reported with the result.
