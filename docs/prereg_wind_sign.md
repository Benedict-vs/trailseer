# Wind-signed link between wobble and brightness: draft pre-registration

**Status: DRAFT of 2026-12-25. Not frozen, nothing fetched.** It becomes binding with a commit that freezes this text and the
analysis code, made before any image of the new nights is downloaded.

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
  for another purpose.
- **Passes:** all 402 candidate Starlink passes already listed for these nights (`data/ztf/crossings_starlink_confirm.csv`).
- **Quadrants:** every quadrant the streak crosses.
- **Expected size**, from the two earlier fetches (recounted 2026-12-25; an earlier figure of 27 GB counted analysed sections
  instead of downloaded quadrants):
  - passes with a usable quadrant: 160 to 200 of the 402 (earlier yields 0.39 and 0.57; 41 candidates belong to satellites that
    were tried before and never usable, 93 to satellites usable before, 268 to satellites never tried);
  - 3.65 quadrants kept per pass at 57 MB each, and 2.1 analysed sections per pass;
  - **all quadrants: 330 to 410 sections, 33 to 42 GB on disk, about 45 to 55 GB transferred (failed candidates included),
    19 to 24 hours** at IRSA's rate on one stream;
  - **at most two quadrants per pass: 180 to 230 sections, 18 to 23 GB on disk, about 13 to 15 hours.**

## Analysis, fixed
- Code at the freezing commit: `ztf_flicker_extract2.py`, `ztf_flicker_stars.py` (primary star control), `ztf_wind_cross.py`.
- Layer 4 km above the telescope, outer scale 8 m. One ERA5 profile per night (the hour of the night's first pass), used for
  the true and for the swapped winds alike. (In the seen data the pass's own hour gives a gain of 234, the night's first hour
  264; the null was computed with the latter.)
- Band 10–70 Hz; 5 Hz bins on pixel-grid lines are left out as in all analyses.
- Sections: positive net brightness power at 15–45 Hz and star term at most 2.65e-6 /Hz (the value of the seen sample).
- Statistic: signed χ² gain $G$ of the prediction. Null: 2000 night swaps among the new nights, no night left in place.

## Decision rule
- **Confirmed:** $m > 0$ and at most 1% of the night swaps reach $G$.
- **Not confirmed:** more than 5% reach it.
- Between the two: undecided.
- **Void:** fewer than 150 sections or fewer than 6 nights after all cuts, or a failed check of the sign conventions (median
  |cos| below 0.99, or the 81–82 Hz quadrature term wrong in sign by at least 2 SD; the line is weak in spring 2022, so a
  term consistent with zero does not void the test). The cause is then reported instead of a verdict.

Reported as well, without weight in the verdict: $m$ with its night bootstrap; the share of nights with the predicted sign; the
same for a layer at 10 km; the in-phase term.

## Power
The same procedure on eight nights drawn at random from the 26 seen ones (300 draws; median 173 sections) gives p ≤ 0.01 in 91%
of the draws and p ≤ 0.05 in 99%. This is optimistic, because the effect was found in these data, and it is not yet a
calculation for the planned nights: two of them are in June, and the night swap only discriminates if the eight wind profiles
differ enough. The planned sample should hold one to two times as many sections as a typical draw.

## Open before freezing
1. Benedict's approval of the download, and the choice between all quadrants and two per pass.
2. ERA5 profiles for the eight nights (public ARCO-ERA5, a few small requests, as for all earlier nights). With them, before
   freezing: the predicted signal and the night swaps on the planned geometry (median flicker and noise of the seen sample), to
   replace the power figure above and to check that the eight profiles differ enough.
3. The height: 4 km is proposed (largest gain, smallest error in the seen data; 2 and 6 km are equally far outside the null).
4. In the check of the 81–82 Hz term, subtract the quadrature of the neighbouring bins. Uncorrected it gives 2.2e-5 against
   1.5e-5 from the powers.
