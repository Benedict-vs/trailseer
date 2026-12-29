# Pre-registration: ZTF header clock against navigation satellites

Written and committed on 2026-12-29, before any of the 46 images was requested. Benedict approved the download (46 science images,
1.7 GB) on 2026-12-29.

## Question
1. Are ZTF's header times (SHUTOPEN, SHUTCLSD) late?
2. Is the offset the same from night to night?

## Seen before
Two navigation satellites in three images on disk (nights 2022-04-05 and 2022-06-10): the light begins and ends about 0.3 s before the
header times (−0.31 ± 0.02 s on 2022-06-10; −0.46 ± 0.06 s and −0.34 ± 0.14 s on 2022-04-05). These led to the
questions. New images from these two nights are shown separately and are **not part of the test**. The other 21 nights have not been looked at for this
question. The same nights' Starlink shutter ends have been seen; they mix the clock with orbit errors.

## Data
`docs/gnss_clock_candidates.csv`: two trails per night on 23 nights of 2022, different satellites, GPS, Galileo or BeiDou, chosen from metadata by
elevation (highest first, i band last); each trail predicted to lie wholly inside one image. Precise orbits: ESA final (SP3). One IRSA stream,
`scripts/fetch_supervised.py --script scripts/ztf_gnss_fetch.py`. The test runs once, after the log says "all candidates completed" and all 46 files
have their full size.

## Measurement (`scripts/ztf_gnss_measure.py`, frozen with this commit)
Star-frame track from the precise orbit on the header's clock; brightness along the track; half-light time of start and stop
from a smoothed step. The error of each end is the scatter of 40 artificial trails with known ends, added beside the real one and measured the same way,
with 15 ms added in quadrature (the shutter blades make the effective time depend on the field position by up to about 30 ms at each end).
An end is used if the trail is detected (peak at least 5 times the noise of the stacked profile), lies within 2″ of the orbit across the motion, and the artificial trails show a
scatter of at most 100 ms and a median error of at most 30 ms.

## Test (`scripts/ztf_gnss_clock_test.py new`, frozen with this commit)
- Night value = weighted mean of its usable ends. Offset = trail time minus header time; negative means the header is late.
- **Verdict 1:** weighted mean over nights (weights include the fitted extra scatter), 95% interval from a bootstrap over nights. "Header times are late" if the interval
  lies below 0, "early" if above, otherwise "no offset shown".
- **Verdict 2:** chi-square of the night values about their weighted mean. "Varies from night to night" if p < 0.01, otherwise "no night-to-night variation
  shown". The fitted extra scatter is given in either case.
- **Void** if fewer than 8 of the 21 nights have a usable end.
- Reported without weight: opening against closing, offsets across the motion.

## What it does not show
A half-light time is not the time at which the shutter command was given. The test covers 2022 only. It says nothing about turbulence; no result on the wobble or
the brightness uses absolute header times to better than a second.

## Use afterwards (exploratory)
The measured offset is taken out of the 84 Starlink shutter ends, which then measure the in-track error of the published orbits.

# RESULT (2026-12-29)

Download 17:13 to 17:47 CET, 46 of 46 images at full size, no retry. The test ran once, at 17:47, with the code of commit 5466330. Log and table unedited in
`docs/gnss_clock_result/`.

- **Verdict 1: HEADER TIMES ARE LATE.** Trail minus header −0.288 s, 95% [−0.305, −0.259]; 41 images, 80 usable ends, 21 nights.
- **Verdict 2: THE OFFSET VARIES FROM NIGHT TO NIGHT.** p = 1e-72, extra scatter 57 ms.
- Opening −0.281 ± 0.010 s, closing −0.293 ± 0.009 s.
- Across the motion all 46 trails lie within 0.13″ of the precise orbits: median +0.01″, robust scatter 0.04″. This confirms the prediction of
  `src/trailseer/satpos.py` on the sky.
- The two nights seen before give −0.290 ± 0.009 s and −0.311 ± 0.009 s with new images. They are not part of the test.

## After the result (post hoc, no weight; `scripts/ztf_gnss_posthoc.py`, log `docs/gnss_clock_result/posthoc.log`, figure `figures/ztf_gnss_clock.png`)
_Corrected on the same evening after a review with fresh context; what was changed is listed at the end._

1. **One usable end is false.** 2022-11-24, G19, closing +0.765 s. The trail stops after 14.5 s, and bright stars have one-sided trails along the columns, some up and
   some down; the cause is not established. The image's own header carries INFOBITS 37748736, which contains bit 25: ZTF's notes advise against using such images. The false end is the
   reason for that night's −0.037 s and for the p-value of 1e-72 in verdict 2.
2. **Selection rule that was not written down.** Candidates also had to have INFOBITS 0, but the value used is that of ccd 1 quadrant 1 of the exposure, not
   of the quadrant with the trail (`scripts/ztf_gnss_count.py`). A cut on the image's own value would have removed exactly the faulty image.
3. **Without the flagged image:** mean −0.299 s, 95% [−0.306, −0.291], extra scatter 15 ms. The p-value for variation then depends on the assumed 15 ms floor: 3e-10 at 15 ms,
   1e-4 at 20 ms, 0.03 at 25 ms, 0.2 at 30 ms. The mean does not depend on it.
4. **The variation is one step.** 17 nights from April to 13 October have mean −0.306 s, the four nights of November and December −0.266 s; these four are the four highest
   of the 21. In the Starlink streaks the shutter's step is 45 to 50 ms wide on every night up to 13 October and 58 to 59 ms on every later night. Closings moved
   by +56 ± 7 ms, openings by +24 ± 6 ms, so the exposure became about 30 ms longer (29.968 to 30.000 s). The shutter changed between 13 October and 14 November; how is not
   known. The reviewer found no dependence of the step on field position, elevation or temperature.
5. **The telescope oscillates after the shutter opens** (found by the reviewer; `scripts/ztf_opening_oscillation.py`, `figures/ztf_opening_oscillation.png`). In some of the bright trails the brightness along the
   trail swings by up to 50% at about 4 Hz and dies away within 2 to 3 s: image motion along the trail of a few tenths of an arcsecond. The Starlink wobble shows it
   too: in the first 0.8 s after opening the power at 2.5 to 6 Hz is 1.29 dex higher than in ordinary sections, 95% [1.10, 1.47]. At 5 to 15, 15 to 45 and 45 to
   75 Hz there is no excess (+0.01, −0.04, +0.05 dex, each within about 0.2).
6. Single openings scatter by 29 ms and closings by 23 ms, more than the 3 to 5 ms scatter of the artificial trails, which contain no image motion.
7. **Starlink:** with each night's offset removed, the published orbits have a median in-track error of −0.11 s, 95% [−0.18, +0.06]: no
   common lag is shown. Single satellites are off by 1.9 km along the motion (median).

## What it means
- The header stamps of 2022 lag the shutter's half-light times by about 0.3 s. A wrong clock and a stamp written late are not separated.
- With that taken out, a shutter end places a satellite along its motion to about 30 ms, or 0.2 km (1 sigma, 2022 only).
- A mean in-track lag of 0.31 s, as derived from the line offsets in `docs/spec_satellite_positions.md`, is disfavoured by the ends: on the same 83 passes the two differ by 0.19 s,
  95% [0.05, 0.40].
- Turbulence results use no absolute header times to better than a second, so the offset does not change them. The oscillation lies below the bands used (5 Hz and up), where no excess is
  seen; sections in the first seconds of an exposure should still be left out of anything below about 6 Hz.

## Review of the pull request (2026-12-29, fresh context, same model family)
The reviewer repeated the test with an orbit calculation and a photometry of their own and found the same offset (median difference 4 to 6 ms). They looked at all 46 light curves and found no
second false end. Changed in the text above because of the review:
- "As if the detector had been read out with the shutter open" is withdrawn: the column trails run in both directions.
- "The frozen criteria did not catch this" stood without the header flag and without the unrecorded selection rule (items 1 and 2).
- "The shutter itself may have become slower. Not tested" is replaced by item 4.
- "Excluded by the ends" and "those offsets come from a displacement of about 120 m, not from timing" were too strong (now "disfavoured"; the displacement is discussed in the other
  document).
- "No turbulence result is affected" had not been checked for the oscillation, which was not known.
