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

Download 17:13 to 17:47 CET, 46 of 46 images at full size, no retry. The test ran once, at 17:47, with the code of commit 2159d07. Log and table unedited in
`docs/gnss_clock_result/`.

- **Verdict 1: HEADER TIMES ARE LATE.** Trail minus header −0.288 s, 95% [−0.305, −0.259]; 41 images, 80 usable ends, 21 nights.
- **Verdict 2: THE OFFSET VARIES FROM NIGHT TO NIGHT.** p = 1e-72, extra scatter 57 ms.
- Opening −0.281 ± 0.010 s, closing −0.293 ± 0.009 s.
- Across the motion all 46 trails lie within 0.13″ of the precise orbits: median +0.01″, robust scatter 0.04″. This confirms the prediction of
  `src/trailseer/satpos.py` on the sky.
- The two nights seen before give −0.290 ± 0.009 s and −0.311 ± 0.009 s with new images. They are not part of the test.

## After the result (post hoc, no weight; `scripts/ztf_gnss_posthoc.py`, figure `figures/ztf_gnss_clock.png`)
1. **One usable end is false.** 2022-11-24, G19, closing +0.765 s. In this image the trail stops after 14.5 s and every bright star has a one-sided trail along
   its column, as if the detector had been read out with the shutter open (cause not established). At the fitted "end" there is no trail. The frozen criteria did not
   catch this, because they test artificial trails beside the real one, not whether the real trail is lit up to its end. It is the reason for
   that night's −0.037 s.
2. **Without that end:** mean −0.299 s, extra scatter 16 ms, p = 2e-10. The variation is a step, not a nightly scatter: 17 nights from April to 13 October
   agree on −0.306 s (p = 0.39), the four nights of November and December on −0.266 s (p = 0.83). The shutter's step in the Starlink streaks is wider in
   November and December too (59 against 48 ms), so the shutter itself may have become slower. Not tested. The split was chosen after seeing the values.
3. Single openings scatter by 29 ms and closings by 23 ms, much more than the measurement error of the bright trails (3 to 5 ms).
4. **Starlink:** with each night's clock error removed, the published orbits have a median in-track error of −0.11 s, 95% [−0.18, +0.06]: no
   common lag is shown. Single satellites are off by 1.9 km along the motion (median).

## What it means
- Header times of 2022 should be corrected by about −0.3 s. With that, a shutter end places a satellite along its motion to about 30 ms, or 0.2 km.
- The mean lag of 0.31 s derived from the line offsets in `docs/spec_satellite_positions.md` is excluded by the ends. Those offsets come from a displacement of the
  published orbits by about 120 m, not from timing.
- No turbulence result is affected.
