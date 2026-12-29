# Satellite positions from the streaks (exploratory; written 2026-12-29, before the full measurement)

**Status: exploratory.** All images used here were already analysed for other questions, and no result here is a test. The spec
fixes what is measured and how errors are judged before the full sample is measured, so that later choices are visible.

**Seen before this text was written:** five quadrants of one pass and three of another (line offsets), and the 138 quadrants
whose predicted track touches a shutter end (line offsets, brightness curves). In these the light starts about 0.4 to 0.5 s
before the header's opening time in most passes; this led to question 2.

## Questions
1. How precisely does a streak give the satellite's position across its motion, and, where the shutter opens or closes
   inside an image, along its motion?
2. Do the header's shutter times refer to the true opening and closing?
3. How far are the satellites from their published element sets (TLE), and how does this depend on the elements' age?

## Data
Starlink passes of 2022 on disk: wind-sign sample (599 quadrants, 174 passes) and confirmation sample (322 quadrants,
322 passes). Element sets: those stored in the pass tables (nearest epoch), and for question 3 the neighbours in the local store.

## Prediction (`src/trailseer/satpos.py`)
SGP4 position minus site position, both in geocentric inertial axes; light time; annual aberration removed as for the stars;
refraction parallax for a finite range (1.9 m × tan z · sec z / range). Checked against IAU matrices from ERFA:
direction equal to 0.01″.
**Fault found on the way:** `kinematics.altaz_track` passes the satellite's geocentric position through astropy's
TEME → AltAz path, which applies stellar aberration about the Earth's centre to an object 1000 km away. Its directions are
wrong by 60 to 150″ (about 0.3 km) in the three cases checked. The effect on earlier results is assessed in the result section.

## Measurement (`scripts/ztf_satpos_measure.py`)
- **Line:** Gaussian fits in 20-px bins, quadratic through their centres with 3-sigma clipping, nine stations mapped to the sky with
  the image's own astrometric solution. Offset = signed distance of the measured line from the predicted track.
- **Ends:** brightness in 10-px bins along the whole chord, placed on the time axis of the predicted track. A smooth step
  (error function) times a linear trend is fitted; the end time is the half-light point. An end counts if at least 0.25 s of dark and
  0.3 s of lit track lie in the image, the step is at least 8 times the bin scatter, and its width is within a factor of 2 of the median.
- Pass value = median over its quadrants.

## How errors are judged
- Within a pass: scatter of the quadrants about one common displacement of the satellite.
- Between exposures: the same satellite in two exposures within 10 minutes, whose orbit error should be nearly the same.
- Shutter times and in-track orbit error are degenerate in the ends alone. They separate across the streak: a satellite early
  by ε seconds crosses in front of an observer who has not yet moved, which shifts the line by v_site·n ε / range (up to
  about 40″ for 0.5 s), while a clock error shifts nothing across. The line offsets of all passes are regressed on the
  partial derivatives with respect to radial, in-track and cross-track displacement; errors from a bootstrap over nights.
- Conversion to metres uses the predicted range. Limits that repeat passes cannot show: site coordinates (four decimals,
  ~10 m; height ~20 m) and the astrometric solution (header rms ~0.08″).

# RESULT (2026-12-29, exploratory)

920 of 921 quadrants measured (one failed), 495 passes, 24 nights of 2022. Figure: `figures/ztf_satellite_positions.png`. Scripts:
`ztf_satpos_measure.py`, `ztf_satpos_analyse.py`, `ztf_satpos_population.py`, `ztf_satpos_epochs.py`, `ztf_satpos_figure.py`.

## 1. Precision
- **Across the motion, within a pass:** quadrants scatter by 0.16″ or 0.70 m about a straight line in time (397 quadrants
  of passes with at least four; the line itself takes up any slow drift and a common offset).
- **Across the motion, between exposures:** 51 pairs of exposures show the same satellite (search window 10 minutes; in fact 47 pairs are
  consecutive exposures 41 to 43 s apart, the others 85 to 124 s). The telescope had moved to another field in every pair
  (6.5 to 36.6° away, median 8.3°), so the two positions rest on different stars. The second offset agrees with the
  one predicted from the first to 7 m (robust scatter), for offsets of 117 m. This includes the real change of the orbit
  error between the exposures, so it is an upper limit on the measurement error, except for errors common to both.
- **Not covered by either number:** site coordinates (~10 m, height ~20 m) and errors common to a whole field.
- **Along the motion:** 84 shutter ends in 83 passes. All but one share one shape (Gaussian width 50 ms); formal error of the half-light time 1.4 ms
  (~11 m). Three pairs of ends of the same satellite agree to 9, 10 and 21 ms (70 to 160 m): one within an exposure, two between
  exposures 41 s apart.

## 2. Header times: NOT SEPARATED from the orbits
_(Superseded the same day: navigation satellites show the header times 0.29 s late, `docs/prereg_gnss_clock.md`.)_
- The light starts and stops 0.41 s (median) before the header times, if the published orbits are taken as right
  (opening −0.44 ± 0.03 s, closing −0.26 ± 0.14 s). Pass to pass the scatter is 0.29 s. It follows the satellite, not the exposure
  (the pairs above), so it is mostly orbit error.
- The planned separation through the line offsets does not work. They give a mean in-track lag of 0.31 ± 0.03 s, which
  would leave only about 0.1 s for the clock. But the same pattern arises if the published orbits are displaced by about
  120 m to the west at Palomar, and a displacement of that size exists: a 120 m northward shift, which no timing error
  can produce, is seen as well (−119 ± 13 m east, +118 ± 11 m north, −27 ± 14 m up; `scripts/ztf_satpos_displacement.py`).
  Neither explains most of the offsets: their scatter falls only from 31.9″ to 26.6″.
- Pass by pass the ends should predict the line offsets with slope 1 if they measure in-track orbit error. The slope is 0.49 ± 0.18, 2.8 standard deviations lower; not explained.
- The site coordinates are not the cause (they agree with the Minor Planet Center and
  OpenStreetMap to about 5 m).
- So **ZTF header times 0.4 s late, Starlink elements 0.4 s late, or a mixture** all remain possible. Halferty et al. 2022
  (arXiv:2208.03226) report 0.3 ± 0.28 s between Starlink elements and observed positions, without stating the sign.
- What would decide it: navigation satellites (GPS, Galileo) in ZTF images. Their orbits are known to centimetres and their
  trails begin and end inside one image.

## 3. Published orbits
- Nearest element set: median miss 119 m across the motion, 95% below 340 m; along the motion a scatter of 0.29 s (~2 km) about the common
  0.41 s.
- By age (all element sets within 6 days; pairs are not independent): across 115 to 160 m within half a day, 250 to 270 m at two
  days, 640 to 730 m at five days; along 1.5 to 2 km within half a day, 3 to 10 km at two days, 13 to 29 km at five days.
- So across the motion the position is repeatable to 7 m, about 17 times less than the miss of the published elements (119 m). Repeatability is not accuracy, see 1. The navigation
  satellites measured later (below) lie within 0.13″ of their orbits, which limits common errors of site and frame to a few metres.

## 4. The fault in `kinematics.altaz_track`
- 15 passes: directions wrong by 78″ (median; 29 to 132″). With the exact prediction the scatter of the measured offsets falls from 51″ to
  32″, so the images confirm the correction.
- Effect on earlier results: angular rates change by at most 0.07%, footprint velocities at 10 km by at most 0.03% and 0.007°.
  No earlier spectrum, wind or sweep-speed number changes noticeably. Affected are only statements about how far streaks
  lie from their predicted tracks, for example "TLE offsets 25 to 350 px".
- The function is part of frozen analyses and was not changed.

## Deviations from the spec
- Repeat exposures were compared by carrying the first offset to the second geometry, as a cross-track or as a radial
  displacement (7.2 and 7.9 m), since two offsets cannot fix three components.
- Site-displacement and aberration terms were tried in addition to the planned regression (post hoc). The aberration term came out at
  −0.6 ± 0.2 where 0 is expected; unexplained, probably orbit errors that vary over the sky.
- One end (STARLINK-2164, −2.50 s) lies at the edge of the search window and may be wrong; medians are not affected.

# ADDED 2026-12-29 (later the same day): navigation satellites as a clock check (exploratory)

**Count, metadata only** (`scripts/ztf_gnss_count.py`; ESA final orbits, one IRSA metadata query per night, no image fetched): on the same 24
nights 1182 trails of GPS, Galileo, BeiDou and GLONASS satellites cross ZTF exposures above 25° elevation. 429 of GPS, Galileo and BeiDou lie
wholly inside one image (trail length about 1000 px, 28 to 37″/s), 301 of them GPS or Galileo. The quality flag used is that of ccd 1 quadrant 1, so the quality of the image itself was not checked.

**Three images on disk already hold such trails** and were measured (`scripts/ztf_gnss_measure.py`):

| Image | Satellite | Across the motion | Start minus header | Stop minus header |
|---|---|---|---|---|
| 2022-04-05 455 c13 q1 | Galileo E02 (faint) | −0.08″ | −0.46 ± 0.06 s | −0.34 ± 0.05 s (injections: 0.14) |
| 2022-06-10 696 c10 q1 | BeiDou C36 | +0.09″ | −0.30 ± 0.02 s | in the next image |
| 2022-06-10 696 c10 q4 | BeiDou C36 | −0.57″ | in the previous image | −0.31 ± 0.02 s |

Errors: formal; 40 trails with known ends added beside each real one scatter by 19 and 23 ms (C36) and 60 and 137 ms (E02), with median errors
of 16 ms or less.

- **The header times are late by about 0.3 s**, for opening and closing alike, on the two nights tested. So this part of the 0.41 s belongs
  to ZTF, and the published Starlink elements would run late by about 0.1 s on average (median). Two exposures do not
  show whether the 0.3 s is constant.
- **The exact prediction is confirmed on the sky:** two of three trails lie within 0.1″ of the precise orbit (about 10 m at
  25,000 km). The third is off by 0.57″; not explained.
- Section 2 of the result ("not separated") is superseded to this extent.
- Proposed next step, not fetched: the images in `docs/gnss_clock_candidates.csv` (two trails per night, science image only).

**Update, same evening:** the 46 images were fetched after a pre-registration and the test was run (`docs/prereg_gnss_clock.md`): header times late by
0.29 s, 95% [0.26, 0.31]. The remaining −0.11 s of the Starlink orbits is not significant, 95% [−0.18, +0.06]; the sentence above that they run late by about 0.1 s is withdrawn.

**After the review of the pull request (same evening):** the slope of 0.49 and the size of the displacement were added, "at least 15 times better" was replaced, and the
displacement script was committed; the two displacement numbers had come from an uncommitted script.
