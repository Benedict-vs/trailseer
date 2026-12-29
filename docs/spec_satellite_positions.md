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
