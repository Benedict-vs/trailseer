# TrailSeer — atmospheric turbulence from satellite streaks

*Trail* + *seeing*: streak tomography. Full write-up of the idea, physics and prior art: [`docs/HANDOFF.md`](docs/HANDOFF.md).

<p align="center">
  <img src="figures/showcase/1_streak.png" width="49%" alt="A bright, straight Starlink trail crossing a star field in a 30-second ZTF exposure">
  <img src="figures/showcase/2_wobble.png" width="49%" alt="The same trail straightened and stretched sideways, with the measured sideways shift in arcseconds against time below it">
</p>

*Left: a Starlink satellite crossing a 30 s ZTF exposure. Right: the same trail straightened and stretched 80× sideways,
with its measured cross-track position below, for this pass one sample every 0.43 ms (`scripts/showcase_images.py`).*

A satellite crossing a long exposure leaves a streak, and every pixel along that streak was exposed at a different
instant (~0.3 ms apart for a Starlink satellite in ZTF). The streak's cross-track position is therefore a kHz-rate
tip-tilt time series, recorded for free in an ordinary image. Because the satellite moves, the line of sight sweeps
through each turbulent layer at a **pseudo-wind** proportional to the layer's height, so in principle the wobble
spectrum encodes the vertical turbulence profile C_n²(h) and upper-level wind, with no wavefront sensor, laser or
tracking mount.

TrailSeer tests that idea, first with an analytic forward model and then on archival images from the
[Zwicky Transient Facility](https://www.ztf.caltech.edu/) (ZTF, 1.2 m Schmidt, Palomar).

![A Starlink pass followed across the ZTF focal plane](figures/ztf_stitched_walkthrough/01_focal_plane.png)

*One Starlink pass across the 64-quadrant ZTF focal plane: SGP4 prediction from the TLE, cross-track offset
calibrated on one quadrant, then followed through every quadrant the streak crosses.*

## What is in the repo

| Part | Where |
|---|---|
| Analytic model: per-layer streak-perpendicular G-tilt PSD (von Kármán, frozen flow, wind + pseudo-wind), centroid-noise floor | `src/trailseer/forward_model.py`, `scripts/feasibility.py` |
| Streak extraction: geometry from the ZTF mask, per-bin template / Gaussian cross-track fits, synthetic noise control | `src/trailseer/streak.py`, `pipeline.py` |
| Spectra and fits: Welch PSD, artefact masks, Whittle-likelihood fit of a frozen-flow layer model | `src/trailseer/spectra.py`, `quality.py` |
| Orbits: local SATCAT + TLE store, vectorised SGP4 screening of whole constellations against the ZTF exposure log | `src/trailseer/orbits.py`, `scripts/ztf_find_crossings.py` |
| Archive access: IRSA IBE queries, supervised single-stream download with back-off and resume | `src/trailseer/ztf.py`, `scripts/fetch_supervised.py` |
| Multi-quadrant stitching: SGP4 track, seedless cross-track calibration, quadrant selection | `src/trailseer/stitch.py`, `scripts/ztf_fetch_crossings.py` |
| Wind: ERA5 profiles along each line of sight | `src/trailseer/kinematics.py` |
| Pre-registered tests and their results | `docs/prereg_*.md` |

## Status (December 2026)

- **The wobble is real and well measured.** ZTF streaks give ~0.26″ rms cross-track wobble, 150–8000× above the
  method floor at 5–50 Hz; repeat passes agree to ~0.12 dex. An exploratory check suggests its power grows with
  airmass and PSF width roughly as Kolmogorov turbulence predicts (to be reproduced).
- **Whether its spectrum is set by the satellite's sweep through the turbulence is not settled.** The key test
  compares OneWeb (~1200 km) with Starlink (~550 km): a high-altitude layer predicts a lower spectral "knee" for
  OneWeb, a source fixed in Hz (e.g. telescope vibration) predicts none. Results so far are inconclusive: a
  same-night comparison sits between the two hypotheses; the fitted knee speed depends on signal-to-noise and on
  the fitted band; within a night it follows the sweep geometry (elevation, angular rate) but not the ERA5-based
  wind prediction; and the spectra turn out to have no genuine knee (a featureless power law seen through the
  estimator), so the knee speed was the wrong statistic. In a frozen exploratory test, the wobble amplitude at fixed
  frequency rises within nights with the predicted sweep speed and with airmass. A pre-registered confirmation on 16
  unseen nights (261 passes) did **not** confirm full frozen-flow sweep: the amplitude scales with airmass like
  atmospheric turbulence, but depends on the predicted sweep speed much more weakly than a swept layer with the
  observed spectrum would, and the verdict is close to the decision boundary
  (`docs/prereg_amplitude_confirmation.md`, incl. an independent review). Post-hoc checks also disfavour turbulence
  simply carried past by the wind, and no frozen-flow tilt model tried reproduces all statistics at once.
- **Brightness flicker (December 2026): promising, not confirmed.** Streaks also flicker by ~2%, and a corrected theory of
  swept air fits the Starlink flicker's spectrum, colour and airmass dependence. A pre-registered, blind test predicted that
  the flicker of OneWeb falls more steeply with frequency than Starlink's on the same nights. It first came out as
  "follows the sweep" (m = 1.66 [0.69, 2.63]; 0 = satellite speed irrelevant, 1 = theory). Two independent reviews then
  found that background stars had been subtracted with a different filter than the streak. Corrected, the result is
  m = 0.89 [−0.14, 1.91] (0.99 [0.02, 1.95] in a reviewer's variant that also rebuilds the Starlink reference; not re-run
  by us): on the boundary of undecided
  ([`docs/prereg_oneweb_flicker.md`](docs/prereg_oneweb_flicker.md)). The same fault was then repaired for the Starlink
  flicker, with rules fixed in advance and a validation on real star backgrounds
  ([`docs/spec_flicker_star_control.md`](docs/spec_flicker_star_control.md)): the flicker's own dependence on satellite speed
  and airmass now agrees with swept air, within large errors. The air seen in the flicker gives about 0.5–0.9 of the wobble
  at 15–45 Hz and 0.4–0.65 at 45–75 Hz, and the wobble still follows the satellite's speed too weakly
  ([`docs/theory.md`](docs/theory.md)).
- **Two findings of 25 December 2026 (exploratory).** (1) A line at 81–82 Hz is north–south image motion of about 6 mas:
  it appears as wobble in east–west streaks and as brightness modulation in north–south streaks, at the size the brightness
  theory predicts from the wobble with no free parameter ([`figures/ztf_line81.png`](figures/ztf_line81.png)). (2) Wobble
  and brightness are correlated with a quarter-period shift whose sign follows the ERA5 wind across the streak, as frozen
  wind-carried air predicts; with the winds of other nights the signal vanishes (0 of 200 swaps). Its size is a fifth to a
  third of the prediction. A test on eight unseen nights was pre-registered on 25 December 2026, before any of their images
  was requested ([`docs/prereg_wind_sign.md`](docs/prereg_wind_sign.md)). **Result (29 December 2026): confirmed by the
  pre-registered rule.** A later review puts the strength at about 2.5 to 3 standard deviations. On 394 streak sections from the 8 unseen nights the measured
  signal is +0.163 ± 0.060 of the prediction, and none of 2000 swaps of the nights' wind profiles reaches the true value
  (counted afterwards: of all 14,833 possible swaps three do, the best with a larger gain than the true winds).
  An independent review found no error, but also a second, stronger quarter-period signal that does not follow the wind, so a
  quarter-period link alone is no proof of wind-carried air. It fits image motion that is larger along the horizontal than along the
  vertical (exploratory); the cause is open ([`docs/wind_sign_result/second_signal.md`](docs/wind_sign_result/second_signal.md)).
  Two further runs that guard against numerical noise of the streak fit agree. The signal is a sixth of what a single
  frozen layer would give, and the test says nothing about whether the satellite's speed sets the spectrum.
- **Second wind test, on new nights (31 December 2026): both claims confirmed by the pre-registered rules**
  ([`docs/prereg_wind_test_2.md`](docs/prereg_wind_test_2.md); recomputed from the same data by an independent
  reviewer, an AI process with fresh context, who puts the strength at about 4 standard deviations). On 646 streak sections from 14 new nights of 2022
  and 2023, chosen for varied winds, the link between wobble and brightness follows each night's own ERA5 wind at 6–10 km (layers chosen in advance): +0.439 ± 0.040 of the
  prediction, positive on all 14 nights, and only one of a million random exchanges of the nights' winds does as well. The second
  signal, image motion larger along the horizontal, was fitted alongside and is confirmed as well (13 of 14 nights). The test does not prove that
  wind-carried air makes the link: anything else that acts like a vector turning with the wind would pass too. Shaking of the
  whole image driven by the wind is not a likely cause: the link stays when steady shaking of any direction is allowed for on every night (checked after the result). Why the signal is less than half of the prediction is open.
- **A faster streak fit for new analyses** (December 2026): validated on unused sections with rules fixed in advance, with 4–11% less noise
  than the frozen fit in the median and one answer on different machines ([`docs/spec_own_bins_validation.md`](docs/spec_own_bins_validation.md), with its limits:
  bright, steady streaks).
  Rerunning the wind-sign data with it gives the same result (exploratory).
- **The ZTF pilot is frozen** (December 2026): [`docs/ztf_record.md`](docs/ztf_record.md) lists every test, its
  pre-registration status and result, the post-hoc findings, and what the data do and do not establish. ZTF cannot
  deliver a C_n²(h) profile (one usable half-decade in frequency, no choice of passes).
- **Corrections are part of the record.** A geometry bug in the predicted sweep speed (horizontal instead of
  line-of-sight-transverse velocity) was found by review and fixed in December 2026; the affected statistics were
  re-run and both versions are reported in `docs/`.
- **Next:** a pre-registered star test on ZTF continuous-readout data, if the data can be obtained
  ([`docs/prereg_crm_star_test.md`](docs/prereg_crm_star_test.md)); a forward-model consistency scan on the cached
  data; and, for the method itself, a 20–30 cm telescope with a simultaneous star as the unswept control.

The analyses were pre-registered (`docs/prereg_*.md`, committed before each run); post-hoc checks are labelled as such,
and errors found later are recorded rather than removed.
The commit history was rewritten once, on 2027-01-01, to remove an email address and credit lines; commit ids changed, dates and
results did not (last section of `docs/ztf_record.md`).

## Reproducing

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/feasibility.py          # analytic model -> figures/streak_feasibility.png
.venv/bin/python scripts/aperture_scan.py         # wobble / knee / defocus vs aperture (~1 min)
.venv/bin/python -m pytest                       # unit tests
```

The ZTF analyses need data that is not in the repo (`data/` is gitignored): ZTF images are fetched anonymously from
IRSA by the scripts; historical orbital elements come from the Space-Track yearly bulk files, which require your own
Space-Track account and may not be redistributed; ERA5 is read from the public ARCO-ERA5 store.

## Data and acknowledgements

- ZTF images from the NASA/IPAC Infrared Science Archive (IRSA). ZTF: Bellm et al. 2019, PASP 131, 018002;
  Masci et al. 2019, PASP 131, 018003.
- Starlink streak table of Mróz et al. 2022, ApJL 924, L30.
- ERA5 reanalysis (Hersbach et al. 2020, QJRMS 146, 1999), Copernicus Climate Change Service, CC-BY 4.0, via
  Google's ARCO-ERA5 copy.
- Orbital elements: Space-Track.org (18th Space Defense Squadron), CelesTrak SATCAT, IAU CPS SatChecker.

## License

MIT, see `LICENSE`.
