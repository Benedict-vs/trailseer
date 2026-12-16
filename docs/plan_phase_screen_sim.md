# Plan: phase-screen streak simulation (written 2026-12-16, not started)

## Question
What does ZTF show if the wobble is 100% swept frozen-flow turbulence? So far the data have only been compared with
the analytic G-tilt model (`forward_model.tilt_psd`), and the independent review of 2026-12-14 showed that model does
not describe the measured spectra: the data are a featureless ~f^-2 over 10–150 Hz with flat f²P, while the model
predicts a fall-off. The confirmation test (`docs/prereg_amplitude_confirmation.md`) measured
amplitude(25 Hz) ∝ V^0.40 [−0.02, 0.71] at fixed airmass (exploratory 0.61); full sweep was assumed to give V^1.
The simulation decides whether that expectation, and the spectral shape, are right for the real measurement chain.

## Components
1. **Phase screens** (`src/trailseer/screens.py`): multi-layer von Kármán (heights e.g. 0, 2, 5, 10, 15 km; C_n²
   weights from Hufnagel–Valley 5/7 and variants; L0 = 25 m), FFT generation plus subharmonics for the low-order
   (tilt-dominant) modes. Each screen is a long strip, because the beam footprint sweeps ~400 m across a 10 km layer
   during one ZTF crossing (138 m/s × ~3 s). Pupil sampling ≲ r0/3; seeded RNG.
2. **Geometry**: real passes from our samples (angular rate, direction, elevation, range from the manifests and
   `kinematics`). Per time step (~0.5 ms = one pixel along track) the footprint in each layer moves by wind + sweep
   (line-of-sight-transverse, as `kinematics.los_transverse`). Include the satellite's finite range (ZTF focuses at
   infinity: defocus ~D/R ≈ 0.5″ at 550 km) and finite size.
3. **Rendering** (`src/trailseer/render.py`): per time step the short-exposure PSF from the annular 1.24 m pupil
   (ε = 0.47) and the summed layer phase; accumulated along the moving track into a ZTF-like quadrant (1.012″/px,
   sky, read noise 8.7 e⁻, gain 6, real streak brightness), so along-track smear and pixel integration are physical.
4. **Extraction with the frozen pipeline**: `pipeline.analyse_frame(..., trim_dark=True)`, the v2 quality chain and
   `ztf_amplitude_test.amplitude()` unchanged; compare spectra and amplitude statistics with the real data.
5. **Experiments**:
   - E1 one swept 10 km layer; E2 realistic multi-layer profile with ERA5-like winds;
   - E3 sweep-speed series at fixed turbulence: amplitude exponent that full sweep actually produces (1, or ~0.5?);
   - E4 the same turbulence for a star (no sweep): the unswept reference;
   - E5 (optional) a fixed-in-Hz vibration added on top.
6. **Validation first**: the simulated single-layer G-tilt PSD must match `forward_model.tilt_psd` where that model is
   valid (pure tilt, no pixelisation); recovery of known inputs through the pipeline. Tests in `tests/` (pytest).

## Pre-specified reading (to be committed before E1–E5 are run)
| Simulation result | Meaning |
|---|---|
| Featureless f^-2 and amplitude exponent ~0.5 | ZTF consistent with full sweep; the analytic model was the problem |
| Clear knee and exponent ~1 | about half the ZTF wobble is something else; ZTF cannot profile turbulence |
| Star-like spectra, no sweep dependence | the streak method itself is weak at this aperture |
Thresholds (e.g. exponent interval separating 0.5 from 1, knee criterion) fixed in that pre-specification.

## Optional extension: own kit
The same code at 72 mm refractor + Canon 77D (1.83″/px, Bayer, ~30% throughput) and the 30 mm guide scope + ASI120MM:
streak vs star-video contrast, photon-noise limit at 100–500 Hz, exposure plan for a first night (+~1 day).

## Open decisions (Benedict)
1. Scope: ZTF only, or ZTF + own-kit predictions (recommended: both; the own-kit part plans the first night).
2. Framework: NumPy reference implementation first (faster to get right, easy to test) with a JAX port only if
   speed or differentiability is needed, or JAX from the start as `CLAUDE.md` Stage 1 suggests. Compute is moderate
   (thousands of small FFTs per streak × passes × realisations): laptop CPU suffices; IWR GPUs only for hundreds of
   realisations.

## Effort
~3–5 days of building and testing (+1 day for own kit). Deliverables: `screens.py`, `render.py`, tests, a validation
figure, one script per experiment, a pre-specification note, and a results section here.

## Context to keep
- Pitfalls list in the local `CLAUDE.md` (pgrep self-match, reparametrisation trap, legends hiding points, log-axis
  tick overlap, `s += X if c else s`).
- The ZTF star-data email (Daniels/Bianco) was sent 2026-12-11; suggest one reminder after ~2 weeks if no reply.
- ZTF fetching is stopped (review: more nights of this geometry do not break the rate–airmass degeneracy).
