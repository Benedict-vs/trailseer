# The extra high-frequency noise of real streaks (2026-12-24, exploratory)

**Question.** Above about 400 Hz, real streaks jitter 2.6 times more (in power) than synthetic ones with photon and read noise. Where
does it come from, and does it explain the 20–40% of the wobble at 45–90 Hz that swept air does not give?

**Answer.** **It does not explain the fast wobble.** Its origin is not established. The leading idea is the changing shape of the image,
turned into jitter by the pixel grid, but the simulation of that idea does not reproduce the size (see "Not understood", and the
correction after review 4 at the end). All data here had been seen before; nothing was pre-registered.

## What the extra noise is
| Finding | Numbers |
|---|---|
| It depends on the angle between streak and pixel rows | extra floor 0.4e-6 arcsec²/Hz within 5° of the rows, 1.6e-6 near the diagonal (30–45°) |
| In every satellite group, so not a property of the satellites or their direction | exponent of sin 2α positive in both Starlink samples, OneWeb, and all four Starlink classes (2–12 SD) |
| Part of it sits at the rate at which the streak crosses pixel rows | 2.6 times the floor within ±20 Hz, spread over ±50 Hz by the wobble |
| The profile changes shape along the streak | scatter around the fit near the streak centre 4–9 times that of synthetic streaks; neighbouring pixels along the streak share it (correlation up to 0.68, synthetic 0) |
| No repeatable error with position inside the pixel | explains < 1% of the jitter, 0.003 px, same as the null (streaks within 5° of the rows cannot be judged) |
| Brightness is affected too | floor 1.4 times photon noise. **Corrects 1.04–1.15 quoted earlier**, which ignored that resampling the image lowers the floor by 0.81 |

- **The shape changes are mostly atmospheric.** They are stronger when the wobble is stronger (ρ = 0.53–0.68), and their spectrum has the
  shape of simulated turbulence.
- **Not understood:** the lean of the real profile has 3–5 times the simulated power. The simulated extra floor is −4e-8, −2e-8 and
  +5e-8 arcsec²/Hz at 3°, 15° and 45° (16 streaks each, no uncertainty computed), against 5e-8, 3e-7 and 1e-6 in the data. So the
  simulation reproduces neither the size nor, with any confidence, the trend with angle.

## Why it does not explain the fast wobble (45–90 Hz)
1. The power at 45–90 Hz relative to 15–45 Hz is the same at all angles (0.92–1.04), while the extra noise changes fourfold.
2. A fit that also lets the profile lean measures the true centre of light. It changes the 45–90 Hz power by −4 ± 2% (−8 ± 2% for
   bright streaks), and the 15–45 Hz power by −6 to −8%.
3. Sections with a stronger lean have no more power at 45–90 Hz (ρ = +0.07, p = 0.39).
4. In wave-optics simulations with two and with four layers, the wobble is the sum of the layers' tilts (0.90 ± 0.03 and
   0.92 ± 0.03 at 45–90 Hz), although the image shape changes.

**So the fast wobble is real motion of the centre of light.**

## What it does affect
- **90–150 Hz:** streaks at 4–12° to the pixel rows have the crossing rate in or near this band. Their relative power is 1.14–1.23, against 0.70–0.72 for
  streaks at more than 20°. Use only the latter in this band.
- **A better fit:** the linearised version of the frozen fit (±8 px, smoothed start values) has a 23% lower noise floor (28% for bright
  streaks) with the same power at 15–150 Hz (0.98–0.99), and is much faster. Not adopted for any published number.

## Telescope vibration at 45–90 Hz
The test with two satellites in the same exposure (8 pairs), repeated in this band: no common motion (p = 0.37). A common share of
0.3 is excluded (p = 0.01), 0.25 is borderline (p = 0.055). Shake can therefore still supply part of the missing 20–40%.
**It is the main candidate left that has not been excluded.**

## Scripts
`ztf_noise_floor.py`, `ztf_pixel_phase.py`, `ztf_streak_residuals.py`, `ztf_shape_fit.py`, `sim_streak_pixels.py`, `sim_streak_layers.py`,
`ztf_simul_common_motion.py --band 45 90`. Logs in `data/ztf/`.

## Correction after review 4 (2026-12-24)
- An independent reviewer pointed out that the first version of this note stated the origin as established. It is a hypothesis.
- **Against a pure image-shape origin:** in a joint fit the extra floor also falls with streak brightness (exponent −0.37 ± 0.05 here,
  −0.45 ± 0.03 in the reviewer's fit) and it correlates with the photon-noise floor of the synthetic streak. A shape term at fixed
  turbulence would not depend on brightness. A noise-model or detector contribution is therefore not excluded.
- The numbers of the first table come from `data/ztf/noise_floor.csv`; `scripts/ztf_noise_floor_table.py` reproduces them.
- The two-satellite limit at 45–90 Hz is a limit on frequency-weighted power (the test correlates the time derivative of the wobble),
  and motion along one sky axis only is hardly tested. See `docs/ztf_record.md`, review 4.
- **"In every satellite group" was too strong for the size.** The extra floor at 30–45° over that within 5° is 5.9 (Starlink 2019–21),
  5.3 (Starlink 2022, exploratory) and 1.7 (Starlink 2022, confirmation sample). It grows with the angle in every sample, but not by
  the same factor; OneWeb has too few sections at either end.
- The faster fit of this note was tested against known answers and **not adopted** (`docs/spec_fit_validation.md`).
