# Same-night Starlink control on the OneWeb nights (pre-specified 2026-12-03, before any Starlink image of these nights)

**Purpose.** The OneWeb (2022) vs Starlink (2019–21) contrast is confounded with epoch, season, wind, telescope state,
SNR and streak geometry. Starlink passes on the *same nights* as the OneWeb passes remove epoch, season, wind and
telescope state. The OneWeb side is already analysed (v1 and pipeline v2); this control is therefore partly post hoc.
It is not the confirmation test (that comes later, on new nights).

**Sample (fixed now).** From `ztf_find_crossings.py --prefix STARLINK-` on the 12 OneWeb nights with usable passes
(local orbits: Space-Track 2022 bulk file; cached CelesTrak catalogue): candidates within 5.3 deg of the field centre
that are within 0.5 h of any of the 62 OneWeb passes in `manifest_oneweb.csv`, plus all polar-shell (i > 90 deg)
candidates on those nights: 336 candidates (`data/ztf/crossings_starlink_samenight.csv`), fetched in order of time
distance to a OneWeb pass. All are fetched unless IRSA becomes unusable; if stopped early, analysis uses what exists.

**Pipeline.** v2 exactly as frozen (`docs/prereg_pipeline_v2.md` incl. amendments, `quality.py`, `ztf_v2_rerun.py`
quadrant function). Starlink passes need >= 1 usable quadrant, OneWeb >= 2 (as before).

**Statistics.**
- Primary: per night n with >= 1 usable OneWeb and >= 2 usable Starlink passes,
  D_obs(n) = median log V(OneWeb, n) − median log V(Starlink, n) and
  D_pred(n) = the same for log |w(10 km) − v_fp(10 km)| (ERA5, `ztf_oneweb_wind.py` estimator);
  Δ = mean over nights of [D_obs(n) − D_pred(n)], night bootstrap (4000).
  Atmosphere (10 km layer): Δ = 0. Fixed in Hz: D_obs = 0, i.e. Δ = −mean D_pred (reported).
- Also reported: pooled kernel-only b on same nights (kernel ratio), and Starlink-2022 median V vs the 2019–21
  sample's 160 m/s (v2) as an epoch/instrument check; polar-shell Starlink vs OneWeb separately (same orientation
  class); within-night pass-level slope of log V on log V_pred(10 km).
- Elevation/pixel-rate regression (log V on log kernel and log pixel rate, (night, satellite) cluster bootstrap)
  on the combined same-night sample.

## RESULT (2026-12-07; `scripts/ztf_samenight_analysis.py`, `figures/ztf_samenight.png`)
Fetch: 190 Starlink passes on all 12 OneWeb nights, 700 quadrants; v2: 0 errors, 630 usable (cuts: lit 1, SNR 14,
shape 55, edge 0); 187 passes (36 polar shell). Epoch check: Starlink-2022 median V 145 m/s vs 160 m/s (2019-21, v2):
-0.04 dex, so the instrument/epoch offset between the samples is small.

| Pre-specified statistic | Result | Atmosphere (10 km) | Fixed in Hz |
|---|---|---|---|
| **Primary Δ** (7 nights, night bootstrap) | **+0.077 dex, 68% [+0.016, +0.134], 95% [-0.049, +0.180]** | 0 | +0.256 |
| Same-night kernel-only b | 0.50, 95% [0.18, 0.89] | 0.71 (wind-aware) | 0 |
| Polar shell only (8 nights, 26 SL passes) | Δ = +0.125, 95% [+0.011, +0.211] | 0 | |
| Within-night slope of log V on log V_pred(10 km), N = 207 | +0.22, 95% [-0.12, +0.67] | 1 | 0 |
| log V on log kernel + log pixel rate, (night, satellite) cluster bootstrap | b = +0.28 ± 0.15, c = +0.05 ± 0.14 | b 1, c 0 | b 0 (pixel-fixed: c 1) |

Reading:
- Primary: fixed in Hz is outside the 95% interval; atmosphere-at-10-km is inside it (at the 2.5% edge of the
  68% interval). Pixel-rate-fixed artefact (c = 1) is excluded: 0.95 below 1, ~7 bootstrap SD.
- The within-night slope excludes 1: inside a night V does not track the ERA5 10 km prediction. Injection (below and
  `prereg_pipeline_v2.md`) recovers per-pass V without such attenuation, so this is not a pipeline effect.
- **Caveat on independence:** this control uses the same v2 pipeline and keeps the SNR and Nyquist asymmetry between
  the constellations (OneWeb: lower SNR, Nyquist ~410 Hz vs ~860 Hz). The post-hoc checks of 2026-12-07 show that
  b is sensitive to exactly these (b ≈ 0.22 with a 5-200 Hz band or SNR-matched Starlink; `prereg_pipeline_v2.md`).
  The same-night result is therefore not an independent confirmation of b ≈ 0.5.

Post hoc (not pre-specified):
- 4 of the 7 primary nights rest on a single OneWeb pass. Night 2022-11-07 (1 OneWeb pass, D_obs = -0.58 vs
  D_pred = -0.36) pulls Δ down; without it Δ ≈ +0.13, halfway between the hypotheses.

## Kernel correction (2026-12-10; `scripts/ztf_kernel_fix.py`, `data/ztf/kernelfix.log`, `figures/ztf_kernel_fix.png`)
**Bug** (found by a fresh-context review, confirmed): x10 and V_pred(10 km) used the horizontal piercing-point
velocity |w − v_fp|; frozen flow needs its component transverse to the line of sight (`kinematics.los_transverse`).
Check: the corrected kernel equals ω·h/sin(el) from the measured streak rate to 0.1% (median 0.999, 5–95% 0.986–1.010).
Old/new kernel: Starlink 2019-21 1.10 (r = 0.84), OneWeb 1.05 (r = 0.60), **Starlink 2022 1.25, 10–90% 1.02–1.73,
r = −0.16**, so all same-night kernel-dependent statistics above used an essentially wrong kernel.

| Statistic (same estimator, same passes) | Old (horizontal) | Corrected (transverse) |
|---|---|---|
| Headline v2 b, OneWeb vs Starlink 2019-21 | 0.54 [0.33, 0.82] | 0.55 [0.32, 0.81] (kernel ratio 2.12 → 2.09) |
| **Same-night primary Δ** (7 nights) | +0.077; boot [−0.044, +0.178]; t [−0.078, +0.231] | **+0.035; boot [−0.107, +0.163]; t [−0.151, +0.220]** |
| Fixed-in-Hz value of Δ; t-test p | +0.256; p = 0.030 | +0.214; p = 0.056 |
| Same-night kernel-only b (wind-aware atmosphere) | 0.50 (0.71) | 0.58 (0.69) |
| Polar shell Δ (8 nights) | +0.125 [+0.014, +0.213] | +0.124 [−0.015, +0.236] |
| Within-night slope on log V_pred(10 km), all | +0.22 [−0.13, +0.67] | +0.25 [−0.03, +0.58] |
| log V on log kernel + log pixel rate | b +0.28 ± 0.15, c +0.05 ± 0.14 (corr 0.19) | **b +0.68 ± 0.21, c −0.35 ± 0.17** (corr 0.71) |

The 7-night percentile bootstrap is too narrow (pre-specified, kept for record); the t-interval is the honest one.
With it, the primary result is **inconclusive**: atmosphere (Δ = 0) inside, fixed in Hz at p ≈ 0.06.
Corrected regression vs the pixel-fixed point: since kernel = ω·h/sin(el) and pixel rate ∝ ω exactly, the
kernel + rate fit and the post-hoc rate + sin(el) fit below are the SAME fit reparametrised (p = b + c, q = −b).
Pixel-fixed is (p, q) = (1, 0): p is ~3.7 SD and q ~3 SD away (correlated), not "~8 SD". All separation between
sweep and pixel rate comes from the elevation term, which is also airmass (amplitude, SNR), so it is weaker than
the SDs suggest.

Post hoc (exploratory, many specifications; within-night, night fixed effects, night bootstrap 95%):
- Slope of log V on the corrected **kernel alone** (no wind): Starlink 2022 +0.70 [+0.26, +0.94]; with log SNR as
  covariate +0.52 [+0.04, +0.85]; Starlink 2022 + OneWeb +0.42 [+0.06, +0.81]. On the wind-aware V_pred only +0.25.
  So V tracks the sweep geometry within nights, but adding ERA5 10 km winds makes the prediction worse, not better.
  Either the turbulence that sets the knee is not at 10 km with ERA5 winds, or the kernel dependence is partly the
  correlated pixel rate (r = 0.71).
- Same fit as the corrected kernel + rate regression, reparametrised: log V on log pixel rate + log sin(el) ((night, satellite) cluster bootstrap SD): p = +0.33 ± 0.18,
  q = −0.67 ± 0.22 (swept (+b, −b); pixel-fixed (+1, 0); fixed in Hz (0, 0)); with log SNR: p = +0.14 ± 0.21,
  q = −0.57 ± 0.23, SNR +0.12 ± 0.05. The elevation term is the clearest sign of a geometric (sweep-like) dependence.
