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
