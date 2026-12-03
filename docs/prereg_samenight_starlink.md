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
