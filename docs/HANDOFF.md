# TrailSeer — streak tomography: full handoff

Profiling atmospheric turbulence (and upper-level wind) from the cross-track wobble of satellite streaks in ordinary long exposures.

Status as of 24 Nov 2026: idea + analytic feasibility model + prior-art search done. No simulation pipeline, no real data yet.
Living doc version (with comments): https://claude.ai/artifact/QtyxBwWAuxm8cNMeAjfdA8

---

## 1. Summary

- A streak is a time axis: each pixel along it is a different instant. Its cross-track centroid is a ~3 kHz tip-tilt time series from one frame on any CCD/CMOS.
- As the satellite moves, the line of sight sweeps through each turbulent layer at a **pseudo-wind** ∝ layer height. High layers wobble fast, low layers slowly → the wobble spectrum encodes C_n²(h).
- **Feasibility (model):** 20 cm telescope, mag-6 satellite → the 10 km layer sits 2–3 orders of magnitude above centroid noise from ~20–600 Hz; ground layer dominates < ~15 Hz. Ground vs high separation is robust; mid-altitude resolution from one streak is weak.
- **Sweet spot:** apertures ~10 cm – 1 m. Large telescopes (Rubin 8.4 m) fail: wobble slows, shrinks and is swamped by the satellite's defocus blur.
- **Novelty:** the altitude-from-satellite-motion physics is established (1990, 2016, 2025 — see §6). No paper found combining satellite streaks/trails with turbulence profiling, angle of arrival or pseudo-wind (ADS full-text search, 24 Nov). **The new claim is the passive measurement method**: from the streak in ordinary images, no wavefront sensor, no laser, no tracking; plus archive mining.

## 2. Measurement

1. Find streak; rotate so streak ∥ x.
2. For each cross-section (pixel column along the streak), fit the cross-track centroid (Gaussian/Moffat or windowed centroid). Along-track component is degenerate with timing/ephemeris → ignore.
3. Convert pixel index → time via satellite angular rate (from TLE/SGP4 for the exact pass). ~0.8°/s ≈ 2850″/s near zenith for Starlink; at 0.78″/px → Δt ≈ 0.28 ms.
4. Remove a low-order polynomial (absorbs TLE/orbit errors; also removes real low-f turbulence — sets the lowest usable frequency).
5. Residual = atmospheric tip-tilt time series → PSD (Welch) → fit layered model.

## 3. Physics

**Pseudo-wind** (standard in laser-satcom link modelling):

    V_ps(h) = (h − h_OGS)/(h_sat − h_OGS) · v⊥      ≈ v⊥ · h / h_sat

Starlink (550 km, 7.6 km/s): ~28 m/s at 2 km, ~138 m/s at 10 km, 0 at ground. OneWeb (~1200 km, ~7.3 km/s): ~60 m/s at 10 km.

**Layer corner frequency** (frozen flow, tilt decorrelates when the D-wide footprint slides ~1 aperture):

    f_c ≈ 0.3 · |V_wind(h) + V_ps(h)| / D

Streak-perpendicular G-tilt PSD per layer: ∝ f^(−2/3) below f_c (flattened by outer scale L0), ∝ f^(−11/3) above (G-tilt; Z-tilt would fall as f^(−17/3); `spectra.LayerShape` gives −3.66).

**Inversion:**

    S(f) = Σ_h C_n²(h) Δh · Φ_tilt(f; V_eff(h), D)

- Height: corner frequency → V_eff → subtract wind → divide by v⊥/h_sat.
- Strength: each layer's tilt variance depends only on C_n²(h)Δh and D, not on speed.
- Wind (two-satellite trick): opposite crossing directions give f₊ ∝ V_ps + V_wind, f₋ ∝ V_ps − V_wind. Half-sum → height, half-difference → along-track wind. Different orbit heights (Starlink vs OneWeb) give independent kernels too.
- **Elevation does NOT give kernel diversity:** range and airmass scale together, so V_ps(h) ≈ v⊥·h/h_sat is ~independent of elevation (138 vs 153 m/s at 80° vs 30°). Diversity must come from orbit height and crossing direction.
- Bonus: 10 km corner shifts by ~±V_jet with crossing direction → jet-stream wind at the tropopause.

## 4. Feasibility model results (`scripts/feasibility.py`, `figures/streak_feasibility.png`)

Setup: analytic one-axis G-tilt temporal PSD perpendicular to streak; von Kármán, L0 = 25 m; λ = 550 nm; frozen flow with V_eff = wind + pseudo-wind; r0 = 10 cm at zenith (~1.1″ seeing): ground 55% (5 m/s), 2 km 15% (10 m/s), 10 km 30% (30 m/s jet). 0.78″/px, satellite at 550 km, elevation 80°.

| Layer | V_eff (m/s) | Pseudo-wind (m/s) | f_c (Hz) | Tilt rms (″) |
|---|---|---|---|---|
| Ground | 5 | 0 | 7.5 | 0.25 |
| 2 km | 37 | 28 | 55 | 0.13 |
| 10 km | 167 | 138 | 250 | 0.19 |

Photon budget: mag 6 through 20 cm (50% throughput) → ~260 e⁻ per 0.28 ms sample; σ_c ≈ 0.4″/√N ≈ 0.025″; white floor ~3.4×10⁻⁷ arcsec²/Hz to 1.8 kHz Nyquist. Mag 7 raises floor ~2.5× — 10 km layer still clear.

Takeaways: ground vs high separation robust (corner frequencies ~30× apart); 2 km layer mostly hidden under the 10 km layer's flat part → ~2 altitude bins + shape per streak. Total 0.35″ rms vs 0.42″ analytic (infinite L0) — consistent with L0 = 25 m.

Model omissions: mount jitter, scintillation-induced centroid bias, finite streak length/windowing, real wind ⟂ track only roughly, idealised layer spectra (no phase-screen sim yet).

## 5. Aperture dependence (`scripts/aperture_scan.py`)

| Aperture | Ground f_c (Hz) | 10 km f_c (Hz) | Total wobble rms (″) | Defocus blur D/range (″) |
|---|---|---|---|---|
| 0.2 m | 7.5 | 250 | 0.35 | 0.07 |
| 1.2 m (ZTF-class) | 1.25 | 42 | 0.21 | 0.44 |
| 8.4 m (Rubin-class) | 0.18 | 6 | 0.06 | 3.1 |

1. f_c ∝ V/D → everything 40× slower at 8.4 m; ground layer becomes a bend the orbit polynomial eats; rest crowds < 10 Hz with telescope vibration.
2. Aperture averaging + outer scale shrink wobble (0.35″ → 0.06″).
3. Satellite at 550 km is out of focus for a telescope focused at infinity: blur ≈ D/range, ~50× the wobble at 8.4 m.
Below ~10 cm, photons/ms run out. 20–30 cm amateur scopes ≈ ideal; ZTF 1.2 m usable for archive work.

## 6. Prior art and novelty

| Work | Year | What | Difference |
|---|---|---|---|
| Krause-Polstorff & Walters, Appl. Opt. (https://core.ac.uk/download/36736303.pdf) | 1990 | C_n² profiling from scintillation of an 820 nm laser on a relay-mirror satellite; motion + spatial filters; theory only | Active laser; scintillation not image motion; special receivers; never demonstrated |
| Churnside & Clifford, SPIE 1115 + earlier airplane work | 1987–89 | Spatio-temporal filtering of scintillation from moving/filtered source | Same moving-source principle; scintillation; dedicated hardware |
| Lutomirski & Buser, Appl. Opt. 13, 2869 | 1974 | Angle-of-arrival power spectrum when tracking a moving point source | Theory basis for the spectra; no profiling |
| **Hart, Jefferies & Hope, SPIE 9982, 998207** (doi:10.1117/12.2257358) | 2016 | 3D layered wavefront from a single guide star if telescope tracks with non-uniform angular velocity (satellites) | **Closest conceptual match.** Needs WFS + tracking; aim is imaging reconstruction |
| Petit et al., Opt. Eng. 55, 111611 (doi:10.1117/1.OE.55.11.111611) | 2016 | Channel characterisation incl. multi-Gaussian turbulence-profile model from SH-WFS on SOTA LEO downlink | WFS on active laser downlink |
| Ma et al., SPIE 9906 | 2016 | Star trail on frame-transfer CCD as ~1 ms exposures → seeing | Static star → no altitude info; special readout |
| Nir et al., arXiv:1806.04204 | 2018 | Notes streak wobble from tracking errors + astrometric scintillation | Nuisance only |
| Laidlaw et al., Appl. Opt. | 2021 | Layer velocities from single-source (GEO) SH-WFS | WFS; real wind only |
| Birch et al., RINGSS on LCRD (arXiv:2403.04148) | 2024 | First profile from a satellite laser-comm downlink (GEO) | Active GEO beam; dedicated instrument |
| Arvis et al., STORM, Appl. Opt. 64, 9586 | 2025 | ML profile from single speckle images; simulation | Speckle; not passive streaks |
| **Frost et al., Opt. Express 33, 45142 (= arXiv:2509.08866)** | 2025 | Decomposes laser-downlink wavefront into layers using apparent wind ∝ height (LEO) | **Same altitude lever**, but WFS + active downlink, for AO uplink pre-compensation |
| Fouchier/Jabet et al. (Miratlas), SPIE 12877 / 12266 | 2022–24 | Passive turbulence profiling from solar scintillation | Passive & commercial; different source/observable |
| OmegaCAM streaks arXiv:2606.30286; synthetic-tracking NEA astrometry arXiv:1805.01107 | 2018, 2026 | Turbulence-induced streak deviation treated as noise | Nuisance only |
| Laser-satcom link design (PICOLO bench JATIS 9(4) 049002; BER-vs-slew OE 64 058104; etc.) | ongoing | Pseudo-wind (~150 m/s) as a modelling parameter | Forward modelling, not measurement |

**ADS full-text search log (SciX, 24 Nov):**

| Query | Hits | Relevant |
|---|---|---|
| full:"satellite streak" full:"turbulence profile" | 0 | – |
| full:"satellite trail" full:"turbulence profile" | 4 | none |
| full:("satellite streak/s" OR "satellite trail/s") full:"angle of arrival" | 3 | none |
| full:"pseudo-wind" full:"turbulence profile" | 10 | Frost 2025 only |
| full:"apparent wind" full:"turbulence profile" full:"satellite" | 23 | Hart 2016, Petit 2016, Frost 2025 |
| abs:(turbulence profile/profiling/profiler) abs:satellite abs:(passive OR sunlit OR streak OR trail OR tracking) | 10 | Miratlas only |
| SPIE DL: "satellite streak" "turbulence profile" | 0 | – (further SPIE queries blocked by CAPTCHA) |

**Still apparently new:** angle-of-arrival from a passive sunlit satellite; time series read off the streak in a single ordinary exposure; orbit height + crossing direction as kernel diversity for a passive profiler; mining survey archives (ZTF, DECam, OmegaCAM) for historical profiles. **Paper framing:** a new cheap passive *measurement method*, not a new principle. Cite Hart 2016, Frost 2025, Krause-Polstorff 1990, Lutomirski & Buser 1974.

**Outstanding:** remaining SPIE DL full-text queries (e.g. `"satellite trail" "turbulence profile"`, `"satellite streak" "atmospheric turbulence"`, `"apparent wind" "turbulence profile" passive`).

## 7. Confounders / open problems

- **Mount jitter / wind shake** (biggest risk): lands in the ground-layer band; common to the frame; field stars carry no timing. Options: accelerometer on tube, guide-camera logs, multiple streaks per night.
- **TLE errors:** smooth → polynomial; caps lowest frequency.
- **Wind degeneracy:** single streak measures |V_wind + V_ps|; need opposite crossings / different orbits; perpendicular wind adds in quadrature.
- **Satellite itself:** ~0.75″ (2 m at 550 km) static blur; glints/tumbling change brightness, could bias brightness-weighted centroid.
- **Rolling-shutter CMOS:** known row time skew → model it.
- **Scintillation:** modulates brightness along streak — nuisance for centroiding but a second, h²-weighted profiling observable.
- **Finite range:** spherical wave from ~550 km; footprint shrink at 10 km ~2%.
- **Statistics:** 1–2 s streak → few thousand samples; noisy per-bin PSD → average several streaks within minutes.
- **Validation:** ERA5/radiosonde 200 hPa winds; DIMM/MASS/SHIMM where co-located.

## 8. Exploration plan

1. **End-to-end simulation (JAX).** Question: how many streaks pin down 2–3 altitude bins + wind?
   - Multi-layer von Kármán phase screens translated at wind + pseudo-wind; render synthetic streak frames incl. detector noise, rolling shutter, mount jitter.
   - Extract centroids, detrend, fit layer strengths/heights/winds via a differentiable spectral forward model.
   - Deliverable: recovered vs input profile; error vs satellite magnitude and number of streaks.
2. **One real pass, 20–30 cm telescope.** Starlink + OneWeb on one night, opposite crossing directions; sidereal tracking; fast-readout CMOS; accelerometer log. Compare inferred 200 hPa wind with ERA5.
3. **Archive pilot (ZTF 1.2 m).** ~100 Starlink streaks from one season; does inferred high-layer power track jet-stream strength?
4. **Write-up** if 1–3 hold: PASP / MNRAS / Applied Optics + open-source pipeline.

## 9. Who could use it

Direct: Miratlas (FR, atmospheric intelligence for satcom), Cailabs (FR, TILBA-OGS ground stations; OGS-as-a-service with RBC Signals), KSAT (NO, ESA Optical Nucleus Network), Astrolight (LT, OGS network). Adjacent: Tesat-Spacecom (DE), SpeQtral (SG, QKD), MZA Associates (US, turbulence profilers), Vyoma (DE), ALPAO / Synopta (AO). Data source + user: ExoAnalytic (US, 350+ telescopes; reported acquired by Anduril), Spaceflux (UK), Digantara (IN, MOSAIC). Distributed data: Unistellar/SETI (12,000 × 114 mm scopes). Non-commercial: ESO, Rubin, DLR/ESA OGS, ANAtOLIA (ESA site testing).

## 10. Appendix — discarded idea (bell tomography)

Church bells as free sources for urban acoustic travel-time tomography (reciprocal t± = L/(c ± v)). Dropped: acoustic tomography is decades old and opportunistic sources (drone noise, Finn et al.) already used. The two-satellite sum/difference trick is its optical analogue.
