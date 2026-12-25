# Theory: what the air does to a satellite streak (2026-12-24)

How a satellite's streak responds to turbulence in position and in brightness, which predictions have been tested, and what is
left unexplained. Formulas checked by `scripts/theory_checks.py`; wave-optics checks by `scripts/sim_streak_waveoptics.py` and
`scripts/sim_streak_ground.py`.

**Summary**
1. One layer of turbulence swept by the satellite makes the streak wobble *and* flicker. Both spectra follow from the same
   phase screen, with no free constant between them.
2. Flicker over wobble power is $g\,(2\pi f/\omega)^2$, with $\omega$ the satellite's angular speed and $g$ = 3–6 at 25 Hz for any layer between
   6 and 14 km. Turbulence strength cancels and height nearly does. The measured level agrees to 0–40%; air moved by the wind alone would be off by a factor of 40.
3. If the air has one of the profiles that fit the flicker spectrum, swept high-altitude air gives about 0.6–0.9 of the wobble power at
   15–45 Hz and about half of it above 45 Hz. Over all profiles tried the range is 0.4–1.2.
4. Unexplained: the weak dependence on the satellite's speed, in the wobble **and** in the flicker, and part of the fast wobble.
5. **No test on unseen data has confirmed the sweep.** The one pre-registered flicker test (OneWeb) is undecided after a correction
   (section 6). Corrections of 2026-12-24 after two independent reviews are marked "review 4".

## 1. Geometry
- The satellite moves at angular speed $\omega$ along $x$; $y$ is across the streak. A layer lies at distance $z = hX$ along the line
  of sight ($X$ = airmass).
- The line of sight crosses the layer at the beam speed $b = \omega z$. The air moves with the wind $\mathbf w$ (component
  transverse to the line of sight). Relative velocity:

$$\mathbf v = \omega z\,\hat{\mathbf x} - \mathbf w$$

- **Frozen flow:** the pattern does not change while it crosses the 1.2 m aperture. A spatial frequency $\boldsymbol\kappa$ [cycles/m]
  appears at $f = \boldsymbol\kappa\cdot\mathbf v$.
- Typical Starlink pass: $\omega \approx 6\times10^{-3}$ rad/s and about 120 m/s at 10 km. OneWeb: about 80 m/s. The wind (10–50 m/s) is not
  negligible.

Phase spectrum of a layer with strength $J = C_n^2\,dz$ (along the line of sight) and outer scale $L_0$:

$$\Phi_\varphi(\kappa) = 0.0229 \cdot 0.423\left(\frac{2\pi}{\lambda}\right)^2 J\,\left(\kappa^2 + L_0^{-2}\right)^{-11/6}$$

$A(\kappa)$ is the filter of the annular aperture.

## 2. Position: the wobble
The centre of light of the image moves with the mean phase gradient over the aperture (G-tilt). Across the streak, for motion
along $x$ and $V = |\mathbf v|$:

$$P_\theta(f) = \frac{2}{V}\int d\kappa_y\,(\lambda\kappa_y)^2\,\Phi_\varphi(\kappa)\,|A(\kappa)|^2, \qquad \kappa_x = f/V$$

- **Scaling law:** $P(f;V) = \Phi(f/V)/V$. If the spectrum falls locally as $f^{-s}$, the power at fixed $f$ grows as $V^{\,s-1}$. A measured
  $f^{-2}$ therefore demands a power proportional to $V$.
- **Limits:** $f^{-2/3}V^{-1/3}$ for $f \ll V/D$ (no outer scale), $f^{-11/3}V^{8/3}$ for $f \gg V/D$. ZTF works in the bend between them:

| | slope 15–45 Hz | slope 45–90 Hz | exponent of $V$ at 25 Hz | at 64 Hz |
|---|---|---|---|---|
| $L_0$ = 8 m | −1.9 | −2.5 | +0.8 | +1.9 |
| $L_0$ = 25 m | −2.2 | −2.6 | +1.1 | +2.0 |

(10 km layer, 119 m/s.) The bend at $V/D \approx 100$ Hz is so gentle that no "knee" is visible.

## 3. Brightness: the flicker
A pixel of the streak records light per unit streak *length*, not the light entering the telescope. Two effects combine:

1. **Focusing.** Curvature of the wavefront changes the light entering the aperture: $\delta I/I = z\,\nabla\!\cdot\boldsymbol\theta$.
2. **Image speed.** The image runs along the streak at $\omega + \dot\theta_x$, with $\dot\theta_x = (\mathbf v\cdot\nabla)\theta_x$. A faster image leaves less light
   per unit length: $-\dot\theta_x/\omega$.

$$\frac{\delta F}{F} = z\left(\partial_x\theta_x + \partial_y\theta_y\right) - \frac{(\omega z\,\partial_x - \mathbf w\cdot\nabla)\,\theta_x}{\omega}
= z\,\partial_y\theta_y + \frac{(\mathbf w\cdot\nabla)\,\theta_x}{\omega}$$

The along-track focusing cancels exactly. In still air a streak is a photograph of a uniform line through a fixed screen, and a
lens cannot change surface brightness. Only focusing *across* the streak, and a wind term, survive. In Fourier space:

$$P_F(f) = \frac{2}{V}\int d\kappa_\perp\; 4\,\Phi_\varphi(\kappa)\,|A|^2\,(\pi\lambda z)^2\left(\kappa^2 - \frac{\kappa_x f}{\omega z}\right)^2$$

- **Independent of colour** and proportional to $z^2$: air near the ground wobbles the streak but hardly makes it flicker.
- **Flat at low frequencies and proportional to $1/V$.** A slower satellite does not flicker less; the same
  flicker is shifted to lower frequencies.
- Valid for scales above $\sqrt{\lambda z} \approx 8$ cm, that is $f \lesssim V/\sqrt{\lambda z}$ (above 1 kHz here), and weak scintillation.

## 4. Two relations between flicker and wobble
**4a. Correlation in time only through cross-track wind.** The wobble is odd in $\kappa_y$, the flicker is even. Their cross-spectrum
vanishes for a layer without cross-track wind. With such wind a quadrature term appears whose sign follows the wind (section 9c).
*Corrected 2026-12-25: an earlier version called the near-zero coherence "required by symmetry". That holds only without cross-track
wind.*

**4b. Closure.** The same screen produces both, so turbulence strength cancels in the ratio:

$$\frac{P_F(f)}{P_\theta(f)} = g\left(\frac{2\pi f}{\omega}\right)^2$$

$g$ is a pure number that depends only on $f/V$ and weakly on $L_0$. For layers at 6–14 km it stays between about 2.8 and 5.9 at 25 Hz
and 2.8 and 3.4 at 45 Hz (`figures/theory_weights.png`).
- **Why the height drops out:** flicker grows as $z^2/V$ and wobble roughly as $V$. With $V \approx \omega z$ the height cancels.
- **Consequence 1:** the ratio cannot give the height of the turbulence from one streak at 25–45 Hz (an idea of the brainstorm agent). At
  10 Hz it varies by a factor of 3–4 between 6 and 14 km, where ZTF has only 1–3 usable frequency bins.
- **Consequence 2:** the ratio is a test of the sweep that needs no turbulence strength and only a rough height, mainly the orbit.

## 5. What the pipeline adds to the ideal signal
| Effect | Size | Status |
|---|---|---|
| Blur along the streak | factor $H(f)$, 0.83 at 90 Hz for Starlink | corrected |
| Fit against centre of light | 0.98 of the power for a window of ±6 px (fit / centroid 1.09, 1.02, 0.85 for ±4, 6, 9 px at 15–45 Hz) | measured, negligible; a simulation gives the same 1.03 ± 0.03 (section 9b) |
| Photon noise | white | subtracted |
| Changing image shape from turbulence near the ground (2″ seeing) | +12 ± 3% at 15–45 Hz, +10 ± 3% at 45–90 Hz, +7 ± 2% at 90–150 Hz | simulated for a layer at 10 km distance, includes the ground layer's own tilt. The sample's median distance is 19 km: section 9b |
| Stars behind the streak | 0 ± 1% at 15–45 Hz, +1 ± 2% at 45–90 Hz, +13 ± 7% at 90–150 Hz of the measured power | injected streaks on real star fields (18 passes) |
| Extra broadband jitter | real white floor 2.6 times that of a synthetic streak with photon noise: +1.0e-6 arcsec²/Hz | changing image shape sampled by the pixel grid (`docs/noise_floor.md`); no effect at 45–90 Hz |

## 6. Predictions against data
| Prediction for swept air | Measured | Verdict |
|---|---|---|
| Flicker spectrum of Starlink, shape | misfit 0.05–0.06 dex | agrees (exploratory) |
| Flicker colour −0.53 to −0.69; airmass exponent +2.6 to +2.8 | −0.62; +2.70 | agrees (exploratory) |
| OneWeb flicker falls more steeply than Starlink's ($m = 1$; 0 if speed is irrelevant) | $m = 0.89$ [−0.14, 1.91] after correcting the star subtraction; 0.99 [0.02, 1.95] with the Starlink reference rebuilt too (reviewer's run). As pre-registered: 1.66 [0.69, 2.63], withdrawn | **undecided** (review 4; `docs/prereg_oneweb_flicker.md`) |
| Starlink flicker falls with satellite speed, exponent −0.7 to −0.9 (5–15 Hz), −0.2 to −0.4 (15–45 Hz) | −0.09 [−0.85, +0.60]; +0.11 [−0.34, +0.54] | weaker than predicted, at the edge of the intervals (review 4) |
| Flicker/wobble ratio, level at 15–45 Hz | measured / predicted 0.62–1.02 | agrees to 0–40%; wind-only air fails by a factor of 40 |
| Wobble power at 45–90 Hz from the same air | 0.52–0.65 of the measured power (profiles that fit the flicker) | too weak |
| Wobble grows with the satellite's rate; regression exponent through the real estimator, from the scan: +0.9 to +1.4 (15–45 Hz), +1.1 to +1.7 (45–90 Hz) | +0.54 ± 0.16; +0.55 ± 0.20 | **too weak**, least so for an 8 km layer (+1.1 at 45–90 Hz) |
| Flicker/wobble ratio: exponent of rate minus exponent of airmass = −2.0 for every swept model | −1.56 [−1.94, −1.22] | **too weak by about 0.45** |

The two ratio rows are new and exploratory (`scripts/ztf_closure_ratio.py`). Turbulence strength cancels in the ratio, so changing turbulence is
not the reason for the weak speed dependence. The wind-only comparison uses the light entering the aperture for the flicker.

**Corrections after review 4.**
- **Speed exponents.** An earlier version of this table quoted the exponents of the layer speed at 25 and 64 Hz (+0.8 to +1.1, about +2)
  against measured regression coefficients on the satellite's rate. The like-for-like predictions are those of the consistency scan
  (models without a non-scaling term), now in the table. For one 10 km layer the band exponents of the layer speed are +1.1 to +1.4
  and +1.4 to +1.5.
- **Ratio.** Within a satellite class, rate and airmass are correlated at −0.87, so the rate exponent alone (−0.36 [−0.78, 0.00] against −1.1 to
  −1.7) mixes two directions. The combination above is the one every swept model predicts alike. The airmass exponent alone is too strong:
  +1.20 [0.70, 1.72] against +0.4 to +0.9.
- **Shares.** "0.73–0.96" left out an equally well fitting profile (8 km, L0 = 4 m: 0.68). A reviewer also found that the Starlink star control
  removes too little: about a tenth of the flicker level is star light (130 sections, not re-run here), which lowers every share by about a tenth.
- **The weak speed dependence is not a wobble-only problem.** The Starlink flicker shows it too (row above).

## 7. What causes the wobble? Candidates
| Candidate | What it would look like | Evidence | Status |
|---|---|---|---|
| Swept air at 6–14 km | linked to flicker, level fixed by it | 0.6–0.9 of the power at 15–45 Hz for the profiles that fit the flicker; weak speed dependence unexplained | **leading candidate, not confirmed** |
| Same air, carried by the wind only | flicker/wobble 40 times higher | level excludes it | excluded as the common source |
| Air near the ground | no flicker, slow | too slow above 15 Hz; needs 3–4″ seeing at 1 km | at most a small part |
| Telescope shake, dome air | same for two satellites at once | two satellites at once: no common motion found. Sensitivity about 25–30% of the frequency-weighted power in each band; slow (5–15 Hz) and north–south-only motion are hardly tested (review 4) | probably not the main source above 15 Hz; may be part of the fast wobble |
| Position fit | fit differs from centre of light | 0.98 of the power | excluded |
| Changing image shape | faster than the tilt | about +10% in simulations with two or four layers; −4 to −8% when the fit follows the shape | too small |
| Stars behind the streak | more wobble in starry fields, fast | injection: +1 ± 2% at 45–90 Hz; from the cleanest to the starriest quarter of the sections the 90–150 Hz power rises by 0.21 dex, the 45–90 Hz power by 0.06 dex | too small below 90 Hz; contributes at 90–150 Hz |
| The satellite itself: centre of light wandering over the body | 1 m at 800 km is 0.26″, so size alone does not exclude it. Falls with distance, so airmass exponent about −1.7; no link to turbulence | airmass exponent +1.6; linked to the flicker (r = 0.55) | not the main source |

**The fast wobble (45–90 Hz).** Swept air gives 0.52–0.65 of it. Image shape (+10%) and stars (+1%) do not close the gap, and the
pipeline returns 0.92–0.96 of a known wobble in this band. About 25–40% remains. *Corrected 2026-12-25: that test shifts a profile of
fixed shape, so it cannot show whether a changing image shape creates power. Section 9b does that test.*
- **The extra jitter above 400 Hz is not the cause** (`docs/noise_floor.md`). It comes from the changing image shape on the pixel grid.
  The power at 45–90 Hz does not depend on the streak's angle to the pixels, and a fit that follows the shape gives 0.92–0.96 of it.
- **Telescope vibration** in this band is below about 25–30% of the power (two satellites at once), so it can still be part of it.
- `scripts/ztf_star_wobble.py`, `ztf_star_wobble_split.py`, `sim_streak_ground.py`. Limit of the injection: only 18 of 64 passes had room for a
  second streak inside the image.

## 8. Open questions, and what would settle them
1. **Why does the wobble follow the sweep speed so weakly?** Within a satellite class, speed and airmass are correlated at −0.87, so the
   two exponents trade against each other. The closure ratio on satellites with very different $\omega$ (OneWeb against Starlink) is the
   cleanest test available. The OneWeb data are now seen, so it needs new passes to count as confirmation. On OneWeb streaks the star light is
   1.6 to 3 times the flicker above 15 Hz, so brighter satellites or darker fields are needed.
2. **The rest of the fast wobble** (45–90 Hz). It is real motion of the centre of light. Stars, image shape and the pixel grid are ruled out as
   the main cause; telescope vibration is not. More exposures with two satellites, or the ZTF star test, would decide it.
3. **The 80 Hz bump** is a line at 81–82 Hz from north–south image motion of about 6 mas rms (section 9a).
4. **Method:** a small telescope (20–30 cm) with a star in the same field remains the decisive test. The flicker should be recorded with
   the wobble, since their ratio needs no knowledge of the turbulence.

## 9. Additions of 2026-12-25
Prompted by an outside agent's report (`data/reviews/ideas_2026-12-25/`, not in the repository) and re-derived or re-measured here.
All of it is exploratory: the data had been seen.

### 9a. A line at 81–82 Hz: north–south image motion
![81–82 Hz line](../figures/ztf_line81.png)

- **What is seen** (`scripts/ztf_line81.py`, 743 streak sections of at least 1.5 s, 1 Hz bins): the wobble of east–west streaks
  is 3.3 times the neighbouring frequencies at 81 Hz, that of north–south streaks 1.4 times. The brightness shows the reverse,
  2.3 against 1.4.
- **Why:** motion across a streak moves it. Motion along a streak changes the image speed and so the light per unit length:

$$\frac{\delta F}{F} = -\frac{1}{\omega}\frac{d\theta_\parallel}{dt}, \qquad \frac{P_F}{P_\theta} = \left(\frac{2\pi f}{\omega}\right)^2$$

- **Size:** north–south 1.84 ± 0.14, east–west 0.33 ± 0.05 (10⁻⁵ arcsec²/Hz in the two bins), about 6 mas rms.
- **The brightness excess follows from the wobble excess with no free parameter:** predicted 2.5, 1.1, 0.8 against measured
  2.8, 1.0, 0.7 (10⁻⁶ /Hz; north–south, intermediate, east–west streaks). This is the first check of the brightness kernel
  against a motion of known size.
- **Not the pixel grid:** the peak is at 81 Hz for all three thirds of pixel rate (0.57 to 0.91 ms per pixel) and remains when
  streaks with a pixel-grid line at 70–95 Hz are left out. Weak in April 2022. For 2019–21 the outside agent found no line in
  the power of 95 streaks but a quadrature term of the same sign (+3.1 ± 0.6); not re-measured here.
- **Consequences:** bands now end at 75 Hz. With 0.2 s segments the 75 Hz bin receives 5.5% of the line's power, the 70 Hz bin
  none. The line is a ready positive control for the star test: every star should show it at once, north–south.

### 9b. Simulations at the sample's own geometry
The earlier wave-optics checks put the high layer at 10 km distance. The Starlink sample has a median airmass of 1.94, so a layer
10 km above the telescope is 19 km away (`scripts/sim_streak_checks.py`, `data/ztf/sim_checks.log`).

**A part of the image motion that is not a tilt.** The same phase screens were run three times: high layer only, ground layer
only, both. The difference $r = y_{\rm both} - y_{\rm high} - y_{\rm ground}$ is what the two layers produce only together:
the high layer lights the pupil unevenly, and the centre of light then weights the ground layer's local slopes.

| Case (12 or 8 paired runs) | $P_r$ at 5–15 Hz | 45–75 Hz | 90–150 Hz | $P_r$ / tilt formula of the high layer at 45–75 Hz |
|---|---|---|---|---|
| 19 km, 90 m/s | 5.7 | 2.4 | 1.2 | +26 ± 1% |
| 19 km, 119 m/s | 3.5 | 2.5 | 1.3 | +19 ± 1% |
| 19 km, 157 m/s | 3.0 | 1.8 | 1.3 | +7 ± 1% |
| 12 km, 75 m/s (airmass 1.2 at the same angular rate) | 1.1 | 0.6 | 0.3 | +11 ± 0.4% |
| 26 km, 163 m/s (airmass 2.6) | 8.9 | 5.4 | 3.0 | +15 ± 1% |
| 19 km, 119 m/s, ground layer half as strong | 1.8 | 1.4 | 0.8 | +10 ± 1% |
| 19 km, 119 m/s, high layer half as strong | 1.9 | 1.4 | 0.8 | +20 ± 2% |
| 10 km, 100 m/s (the earlier geometry) | 1.4 | 0.7 | 0.4 | +9 ± 0.4% |

($P_r$ in 10⁻⁶ arcsec²/Hz. Strengths: $r_0$ = 0.168 m for the high layer and 0.061 m for the ground layer at 600 nm along the line
of sight, which gives the observed image size; scaled with airmass in the second block.)

- It scales as $z^2 J_{\rm high} J_{\rm ground} / V$: from 19 km to 26 km the rule predicts a factor 2.6 at low frequency and
  the runs give 2.5; halving either layer halves it. It is nearly flat up to about 90 Hz and is not correlated with the tilts.
- The ground layer alone adds little beyond its own tilt: under 0.5% of the high layer's tilt at 45–75 Hz, 1–5% at 15–45 Hz.
- **The tilt formula is too high for the simulated high layer alone:** 0.92 of it at 12 km, about 0.88 at 19 km, 0.80 at 26 km,
  roughly the same at all frequencies, and 0.97 at 19 km when the layer is half as strong. The deficit grows with the strength
  of the scintillation. First-order diffraction does not explain it (under 1% below 90 Hz). The cause is not identified.
- The simulated high layer is 1.5 to 1.7 times stronger than the flicker of the real sample implies. Scaled to the real flicker,
  the non-additive part is about 3% of the measured wobble at 15–45 Hz and about 10% at 45–75 Hz.

**The fit against the centre of light.** On the same simulated pixel images the fit's power is 1.03 ± 0.03 of the ±6 px
centroid's at 15–45 Hz. The real streaks give 1.02 [0.99, 1.04]. So the simulation reproduces the real comparison, and the
earlier "the fit does not inflate the wobble" stands for what it tested: fit and centroid agree. Against the noise-free centre
of light of the finely sampled streak the fit has 1.06 ± 0.03 (15–45 Hz) and 1.17 ± 0.03 (45–90 Hz) of the power. Part of that is
the window: the fine centre of light is taken within ±6″ without correcting for the light outside.

**End to end.** The full chain (pixels, noise, fit, floor subtraction, blur correction; 16 streaks at two angles per case)
returns, relative to the tilt formula of the two layers:

| Sweep speed at 19 km | 15–45 Hz | 45–75 Hz | 90–150 Hz |
|---|---|---|---|
| 90 m/s | 1.25 ± 0.09 | 1.22 ± 0.09 | 2.43 ± 0.10 |
| 119 m/s | 1.09 ± 0.04 | 1.08 ± 0.07 | 1.58 ± 0.06 |
| 157 m/s | 1.04 ± 0.06 | 1.02 ± 0.07 | 1.57 ± 0.09 |

(High layer at the strength the real flicker implies, $r_0$ = 0.218 m. With the 1.5 times stronger layer of the table above:
1.23, 1.01, 1.02 at 15–45 Hz and 1.15, 1.00, 0.94 at 45–75 Hz.)

- **Speed: a trend, not established.** In these runs the chain returns more for slow sweeps: the ratio falls with speed as
  the power −0.33 ± 0.17 (15–45 Hz), −0.32 ± 0.18 (45–75 Hz) and −0.8 ± 0.1 (90–150 Hz). The outside agent's runs gave −0.29 ± 0.10,
  −0.42 ± 0.11 and −0.97 ± 0.12, but they use the same pixel and fit code with other random screens, so they do not test that code.
  - The paired centre-of-light runs show **no** such trend below 75 Hz: both layers over the formula is 0.93, 0.90, 0.92 at
    15–45 Hz and 0.92, 0.90, 0.91 at 45–75 Hz for 90, 119, 157 m/s. The non-additive part grows for slow sweeps, and the
    tilt of the high layer falls short by a similar amount.
  - So below 75 Hz the trend comes from the pixel and fit stage alone (fit over the fine centre of light at 15–45 Hz: 1.21,
    1.07, 1.12).
  - Real streaks show less of it: the fit exceeds the ±6 px centroid by 1.035 ± 0.037 in the slowest tenth (1.04 ms per
    pixel), where the simulation gives 1.10 ± 0.03.
  - If real, it would lower the wobble's predicted rate exponent by about 0.3, against a shortfall of 0.3 to 0.9 at 15–45 Hz.
- **Level:** at the median speed the chain returns 1.0 to 1.1 times the formula below 90 Hz (1.09 ± 0.04 at the calibrated
  strength, 1.01 ± 0.05 at the stronger one). The gap of the fast wobble stays.
- **Above 90 Hz** the chain returns 1.6 to 2.4 times the formula, and there the trend with speed is strong. Nothing in that band
  should be compared with the tilt formula.
- **Limits:** one high and one ground layer; three speeds at one distance. The dependence on airmass has not been run end to
  end here (the agent found −0.3).

### 9c. A correlation between wobble and brightness whose sign follows the wind
- **Prediction** (`trailseer.scintillation.streak_cross_psd`): with $x$ along the streak in the direction of motion, $y$ the positive
  direction of the wobble and $\mathbf v_{\rm rel} = \omega z\,\hat x - \mathbf w$, the quadrature term $\mathrm{Im}\langle W^*F\rangle$ at
  $f>0$ has the sign of $v_{{\rm rel},y}$, that is of minus the wind's cross-track component. For a drift of 11° against the
  streak the quadrature coherency of one frozen layer is 0.12 to 0.35.
- **Wave optics** (`scripts/sim_streak_crosswind.py`, 19 km, 8 runs): simulated / predicted 1.02 ± 0.16, 0.83 ± 0.11, 0.97 ± 0.07
  (drift one way) and 1.27 ± 0.33, 0.66 ± 0.13, 0.85 ± 0.11 (the other way); nothing without drift.
- **Data** (`scripts/ztf_wind_cross.py`, 564 sections, 26 nights; prediction from ERA5 winds at a fixed height, strength from each
  section's own flicker, nothing fitted): measured / predicted = +0.19 ± 0.03 for a layer 4 km above the telescope, +0.24 ± 0.04
  at 6 km, +0.22 ± 0.09 at 10 km. With the wind profiles swapped between nights the signal vanishes: none of 200 swaps reaches
  the true value. 21 of 26 nights have the predicted sign.
- **Reading:** part of the wobble and part of the flicker come from the same wind-carried air. The signal is a fifth to a third
  of what one frozen layer carrying all the flicker would give, which is not explained. Low-level winds fit better than
  jet-level winds, but that rests mostly on two nights where the winds at 4 and 10 km differ; heights of 2, 4 and 6 km are not
  told apart (gains 205, 234, 185). The test says nothing about the sweep speed.
- A draft pre-registration for unseen nights is in `docs/prereg_wind_sign.md`.

### 9d. The Starlink flicker with the star control repaired
`docs/spec_flicker_star_control.md` (criteria fixed before the run, all met). The rows of section 6 that used the Starlink
flicker change as follows.

| Prediction for swept air | Measured, repaired | Verdict |
|---|---|---|
| Flicker falls with satellite speed: −0.7 to −0.9 (5–15 Hz), −0.13 to −0.50 (15–45 Hz) | −0.67 ± 0.57; −0.22 ± 0.25 | agrees within large errors |
| Flicker airmass exponent +2.5 to +2.9 (15–45 Hz) | +2.63 ± 0.35 | agrees |
| Flicker/wobble ratio at 15–45 Hz: rate −1.1 to −1.7, airmass +0.3 to +0.9 | −0.70 [−1.15, −0.31]; +1.13 [+0.53, +1.72] | rate **too weak** for 6–10 km and HV-5/7 |
| Flicker/wobble ratio at 45–75 Hz: rate −0.7 to −2.0, airmass 0.0 to +1.3 | −0.89 [−1.52, −0.13]; +0.72 [+0.12, +1.44] | inside the range of the models |
| Ratio level, measured / predicted | 0.54–0.91 (15–45 Hz), 0.43–0.65 (45–75 Hz) | more wobble than the flicker's air gives |

The sentence "the weak speed dependence is not a wobble-only problem" of the corrections after review 4 is withdrawn: with the
repaired star control the flicker's own exponents agree with swept air. On central values the misfit then sits in the wobble;
the flicker's error of ±0.25 could still hide 0.3 to 0.4 of it.
