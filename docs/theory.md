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
**4a. No correlation in time.** The wobble is odd in $\kappa_y$, the flicker is even. Their cross-spectrum vanishes for a layer without
cross-track wind. The measured near-zero coherence is therefore required by symmetry. It is not evidence for two sources.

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
| Fit against centre of light | 0.98 of the power | measured, negligible |
| Photon noise | white | subtracted |
| Changing image shape from turbulence near the ground (2″ seeing) | +12 ± 3% at 15–45 Hz, +10 ± 3% at 45–90 Hz, +7 ± 2% at 90–150 Hz | simulated; includes the ground layer's own tilt |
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
pipeline returns 0.92–0.96 of a known wobble in this band, so it does not create power. About 25–40% remains.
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
3. **The 80 Hz bump:** at a fixed frequency for all satellites, probably the instrument.
4. **Method:** a small telescope (20–30 cm) with a star in the same field remains the decisive test. The flicker should be recorded with
   the wobble, since their ratio needs no knowledge of the turbulence.
