Feasibility of a test with slow satellites (`docs/slow_satellites.md`). Exploratory; paths are those of compgpu10. Run from the repo root.

1. `images.py data/work/images.csv`: science images on disk. `tles.py data/work/nights.txt data/work/tle`: nearest elements of every catalogued object (Space-Track bulk files, not in the repo). `data/work/satcat.csv`: CelesTrak satcat.csv, one request.
2. `cross.py`: objects that cross an image on disk. `measure.py OUT.pkl RATE_LO RATE_HI MIN_LEN`: fit of these streaks (slow_gnss 20 60 300, slow_mid 60 600 300, slow_leo 600 1700 700).
3. `ref.py`: Starlink band powers. `model.py`, `modcmp.py`: measured against swept air. `reg.py`: exponents. `pixlock.py`: detector pattern.
4. `plan.py`, `power.py`, `psim.py`: candidates on the nights with Starlink images, expected contrast, power. `inj.py`, `inj2.py`: response to a known wobble. `figure.py`.
`scripts/ztf_sweep_expected.py`: expected wobble against angular rate.

Test (`docs/prereg_slow_satellites.md`): `sample.py find PART NPARTS H|C`, `inputs.py` (lists, reference, winds), `yield.py`, `testpower.py setup|run`, `signvariants.py`, `drawn.py`; then `scripts/ztf_slow_fetch.py` and `scripts/ztf_slow_test.py measure|test`.
