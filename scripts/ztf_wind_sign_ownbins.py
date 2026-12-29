"""EXPLORATORY rerun of the wind-sign chain with the own-bins streak fit (docs/spec_own_bins_validation.md). It has no weight in the
registered verdict (docs/prereg_wind_sign.md) and never writes into the registered run's folders.

  tree  builds a separate folder: a real directory per quadrant holding links to the images, plus the pass tables. The chain
        writes its fits next to the images, so the links keep the registered run's fits untouched and out of sight.
  run   the frozen script scripts/ztf_wind_sign_test.py in this folder, unchanged, with one replacement made in memory:
        streak.extract(method="template") returns the own-bins fit.

usage (in a clone of the repository used for nothing else):
  ztf_wind_sign_ownbins.py tree --source /path/to/trailseer/data --sample new|conf
  ztf_wind_sign_ownbins.py run --sample new|conf [--workers 24]"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from trailseer import streak, streakfit  # noqa: E402

TABLES = {"new": (["manifest_windsign.csv"], "crossings_starlink_wind.csv"),
          "conf": (["manifest_starlink2022c.csv", "manifest_starlink2022c_iwr.csv"], "crossings_starlink_confirm16.csv")}
GRID = np.arange(-10.975, 10.976, 0.05)                    # the frozen template's grid
_frozen = streak.extract


def extract(img, mask, *, method="template", gain=6.0, read_noise_e=8.7, **kw):
    """`streak.extract` with the own-bins fit in place of the template fit; the Gaussian method is the frozen one."""
    if method != "template":
        return _frozen(img, mask, method=method, gain=gain, read_noise_e=read_noise_e, **kw)
    assert not kw, f"options the own-bins fit does not know: {kw}"
    geom, b, prof, _ = streakfit.extract(img, mask, mode="hard", gain=gain, read_noise_e=read_noise_e); T = prof(GRID); ok = np.isfinite(b.mu)
    # The chain counts bins from the first one that has a centre. The frozen fit gives every bin one; here missing bins get the
    # interpolated centre that streak.centroid_series would give them, and no light, so the count stays right.
    return geom, streak.BinFits(b.s, np.interp(b.s, b.s[ok], b.mu[ok]), b.sig_mu, np.where(ok, b.amp, 0.0) * T.max(), b.width, b.bkg, b.chi2, b.npix), streak.Template(GRID, T / T.max())


streak.extract = extract                                   # at import, so that worker processes get it too


def tree(source: Path, sample: str) -> None:
    man, cand = TABLES[sample]; assert not (ROOT / "data").is_symlink(), "data/ must be a folder of its own"; D.mkdir(parents=True, exist_ok=True); n = 0
    if not (ROOT / "data/cache").exists(): (ROOT / "data/cache").symlink_to(source / "cache")
    for t in man + [cand]:
        if not (D / t).exists(): (D / t).symlink_to((source / "ztf" / t).resolve())
    for t in man:
        for r in csv.DictReader(open(D / t)):
            d = ROOT / r["dir"]; d.mkdir(exist_ok=True)
            for f in (r["sci"], r["msk"]):
                src = (source.parent / r["dir"] / f).resolve(strict=True)
                if not (d / f).exists(): (d / f).symlink_to(src); n += 1
    print(f"{sample}: {n} links made; analysis output already here: {len(list(D.glob('*/framespectrum*')))}")


def main() -> None:
    a = argparse.ArgumentParser(); a.add_argument("mode", choices=("tree", "run")); a.add_argument("--sample", required=True, choices=list(TABLES)); a.add_argument("--source", type=Path); a.add_argument("--workers", type=int, default=24); a = a.parse_args()
    if a.mode == "tree": return tree(a.source, a.sample)
    print("EXPLORATORY rerun with the own-bins streak fit: no weight in the registered verdict", flush=True)
    import ztf_wind_sign_test
    sys.argv = ["ztf_wind_sign_test.py", a.sample, "--workers", str(a.workers)]; ztf_wind_sign_test.main()


if __name__ == "__main__":
    main()
