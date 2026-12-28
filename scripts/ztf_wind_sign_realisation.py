#!/usr/bin/env python
"""Wind-sign test: a copy of the images that differs from the originals far below any real noise.

Why. The frozen streak fit is not unique in its last step (docs/prereg_wind_sign.md, note of 2026-12-28): its result
moves when an image changes in its last digits, by as much as between two machines. The registered test is the frozen
script on the UNCHANGED images. The same frozen script on two such copies shows whether the verdict depends on that
numerical noise. This tool only builds the copies; it analyses nothing.

build   DST becomes a second data tree for a clone of the repository at the same commit:
          - science image of every pass-table row: the stored 32-bit values as 64-bit floats plus Gaussian noise of
            --noise DN (default 1e-9), header carried over. A 32-bit file cannot hold a change of 1e-9 DN, and the chain
            converts every image to 64 bits on reading (`fits.getdata(...).astype(float)`), so this reproduces the
            in-memory test of scripts/ztf_machine_check.py --perturb;
          - mask: a symbolic link to the original (the chain only reads it);
          - pass tables and candidate lists: copies; data/cache: a symbolic link (only read).
        Each quadrant folder of DST is a real folder, because the chain writes its streak fits there and reuses what
        it finds. Nothing is ever overwritten. Every image is read back through the chain's own line and compared.

usage: ztf_wind_sign_realisation.py build --src ROOT --dst ROOT --seed K --manifest NAME [NAME ...] [--copy NAME ...]
                                          [--only PASS_ID ...] [--noise 1e-9] [--workers 8]
       --only keeps the rows of these passes (plumbing tests on seen data); without it the pass tables are copied as they are.
"""
import argparse
import csv
import os
import shutil
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits


def perturbed(data: np.ndarray, seed: int, name: str, noise_dn: float) -> np.ndarray:
    """The image as 64-bit floats plus noise. The random stream depends on the realisation and on the file name only,
    so a subset of the files (--only) gets the same values as the full build."""
    rng = np.random.default_rng([seed, zlib.crc32(name.encode())])
    return data.astype(np.float64) + rng.normal(0.0, noise_dn, data.shape)


def one_image(job: tuple[str, str, str, int, float]) -> dict:
    """Write one changed science image and check it by reading it back the way the chain does."""
    src, dst, name, seed, noise_dn = job
    with fits.open(src) as hdul:
        assert len(hdul) == 1, f"{name}: more than one extension"
        header, data = hdul[0].header.copy(), hdul[0].data
    assert header["BITPIX"] == -32 and "BSCALE" not in header and "BZERO" not in header, f"{name}: not a plain 32-bit float image"
    new = perturbed(data, seed, name, noise_dn)
    fits.PrimaryHDU(new, header=header).writeto(dst, overwrite=False)
    back = fits.getdata(dst).astype(float)                                # the chain's own way of reading an image
    assert back.dtype == np.float64 and np.array_equal(back, new, equal_nan=True), f"{name}: the file does not hold what was written"
    h2 = fits.getheader(dst)
    # astropy rewrites the structural cards of a primary image (BITPIX; PCOUNT and GCOUNT are dropped); the chain reads
    # shutter times, gain, read noise and the sky coordinates, which must come through unchanged and in order
    cards = lambda h: [(c.keyword, c.value) for c in h.cards if c.keyword not in ("BITPIX", "PCOUNT", "GCOUNT")]
    assert cards(h2) == cards(header), f"{name}: header changed"
    ok = np.isfinite(data); d = np.abs(back[ok] - data[ok].astype(float))
    return dict(name=name, pixels=int(ok.sum()), changed=int((d > 0).sum()), largest=float(d.max()), rms=float(np.sqrt(np.mean(d ** 2))),
                not_finite=int((~ok).sum()))


def build(a: argparse.Namespace) -> None:
    src, dst = Path(a.src).resolve(), Path(a.dst).resolve()
    assert src != dst and (src / "data/ztf").is_dir(), "source tree not found"
    ztf_dst = dst / "data/ztf"
    assert not ztf_dst.exists(), f"{ztf_dst} exists already: nothing is overwritten"
    (dst / "data").mkdir(mode=0o700, exist_ok=True); ztf_dst.mkdir(mode=0o700)
    os.symlink(src / "data/cache", dst / "data/cache")
    rows = []
    for m in a.manifest:
        if a.only:                                                         # plumbing test: the chosen passes' rows only
            with open(src / "data/ztf" / m) as fh: R = list(csv.DictReader(fh)); cols = list(R[0].keys())
            R = [r for r in R if r["pass_id"] in a.only]
            with open(ztf_dst / m, "w", newline="") as fh: w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(R)
        else:
            shutil.copy2(src / "data/ztf" / m, ztf_dst / m)
            with open(ztf_dst / m) as fh: R = list(csv.DictReader(fh))
        rows += R
    for c in a.copy: shutil.copy2(src / "data/ztf" / c, ztf_dst / c)
    files = sorted({(r["dir"], r["sci"], r["msk"]) for r in rows})
    print(f"realisation {a.seed}: noise {a.noise:g} DN; {len(rows)} pass-table rows, {len(files)} distinct quadrant folders; {src} -> {dst}", flush=True)
    jobs = []
    for d, sci, msk in files:
        assert (src / d / sci).is_file() and (src / d / msk).is_file(), f"missing in the source: {d}"
        (dst / d).mkdir(mode=0o700)
        os.symlink(src / d / msk, dst / d / msk)
        jobs.append((str(src / d / sci), str(dst / d / sci), sci, a.seed, a.noise))
    with ProcessPoolExecutor(a.workers) as ex: out = list(ex.map(one_image, jobs, chunksize=4))
    px = sum(o["pixels"] for o in out); ch = sum(o["changed"] for o in out)
    print(f"images written and read back: {len(out)}; pixels changed {ch} of {px} ({100 * ch / px:.3f}%); largest change {max(o['largest'] for o in out):.2e} DN; "
          f"rms change {np.sqrt(np.mean([o['rms'] ** 2 for o in out])):.2e} DN; pixels without a finite value {sum(o['not_finite'] for o in out)}; header values equal (structural cards BITPIX, PCOUNT, GCOUNT aside)")
    left = [p.name for p in ztf_dst.rglob("*.pkl")] + [p.name for p in ztf_dst.glob("v2_quadrants_*.csv")]
    assert not left, f"analysis output in a fresh tree: {left[:3]}"
    print("no streak fit and no quadrant table in the new tree: ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["build"]); ap.add_argument("--src", required=True); ap.add_argument("--dst", required=True)
    ap.add_argument("--seed", type=int, required=True); ap.add_argument("--manifest", nargs="+", required=True)
    ap.add_argument("--copy", nargs="*", default=[]); ap.add_argument("--only", nargs="*", default=[])
    ap.add_argument("--noise", type=float, default=1e-9); ap.add_argument("--workers", type=int, default=8)
    build(ap.parse_args())
