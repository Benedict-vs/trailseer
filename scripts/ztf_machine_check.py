"""Why do two machines give different streak fits? Stage-by-stage record of the frozen fit for one SEEN quadrant.

The frozen chain (streak.extract, method "template") is not changed: its own functions are called in its own order, and
scipy's least_squares is wrapped only to record how each per-bin fit ended. Nothing is written into the data folders.

  record   run the stages on the real image and store every intermediate result
           --perturb X   add Gaussian noise of X DN (far below any real noise) to the image first: does the SAME
                         machine give a different answer when its input changes in the last digits?
  make     build one synthetic streak with a KNOWN wobble from the recorded geometry and profile (run on one machine,
           copy the file to the other, so that both fit the identical image)
  truth    fit that synthetic streak and store the result next to the known wobble
  compare  two records (any two of the above): the first stage that differs, and by how much

usage: ztf_machine_check.py record|make|truth --out FILE [--pass-id ID] [--perturb X] [--synthetic FILE]
       ztf_machine_check.py compare A.npz B.npz [--labels laptop server]"""
import argparse, csv, hashlib, platform, sys, time, warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
warnings.simplefilter("ignore")
from astropy.io import fits  # noqa: E402
from astropy.time import Time  # noqa: E402
from trailseer import pipeline, stitch, streak, ztf  # noqa: E402

PASS = "20220920516458_STARLINK-4349"      # confirmation sample (seen); the laptop's stored fit of it is reproduced bit for bit
MANIFESTS = ("manifest_starlink2022c.csv", "manifest_starlink2022c_iwr.csv")
STAGES = ("coarse", "gauss", "tpl1", "tpl2")
FIELDS = ("s", "mu", "sig_mu", "amp", "width", "bkg", "chi2", "npix")


def load(pass_id: str) -> tuple[np.ndarray, np.ndarray, dict, float, float]:
    """Image, selected track mask and header values of one manifest row, exactly as ztf_v2_rerun.quadrant prepares them."""
    row = next(r for m in MANIFESTS for r in csv.DictReader(open(D / m)) if r["pass_id"] == pass_id)
    d = ROOT / row["dir"]; h = fits.getheader(d / row["sci"]); jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
    jd, c = stitch.track_icrs(row["name"], jd0 - 10 / 86400, jd1 + 10 / 86400, tle=(row["tle1"], row["tle2"]))
    trk = stitch.quadrant_track(fits.getheader(d / row["msk"]), jd, stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"])))
    sel, _ = stitch.select_mask(fits.getdata(d / row["msk"]), trk, 150.0)
    return fits.getdata(d / row["sci"]).astype(float), sel, row, float(h.get("GAIN", 6.0)), float(h.get("READNOI", 8.7))


def stages(img: np.ndarray, sel: np.ndarray, gain: float, rn: float) -> dict:
    """streak.extract(img, sel, method='template') step by step, with every per-bin fit's ending recorded."""
    rec: list[tuple] = []; orig = streak.least_squares

    def wrapped(fun, x0, **kw):
        r = orig(fun, x0, **kw); rec.append((r.status, r.nfev, r.cost, r.optimality)); return r

    streak.least_squares = wrapped; out: dict = {}; marks = [0]
    try:
        g0 = streak.geometry_from_mask(sel); geom = streak.refine_geometry(img, g0, gain=gain, read_noise_e=rn); marks.append(len(rec))
        cur = streak.fit_bins_gaussian(img, geom, half_width=12.0, gain=gain, read_noise_e=rn); marks.append(len(rec))
        out.update(g0=np.r_[g0.centre, g0.u], geom=np.r_[geom.centre, geom.u], **{f"gauss_{k}": getattr(cur, k) for k in FIELDS})
        for it in (1, 2):
            tpl = streak.stack_template(img, geom, cur.s, cur.mu, cur.bkg, cur.amp, half_width=12.0)
            cur = streak.fit_bins_template(img, geom, tpl, half_width=12.0, gain=gain, read_noise_e=rn, mu_guess=cur.mu, stretch=True); marks.append(len(rec))
            out.update({f"tpl{it}_T": tpl.T, f"tpl{it}_p": tpl.p}, **{f"tpl{it}_{k}": getattr(cur, k) for k in FIELDS})
    finally:
        streak.least_squares = orig
    R = np.array(rec, float)
    for name, a, b in zip(STAGES, marks[:-1], marks[1:]): out[f"ends_{name}"] = R[a:b]
    return out


def record(a: argparse.Namespace) -> None:
    t = time.time(); img, sel, row, gain, rn = load(a.pass_id)
    if a.synthetic:
        z = np.load(a.synthetic); img = z["img"].astype(float); extra = dict(truth_s=z["truth_s"], truth_px=z["truth_px"])
    else:
        extra = {}
    if a.perturb: img = img + np.random.default_rng(1).normal(0.0, a.perturb, img.shape)
    out = stages(img, sel, gain, rn)
    fs = None if (a.synthetic or a.perturb) else pipeline.analyse_frame(img, sel, float(row["rate_px_s"]) * ztf.ZTF_PIXSCALE, gain=gain, read_noise_e=rn, trim_dark=True)
    if fs is not None: extra.update(y=fs.y, P=fs.P, f=fs.f)
    np.savez(a.out, mask_pixels=int(sel.astype(bool).sum()), mask_hash=hashlib.sha256(np.ascontiguousarray(sel)).hexdigest()[:16],
             image_hash=hashlib.sha256(np.ascontiguousarray(img)).hexdigest()[:16], machine=f"{platform.machine()} {platform.system()}", **out, **extra)
    e = out["ends_tpl2"]; print(f"{a.pass_id}: {platform.machine()}, {time.time() - t:.0f} s; final fits: {len(e)}, ended by reaching the evaluation limit {int((e[:, 0] == 0).sum())}, "
                                f"median evaluations {np.median(e[:, 1]):.0f}, largest {e[:, 1].max():.0f} -> {a.out}")


def make(a: argparse.Namespace) -> None:
    """A straight streak with the recorded profile and brightness and a known wobble (red spectrum, 0.2 px rms), plus noise."""
    z = np.load(a.record); img, sel, row, gain, rn = load(a.pass_id); rng = np.random.default_rng(20261228)
    geom = streak.StreakGeometry(z["geom"][:2], z["geom"][2:], np.array([-z["geom"][3], z["geom"][2]]))
    s = np.arange(np.floor(np.nanmin(z["tpl2_s"])) - 20, np.nanmax(z["tpl2_s"]) + 20, 1.0)
    w = np.cumsum(rng.normal(size=len(s))); w -= np.polyval(np.polyfit(s, w, 1), s); w *= 0.2 / w.std()      # random walk: f^-2 spectrum
    amp = float(np.nanmedian(z["tpl2_amp"])); sky = float(np.nanmedian(z["tpl2_bkg"]))
    syn = streak.synthetic_straight_streak(img.shape, geom, z["tpl2_p"], z["tpl2_T"] * amp, sky=sky, gain=gain, read_noise_e=rn, rng=rng, wobble_s=s, wobble_px=w)
    np.savez(a.out, img=syn, truth_s=s, truth_px=w); print(f"synthetic streak: amplitude {amp:.0f} DN, sky {sky:.0f} DN, known wobble {w.std():.3f} px rms -> {a.out}")


def compare(a: argparse.Namespace) -> None:
    A, B = np.load(a.files[0]), np.load(a.files[1]); la, lb = a.labels
    print(f"{la}: {A['machine']} | {lb}: {B['machine']} | same track mask {A['mask_hash'] == B['mask_hash']} ({int(A['mask_pixels'])} pixels) | same image {A['image_hash'] == B['image_hash']}")
    d = lambda k: float(np.nanmax(np.abs(A[k] - B[k])))
    print(f"line of the streak: mask geometry differs by at most {d('g0'):.1e}, refined geometry by {d('geom'):.1e} (px; unit vector components)")
    print("stage              | bins | position mu [px]: median, 90%, largest difference | share above 1e-6 / 1e-3 / 0.01 px | background [DN] median | fits ended differently | evaluation limit reached")
    for st, lab in (("gauss", "Gaussian per bin"), ("tpl1", "profile fit, round 1"), ("tpl2", "profile fit, round 2")):
        x, y = A[f"{st}_mu"], B[f"{st}_mu"]; m = np.isfinite(x) & np.isfinite(y); dd = np.abs(x[m] - y[m]); ea, eb = A[f"ends_{st}"], B[f"ends_{st}"]
        same_n = len(ea) == len(eb)
        print(f"{lab:18s} | {m.sum():4d} | {np.median(dd):.1e}, {np.percentile(dd, 90):.1e}, {dd.max():.1e} | {100 * np.mean(dd > 1e-6):.0f}% / {100 * np.mean(dd > 1e-3):.0f}% / {100 * np.mean(dd > 1e-2):.1f}% | "
              f"{np.nanmedian(np.abs(A[f'{st}_bkg'] - B[f'{st}_bkg'])):.1e} | " + (f"{int((ea[:, 0] != eb[:, 0]).sum())} status, {int((ea[:, 1] != eb[:, 1]).sum())} evaluation count" if same_n else "different number of fits") +
              f" | {int((ea[:, 0] == 0).sum())} / {int((eb[:, 0] == 0).sum())}")
        if st != "gauss":
            t = np.abs(A[f"{st}_T"] - B[f"{st}_T"]); print(f"{'':18s}   stacked profile (peak 1): median difference {np.median(t):.1e}, largest {t.max():.1e}, bins that differ {int((t > 0).sum())} of {len(t)}")
    for st in ("gauss", "tpl2"):
        for lab, Z in ((la, A), (lb, B)):
            e = Z[f"ends_{st}"]; u, c = np.unique(e[:, 0].astype(int), return_counts=True)
            print(f"   how the {st} fits ended on {lab}: " + ", ".join(f"status {k}: {n}" for k, n in zip(u, c)) + f"; evaluations median {np.median(e[:, 1]):.0f}, 99% {np.percentile(e[:, 1], 99):.0f}; chi2 median {np.nanmedian(Z[f'{st}_chi2']):.4f}")
    if "y" in A.files and "y" in B.files and A["y"].shape == B["y"].shape:
        dy = np.abs(A["y"] - B["y"]); r = np.sqrt(np.mean(A["y"] ** 2)); print(f"final wobble series: rms {r:.4f} arcsec; difference median {np.median(dy) / r:.1e} rms, above 0.1 rms in {100 * np.mean(dy > 0.1 * r):.1f}% of samples; correlation {np.corrcoef(A['y'], B['y'])[0, 1]:.6f}")
    if "truth_px" in A.files:
        print("against the known wobble (straight line removed, edges of 40 bins left out):")
        res = {}
        for lab, Z in ((la, A), (lb, B)):
            s, mu = Z["tpl2_s"], Z["tpl2_mu"]; m = np.isfinite(mu); m[:40] = False; m[-40:] = False; tr = np.interp(s[m], Z["truth_s"], Z["truth_px"])
            e = mu[m] - tr; e -= np.polyval(np.polyfit(s[m], e, 1), s[m]); g = float(np.polyfit(tr - tr.mean(), mu[m] - mu[m].mean(), 1)[0]); res[lab] = (s[m], e)
            print(f"   {lab}: error {e.std():.4f} px rms (median absolute {np.median(np.abs(e)):.4f}), gain {g:.4f}, known wobble {tr.std():.3f} px rms, {m.sum()} bins")
        (sa, ea), (sb, eb) = res[la], res[lb]
        if len(ea) == len(eb): print(f"   difference between the two machines: {np.std(ea - eb):.4f} px rms; correlation of their errors {np.corrcoef(ea, eb)[0, 1]:.4f}; error of their mean {np.std(0.5 * (ea + eb)):.4f} px rms")


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("record", "make", "truth", "compare")); ap.add_argument("files", nargs="*")
    ap.add_argument("--out"); ap.add_argument("--pass-id", default=PASS); ap.add_argument("--perturb", type=float, default=0.0)
    ap.add_argument("--synthetic"); ap.add_argument("--record"); ap.add_argument("--labels", nargs=2, default=("first", "second"))
    a = ap.parse_args()
    if a.mode == "compare": compare(a)
    elif a.mode == "make": make(a)
    else:
        if a.mode == "truth": assert a.synthetic, "truth needs --synthetic FILE"
        record(a)


if __name__ == "__main__":
    main()
