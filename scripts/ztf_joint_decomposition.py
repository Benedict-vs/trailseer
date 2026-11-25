"""Joint decomposition of all stitched ZTF passes: per-night layer profile + one fixed-in-Hz component.

Run from the repo root:
  python -u scripts/ztf_joint_decomposition.py --stage validate   # synthetic recovery (truths built from the
                                                                  # atm-only and vib-only fits; the 'both' fit
                                                                  # to the real data is not run in this stage)
  python -u scripts/ztf_joint_decomposition.py --stage real       # fit real data, night bootstrap, figure
Model and assumptions: src/trailseer/joint.py. Inputs: data/ztf/stitched_quadrants.csv + cached spectra, ERA5 cache.

Frozen before the real 'both' fit (2026-11-25):
  Primary metric  F = median over passes of the swept fraction of signal power in 20-100 Hz
                  (layers / (layers + fixed-Hz), floor excluded), 68% interval from a night bootstrap.
  Validation gate F is recovered within +-0.15 for synthetic truths F = 0, 0.2, 0.5, 0.8, 1 with per-quadrant
                  slope jitter 0.15. If the gate fails, the real F is reported but not interpreted.
  Verdict         'usable atmospheric signal' if the 68% lower bound of F >= 0.5;
                  'instrument-dominated' if the 68% upper bound <= 0.3; otherwise 'mixed / inconclusive'.
  Secondary       Delta AIC both vs atm-only and vib-only (indicative: model mismatch inflates Whittle
                  significance); fraction of layer variance above 5 km; shape of G.
Writes data/ztf/joint_*.npz and figures/ztf_joint_decomposition.png.

Outcome (2026-11-25): validation gate FAILED. Recovered F is biased high by 0.2-0.3 (the per-night layers
absorb the fixed-in-Hz component; 0.5 -> 0.68 even without slope jitter), so per the protocol the real-data
F is not interpreted and the 'real' stage was not run as an analysis. Protocol note: a smoke test before the
validation printed the real 'both' median F (0.98), so the validation was not blind to it; the criteria
above were written before and are unchanged. Synthetic-only variant search (scripts/ztf_joint_contrast_study.py):
4 heights still fail on the actual ZTF geometry (worst |dF| 0.17) but pass with >= x2 within-night
sweep-speed contrast; 8 heights fail at any contrast. The archive sample lacks the lever arm, not S/N.
"""
import argparse
import csv
import pickle
import sys
import warnings
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from trailseer import joint, kinematics as K, spectra, ztf  # noqa: E402

SHAPE = spectra.LayerShape(ztf.ZTF_APERTURE, eps=ztf.ZTF_EPS)
TARGETS = (0.0, 0.2, 0.5, 0.8, 1.0)
JITTER = 0.15
BAND = (20.0, 100.0)


def wind_of(jd: float) -> np.ndarray:
    prof = K.era5_profile(jd)            # local cache / public ARCO-ERA5 (no Space-Track)
    z = ztf.ZTF_ALT + joint.HEIGHTS
    return np.column_stack([np.interp(z, prof["z_m"], prof["u"]), np.interp(z, prof["z_m"], prof["v"])])


def load_quads() -> list[dict]:
    out = []
    for r in csv.DictReader(open(ROOT / "data/ztf/stitched_quadrants.csv")):
        if r["error"] or float(r["snr_5_50"]) < 10:
            continue
        out.append(dict(pass_id=r["pass_id"], el=float(r["el"]), vfp_e=float(r["vfp_e"]), vfp_n=float(r["vfp_n"]),
                        jd_mid=float(r["jd_mid"]), x10=float(r["x10"]), sat_alt_km=float(r["sat_alt_km"]),
                        fs=pickle.load(open(ROOT / r["dir"] / f"framespectrum_{r['name']}.pkl", "rb"))))
    return out


def aic(m: joint.Model, nll: float) -> float:
    return 2 * m.n_free() + 2 * nll


def mixture_truth(m_both: joint.Model, th_atm: np.ndarray, th_vib: np.ndarray, F: float) -> np.ndarray:
    """Layers from the atm-only fit, G shape from the vib-only fit, c_p set so each pass has swept fraction F."""
    sa, sv = m_both.split(th_atm), m_both.split(th_vib)
    th = np.concatenate([np.ravel(sa["a"]), np.zeros(m_both.sizes["c"]), sa["b"], sv["g"]])
    if F <= 0:
        th[:m_both.sizes["a"]] = -40.0
        th[m_both.sizes["a"]:m_both.sizes["a"] + m_both.sizes["c"]] = sv["c"]
        th[m_both.sizes["a"] + m_both.sizes["c"]:-m_both.sizes["g"]] = sv["b"]
        return th
    if F >= 1:
        th[m_both.sizes["a"]:m_both.sizes["a"] + m_both.sizes["c"]] = -40.0
        return th
    f1 = joint.swept_fraction(m_both, th, BAND)            # with c = 1 (log c = 0): F1 = A / (A + B1)
    A_over_B1 = f1 / (1 - f1)
    c = A_over_B1 * (1 - F) / F
    th[m_both.sizes["a"]:m_both.sizes["a"] + m_both.sizes["c"]] = np.log10(c)
    return th


def validate(d: joint.Data) -> None:
    m_atm, m_vib, m_both = joint.Model(d, "atm"), joint.Model(d, "vib"), joint.Model(d, "both")
    th_atm, nll_atm, _ = m_atm.fit(); print(f"atm-only fit to real data: NLL {nll_atm:.1f}", flush=True)
    th_vib, nll_vib, _ = m_vib.fit(); print(f"vib-only fit to real data: NLL {nll_vib:.1f}", flush=True)
    np.savez(ROOT / "data/ztf/joint_single.npz", th_atm=th_atm, th_vib=th_vib, nll_atm=nll_atm, nll_vib=nll_vib)
    rng = np.random.default_rng(20261125)
    rows = []
    for F in TARGETS:
        for jit in ((0.0, JITTER) if F == 0.5 else (JITTER,)):
            truth = mixture_truth(m_both, th_atm, th_vib, F)
            Ft = np.median(joint.swept_fraction(m_both, truth, BAND))
            ds = joint.simulate(m_both, truth, rng, slope_jitter=jit)
            th, nll, _ = joint.Model(ds, "both").fit()
            Fr = np.median(joint.swept_fraction(joint.Model(ds, "both"), th, BAND))
            ok = abs(Fr - Ft) <= 0.15
            rows.append((F, jit, Ft, Fr, ok))
            print(f"  truth F={Ft:.2f} (target {F:.1f}), slope jitter {jit:.2f}: recovered F = {Fr:.2f}  {'OK' if ok else 'FAIL'}", flush=True)
    gate = all(r[4] for r in rows if r[1] == JITTER)
    print(f"validation gate (|dF| <= 0.15 at jitter {JITTER} for all truths): {'PASS' if gate else 'FAIL'}")
    np.savez(ROOT / "data/ztf/joint_validation.npz", rows=np.array([r[:4] for r in rows]), gate=gate)


def real(quads: list[dict], d: joint.Data, n_boot: int) -> None:
    single = np.load(ROOT / "data/ztf/joint_single.npz")
    m_both = joint.Model(d, "both")
    th, nll, r = m_both.fit()
    F = joint.swept_fraction(m_both, th, BAND)
    m_atm, m_vib = joint.Model(d, "atm"), joint.Model(d, "vib")
    a_b, a_a, a_v = aic(m_both, nll), aic(m_atm, float(single["nll_atm"])), aic(m_vib, float(single["nll_vib"]))
    print(f"both fit: NLL {nll:.1f} ({r.message})")
    print(f"Delta AIC: atm-only - both = {a_a - a_b:+.1f}; vib-only - both = {a_v - a_b:+.1f} (indicative)")
    print(f"swept fraction F (20-100 Hz): median {np.median(F):.2f}; per pass 16/50/84%: "
          f"{np.percentile(F, 16):.2f}/{np.percentile(F, 50):.2f}/{np.percentile(F, 84):.2f}")
    lo = np.array([q["sat_alt_km"] < 450 for q in quads])
    pas_low = np.zeros(d.n_pass, bool); pas_low[d.pas[lo]] = True
    print(f"   LOW passes median F {np.median(F[pas_low]):.2f} (N={pas_low.sum()}), HIGH {np.median(F[~pas_low]):.2f}")
    a = 10 ** m_both.split(th)["a"]
    frac_hi = (a[:, joint.HEIGHTS > 5e3].sum(1) / a.sum(1))
    print(f"layer variance above 5 km, per night: median {np.median(frac_hi):.2f} (range {frac_hi.min():.2f}-{frac_hi.max():.2f})")
    # night bootstrap
    nights = d.night_ids
    rng = np.random.default_rng(7)
    boot = []
    for i in range(n_boot):
        draw = list(rng.choice(nights, len(nights)))
        qs = []
        for j, n in enumerate(draw):
            for q in quads:
                if q["pass_id"][:8] == n:
                    qs.append(dict(q, pass_id=f"B{j:03d}{n[4:8]}_{q['pass_id']}"))     # first 8 chars: B + draw + MMDD
        db = joint.build(qs, SHAPE, wind_of)
        mb = joint.Model(db, "both")
        tb, _, _ = mb.fit(maxiter=3000)
        boot.append(np.median(joint.swept_fraction(mb, tb, BAND)))
        print(f"  bootstrap {i + 1}/{n_boot}: median F {boot[-1]:.2f}", flush=True)
    boot = np.array(boot)
    lo68, hi68 = np.percentile(boot, [16, 84])
    print(f"\nPRIMARY: F = {np.median(F):.2f}, night-bootstrap 68% [{lo68:.2f}, {hi68:.2f}]")
    val = np.load(ROOT / "data/ztf/joint_validation.npz")
    verdict = ("usable atmospheric signal" if lo68 >= 0.5 else "instrument-dominated" if hi68 <= 0.3 else "mixed / inconclusive")
    print(f"validation gate {'PASS' if bool(val['gate']) else 'FAIL'} -> verdict: {verdict if bool(val['gate']) else '(not interpreted: gate failed) ' + verdict}")
    np.savez(ROOT / "data/ztf/joint_real.npz", th=th, F=F, boot=boot, nll=nll)
    figure(d, m_both, th, F, boot, quads, val)


def figure(d, m, th, F, boot, quads, val) -> None:
    atm, vib, flo = (np.asarray(x) for x in m.components(th))
    p = m.split(th)
    fig = plt.figure(figsize=(18, 10))
    gs = fig.add_gridspec(2, 3)
    # (a) G shape vs a typical layer spectrum
    a_ = fig.add_subplot(gs[0, 0])
    ff = np.geomspace(5, 400, 200)
    a_.plot(ff, np.asarray(joint.g_shape(p["g"], ff)), "C0", lw=2, label="fixed-in-Hz component G(f) (shared)")
    for h_km, ls in [(2, ":"), (10, "--")]:
        k = int(np.argmin(np.abs(joint.HEIGHTS - h_km * 1e3)))
        Vt = np.median(d.V[:, k])
        s = SHAPE(ff, Vt); a_.plot(ff, s / SHAPE(np.array([20.0]), Vt)[0], ls, color="C3", label=f"layer at {h_km} km (V = {Vt:.0f} m/s)")
    a_.set_xscale("log"); a_.set_yscale("log"); a_.set_ylim(1e-5, 10); a_.grid(True, which="both", alpha=0.2)
    a_.set_xlabel("frequency [Hz]"); a_.set_ylabel("shape, normalised at 20 Hz"); a_.legend(fontsize=8)
    a_.set_title("Recovered fixed-in-Hz shape vs swept-layer shapes", fontsize=9)
    # (b) per-night layer profiles
    a_ = fig.add_subplot(gs[0, 1])
    A = 10 ** p["a"]
    for n in range(d.n_night):
        a_.plot(A[n] / A[n].sum(), joint.HEIGHTS / 1e3, "-o", ms=3, lw=0.8, alpha=0.7)
    a_.set_xscale("log"); a_.set_xlim(1e-4, 1.5); a_.set_xlabel("fraction of night's layer variance")
    a_.set_ylabel("height above site [km]"); a_.grid(True, which="both", alpha=0.2)
    a_.set_title(f"Per-night layer profiles ({d.n_night} nights)", fontsize=9)
    # (c) swept fraction per pass vs sweep speed
    a_ = fig.add_subplot(gs[0, 2])
    x10 = np.array([np.mean([q["x10"] for q, pi in zip(quads, d.pas) if pi == i]) for i in range(d.n_pass)])
    low = np.array([np.mean([q["sat_alt_km"] for q, pi in zip(quads, d.pas) if pi == i]) < 450 for i in range(d.n_pass)])
    a_.plot(x10[~low], F[~low], "o", color="C0", label="HIGH shell"); a_.plot(x10[low], F[low], "o", color="C3", label="LOW shell")
    a_.axhspan(*np.percentile(boot, [16, 84]), color="k", alpha=0.12, label="median F, night-bootstrap 68%")
    a_.axhline(np.median(F), color="k", lw=1)
    a_.set_ylim(-0.02, 1.02); a_.set_xlabel("pseudo-wind kernel |v_fp(10 km)| [m/s]")
    a_.set_ylabel(f"swept fraction of {BAND[0]:.0f}–{BAND[1]:.0f} Hz signal power"); a_.legend(fontsize=8); a_.grid(alpha=0.2)
    a_.set_title("How much of the knee region is atmosphere?", fontsize=9)
    # (d,e) decomposition for one LOW and one HIGH pass of the same night
    for col, pid in [(0, "20200930529861_STARLINK-1713"), (1, "20200930528264_STARLINK-1298")]:
        a_ = fig.add_subplot(gs[1, col])
        if pid not in d.pass_ids:
            continue
        i = d.pass_ids.index(pid)
        qs = np.flatnonzero(d.pas == i)
        q0 = qs[0]; mk = d.w[q0] > 0
        Pm = np.mean([np.interp(d.f[q0][mk], d.f[q][d.w[q] > 0], d.P[q][d.w[q] > 0]) for q in qs], 0)
        comp = lambda X: np.mean([np.interp(d.f[q0][mk], d.f[q][d.w[q] > 0], X[q][d.w[q] > 0]) for q in qs], 0)
        a_.plot(d.f[q0][mk], Pm, color="0.5", lw=0.9, label="data (pass mean)")
        a_.plot(d.f[q0][mk], comp(atm), "C3", lw=1.5, label="layers")
        a_.plot(d.f[q0][mk], comp(vib), "C0", lw=1.5, label="fixed-in-Hz")
        a_.plot(d.f[q0][mk], comp(atm + vib + flo), "k", lw=1.2, label="total model")
        a_.set_xscale("log"); a_.set_yscale("log"); a_.grid(True, which="both", alpha=0.2); a_.legend(fontsize=8)
        a_.set_xlabel("frequency [Hz]"); a_.set_ylabel("PSD [arcsec²/Hz]")
        a_.set_title(f"{pid.split('_')[1]} ({'LOW' if col == 0 else 'HIGH'} shell): F = {F[i]:.2f}", fontsize=9)
    # (f) validation
    a_ = fig.add_subplot(gs[1, 2])
    rows = val["rows"]
    for r in rows:
        a_.plot(r[2], r[3], "o" if r[1] > 0 else "s", color="k", mfc="none" if r[1] == 0 else "k")
    a_.plot([0, 1], [0, 1], "k--", lw=0.8); a_.fill_between([0, 1], [-0.15, 0.85], [0.15, 1.15], color="C2", alpha=0.1, label="±0.15 gate")
    a_.set_xlim(-0.05, 1.05); a_.set_ylim(-0.05, 1.05); a_.grid(alpha=0.2)
    a_.set_xlabel("true swept fraction (synthetic)"); a_.set_ylabel("recovered"); a_.legend(fontsize=8)
    a_.set_title(f"Validation on synthetic spectra (filled: slope jitter {JITTER})", fontsize=9)
    fig.suptitle("ZTF joint decomposition: per-night layer profile (swept by each pass) + one fixed-in-Hz component", fontsize=11)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_joint_decomposition.png", dpi=140)
    print("figure written")


def main() -> None:
    warnings.simplefilter("ignore")
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["validate", "real"], required=True)
    ap.add_argument("--boot", type=int, default=30)
    a = ap.parse_args()
    quads = load_quads()
    d = joint.build(quads, SHAPE, wind_of)
    print(f"{len(quads)} quadrants, {d.n_pass} passes, {d.n_night} nights; {int((d.w > 0).sum())} spectral bins", flush=True)
    if a.stage == "validate":
        validate(d)
    else:
        real(quads, d, a.boot)


if __name__ == "__main__":
    main()
