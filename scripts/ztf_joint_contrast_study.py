"""Design study (synthetic only): can the joint decomposition separate swept layers from a fixed-in-Hz component,
as a function of the within-night sweep-speed contrast and the height grid?

Run from the repo root:  python -u scripts/ztf_joint_contrast_study.py   (needs the ztf_joint_decomposition inputs)
The real ZTF geometry is kept (30 passes on 13 multi-pass nights); each night's passes get their footprint velocity
scaled by factors log-spaced over [1/sqrt(C), sqrt(C)], mimicking a mix of shells (Starlink 350/550 km,
OneWeb 1200 km) and elevations. Truths: layers from an atm-only fit, G from a vib-only fit, mixed to a target
swept fraction F (scripts/ztf_joint_decomposition.mixture_truth); Gamma(K) noise + per-quadrant slope jitter 0.15;
3 realisations per point. C = 1 is the actual ZTF sample.
Result (2026-11-25): 4 heights pass the +-0.15 gate for C >= 2 (worst |dF| 0.11 at x2, 0.08 at x4) and fail at
C = 1 (0.17); 8 heights fail at every contrast (0.19-0.30): too flexible.
Writes figures/ztf_joint_contrast_study.png.
"""
import importlib.util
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
from trailseer import joint  # noqa: E402

spec = importlib.util.spec_from_file_location("jd", ROOT / "scripts/ztf_joint_decomposition.py")
jd = importlib.util.module_from_spec(spec); spec.loader.exec_module(jd)
GRIDS = {"4 heights (0.5, 3, 8, 14 km)": [0.5, 3, 8, 14], "8 heights (0.2–16 km)": [0.2, 1, 2, 4, 7, 10, 13, 16]}
CONTRASTS = (1.0, 2.0, 3.0, 4.0)


def main() -> None:
    warnings.simplefilter("ignore")
    quads_all = jd.load_quads()
    passes = defaultdict(set)
    for q in quads_all:
        passes[q["pass_id"][:8]].add(q["pass_id"])
    nights = {n: sorted(v) for n, v in passes.items() if len(v) >= 2}
    out = {}
    for lab, H in GRIDS.items():
        joint.HEIGHTS = np.array(H, float) * 1e3
        for C in CONTRASTS:
            fac = {p: x for n, ps in nights.items() for p, x in zip(ps, np.geomspace(1 / np.sqrt(C), np.sqrt(C), len(ps)))}
            quads = [dict(q, vfp_e=q["vfp_e"] * fac[q["pass_id"]], vfp_n=q["vfp_n"] * fac[q["pass_id"]])
                     for q in quads_all if q["pass_id"] in fac]
            d = joint.build(quads, jd.SHAPE, jd.wind_of); mb = joint.Model(d, "both")
            th_a, _, _ = joint.Model(d, "atm").fit(); th_v, _, _ = joint.Model(d, "vib").fit()
            rng = np.random.default_rng(1)
            res = []
            for F in jd.TARGETS:
                truth = jd.mixture_truth(mb, th_a, th_v, F)
                Ft = float(np.median(joint.swept_fraction(mb, truth, jd.BAND)))
                rec = []
                for _ in range(3):
                    ds = joint.simulate(mb, truth, rng, slope_jitter=jd.JITTER)
                    m2 = joint.Model(ds, "both"); th, _, _ = m2.fit()
                    rec.append(float(np.median(joint.swept_fraction(m2, th, jd.BAND))))
                res.append((Ft, np.mean(rec), np.std(rec)))
            out[(lab, C)] = np.array(res)
            worst = np.max(np.abs(out[(lab, C)][:, 1] - out[(lab, C)][:, 0]))
            print(f"{lab:28s} contrast x{C:.0f}: worst |dF| = {worst:.2f} {'PASS' if worst <= 0.15 else 'FAIL'}", flush=True)
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.5))
    for a_, lab in zip(ax, GRIDS):
        a_.fill_between([0, 1], [-0.15, 0.85], [0.15, 1.15], color="C2", alpha=0.1, label="±0.15 gate")
        a_.plot([0, 1], [0, 1], "k--", lw=0.8)
        for i, C in enumerate(CONTRASTS):
            r = out[(lab, C)]
            a_.errorbar(r[:, 0] + 0.008 * (i - 1.5), r[:, 1], yerr=r[:, 2], fmt="o-", ms=4, capsize=2, color=f"C{i}",
                        label=f"within-night sweep contrast ×{C:.0f}" + (" (actual ZTF)" if C == 1 else ""))
        a_.set_xlim(-0.05, 1.05); a_.set_ylim(-0.05, 1.08); a_.grid(alpha=0.2)
        a_.set_xlabel("true swept fraction F (20–100 Hz)"); a_.set_ylabel("recovered F"); a_.legend(fontsize=8)
        a_.set_title(lab, fontsize=9)
    fig.suptitle("Separating swept layers from a fixed-in-Hz component needs ≥ ×2 sweep-speed contrast per night and a coarse height grid",
                 fontsize=10)
    fig.tight_layout(); fig.savefig(ROOT / "figures/ztf_joint_contrast_study.png", dpi=140)
    print("figure written")


if __name__ == "__main__":
    main()
