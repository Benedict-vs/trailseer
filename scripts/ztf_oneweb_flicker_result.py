"""Pre-registered result of the OneWeb flicker test (docs/prereg_oneweb_flicker.md). Needs data/ztf/oneweb_flicker.pkl
(ztf_oneweb_flicker_extract.py --unblind). Writes figures/ztf_oneweb_flicker.png; log on stdout.
`--dry-run` runs the same code on synthetic streaks (truth m given) made from the blind file."""
import argparse, pickle, sys, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data/ztf"
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import ztf_amplitude_test as AT, ztf_consistency_scan as CS, ztf_oneweb_flicker as Z, ztf_shape_gate as SG  # noqa: E402
from trailseer import spectra  # noqa: E402

warnings.simplefilter("ignore")
CAL = (0.22, 1.05)              # simulated mean estimate for truth m = 0 and m = 1 (data/ztf/oneweb_flicker_sim.log)
SIM_SD = 0.26                  # simulated SD of the estimate
B = (Z.GRID >= 15) & (Z.GRID <= 45); ci = lambda x: np.percentile(x, [2.5, 97.5])


def prof_job(a): return Z.profile(*a)


def fake(r: dict, t: dict, m: float, rng) -> np.ndarray:
    S = np.interp(Z.FINE, Z.GRID, t["E"] + m * t["Rm"]); S[Z.FINE <= 5] += 0.13; S[Z.FINE > 90] += -3.5 * np.log10(Z.FINE[Z.FINE > 90] / 90)
    x = Z.synth(t["lev"] + S + np.log10(spectra.transfer_along_track(Z.FINE, r["dt"], r["sigma_px"])), r["n"], r["dt"], rng)
    return r["trend"] * (1 + x) + r["strips"][0] + r["noise"][0] * np.sqrt(r["var_streak"] / 13)


def wobble_share(P: list[dict], ratio: dict, amp: dict, i: int) -> dict:
    """Wobble power at 25 Hz from swept tilt of the air seen in the flicker, over the observed wobble power, per pass."""
    pn, L0 = Z.PROFILES[i]; h, c = CS.profiles()[pn]; sh = SH.setdefault(L0, CS.Shape2(L0)); f = np.arange(15., 45.1, 5.); out = {}
    for p in P:
        if p["pass_id"] not in ratio or not np.isfinite(amp.get(p["pass_id"], np.nan)): continue
        V, th = CS.layer_motion(p, h); W = sum(ci_ * p["X"] / CS.J_REF * sh(f, v, t) for ci_, v, t in zip(c, V, th)); g = 10 ** np.interp(Z.GRID, Z.FINE, p["model"][i])[B]
        out[p["pass_id"]] = ratio[p["pass_id"]] / g.mean() * np.mean(W * (f / 25) ** 2) / 10 ** amp[p["pass_id"]]
    return out


SH: dict = {}
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--dry-run", type=float, default=None); a = ap.parse_args(); rng = np.random.default_rng(Z.SEED)
    T, S = Z.setup(); blind = [r for r in pickle.load(open(D / "oneweb_flicker_blind.pkl", "rb")) if r["pass_id"] in T]; tmpl = Z.star_template(blind)
    if a.dry_run is None: R = [r for r in pickle.load(open(D / "oneweb_flicker.pkl", "rb")) if r["pass_id"] in T]
    else: R = [dict(r, flux=fake(r, T[r["pass_id"]], a.dry_run, rng), strips=r["strips"][1:]) for r in blind]
    q = [Z.measure(r["flux"], r, r["strips"], tmpl) for r in R]; pid = np.array([r["pass_id"] for r in R]); star = np.array([x["star"] for x in q]); keep = star <= Z.STAR_MAX
    net = np.array([np.where(x["ok"], (x["P"] - x["add"]) / x["H"], np.nan) for x in q])
    print(f"{len(q)} quadrants, {keep.sum()} kept ({len(set(pid[keep]))} passes); star power median {np.median(star[keep]):.1e}/Hz, floor median {np.median([x['W'] for x in q]):.1e}/Hz, floor/photon noise {np.median([x['W'] / (2 * r['dt'] * np.mean(r['var'] / r['trend'] ** 2)) for x, r in zip(q, R)]):.2f}, clipped rows median {np.median([x['clipped'] for x in q]):.0f}")
    nb = {p: np.nanmean(net[(pid == p) & keep][:, B]) for p in sorted(set(pid[keep]))}; v = np.array(list(nb.values()))
    print(f"gate: net flicker at 15-45 Hz per pass: mean {v.mean():.2e}/Hz, mean/SE {v.mean() / (v.std(ddof=1) / np.sqrt(len(v))):.1f}; positive in {np.mean(v > 0) * 100:.0f}% of passes")
    with ProcessPoolExecutor(8) as ex:
        fit = lambda key, sel=keep, qq=q: Z.by_pass(np.array(list(ex.map(prof_job, [(qq[i], T[pid[i]]["E"], key(T[pid[i]])) for i in np.flatnonzero(sel)], chunksize=2))), pid[sel])
        U, X = fit(lambda t: t["Rm"]); ni = np.array([u[:8] for u in U]); m = Z.estimate(X); ps, ns = Z.boot(X, ni, rng); sd = max(ps.std(), ns.std(), SIM_SD or 0)
        print(f"PRIMARY: m = {m:+.2f}; bootstrap SD passes {ps.std():.2f}, nights {ns.std():.2f}, simulated {SIM_SD}; -2 log L(m=0) - (m=1) = {X.sum(0)[np.argmin(abs(Z.MG))] - X.sum(0)[np.argmin(abs(Z.MG - 1))]:+.1f}")
        if CAL[0] is not None:
            c, s = (m - CAL[0]) / (CAL[1] - CAL[0]), sd / (CAL[1] - CAL[0]); lo, hi = c - 1.96 * s, c + 1.96 * s
            v0, v1 = lo <= 0 <= hi, lo <= 1 <= hi; verdict = "follows the sweep" if v1 and not v0 else "ignores the sweep" if v0 and not v1 else "undecided" if v0 and v1 else "partial" if 0 < c < 1 else "outside the model"
            print(f"   calibrated m = {c:+.2f} [{lo:+.2f}, {hi:+.2f}] -> VERDICT: {verdict}")
        for i, lab in enumerate([f"{x} L0 {y:.0f}" for x, y in Z.PROFILES] + ["wind only HV-5/7"]):
            _, Y = fit(lambda t: t["R"][i]); print(f"   with {lab}: m = {Z.estimate(Y):+.2f}; -2 log L at m = 1 relative to m = 0: {Y.sum(0)[np.argmin(abs(Z.MG - 1))] - Y.sum(0)[np.argmin(abs(Z.MG))]:+.1f}")
        print("   leave one night out:", {n: round(Z.estimate(X[ni != n]), 2) for n in np.unique(ni)})
        for lab, sel in (("star cut 3e-6", star <= 3e-6), ("no star cut", star < 1)): print(f"   {lab}: m = {Z.estimate(fit(lambda t: t['Rm'], sel)[1]):+.2f} ({sel.sum()} quadrants)")
        q5 = [dict(x, ok=x["ok"] & (Z.GRID > 6)) for x in q]; print(f"   without the 5 Hz bin: m = {Z.estimate(fit(lambda t: t['Rm'], keep, q5)[1]):+.2f}")
        q10 = [dict(x, ok=x["ok"] & (Z.GRID > 14)) for x in q]; print(f"   only 15-90 Hz: m = {Z.estimate(fit(lambda t: t['Rm'], keep, q10)[1]):+.2f}")
        L0 = np.array(list(ex.map(prof_job, [(q[i], T[pid[i]]["E"], T[pid[i]]["Rm"]) for i in np.flatnonzero(keep)], chunksize=2)))
        for sg in (0.1, 0.3): print(f"   slope scatter {sg}: m = {Z.estimate(Z.by_pass(L0, pid[keep], sg)[1]):+.2f}")
    # level and wobble (secondary)
    lv = np.array([nb[p] / 10 ** (T[p]["lev"] + np.log10(np.mean(10 ** T[p]["E"][B]))) for p in nb]); bl = [np.median(rng.choice(lv, len(lv))) for _ in range(2000)]
    print(f"SECONDARY level: measured / predicted flicker at 15-45 Hz, median over passes {np.median(lv):.2f} [{ci(bl)[0]:.2f}, {ci(bl)[1]:.2f}] (prediction 1, scaled from Starlink on the same night)")
    amp = {}
    for Q_, fs in SG.load(*SG.SAMPLES["OneWeb 2022"][:2]): amp.setdefault(Q_["pass_id"], []).append(AT.amplitude(fs, float(Q_["white"]), (15., 45.), 2.0))
    amp = {k: float(np.nanmean(x)) for k, x in amp.items()}; nights = {t["p"]["night"] for t in T.values()}; SL = [p for p in S if p["night"] in nights]; O = [T[p]["p"] for p in nb]
    aS = {p["pass_id"]: AT.amplitude(p["fs"], p["W"], (15., 45.), 2.0) for p in SL}; rS = {p["pass_id"]: float(np.nanmean(p["net"][B])) for p in SL}
    for i, (pn, L0_) in enumerate(Z.PROFILES):
        so, ss = np.array(list(wobble_share(O, nb, amp, i).values())), np.array(list(wobble_share(SL, rS, aS, i).values())); bo = [np.median(rng.choice(so, len(so))) for _ in range(2000)]
        print(f"SECONDARY wobble share, {pn} L0 {L0_:.0f}: OneWeb {np.median(so):.2f} [{ci(bo)[0]:.2f}, {ci(bo)[1]:.2f}] ({len(so)} passes), Starlink same nights {np.median(ss):.2f} ({len(ss)})")
    # figure: stacked OneWeb flicker over the Starlink shape, with the theory
    use = [p for p in nb if nb[p] > 0]; y = np.array([np.nanmean(net[(pid == p) & keep], 0) / nb[p] / 10 ** T[p]["E"] for p in nb if p in use]); w = np.array([nb[p] for p in use]); st = lambda j: np.nansum(y[j] * w[j, None], 0) / np.nansum(np.isfinite(y[j]) * w[j, None], 0)
    bs = np.array([st(rng.integers(0, len(y), len(y))) for _ in range(1000)]); k = Z.FIT; Rb = np.array([T[p]["R"] for p in use]); fig, ax = plt.subplots(figsize=(6.4, 4.2)); n = lambda z: z / np.nanmean(z[B])
    band = np.array([n(10 ** np.average(Rb[:, i], axis=0, weights=w)) for i in range(len(Z.PROFILES))]); ax.fill_between(Z.GRID, band.min(0), band.max(0), color="C0", alpha=.3, lw=0, label="air swept by the satellite (theory)")
    ax.axhline(1, color="0.4", ls="--", label="same spectrum as Starlink"); ax.plot(Z.GRID, n(10 ** np.average(Rb[:, -1], axis=0, weights=w)), color="C3", ls=":", label="air moved by the wind only (theory)")
    e = np.nanpercentile(bs, [16, 84], axis=0); s0 = st(np.arange(len(y))); ax.errorbar(Z.GRID[k], s0[k], np.abs(e[:, k] - s0[k]), fmt="ko", ms=4, capsize=2, label=f"OneWeb, {len(y)} passes")
    ax.set(xscale="log", xlabel="Frequency [Hz]", ylabel="OneWeb / Starlink flicker power\n(both scaled to 1 at 15–45 Hz)", ylim=(0, 2.5), title="Synthetic data (dry run)" if a.dry_run is not None else "Flicker spectrum: OneWeb against Starlink on the same nights")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.0f")); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xticks([5, 10, 20, 40, 80]); ax.legend(frameon=False, fontsize=8); fig.tight_layout()
    fig.savefig(ROOT / "figures" / ("_dry_oneweb_flicker.png" if a.dry_run is not None else "ztf_oneweb_flicker.png"), dpi=180)
