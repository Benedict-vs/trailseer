"""Absolute-time wobble series of every usable quadrant in exposures where two satellites overlap in time.
Time from the SGP4 track (cross-track calibrated; the along-track element error stays as one unknown lag per satellite)."""
import csv, sys, pickle, warnings, numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
warnings.simplefilter("ignore")
R = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(R/"src"), str(R/"scripts")]
from astropy.io import fits; from astropy.time import Time; from astropy.wcs import WCS
from astropy.utils import iers; iers.conf.auto_download = False; iers.conf.auto_max_age = None
from trailseer import stitch, streak, pipeline, ztf
EXP = {"20221014521123","20221106093912","20220920517870","20221015095532","20221106092014","20221014100926","20221015108322","20221107086840"}
def job(row):
    warnings.simplefilter("ignore")
    d = R/row["dir"]; h = fits.getheader(d/row["sci"]); jd0, jd1 = Time(h["SHUTOPEN"]).jd, Time(h["SHUTCLSD"]).jd
    fs = pickle.load(open(d/f"framespectrum_v2_{row['name']}.pkl", "rb"))
    jd, c = stitch.track_icrs(row["name"], jd0-10/86400, jd1+10/86400, tle=(row["tle1"], row["tle2"]))
    c = stitch.shift_track(c, float(row["dlon_deg"]), float(row["dlat_deg"]))
    hm = fits.getheader(d/row["msk"]); trk = stitch.quadrant_track(hm, jd, c)
    sel, _ = stitch.select_mask(fits.getdata(d/row["msk"]), trk, 150.0)
    geom, ft, _ = streak.extract(fits.getdata(d/row["sci"]).astype(float), sel, method="template", gain=float(h.get("GAIN", 6.0)), read_noise_e=float(h.get("READNOI", 8.7)))
    w0, w1 = fs.meta["s_window"]; m = (ft.s >= w0) & (ft.s < w1)
    b = streak.BinFits(*(getattr(ft, k)[m] for k in streak.BinFits.__dataclass_fields__))
    ts = streak.centroid_series(b, pixscale=ztf.ZTF_PIXSCALE, rate_arcsec_s=float(row["rate_px_s"])*ztf.ZTF_PIXSCALE, trim=pipeline.TRIM)
    y = fs.y; chk = float(np.corrcoef(y, ts["mu"] - np.polyval(np.polyfit(ts["t"], ts["mu"], 3), ts["t"]))[0, 1]) if len(y) == len(ts["s"]) else -1
    xy = geom.centre[None] + ts["s"][:, None]*geom.u[None]
    w = WCS(hm); X, Y = w.world_to_pixel(c); inq = (X > -500) & (X < 4000) & (Y > -500) & (Y < 4000)
    X, Y, T = X[inq], Y[inq], (jd[inq]-jd0)*86400; dr = np.array([X[-1]-X[0], Y[-1]-Y[0]]); dr /= np.hypot(*dr)
    a = X*dr[0]+Y*dr[1]; t = np.interp(xy@dr, a, T)
    # sky direction of +n (East, North)
    p0 = geom.centre; s0, s1 = w.pixel_to_world(*p0), w.pixel_to_world(*(p0+100*geom.n)); de = s0.spherical_offsets_to(s1)
    nv = np.array([de[0].arcsec, de[1].arcsec]); nv /= np.hypot(*nv)
    o = np.argsort(t); amp = ts["amp"]
    return dict(p=row["pass_id"], exp=row["pass_id"].split("_")[0], q=(row["ccd"], row["qid"]), t=t[o], y=y[o], amp=amp[o], n=nv, chk=chk, c=(s0.ra.deg, s0.dec.deg), expo=(jd1-jd0)*86400, W=None)
if __name__ == "__main__":
    rows = []
    for q, ms in (("v2_quadrants_starlink2022.csv", ["manifest_starlink2022.csv"]), ("v2_quadrants_oneweb.csv", ["manifest_oneweb.csv"]), ("v2_quadrants_starlink2022c.csv", ["manifest_starlink2022c.csv", "manifest_starlink2022c_iwr.csv"])):
        M = {(r["pass_id"], r["ccd"], r["qid"]): r for m in ms for r in csv.DictReader(open(R/"data/ztf"/m))}
        for r in csv.DictReader(open(R/"data/ztf"/q)):
            if r["usable"] == "True" and not r["error"] and r["pass_id"].split("_")[0] in EXP: rows.append(M[(r["pass_id"], r["ccd"], r["qid"])])
    with ProcessPoolExecutor(8) as ex: out = list(ex.map(job, rows))
    pickle.dump(out, open(R/"data/ztf/simul_series.pkl", "wb"))
    for o in sorted(out, key=lambda o: (o["exp"], o["p"], o["t"][0])): print(o["p"], o["q"], f"t {o['t'][0]:.2f}-{o['t'][-1]:.2f} of {o['expo']:.0f} s; n(E,N) {o['n'].round(2)}; reproduces cached y: r={o['chk']:.4f}")
