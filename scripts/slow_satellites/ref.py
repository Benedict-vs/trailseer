"""Starlink wobble series of all four samples on compgpu10 -> band powers (same estimator as for the slow streaks)."""
import csv, pickle, sys, warnings; warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.signal import welch
R=Path("/export/data/bschuber/trailseer_sweep"); sys.path.insert(0,str(R/"src"))
from trailseer import quality as Q, spectra
BANDS=((5,10),(10,15),(15,25),(25,45),(15,45))
def bands(y,dt,ang,sig,seg=.4,W=None,lat=True):
    """Mean (P - W)/H (f/25)^2 per band [arcsec^2/Hz at 25 Hz], noise W, relative statistical error."""
    y=np.asarray(y,float); t=np.arange(len(y))*dt; y=spectra.detrend_poly(t,y); n=min(int(round(seg/dt)),len(y)); f,P=welch(y,fs=1/dt,nperseg=n,detrend="linear"); f,P=f[1:],P[1:]; L=Q.lattice_mask(f,dt,ang) if lat else np.ones(len(f),bool); fn=.5/dt
    top=(f>=.6*fn)&(f<=.95*fn)&L; W=float(np.median(P[top])) if W is None else W; H=spectra.transfer_along_track(f,dt,sig); out=[]; err=[]
    for a,b in BANDS:
        m=L&(f>=a)&(f<b)&(H>.15)
        out.append(float(np.mean((P[m]-W)/H[m]*(f[m]/25)**2)) if m.sum()>=2 else np.nan); k=max(len(y)*dt/seg*1.9-1,1)
        err.append(float(np.sqrt(np.sum((P[m]/H[m]*(f[m]/25)**2)**2)*1.5/k)/m.sum()) if m.sum()>=2 else np.nan)
    return out,W,err
def job(a):
    p,q=a
    try:
        fs=pickle.load(open(p,"rb")); o,W,e=bands(fs.y,fs.dt,fs.angle_deg,fs.sigma_px); return dict(night=q["pass_id"][:8],pid=q["pass_id"],el=float(q["el"]),dt=fs.dt,ang=fs.angle_deg,sig=fs.sigma_px,A=o,W=W,e=e,t0=float(q["t_in_s"]),jd=float(q["jd_mid"]))
    except Exception as ex: return dict(err=f"{type(ex).__name__}: {ex}")
if __name__=="__main__":
    B=Path("/export/data/bschuber"); J=[]; T=pickle.load(open(B/"trailseer/data/work/wobble_nights/out/table.pkl","rb")); O=[]
    for root,qc,man in ((B/"trailseer_wind2","v2_quadrants_wind2.csv","manifest_wind2.csv"),):
        M={(r["pass_id"],r["ccd"],r["qid"]):r for r in csv.DictReader(open(root/"data/ztf"/man))}
        for q in csv.DictReader(open(root/"data/ztf"/qc)):
            m=M.get((q["pass_id"],q["ccd"],q["qid"]))
            if q["usable"]=="True" and m: J.append((root/m["dir"]/f"framespectrum_v2_{q['name']}.pkl",dict(q,t_in_s=m["t_in_s"])))
    for t in T: o,W,e=bands(t["y"],t["dt"],t["angle"],t["sig_px"]); O.append(dict(night=t["night"],pid=t["pid"],el=t["el"],dt=t["dt"],ang=t["angle"],sig=t["sig_px"],A=o,W=W,e=e,t0=t["t_in"],jd=t["jd"]))
    with ProcessPoolExecutor(12) as ex: N=list(ex.map(job,J,chunksize=8))
    print("new errors",len([n for n in N if "err" in n]),[n for n in N if "err" in n][:2]); O+=[n for n in N if "err" not in n]; pickle.dump(O,open(R/"data/work/ref.pkl","wb")); print(len(O),"Starlink quadrants",len({o["night"] for o in O}),"nights")
