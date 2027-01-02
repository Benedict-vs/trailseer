"""EXPLORATORY: measured slow/Starlink power ratio of the chance streaks against frozen air swept by each satellite (orbit + ERA5 wind) and against air that ignores the satellite."""
import csv, pickle, sys, warnings; warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
R=Path("/export/data/bschuber/trailseer_sweep"); sys.path[:0]=[str(R/"scripts/slow_satellites"),str(R/"src"),str(R/"scripts")]
from ref import bands, BANDS
import ztf_consistency_scan as CS
from trailseer import satpos as P, ztf
from astropy.time import Time; import astropy.units as U
ERA={}
for d in ("trailseer/data/cache/era5","trailseer_check/data/cache/era5","trailseer_wind2/data/cache/era5_public"):
    for f in (Path("/export/data/bschuber")/d).glob("era5_*.npz"): ERA[f.stem[5:]]=f
MOD=[(pn,L0) for L0 in (8.,25.) for pn in ("single 6 km","single 10 km","single 14 km","HV-5/7 free")]
OM=np.array([0,0,7.2921159e-5]); FG=np.arange(15.,45.1,2.5); SH={}
def geo(a):
    """Model band values (15-25, 25-45 Hz, scaled to 25 Hz) for one streak: swept, and the same air for a satellite at rest."""
    tle,jd,el=a; t0=Time(jd,format="jd",scale="utc"); ts=np.array([-.2,-.1,0.,.1,.2]); k=P.track(tle,t0,ts); u=k.u[2]; du=(k.u[3]-k.u[1])/.2
    up=(P.SITE_UP.get_gcrs_posvel(t0)[0].xyz-P.SITE.get_gcrs_posvel(t0)[0].xyz).to_value(U.m); up/=np.linalg.norm(up); ea=np.cross(OM/np.linalg.norm(OM),up); ea/=np.linalg.norm(ea); no=np.cross(up,ea)
    X=1/max(float(u@up),.2); x=du/np.linalg.norm(du); y=np.cross(u,x); dg=du-np.cross(OM,u); tm=t0.datetime; key=min((h for h in ERA if h[:8]==f"{tm:%Y%m%d}"),key=lambda h:abs(int(h[-2:])-(tm.hour+tm.minute/60)),default=None)
    if key is None: return None
    if key not in SH: d=np.load(ERA[key]); SH[key]=(d["z_m"],d["u"],d["v"])
    z,wu,wv=SH[key]; out=[]
    for pn,L0 in MOD:
        if L0 not in SH: SH[L0]=CS.Shape2(L0)
        h,c=CS.profiles()[pn]; S=[0.,0.]
        for hi,ci in zip(h,c):
            w=np.interp(ztf.ZTF_ALT+hi,z,wu)*ea+np.interp(ztf.ZTF_ALT+hi,z,wv)*no
            for j,bm in enumerate((dg*hi*X,-np.cross(OM,u)*hi*X)): v=bm-w; a_,b_=v@x,v@y; S[j]=S[j]+ci*X/CS.J_REF*SH[L0](FG,max(np.hypot(a_,b_),.5),np.arctan2(b_,a_))
        out.append([[np.mean((s*(FG/25)**2)[(FG>=lo)&(FG<hi_)]) for lo,hi_ in ((15,25),(25,45),(15,45))] for s in S])
    return X,np.array(out)
if __name__=="__main__":
    O=pickle.load(open(R/"data/work/ref.pkl","rb")); T={}
    for y in ("2022","2023"): T.update(pickle.load(open(R/f"data/work/tle_{y}.pkl","rb")))
    N={r["OBJECT_NAME"]:int(r["NORAD_CAT_ID"]) for r in csv.DictReader(open(R/"data/work/satcat.csv"))}
    S=[o for f in ("slow_mid","slow_leo") for o in pickle.load(open(R/f"data/work/{f}.pkl","rb")) if not o["err"] and o["snr"]>=12 and o["miss"]<.1 and o["ncut"]*o["dt"]>=.9 and float(o["rate"])>150]; nights={s["night"] for s in S}
    from astropy.io import fits
    J=[];M=[]
    for o in O:
        n=N.get(o["pid"].split("_",1)[1].split(" (")[0]) or N.get(o["pid"].split("_",1)[1])
        if o["night"] in nights and n in T[o["night"]]: J.append((T[o["night"]][n][1:],o["jd"],o["el"])); M.append(("SL",o["night"],1.012/o["dt"],o["A"],o["e"],o["pid"]))
    for s in S:
        h=fits.getheader(s["sci"]); J.append(((s["tle1"],s["tle2"]),Time(h["SHUTOPEN"],scale="utc").jd+(-.3+(float(s["t0"])+float(s["t1"]))/2)/86400,float(s["el"]))); a,W,e=bands(s["y"],s["dt"],s["angle"],s["sig"]); M.append((s["name"],s["night"],float(s["rate"]),a,e,s["dir"][:14]+s["norad"]))
    with ProcessPoolExecutor(16) as ex: G=list(ex.map(geo,J,chunksize=8))
    pickle.dump((M,G),open(R/"data/work/model.pkl","wb")); print(len(G),"streaks;",sum(g is None for g in G),"without wind")
