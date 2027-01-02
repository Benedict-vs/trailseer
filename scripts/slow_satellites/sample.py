"""Sample of the speed test: every large catalogued object of suitable speed that crosses a ZTF exposure close in time to Starlink streaks on disk.
Orbits, exposure log and the measured Starlink table only; no image is requested. usage: sample.py find PART NPARTS C|H | check | choose OUT.csv
'find' parts run side by side. Group S (slow): 150-600 arcsec/s. Group C (control): 900-1700 arcsec/s, not Starlink."""
import csv, pickle, sys, warnings; warnings.simplefilter("ignore")
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
sys.path[:0]=["scripts/slow_satellites","src","scripts"]
W=Path("data/work"); E=Path("/export/data/bschuber/trailseer/data/work/next_wind_test/prep/data/ztf/exposures"); B=Path("/export/data/bschuber")
from trailseer import orbits, quality as Q, satpos as P
from astropy.time import Time; import astropy.units as u
GROUPS={"S":(150.,600.),"C":(900.,1700.)}; RCS=3.; EL=30.; WIN=1.5/24; NREF=3; SEG=.4; BAND=(15.,25.); MINBINS=3; MIN_S={"S":4.,"C":1.8}; SHUTTER=.7           # SHUTTER: obsjd to light [s], +1.0 (header) - 0.3 (clock)
FC={int(p[0]):(float(p[1]),float(p[2])) for p in (l.split() for l in open(B/"trailseer_wind2/data/catalogs/ZTF_Fields.txt")) if p and p[0].isdigit()}
S={int(r["NORAD_CAT_ID"]):r for r in csv.DictReader(open(W/"satcat.csv"))}
def gno(v,c):
    e=np.cross([0,0,1.],c); e/=np.linalg.norm(e); n=np.cross(c,e); q=v@c; return np.degrees(np.stack([v@e,v@n],-1)/np.where(q>.1,q,np.nan)[...,None])
def layout():
    L=list(csv.DictReader(open("data/ztf/exposures/layout.csv"))); ra,de=FC[int(L[0]["field"])]; c=P.unit(np.array([ra]),np.array([de]))[0]
    return {(int(r["ccdid"]),int(r["qid"])):gno(P.unit(np.array([float(r[f"ra{i}"]) for i in range(1,5)]),np.array([float(r[f"dec{i}"]) for i in range(1,5)])),c) for r in L}
def nbins(rate,ang):
    """Usable 2.5-Hz bins of the band for a streak of this speed and angle (pixel-grid lines masked)."""
    dt=1.012/rate; n=int(round(SEG/dt)); f=np.fft.rfftfreq(n,dt)[1:]; return int((Q.lattice_mask(f,dt,ang)&(f>=BAND[0])&(f<BAND[1])).sum())
ONLY=sys.argv[4] if len(sys.argv)>4 else ""                                  # "C": apogee up to 1300 km; "H": higher. Slow passes come from both searches, control passes from "C" alone
def big(i):
    s=S.get(i)
    try: return s is not None and ((float(s["APOGEE"] or 9e9)<=1300)==(ONLY=="C")) and float(s["RCS"] or 0)>=RCS and not s["OBJECT_NAME"].startswith(("STARLINK","ISS","CSS"))
    except ValueError: return False
def refs():
    R=defaultdict(list)
    for o in pickle.load(open(W/"ref.pkl","rb")): R[o["night"]].append((o["jd"],o["pid"]))
    return R
def job(a):
    n,tl,ex=a; ids=sorted(tl); T=np.arange(0,30.1,3.); out=[]; jd=np.array([float(e["obsjd"]) for e in ex]); ra=np.array([FC[int(e["field"])][0] for e in ex]); de=np.array([FC[int(e["field"])][1] for e in ex]); from matplotlib.path import Path as MP
    Lq={k:MP(v[np.argsort(np.arctan2(*(v-v.mean(0)).T))]) for k,v in layout().items()}
    H=[h for k in range(0,len(ids),800) for h in orbits.screen({i:tl[i][1:] for i in ids[k:k+800]},jd[:,None]+T[None]/86400,ra,de,radius_deg=5.2,min_el_deg=EL-1)]
    for norad,i,sep,el in H:
        t0=Time(jd[i],format="jd",scale="utc")+SHUTTER*u.s; ts=np.arange(0.,30.01,.25 if ONLY!="C" else .1)
        try: k=P.track(tl[norad][1:],t0,ts)
        except Exception: continue
        rate=float(np.median(np.linalg.norm(np.diff(k.u,axis=0),axis=1))/(ts[1]-ts[0])*P.ASEC); g=next((g for g,(a_,b_) in GROUPS.items() if a_<=rate<b_),None); el_=90-float(np.median(k.z_deg))
        if g is None or el_<EL: continue
        xy=gno(k.u,P.unit(np.array([ra[i]]),np.array([de[i]]))[0]); best=None
        for q,p in Lq.items():
            m=p.contains_points(xy)
            if m.sum()<3: continue
            j=np.flatnonzero(m); d=xy[j[-1]]-xy[j[0]]; ang=float(np.degrees(np.arctan2(-d[1],-d[0]))); ang=(ang+90)%180-90; loc=float(np.median(np.linalg.norm(np.diff(k.u[j[0]:j[-1]+1],axis=0),axis=1))/(ts[1]-ts[0])*P.ASEC); nb=nbins(loc,ang); dur=float(ts[j[-1]]-ts[j[0]])
            if nb>=MINBINS and dur>=MIN_S[g] and (best is None or dur>best[2]): best=(q,ang,dur,nb,float(ts[j[0]]),float(ts[j[-1]]))
        out.append(dict(group=g,night=n,filefracday=ex[i]["filefracday"],field=ex[i]["field"],filt=ex[i]["filtercode"],obsjd=ex[i]["obsjd"],norad=norad,name=S[norad]["OBJECT_NAME"],type=S[norad]["OBJECT_TYPE"],rcs=S[norad]["RCS"],age_d=round(tl[norad][0],2),rate=round(rate,1),rho_km=round(float(np.median(k.rho))/1e3),el=round(el_,1),ccd=best[0][0] if best else "",qid=best[0][1] if best else "",angle=round(best[1],1) if best else "",dur_s=best[2] if best else "",bins=best[3] if best else "",t_in=best[4] if best else "",t_out=best[5] if best else ""))
    return out
if __name__=="__main__":
    if sys.argv[1]=="find":
        part,np_=int(sys.argv[2]),int(sys.argv[3]); T={}; R=refs(); J=[]
        for y in ("2022","2023"): T.update(pickle.load(open(W/f"tle_{y}.pkl","rb")))
        for n in sorted(T)[part::np_]:
            f=E/f"{n}.csv"
            if n not in R or not f.exists(): continue
            rj=np.array([r[0] for r in R[n]]); rp=np.array([r[1] for r in R[n]]); ex=[e for e in csv.DictReader(open(f)) if abs(float(e["exptime"])-30)<1 and int(e["field"]) in FC and len(set(rp[np.abs(rj-float(e["obsjd"]))<WIN]))>=NREF]; tl={i:v for i,v in T[n].items() if big(i)}; J+=[(n,tl,ex[k:k+30]) for k in range(0,len(ex),30)]
        with ProcessPoolExecutor(9) as ex: O=[x for v in ex.map(job,J) for x in v]
        pickle.dump(O,open(W/f"test/find_{part}{ONLY}.pkl","wb")); print(part,len(J),"jobs",len(O),"passes",Counter(o["group"] for o in O))
    elif sys.argv[1]=="check":                                                 # predicted quadrant centres and streak angles against images on disk
        L=layout(); d=[]
        for r in csv.DictReader(open(W/"images.csv")):
            p=r["dir"].split("_"); fd=int(p[1][1:]); 
            if fd not in FC: continue
            c=P.unit(np.array([FC[fd][0]]),np.array([FC[fd][1]]))[0]; x=gno(P.unit(np.array([float(r["ra4"])]),np.array([float(r["dec4"])])),c)[0]; d.append((x-L[(int(p[2][1:]),int(p[3][1:]))].mean(0))*3600)
        d=np.array(d); print("quadrant centre, image minus layout [arcsec], percentiles 1 50 99:",np.percentile(d,[1,50,99],axis=0).round())
        a=[]
        for f in ("slow_mid","slow_leo"):
            for o in pickle.load(open(W/f"{f}.pkl","rb")):
                if o["err"]: continue
                from astropy.wcs import WCS; from astropy.io import fits
                w=WCS(fits.getheader(o["sci"])); c=w.pixel_to_world([float(o["x0"]),float(o["x1"])],[float(o["y0"]),float(o["y1"])]); dE=(c[1].ra.deg-c[0].ra.deg)*np.cos(np.radians(c[0].dec.deg)); dN=c[1].dec.deg-c[0].dec.deg; p=(np.degrees(np.arctan2(-dN,-dE))+90)%180-90; a.append((p-o["angle"]+90)%180-90)
        print("predicted minus measured streak angle [deg], percentiles:",np.percentile(a,[1,16,50,84,99]).round(2),len(a))
