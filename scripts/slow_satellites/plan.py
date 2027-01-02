"""Slow, large catalogued objects crossing ANY ZTF exposure of the nights with Starlink images on disk (orbits + exposure log only)."""
import csv, pickle, sys, warnings; warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
sys.path.insert(0,"/export/data/bschuber/trailseer_sweep/src")
W=Path("/export/data/bschuber/trailseer_sweep/data/work"); E=Path("/export/data/bschuber/trailseer/data/work/next_wind_test/prep/data/ztf/exposures")
from trailseer import orbits, satpos as P
from astropy.time import Time; import astropy.units as u
orbits_fc={}
for l in open("/export/data/bschuber/trailseer_wind2/data/catalogs/ZTF_Fields.txt"):
    p=l.split()
    if p and not l.startswith("%"): orbits_fc[int(p[0])]=(float(p[1]),float(p[2]))
S={int(r["NORAD_CAT_ID"]):r for r in csv.DictReader(open(W/"satcat.csv"))}
def ok(i):
    s=S.get(i)
    try: return s is not None and float(s["RCS"] or 0)>=2 and float(s["APOGEE"])>1300
    except ValueError: return False
def job(a):
    n,tl,ex=a; ids=sorted(tl); T=np.arange(0,30.1,3.); out=[]; jd=np.array([float(e["obsjd"]) for e in ex]); ra=np.array([orbits_fc[int(e["field"])][0] for e in ex]); de=np.array([orbits_fc[int(e["field"])][1] for e in ex])
    H=[h for k in range(0,len(ids),800) for h in orbits.screen({i:tl[i][1:] for i in ids[k:k+800]},jd[:,None]+T[None]/86400,ra,de,radius_deg=3.9,min_el_deg=25.)]
    for norad,i,sep,el in H:
        t0=Time(jd[i],format="jd",scale="utc"); ts=np.arange(0.,30.1,1.)
        try: k=P.track(tl[norad][1:],t0,ts)
        except Exception: continue
        c=P.unit(np.array([ra[i]]),np.array([de[i]]))[0]; e=np.cross([0,0,1.],c); e/=np.linalg.norm(e); m=np.cross(c,e); x,y=np.degrees(k.u@e),np.degrees(k.u@m); ins=(np.abs(x)<3.6)&(np.abs(y)<3.6)
        if ins.sum()<2: continue
        rate=float(np.median(np.linalg.norm(np.diff(k.u,axis=0),axis=1))*P.ASEC)
        out.append((n,norad,ex[i]["filefracday"],ex[i]["field"],ex[i]["filtercode"],rate,float(np.median(k.rho))/1e3,90-float(np.median(k.z_deg)),float(ins.mean()*30),jd[i]))
    return out
if __name__=="__main__":
    T={}
    for y in ("2022","2023"): T.update(pickle.load(open(W/f"tle_{y}.pkl","rb")))
    J=[];nex={}
    for n in T:
        f=E/f"{n}.csv"
        if not f.exists(): print("no log",n); continue
        ex=[e for e in csv.DictReader(open(f)) if abs(float(e["exptime"])-30)<1 and int(e["field"]) in orbits_fc]; nex[n]=len(ex); tl={i:v for i,v in T[n].items() if ok(i)}
        J+=[(n,tl,ex[k:k+60]) for k in range(0,len(ex),60)]
    print(len(J),"jobs",sum(nex.values()),"exposures; objects",len(J[0][1]),flush=True)
    with ProcessPoolExecutor(28) as ex: R=[x for v in ex.map(job,J) for x in v]
    pickle.dump((R,nex),open(W/"plan.pkl","wb")); r=np.array([x[5] for x in R]); ty=np.array([S[x[1]]["OBJECT_TYPE"] for x in R]); ng=np.array([x[0] for x in R]); el=np.array([x[7] for x in R])
    for a,b in ((0,20),(20,60),(60,120),(120,200),(200,350),(350,600),(600,1000),(1000,3000)):
        k=(r>=a)&(r<b); print(f"{a}-{b} arcsec/s: {k.sum()} crossings ({(k&(ty=='R/B')).sum()} rocket bodies; {(k&(ty=='R/B')&(el>35)).sum()} above 35 deg), per night {k.sum()/len(nex):.1f}, nights with a rocket body {len(set(ng[k&(ty=='R/B')]))}")
