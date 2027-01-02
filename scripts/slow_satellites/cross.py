"""Every catalogued object that crosses an image on disk: predicted rate, range, position in the image."""
import csv, pickle, sys, warnings; warnings.simplefilter("ignore")
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
sys.path.insert(0,"/export/data/bschuber/trailseer_sweep/src")
W=Path("/export/data/bschuber/trailseer_sweep/data/work")
from trailseer import orbits, satpos as P, ztf
from astropy.time import Time; from astropy.io import fits; from astropy.wcs import WCS; from astropy.coordinates import SkyCoord
import astropy.units as u
def night(a):
    n,rows,tles=a; ids=sorted(tles); by=defaultdict(list)
    for r in rows: by[r["open"]].append(r)
    op=sorted(by); jd=np.array([Time(o,scale="utc").jd for o in op])-.3/86400; T=np.arange(0,30.1,2.)
    ra=[];de=[]
    for o in op:                                                     # a centre that covers the images of this exposure
        v=P.unit(np.array([float(r["ra4"]) for r in by[o]]),np.array([float(r["dec4"]) for r in by[o]])).mean(0); v/=np.linalg.norm(v); ra.append(np.degrees(np.arctan2(v[1],v[0]))); de.append(np.degrees(np.arcsin(v[2])))
    hits=[h for k in range(0,len(ids),800) for h in orbits.screen({i:tles[i][1:] for i in ids[k:k+800]},jd[:,None]+T[None]/86400,np.array(ra),np.array(de),radius_deg=7.,min_el_deg=20.)]
    out=[]
    for norad,i,sep,el in hits:
        t0=Time(op[i],scale="utc")-.3*u.s; ts=np.arange(-1.,31.01,.25)
        try: k=P.track(tles[norad][1:],t0,ts,light_time=True)
        except Exception: continue
        rate=float(np.median(np.linalg.norm(np.diff(k.u,axis=0),axis=1))/.25*P.ASEC); ra_,de_=np.degrees(np.arctan2(k.u[:,1],k.u[:,0])),np.degrees(np.arcsin(k.u[:,2])); c=SkyCoord(ra_*u.deg,de_*u.deg)
        for r in by[op[i]]:
            ce=P.unit(np.array([float(r["ra4"])]),np.array([float(r["dec4"])]))[0]
            if np.min(np.linalg.norm(k.u-ce,axis=1))>np.radians(1.2): continue
            x,y=WCS(fits.getheader(r["sci"])).world_to_pixel(c); m=(x>-100)&(x<3172)&(y>-100)&(y<3180)&(ts>=0)&(ts<=30)
            if m.sum()<2: continue
            j=np.flatnonzero(m); out.append(dict(night=n,norad=norad,age_d=round(tles[norad][0],2),dir=r["dir"],sci=r["sci"],msk=r["msk"],rate=round(rate,1),rho_km=round(float(np.median(k.rho[m]))/1e3),el=round(90-float(np.median(k.z_deg[m])),1),t0=float(ts[j[0]]),t1=float(ts[j[-1]]),x0=float(x[j[0]]),y0=float(y[j[0]]),x1=float(x[j[-1]]),y1=float(y[j[-1]]),len_px=float(np.hypot(x[j[-1]]-x[j[0]],y[j[-1]]-y[j[0]])),tle1=tles[norad][1],tle2=tles[norad][2]))
    return out
if __name__=="__main__":
    R=defaultdict(list)
    for r in csv.DictReader(open(W/"images.csv")): R[r["night"]].append(r)
    T={}
    for y in ("2022","2023"): T.update(pickle.load(open(W/f"tle_{y}.pkl","rb")))
    jobs=[]
    for n,v in R.items():
        o=sorted({r["open"] for r in v})
        for k in range(0,len(o),8): s=set(o[k:k+8]); jobs.append((n,[r for r in v if r["open"] in s],T[n]))
    jobs.sort(key=lambda j:-len(j[1]))
    with ProcessPoolExecutor(24) as ex: rows=[x for v in ex.map(night,jobs) for x in v]
    w=csv.DictWriter(open(W/"cross.csv","w",newline=""),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows); print(len(rows),"crossings")
