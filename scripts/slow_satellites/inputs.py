"""Public inputs of the speed test (no orbital elements in them): planned passes, Starlink reference, winds. Needs the private orbit files and the fits on compgpu10.
usage: inputs.py            writes data/slow_inputs/{passes,starlink_reference,winds}.csv (private) and, without everything worked out from the orbits' positions, docs/slow_satellites/
       inputs.py rehearsal  writes data/work/test/rehearsal.csv: the chance streaks on disk in the same format"""
import csv, glob, pickle, sys, warnings; warnings.simplefilter("ignore")
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
sys.path[:0]=["scripts/slow_satellites","src","scripts"]
from ztf_slow_test import band_power, DOC, G0
from trailseer import satpos as P
from astropy.time import Time; import astropy.units as u
W=Path("data/work"); B=Path("/export/data/bschuber"); OM=np.array([0,0,7.2921159e-5])
def geometry(tle,jd):
    t0=Time(jd,format="jd",scale="utc"); k=P.track(tle,t0,np.array([-.2,-.1,0.,.1,.2])); v=k.u[2]; du=(k.u[3]-k.u[1])/.2; up=(P.SITE_UP.get_gcrs_posvel(t0)[0].xyz-P.SITE.get_gcrs_posvel(t0)[0].xyz).to_value(u.m); up/=np.linalg.norm(up); e=np.cross(OM/np.linalg.norm(OM),up); e/=np.linalg.norm(e); n=np.cross(up,e); x=du/np.linalg.norm(du); y=np.cross(v,x); g=du-np.cross(OM,v)
    return dict(rate=f"{np.linalg.norm(du)*P.ASEC:.1f}",**dict(zip(G0,(f"{a:.6g}" for a in (1/float(v@up),g@x,g@y,e@x,e@y,n@x,n@y)))))
def sky(tle,t0,a,b):
    k=P.track(tle,t0,np.array([a,b])); ra,de=np.degrees(np.arctan2(k.u[:,1],k.u[:,0]))%360,np.degrees(np.arcsin(k.u[:,2])); return dict(ra0=f"{ra[0]:.6f}",dec0=f"{de[0]:.6f}",ra1=f"{ra[1]:.6f}",dec1=f"{de[1]:.6f}")
def slow_row(a):
    o,tle=a; t0=Time(float(o["obsjd"]),format="jd",scale="utc")+.7*u.s; m=(o["t_in"]+o["t_out"])/2; jd=(t0+m*u.s).jd; return dict(group=o["group"],night=o["night"],filefracday=o["filefracday"],field=o["field"],filt=o["filt"],ccd=o["ccd"],qid=o["qid"],norad=o["norad"],name=o["name"],type=o["type"],rcs=o["rcs"],jd=f"{jd:.6f}",rho_km=o["rho_km"],el=o["el"],angle=o["angle"],dur_s=round(o["dur_s"],2),bins=o["bins"],**sky(tle,t0,o["t_in"],o["t_out"]),**geometry(tle,jd))
def ref_row(a):
    q,pid,path,series,tle,jd,src=a
    try:
        if path: fs=pickle.load(open(path,"rb")); series=(fs.y,fs.dt,fs.angle_deg,fs.sigma_px)
        A,e,n,b=band_power(*series); return dict(night=pid[:8],pass_id=pid,jd=f"{jd:.6f}",A=f"{A:.5g}",err=f"{e:.3g}",bins=b,fit=src,**{**geometry(tle,jd),"rate":f"{1.012/series[1]:.1f}"}) if b>=3 else None
    except Exception as ex: return dict(error=f"{pid} {type(ex).__name__}: {ex}")
def write(rows,f):
    with open(f,"w",newline="") as h: w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print(f,len(rows))
def reference(pr,T,out):
    N={r["OBJECT_NAME"]:int(r["NORAD_CAT_ID"]) for r in csv.DictReader(open(W/"satcat.csv"))}; J=[]
    for root,qc,mans in ((B/"trailseer_wind2","v2_quadrants_wind2.csv",["manifest_wind2.csv"]),(B/"trailseer/data/work/rerun2_new","v2_quadrants_windsign.csv",["manifest_windsign.csv"]),(B/"trailseer/data/work/rerun2_conf","v2_quadrants_starlink2022c.csv",["manifest_starlink2022c.csv","manifest_starlink2022c_iwr.csv"])):
        M={(r["pass_id"],r["ccd"],r["qid"]):r for m in mans for r in csv.DictReader(open(root/"data/ztf"/m))}
        for q in csv.DictReader(open(root/"data/ztf"/qc)):
            m=M.get((q["pass_id"],q["ccd"],q["qid"]))
            if q["usable"]=="True" and m: J.append((q,q["pass_id"],root/m["dir"]/f"framespectrum_v2_{q['name']}.pkl",None,(m["tle1"],m["tle2"]),float(q["jd_mid"]),"own bins"))
    for t in pickle.load(open(B/"trailseer/data/work/wobble_nights/out/table.pkl","rb")):
        if t["tag"]!="first": continue
        nm=t["pid"].split("_",1)[1]; i=N.get(nm); tl=T.get(t["night"],{}).get(i)
        if tl: J.append((None,t["pid"],None,(t["y"],t["dt"],t["angle"],t["sig_px"]),tl[1:],t["jd"],"frozen"))
    nights={r["night"] for r in pr}; J=[j for j in J if j[1][:8] in nights]
    with ProcessPoolExecutor(16) as ex: rr=list(ex.map(ref_row,J,chunksize=8))
    bad=[r["error"] for r in rr if r and "error" in r]; print("reference errors",len(bad),bad[:3],"without enough frequencies",sum(r is None for r in rr)); write(sorted((r for r in rr if r and "error" not in r),key=lambda r:(r["pass_id"],float(r["jd"]))),out/"starlink_reference.csv")
    ERA={f.stem[5:]:f for d in ("trailseer_wind2/data/cache/era5_public","trailseer/data/cache/era5","trailseer_check/data/cache/era5") for f in (B/d).glob("era5_*.npz")}; WR=[]
    for n in sorted(nights):
        for half,f in (("evening",lambda h:h<8),("morning",lambda h:h>=8)):
            hs=[((float(r["jd"])+.5)%1*24) for r in pr if r["night"]==n and f((float(r["jd"])+.5)%1*24)]
            if not hs: continue
            c=[k for k in ERA if k[:8]==n and f(int(k[-2:]))]; 
            if not c: print("no wind",n,half); continue
            k=min(c,key=lambda k:abs(int(k[-2:])-np.median(hs))); d=np.load(ERA[k]); WR+=[dict(night=n,half=half,hour=k[-2:],z_m=f"{a:.0f}",u=f"{b:.2f}",v=f"{c_:.2f}") for a,b,c_ in zip(d["z_m"],d["u"],d["v"])]; 
            if abs(int(k[-2:])-np.median(hs))>2: print("wind hour far",n,half,k,round(np.median(hs),1))
    write(WR,out/"winds.csv")
if __name__=="__main__":
    T={}; [T.update(pickle.load(open(W/f"tle_{y}.pkl","rb"))) for y in ("2022","2023")]; imgs=list(csv.DictReader(open(W/"images.csv"))); ondisk={r["dir"] for r in imgs}; expo={r["dir"]:r for r in imgs}
    if len(sys.argv)>1:                                                       # chance streaks: where the satellite enters and leaves the image, from cross.csv
        R=[]; J=[]
        for c in csv.DictReader(open(W/"cross.csv")):
            r=float(c["rate"]); rcs=[s for s in [0]]; 
            if not (150<=r<1700) or float(c["t1"])-float(c["t0"])<1.: continue
            J.append(c)
        S={int(r["NORAD_CAT_ID"]):r for r in csv.DictReader(open(W/"satcat.csv"))}; good={(o["dir"],o["norad"]) for f in ("slow_mid","slow_leo") for o in pickle.load(open(W/f"{f}.pkl","rb")) if not o["err"]}; J=[c for c in J if (c["dir"],c["norad"]) in good]; A=[]
        for c in J: r=float(c["rate"]); p=c["dir"].split("_"); A.append((dict(group="S" if r<900 else "C",night=c["night"],filefracday=p[0],field=int(p[1][1:]),filt="",ccd=int(p[2][1:]),qid=p[3][1:],norad=c["norad"],name=S[int(c["norad"])]["OBJECT_NAME"],type="",rcs=S[int(c["norad"])]["RCS"],obsjd=Time(expo[c["dir"]]["open"]).jd-1/86400,rate=r,rho_km=c["rho_km"],el=c["el"],angle="",dur_s=float(c["t1"])-float(c["t0"]),bins="",t_in=float(c["t0"]),t_out=float(c["t1"])),(c["tle1"],c["tle2"])))
        with ProcessPoolExecutor(12) as ex: pr=list(ex.map(slow_row,A,chunksize=4)); write(pr,W/"test/rehearsal.csv")
        reference(pr,T,W/"test"); sys.exit()
    O=[x for t in "CH" for f in sorted(glob.glob(str(W/f"test/find_*{t}.pkl"))) for x in pickle.load(open(f,"rb")) if x["group"]=="S" or t=="C"]
    seen={(c["night"],int(c["norad"])) for c in csv.DictReader(open(W/"cross.csv"))}; free=lambda o:f'{o["filefracday"]}_f{int(o["field"]):03d}_c{int(o["ccd"]):02d}_q{o["qid"]}' not in ondisk and (o["night"],o["norad"]) not in seen
    best={}
    for o in O:
        if o["ccd"]=="" or not free(o): continue
        k=(o["group"],o["night"],o["norad"]); best[k]=o if k not in best or (o["dur_s"],o["filefracday"])>(best[k]["dur_s"],best[k]["filefracday"]) else best[k]
    slow=[o for k,o in best.items() if k[0]=="S"]; ctrl=[]
    for n in sorted({o["night"] for o in slow}): m=np.median([o["el"] for o in slow if o["night"]==n]); ctrl+=sorted((o for k,o in best.items() if k[:2]==("C",n)),key=lambda o:(abs(o["el"]-m),o["norad"]))[:2]
    sel=sorted(slow+ctrl,key=lambda o:(o["night"],o["group"],o["norad"]))
    with ProcessPoolExecutor(16) as ex: pr=list(ex.map(slow_row,[(o,T[o["night"]][o["norad"]][1:]) for o in sel],chunksize=4))
    import hashlib
    V=Path("data/slow_inputs"); V.mkdir(exist_ok=True); write(pr,V/"passes.csv"); reference(pr,T,V); HIDE={"ra0","dec0","ra1","dec1","rho_km",*G0}
    for f in ("passes.csv","starlink_reference.csv"): write([{k:v for k,v in r.items() if k not in HIDE} for r in csv.DictReader(open(V/f))],DOC/f)
    (DOC/"winds.csv").write_bytes((V/"winds.csv").read_bytes()); (DOC/"inputs.sha256").write_text("".join(f"{hashlib.sha256((V/f).read_bytes()).hexdigest()}  {f}\n" for f in ("passes.csv","starlink_reference.csv","winds.csv")))
