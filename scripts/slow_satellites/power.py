"""Power of a test on new images: slow rocket bodies on nights whose Starlink images are on disk. Uses orbits, exposure log, ERA5 and the scatter measured on seen data."""
import csv, pickle, sys, warnings; warnings.simplefilter("ignore")
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path[:0]=["scripts/slow_satellites","src","scripts"]; from model import MOD, geo
if __name__=="__main__":
    R_,nex=pickle.load(open("data/work/plan.pkl","rb")); S={int(r["NORAD_CAT_ID"]):r for r in csv.DictReader(open("data/work/satcat.csv"))}; O=pickle.load(open("data/work/ref.pkl","rb")); T={}
    for y in ("2022","2023"): T.update(pickle.load(open(f"data/work/tle_{y}.pkl","rb")))
    N={r["OBJECT_NAME"]:int(r["NORAD_CAT_ID"]) for r in S.values()}; J=defaultdict(list)
    for o in O: J[o["night"]].append(o)
    seen={(c["dir"].split("_")[0],c["norad"]) for c in csv.DictReader(open("data/work/cross.csv"))}
    C=[]
    for r in R_:
        s=S[r[1]]; n=r[0]
        if s["OBJECT_TYPE"]!="R/B" or float(s["RCS"])<3 or not 150<=r[5]<600 or r[7]<30 or r[8]<3 or (r[2],str(r[1])) in seen: continue
        near=[o for o in J[n] if abs(o["jd"]-r[9])<1.5/24]; np_=len({o["pid"] for o in near}); C.append((r,np_,near))
    print("rocket bodies, 150-600 arcsec/s, above 30 deg, at least 3 s in the field, not on disk:",len(C),"crossings on",len({c[0][0] for c in C}),"nights"); C=[c for c in C if c[1]>=3]; print("of these with at least 3 Starlink passes on disk within 1.5 h:",len(C),"crossings,",len({(c[0][0],c[0][1]) for c in C}),"different satellite-nights,",len({c[0][0] for c in C}),"nights")
    best={}
    for c in C: k=(c[0][0],c[0][1]); best[k]=c if k not in best or c[0][8]>best[k][0][8] else best[k]            # one exposure per satellite and night: the longest
    C=sorted(best.values(),key=lambda c:c[0][5]); ra=np.array([c[0][5] for c in C]); print("rates:",np.percentile(ra,[10,50,90]).round(),"; time in the field [s]",np.percentile([c[0][8] for c in C],[10,50,90]).round(1),"; range [km]",np.percentile([c[0][6] for c in C],[10,50,90]).round(),"; elevation",np.percentile([c[0][7] for c in C],[10,50,90]).round()); print(Counter(S[c[0][1]]["OBJECT_NAME"].split(" R/B")[0][:14] for c in C).most_common(14)); print("per night:",sorted(Counter(c[0][0] for c in C).values()))
    W=[];ix=[]
    for a,(r,_,near) in enumerate(C):
        W.append((T[r[0]][r[1]][1:],r[9]+15/86400,r[7])); ix.append((a,1))
        for o in near[:: max(1,len(near)//6)][:6]:
            n=N.get(o["pid"].split("_",1)[1])
            if n in T[o["night"]]: W.append((T[o["night"]][n][1:],o["jd"],o["el"])); ix.append((a,0))
    with ProcessPoolExecutor(16) as ex: G=list(ex.map(geo,W,chunksize=6))
    Ds=np.full((len(C),len(MOD)),np.nan); Du=np.zeros(len(C))
    for a in range(len(C)):
        k=[i for i,(b,f) in enumerate(ix) if b==a and not f and G[i]]; s=[i for i,(b,f) in enumerate(ix) if b==a and f][0]; b=0 if C[a][0][5]<350 else 2
        if not k or not G[s]: continue
        Ds[a]=np.log10(G[s][1][:,0,b])-np.median([np.log10(G[i][1][:,0,b]) for i in k],0); Du[a]=np.log10(G[s][0])-np.median([np.log10(G[i][0]) for i in k])
    ok=np.isfinite(Ds[:,0]); print("\nexpected log10(slow / Starlink), median [10-90%] over",ok.sum(),"candidates; no dependence on the satellite:",np.percentile(Du[ok],[50,10,90]).round(2))
    for j,p in enumerate(MOD): print(f"   swept, {p[0]:13s} L0 {p[1]:2.0f}:",np.percentile(Ds[ok,j],[50,10,90]).round(2))
    pickle.dump((C,Ds,Du),open("data/work/cand.pkl","wb"))
