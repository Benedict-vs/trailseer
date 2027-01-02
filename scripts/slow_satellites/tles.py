"""For a list of nights (MJD-like JD of 08 UT): the nearest element set of every catalogued object from the yearly bulk files. Parallel over byte ranges."""
import pickle, sys, os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
import numpy as np
BULK="/export/data/bschuber/trailseer/data/work/laptop_next/data/cache/orbits/bulk/tle{}.txt"
def job(a):
    path,lo,hi,days=a; days=np.array(days); best={}
    with open(path,"rb") as fh:
        fh.seek(lo)
        if lo: fh.readline()
        prev=None
        while True:
            pos=fh.tell(); l=fh.readline()
            if not l: break
            if l[:2]==b"1 ":
                if pos>=hi: break
                prev=l
            elif l[:2]==b"2 " and prev is not None:
                try: e=(datetime(2000+int(prev[18:20]),1,1)-datetime(2000,1,1)).days+float(prev[20:32])-1; n=int(prev[2:7])
                except ValueError: prev=None; continue
                i=np.searchsorted(days,e)
                for k in (i-1,i):
                    if 0<=k<len(days) and abs(days[k]-e)<4:
                        d=abs(days[k]-e); q=best.get((k,n))
                        if q is None or d<q[0]: best[(k,n)]=(d,prev[:69].decode(),l[:69].decode())
                prev=None
    return best
if __name__=="__main__":
    nights=sorted(set(open(sys.argv[1]).read().split())); out=sys.argv[2]
    for y in ("2022","2023"):
        N=[n for n in nights if n[:4]==y]
        if not N: continue
        days=[(datetime.strptime(n,"%Y%m%d")-datetime(2000,1,1)).days+8/24 for n in N]; p=BULK.format(y); s=os.path.getsize(p); nc=96; ed=np.linspace(0,s,nc+1).astype(int)
        B={}
        with ProcessPoolExecutor(24) as ex:
            for b in ex.map(job,[(p,int(a),int(c),days) for a,c in zip(ed,ed[1:])]):
                for k,v in b.items():
                    if k not in B or v[0]<B[k][0]: B[k]=v
        R={n:{} for n in N}
        for (k,n),v in B.items(): R[N[k]][n]=v
        pickle.dump(R,open(f"{out}_{y}.pkl","wb")); print(y,len(N),"nights; objects per night",[len(v) for v in R.values()][:6],flush=True)
