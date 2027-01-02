import pickle, sys
import numpy as np
sys.path.insert(0,"scripts/slow_satellites"); from model import MOD
C,Ds,Du=pickle.load(open("data/work/cand.pkl","rb")); ok=np.isfinite(Ds[:,0]); C=[c for c,k in zip(C,ok) if k]; Ds,Du=Ds[ok],Du[ok]; ng=np.array([c[0][0] for c in C]); ra=np.array([c[0][5] for c in C]); el=np.array([c[0][7] for c in C]); T=pickle.load(open("data/work/wobtag.pkl","rb")) if False else None
rng=np.random.default_rng(5); ML=[f"{p[0]} L0 {p[1]:.0f}" for p in MOD]; FGR=np.linspace(-.2,1.2,141)
def run(frac,truth,F,sc,nsim=400,fitm=(1,3,5,7)):
    """share of simulated tests: (A) 'no dependence' rejected (mean over nights, 3 SE), (B) the best-fit share not following the satellite for several assumed models"""
    a=[];f=[]
    for _ in range(nsim):
        k=np.flatnonzero(rng.random(len(ng))<frac); mu=np.log10((1-F)*10**Ds[k,truth]+F*10**Du[k]); nt={n:rng.normal(0,.12) for n in set(ng[k])}; y=mu+rng.normal(0,sc,len(k))+np.array([nt[n] for n in ng[k]]); d=y-Du[k]; m=np.array([d[ng[k]==n].mean() for n in sorted(set(ng[k]))]); a.append(m.mean()/(m.std(ddof=1)/np.sqrt(len(m))))
        f.append([FGR[np.argmin([((y-np.log10(np.clip((1-q)*10**Ds[k,j]+q*10**Du[k],1e-3,None)))**2).sum() for q in FGR])] for j in fitm])
    return np.array(a),np.array(f),len(k)
print(len(ng),"candidates,",len(set(ng)),"nights; near a pixel axis unknown until the image is seen")
for frac in (.25,.5):
    for truth in (3,5):
        for F in (0.,.25,.5,1.):
            a,f,n=run(frac,truth,F,.25,120); print(f"yield {frac:.2f} (~{int(frac*len(ng))} streaks), truth {ML[truth]}, share not following {F:.2f}: mean/SE {np.median(a):+.1f} [{np.percentile(a,5):+.1f},{np.percentile(a,95):+.1f}], below -3 in {100*(a<-3).mean():.0f}% | fitted share with model "+", ".join(f"{ML[j].replace('single ','')}: {np.median(f[:,i]):+.2f}+-{f[:,i].std():.2f}" for i,j in enumerate((1,3,5,7))),flush=True)
