"""Rival: a pattern fixed on the detector along the streak (power proportional to the satellite's rate, no wind). Chance streaks, then the planned sample."""
import pickle, sys, warnings; warnings.simplefilter("ignore")
import numpy as np
sys.path[:0]=["scripts/slow_satellites","src","scripts"]; from model import MOD
M,G=pickle.load(open("data/work/model.pkl","rb")); ng=np.array([m[1] for m in M]); sl=np.array([m[0]!="SL" for m in M]); rate=np.array([m[2] for m in M]); X=np.array([g[0] for g in G])
for b,bi,gi,lo in (("15-25",2,0,150),("15-45",4,2,350)):
    A=np.log10(np.array([m[3][bi] for m in M])); E=.434*np.array([m[4][bi] for m in M])/10**A; P=np.log10(np.array([g[1][:,0,gi] for g in G])); I=[i for i in np.flatnonzero(sl) if np.isfinite(A[i]) and rate[i]>lo]; y=[];pl=[];sw=[];w=[]
    for i in I: k=(ng==ng[i])&~sl&np.isfinite(A); y.append(A[i]-np.median(A[k])); pl.append(np.log10(rate[i]*X[i]/np.median(rate[k]*X[k]))); sw.append(P[i]-np.median(P[k],0)); w.append(1/(E[i]**2+.2**2))
    y,pl,sw,w=map(np.array,(y,pl,sw,w)); c=lambda p:(w*(y-p-(w*(y-p)).sum()/w.sum()*0)**2).sum(); ss=np.array(I); nn=len({(ng[i],M[i][0]) for i in I})
    print(f"{b} Hz, {len(I)} chance streaks ({nn} satellites): chi2 detector pattern {c(pl):.0f}; swept "+", ".join(f"{p[0].replace('single ','')}/{p[1]:.0f} {c(sw[:,j]):.0f}" for j,p in enumerate(MOD))+f"; no dependence {c(np.log10(X[I])-np.array([np.median(np.log10(X[(ng==ng[i])&~sl])) for i in I])):.0f}")
C,Ds,Du=pickle.load(open("data/work/cand.pkl","rb")); O=pickle.load(open("data/work/ref.pkl","rb")); on=np.array([o["night"] for o in O]); oj=np.array([o["jd"] for o in O]); orr=np.array([1.012/o["dt"] for o in O]); ox=1/np.sin(np.radians([o["el"] for o in O])); pl=[]
for c in C: k=(on==c[0][0])&(abs(oj-c[0][9])<1.5/24); pl.append(np.log10(c[0][5]/np.median(orr[k]))+np.log10(1/np.sin(np.radians(c[0][7]))/np.median(ox[k])))
pl=np.array(pl); ok=np.isfinite(Ds[:,0]); rng=np.random.default_rng(2); ngc=np.array([c[0][0] for c in C]); print("\nplanned sample: median log ratio of a detector pattern",np.median(pl[ok]).round(2),"against swept",np.median(Ds[ok],0).round(2))
for frac in (.25,.5):
    for j in (1,3,5,7):
        z=[]
        for _ in range(2000):
            k=np.flatnonzero(ok&(rng.random(len(pl))<frac)); nt={n:rng.normal(0,.12) for n in set(ngc[k])}; y=Ds[k,j]+rng.normal(0,.3,len(k))+[nt[n] for n in ngc[k]]; d=Ds[k,j]-pl[k]; d=d-d.mean(); r=y-pl[k]; z.append((d@r/(d@d))/(np.sqrt(.33**2/(d@d))))
        print(f"  yield {frac}: swept {MOD[j][0]} L0 {MOD[j][1]:.0f} told apart from a detector pattern by the scatter with the wind alone (offset free): {np.median(z):.1f} SD, > 3 SD in {100*np.mean(np.array(z)>3):.0f}%")
