import pickle, sys, warnings; warnings.simplefilter("ignore")
import numpy as np
sys.path.insert(0,"scripts/slow_satellites"); from model import MOD
M,G=pickle.load(open("data/work/model.pkl","rb")); ng=np.array([m[1] for m in M]); sl=np.array([m[0]!="SL" for m in M]); B={"15-25":2,"15-45":4}; GI={"15-25":0,"15-45":2}; rate=np.array([m[2] for m in M]); Xx=np.array([g[0] for g in G]); rng=np.random.default_rng(1)
for b in B:
    A=np.log10(np.array([m[3][B[b]] for m in M])); E=.434*np.array([m[4][B[b]] for m in M])/10**A; P=np.log10(np.array([g[1][:,:,GI[b]] for g in G]))            # streak x model x (swept, at rest)
    print(f"\n{b} Hz: log10(measured / Starlink median of the night) against the models; only rates where the chain is right ({'150+' if b=='15-25' else '350+'} arcsec/s)")
    I=[i for i in np.flatnonzero(sl) if np.isfinite(A[i]) and rate[i]>(150 if b=="15-25" else 350)]; D=np.zeros((len(I),len(MOD),2)); y=np.zeros(len(I)); lr=np.zeros(len(I)); un=np.zeros((len(I),len(MOD)))
    for a,i in enumerate(I):
        k=(ng==ng[i])&~sl&np.isfinite(A); y[a]=A[i]-np.median(A[k]); lr[a]=np.log10(rate[i]/np.median(rate[k]))
        for j in range(len(MOD)): D[a,j,0]=P[i,j,0]-np.median(P[k,j,0]); D[a,j,1]=np.log10(Xx[i])-np.median(np.log10(Xx[k])); un[a,j]=P[i,j,1]-np.median(P[k,j,0])
    o=np.argsort(rate[I])
    for a in o: i=I[a]; print(f"  {M[i][1]} {M[i][0][:18]:18s} rate {rate[i]:5.0f} X {Xx[i]:.2f}: measured {y[a]:+.2f}+-{E[i]:.2f} | swept "+" ".join(f"{D[a,j,0]:+.2f}" for j in range(len(MOD)))+f" | no speed dependence {D[a,0,1]:+.2f}")
    for lab,s in (("rate < 600",rate[I]<600),("600-900",(rate[I]>=600)&(rate[I]<900)),("> 900",rate[I]>=900)):
        w=1/(E[np.array(I)[s]]**2+.2**2); m=lambda v:(w*v).sum()/w.sum(); se=1/np.sqrt(w.sum())
        print(f"  {lab:10s} n {s.sum():2d}: measured {m(y[s]):+.2f} +- {se:.2f} | no speed dependence {m(D[s,0,1]):+.2f} | swept "+", ".join(f"{p[0].replace('single ','')} L0 {p[1]:.0f}: {m(D[s,j,0]):+.2f}" for j,p in enumerate(MOD)))
    print("  share of the Starlink power that does not follow the satellite (least squares over all chance streaks, in log; same airmass law), error from a bootstrap of the streaks:")
    w=1/(E[np.array(I)]**2+.2**2); F=np.linspace(-.3,1.2,301)
    for j,p in enumerate(MOD):
        f=lambda ix:F[np.argmin([(w[ix]*(y[ix]-np.log10(np.clip((1-q)*10**D[ix,j,0]+q*10**D[ix,j,1],1e-3,None)))**2).sum() for q in F])]; al=np.arange(len(I)); c=f(al); bs=[f(rng.integers(0,len(I),len(I))) for _ in range(200)]; r=lambda q:(w*(y-np.log10(np.clip((1-q)*10**D[:,j,0]+q*10**D[:,j,1],1e-3,None)))**2).sum(); print(f"    {p[0]:13s} L0 {p[1]:2.0f}: {c:+.2f} [{np.percentile(bs,2.5):+.2f}, {np.percentile(bs,97.5):+.2f}]; chi2 swept {r(0):.0f}, mixture {r(c):.0f}, no speed dependence {r(1.):.0f} for {len(I)} streaks")
