"""EXPLORATORY: log A(15-45 Hz) = night + a log X + b log rate (+ c log SNR-proxy), Starlink and chance streaks; night bootstrap."""
import pickle, sys, warnings; warnings.simplefilter("ignore")
import numpy as np
sys.path.insert(0,"scripts/slow_satellites"); from ref import bands, BANDS
O=pickle.load(open("data/work/ref.pkl","rb")); rng=np.random.default_rng(3)
S=[o for f in ("slow_mid","slow_leo") for o in pickle.load(open(f"data/work/{f}.pkl","rb")) if not o["err"] and o["snr"]>=12 and o["miss"]<.1 and o["ncut"]*o["dt"]>=.9 and float(o["rate"])>150]
L=[]
for o in O: L.append((o["night"],o["pid"],o["el"],1.012/o["dt"]*1.0,o["A"],o["e"],0))
for s in S: a,W,e=bands(s["y"],s["dt"],s["angle"],s["sig"]); L.append((s["night"],s["dir"][:14]+s["norad"],float(s["el"]),float(s["rate"]),a,e,1))
ng=np.array([l[0] for l in L]); pid=np.array([l[1] for l in L]); X=-np.log10(np.sin(np.radians([l[2] for l in L]))); r=np.log10([l[3] for l in L]); sl=np.array([l[6] for l in L])
def fit(y,w,cols,g):
    Z=np.column_stack(cols); u,i=np.unique(g,return_inverse=True); W=np.bincount(i,w); c=lambda v:v-(np.bincount(i,w*v)/W)[i]; Zc=np.column_stack([c(z) for z in Z.T]); return np.linalg.lstsq(Zc*np.sqrt(w)[:,None],c(y)*np.sqrt(w),rcond=None)[0]
for bi,b in enumerate(BANDS):
    A=np.array([l[4][bi] for l in L]); E=np.array([l[5][bi] for l in L]); ok=np.isfinite(A)&(A>0); 
    print(f"{b[0]}-{b[1]} Hz: chance streaks {int((sl[ok]==1).sum())} (power <= 0 left out: {int(((A<=0)&(sl==1)).sum())})")
    for lab,k in (("Starlink only",ok&(sl==0)),("with chance streaks",ok),("Starlink only, airmass exponent fixed at 1.0",ok&(sl==0)),("Starlink only, airmass exponent fixed at 2.0",ok&(sl==0)),("with them, airmass exponent fixed at 1.0",ok),("with them, airmass exponent fixed at 2.0",ok)):
        y=np.log10(A[k]); _,pi,pn=np.unique(pid[k],return_inverse=True,return_counts=True); w=1/(.15**2+.09**2/1+(.434*E[k]/A[k])**2)/np.sqrt(pn[pi])
        fix=float(lab.split()[-1]) if "fixed" in lab else None; yy=y-fix*X[k] if fix else y; C=[r[k]] if fix else [r[k],X[k]]; c=fit(yy,w,C,ng[k]); U=np.unique(ng[k]); ix={n:np.flatnonzero(ng[k]==n) for n in U}; B=[]
        for _ in range(300): d=rng.choice(U,len(U)); j=np.concatenate([ix[n] for n in d]); g=np.concatenate([np.full(len(ix[n]),q) for q,n in enumerate(d)]); B.append(fit(yy[j],w[j],[z[j] for z in C],g))
        sd=np.std(B,0); print(f"   {lab:45s} n {k.sum():4d}: rate exponent {c[0]:+.2f} +- {sd[0]:.2f}"+("" if fix else f", airmass {c[1]:+.2f} +- {sd[1]:.2f}; corr of the two in the bootstrap {np.corrcoef(np.array(B).T)[0,1]:+.2f}"))
