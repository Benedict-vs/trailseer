"""Versions of claim 5 (true against reversed wind), compared on invented data only. Needs `testpower.py setup`. The last version is the one in the test script.
Version = streaks used and the terms removed besides an offset and a power law in the speed: E mean of the predictions for true and reversed wind; 10, 0 shaking along the 10 km / surface wind; air moved by the wind only; iso the same shaking in all directions; east a shared part present only with easterly wind."""
import pickle, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path[:0]=["scripts/slow_satellites","scripts","src"]; import testpower as T; Z=T.Z
VAR={"slow: none":(0,()),"slow: E":(0,("E",)),"slow: E,10,0":(0,("E","10","0")),"slow: E,10,0,air":(0,("E","10","0","air")),"slow: E,air":(0,("E","air")),"slow: 10,0,air":(0,("10","0","air")),"slow: E,10,0,air,iso":(0,("E","10","0","air","iso10","iso0")),"slow: E,10,0,east":(0,("E","10","0","east")),"all: E,10,0":(1,("E","10","0")),"all: E,10,0,east":(1,("E","10","0","east")),"all: E,10,0,east, speed law each":(2,("E","10","0","east"))}
TRUE=[("swept 10 km, wind wrong",5,0.),("swept HV-5/7 L0 8, wind wrong",3,0.),("swept 10 km, wind wrong, 25% shared",5,.25)]+[(n,a) for n,a in (("pattern, control group the same at any speed",("C",0.,"flat")),("pattern",(0.,"flat")),("pattern + 25% along 10 km wind",(.25,"10 km along the wind")),("pattern + 50% along 10 km wind",(.5,"10 km along the wind")),("pattern + 50% along surface wind",(.5,"surface along the wind")),("pattern + 25% air moved by the wind only",(.25,"air moved by the wind only")),("pattern + 25% along 10 km wind, +40% on east-wind nights",(.25,"10 km along the wind",.4)),("pattern + 25% along 10 km wind, +100% on east-wind nights",(.25,"10 km along the wind",1.)))]
def sim(a):
    i,yl,ns,seed=a; (S,G),P=pickle.load(open(T.F_,"rb")); B=T.bright(); rng=np.random.default_rng((i,seed,int(100*yl))); t_=TRUE[i]; col=lambda R,k:np.array([float(r[k]) for r in R]); g=np.array([r["group"]=="S" for r in S.rows]); ok=np.isfinite(S.ref)&np.isfinite(S.swept[:,0]); dur,rho=col(S.rows,"dur_s"),col(S.rows,"rho_km"); small=np.array([r["name"].startswith(("SL-8","COSMOS")) for r in S.rows]); need=np.interp(S.rate,[160,300,580,1600],[27,16,9.5,9.5]); m_=lambda s:T.mixture(G,"pattern",.25,s)-S.lrate
    full,rev=S.turned[:,0],S.turned[:,Z.TURNS//2]; D,E=(full-rev)/2,(full+rev)/2; X={"E":E,"10":S.shake[:,0],"0":S.shake[:,1],"east":S.shake[:,2],"air":m_("air moved by the wind only"),"iso10":m_("10 km all directions"),"iso0":m_("surface all directions")}; out=[]
    for _ in range(ns):
        t=np.log10((1-t_[2])*10**P[rng.integers(len(P))][:,t_[1]]+t_[2]) if len(t_)==3 else T.mixture(G,"pattern, fast old satellites the same at any speed",*t_[1][1:]) if t_[1][0]=="C" else T.mixture(G,"pattern",*t_[1])
        snr=np.where(small,rng.choice(B["small"],len(g)),rng.choice(B["other"],len(g)))*(5000/rho)**2*200/S.rate; k=np.flatnonzero(ok&(snr>need)&(rng.random(len(g))<yl)); n5=np.unique(S.night[k],return_inverse=True)[1]; r=10**(t[k]+rng.normal(0,.2,len(k))+rng.normal(0,.12,n5.max()+1)[n5]); sd=(r+.5*(need[k]/snr[k])**2)/np.sqrt(4*1.9*dur[k]/Z.SEG/1.5); m=r+rng.normal(0,sd); y=np.log10(np.maximum(m,Z.FLOOR)); e=.434*sd/np.maximum(m,.1); f=np.vstack([np.ones(n5.max()+1),rng.integers(0,2,(1000,n5.max()+1))*2.-1])[:,n5]; row=[]
        for al,c in VAR.values():
            u=np.ones(len(k),bool) if al else g[k]; w=1/np.sqrt(e[u]**2+Z.SCAT**2); C=[np.ones(u.sum()),S.lrate[k][u]]+([~g[k]] if al else [])+([~g[k]*S.lrate[k]] if al==2 else [])+[X[x][k][u] for x in c]; q,_=np.linalg.qr(np.column_stack(C)*w[:,None]); yt=y[u]*w; yt=yt-q@(q.T@yt); M=((0 if c else E[k][u])+f[:,u]*D[k][u])*w; M=M-(M@q)@q.T; xy=M@yt; G_=np.sign(xy)*xy**2/(M**2).sum(1); row.append(((G_[1:]>=G_[0]).sum()+1)/1001 if xy[0]>0 else 1.)
        out.append(row)
    return np.array(out)
if __name__=="__main__":
    J=[(i,yl,50,r) for i in range(len(TRUE)) for yl in (.45,.85) for r in range(8)]
    with ProcessPoolExecutor(20) as ex: O=list(ex.map(sim,J))
    print("claim 5 alone, 400 simulated tests per entry: share with p <= 0.01 [%], about 44 / 83 usable slow streaks"); print(f"{'':34s}"+" ".join(f"({i})".rjust(9) for i in range(len(TRUE)))); [print(f"({i}) {t[0]}") for i,t in enumerate(TRUE)]
    for j,v in enumerate(VAR): print(f"{v:34s}"+" ".join("{:.0f} / {:.0f}".format(*(100*(np.vstack(O[16*i+8*h:16*i+8*h+8])[:,j]<=.01).mean() for h in (0,1))).rjust(9) for i in range(len(TRUE))))
