"""Power and false alarms of the three claims on the planned passes, through the statistics of the test script.  usage: testpower.py setup | run"""
import pickle, sys, warnings; warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path[:0]=["scripts","src"]; import ztf_slow_test as Z
F_="data/work/test/setups.pkl"
def mk(seed):
    L,ref,W=Z.load_inputs(); rng=np.random.default_rng(seed)
    if seed: W={n:tuple((h[0],h[1]+d[0],h[2]+d[1]) for h in v) for n,v in W.items() for d in [rng.normal(0,5.,2)]}          # the real air: ERA5 plus an error of 5 m/s per component and night
    S=Z.Setup(L,ref,W); return S if seed==0 else S.swept
def sim(a):
    truth,F,ys,sc,nsim,seed=a; S,P=pickle.load(open(F_,"rb")); rng=np.random.default_rng(seed); g=np.array([r["group"]=="S" for r in S.rows]); ok=np.isfinite(S.ref)&np.isfinite(S.swept[:,0]); out=[]
    for i in range(nsim):
        k=np.flatnonzero(ok&(rng.random(len(g))<np.where(g,ys,.5))); T=S.swept if truth[1]==0 else P[rng.integers(len(P))]
        mu=(S.lrate*1. if truth[0]=="detector" else T[:,truth[0]])[k]; mu=np.log10(np.clip((1-F)*10**mu+F,1e-3,None)); S2=object.__new__(Z.Setup); S2.night=S.night[k]; S2.lrate=S.lrate[k]; S2.swept=S.swept[k]; S2.table=S.table[k]; S2.col=S.col[k]; nt={n:rng.normal(0,.12) for n in set(S2.night)}; e=np.full(len(k),.08)
        y=np.log10(np.maximum(10**(mu+rng.normal(0,sc,len(k))+[nt[n] for n in S2.night])*(1+rng.normal(0,.18,len(k))),Z.FLOOR)); o=Z.statistics(S2,y,e,g[k],rng,nperm=2000,nboot=100); v=Z.verdicts(o); out.append((v["claim1"],v["claim2"],v["claim3"],o["mean"],o["share"].min(),o["share"].max(),o["m3"],o["n_slow"],o["nights"]))
    return out
if __name__=="__main__":
    if sys.argv[1]=="setup":
        with ProcessPoolExecutor(7) as ex: R=list(ex.map(mk,range(7)))
        pickle.dump((R[0],R[1:]),open(F_,"wb")); S=R[0]; g=np.array([r["group"]=="S" for r in S.rows]); print("slow without reference",int((~np.isfinite(S.ref)&g).sum()),"control",int((~np.isfinite(S.ref)&~g).sum())); print("expected log ratio, median [10-90%]"); [print("  ",m,np.nanpercentile(S.swept[g,j],[50,10,90]).round(2),"control",np.nanpercentile(S.swept[~g,j],[50]).round(2)) for j,m in enumerate(Z.MODELS)]
    else:
        C=[(l,t,F,y,.2) for y in (.25,.5) for l,t,F in (("swept 10 km L0 25",(5,0),0.),("swept HV-5/7 L0 8",(3,0),0.),("swept 6 km L0 8",(0,0),0.),("swept 14 km L0 25",(6,0),0.),("swept HV-5/7 L0 8, wind wrong by 5 m/s",(3,1),0.),("swept 10 km L0 25, wind wrong by 5 m/s",(5,1),0.),("same, a quarter does not follow",(5,1),.25),("same, half does not follow",(5,1),.5),("speed has no influence",(5,0),1.),("pattern on the detector",("detector",0),0.))]
        J=[(c[1],c[2],c[3],c[4],60,100*i+r) for i,c in enumerate(C) for r in range(14)]
        with ProcessPoolExecutor(28) as ex: O=list(ex.map(sim,J))
        for i,c in enumerate(C):
            o=[x for a in range(14) for x in O[14*i+a]]; f=lambda a,t:f"{100*np.mean([x[a]==t for x in o]):3.0f}%"; A=np.array([x[3:] for x in o],float); print(f"{c[3]:.2f} ({np.median(A[:,4]):.0f} streaks, {np.median(A[:,5]):.0f} nights) {c[0]:42s} claim 1 conf {f(0,'confirmed')} not {f(0,'not confirmed')} | claim 2 follows {f(1,'most of the power follows the satellite')} not {f(1,'most of the power does not follow the satellite')}, share {np.median(A[:,1]):+.2f}..{np.median(A[:,2]):+.2f} | claim 3 conf {f(2,'confirmed')} undecided {f(2,'undecided')} m {np.median(A[:,3]):+.2f} | mean {np.median(A[:,0]):+.2f}")
