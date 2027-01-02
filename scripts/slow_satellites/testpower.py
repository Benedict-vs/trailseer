"""Power and false alarms of the four claims on the planned passes, through the statistics of the test script.  usage: testpower.py setup | run
Streaks survive by brightness (yield.py), their noise follows from it. Mixtures without swept air: a pattern on the detector plus motion shared by all objects that grows with the wind."""
import csv, pickle, sys, warnings; warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path[:0]=["scripts","src"]; import ztf_slow_test as Z
F_="data/work/test/setups.pkl"
def mk(seed):
    L,ref,W=Z.load_inputs(); rng=np.random.default_rng(seed)
    if seed: W={n:tuple((h[0],h[1]+d[0],h[2]+d[1]) for h in v) for n,v in W.items() for d in [rng.normal(0,5.,2)]}          # the real air: ERA5 plus an error of 5 m/s per component and night
    S=Z.Setup(L,ref,W)
    if seed: return S.swept
    at=lambda h:np.array([np.hypot(*(np.interp(Z.ztf.ZTF_ALT+h,w[0],w[c]) for c in (1,2))) for r in L for w in [W[r["night"]][0 if (float(r["jd"])+.5)%1*24<8 else 1]]]); air=Z.Air(); rest=np.zeros(len(L))
    for i,r in enumerate(L):
        g={k:np.array([float(r[k])]) for k in Z.G0}; g["gx"]=g["gx"]*0; g["gy"]=g["gy"]*0; w=W[r["night"]][0 if (float(r["jd"])+.5)%1*24<8 else 1]; rest[i]=(air.power(g,w,(Z.WINDH,25.))/g["X"])[0]
    return S,dict(jet=at(1e4)**2,surface=at(30.)**2,rest=rest,flat=np.ones(len(L)))
def bright():
    B=pickle.load(open("data/work/test/bright.pkl","rb")); return B
def sim(a):
    truth,F,extra,yl,nsim,seed=a; (S,G),P=pickle.load(open(F_,"rb")); B=bright(); rng=np.random.default_rng(seed); g=np.array([r["group"]=="S" for r in S.rows]); ok=np.isfinite(S.ref)&np.isfinite(S.swept[:,0]); dur=np.array([float(r["dur_s"]) for r in S.rows]); rho=np.array([float(r["rho_km"]) for r in S.rows]); small=np.array([r["name"].startswith(("SL-8","COSMOS")) for r in S.rows]); need=np.interp(S.rate,[160,300,580,1600],[27,16,9.5,9.5]); out=[]; gx=G[extra]/np.average(G[extra][g])
    for i in range(nsim):
        snr=np.where(small,rng.choice(B["small"],len(g)),rng.choice(B["other"],len(g)))*(5000/rho)**2*200/S.rate; k=np.flatnonzero(ok&(snr>need)&(rng.random(len(g))<yl)); j,wrong=truth; T=S.swept if not wrong else P[rng.integers(len(P))]
        if j=="night": nj={n:rng.integers(T.shape[1]) for n in set(S.night)}; t=np.array([T[i_,nj[n]] for i_,n in enumerate(S.night)])
        else: t=S.lrate if j=="detector" else T[:,j]
        r=((1-F)*10**t+F*gx)/((1-F)+F*gx); r=r[k]; S2=object.__new__(Z.Setup); S2.night=S.night[k]; S2.lrate=S.lrate[k]; S2.swept=S.swept[k]; S2.table=S.table[k]; S2.turned=S.turned[k]; S2.col=S.col[k]; nt={n:rng.normal(0,.12) for n in set(S2.night)}; r=r*10**(rng.normal(0,.2,len(k))+[nt[n] for n in S2.night])
        sd=(r+.5*(need[k]/snr[k])**2)/np.sqrt(4*1.9*dur[k]/Z.SEG/1.5); m=r+rng.normal(0,sd); e=.434*sd/np.maximum(m,.1); o=Z.statistics(S2,np.log10(np.maximum(m,Z.FLOOR)),e,g[k],rng,nperm=2000,nboot=100); v=Z.verdicts(o); out.append((v["claim1"],v["claim2"],v["claim3"],v["claim4"],o["mean"],o["share"].min(),o["share"].max(),o["n_slow"],o["nights"]))
    return out
if __name__=="__main__":
    if sys.argv[1]=="setup":
        with ProcessPoolExecutor(7) as ex: R=list(ex.map(mk,range(7)))
        pickle.dump((R[0],R[1:]),open(F_,"wb")); S=R[0][0]; g=np.array([r["group"]=="S" for r in S.rows]); print("slow without reference",int((~np.isfinite(S.ref)&g).sum()),"control",int((~np.isfinite(S.ref)&~g).sum())); print("expected log ratio, median [10-90%]"); [print("  ",m,np.nanpercentile(S.swept[g,j],[50,10,90]).round(2),"control",np.nanpercentile(S.swept[~g,j],[50]).round(2)) for j,m in enumerate(Z.MODELS)]
    else:
        D="detector"; C=[(l,t,F,x,y) for y in (.45,.85) for l,t,F,x in (("swept 10 km L0 25",(5,0),0.,"flat"),("swept 10 km L0 25, wind wrong by 5 m/s",(5,1),0.,"flat"),("swept HV-5/7 L0 8, wind wrong",(3,1),0.,"flat"),("swept, another model each night, wind wrong",("night",1),0.,"flat"),("swept 14 km L0 25",(6,0),0.,"flat"),("swept 10 km, wind wrong, 25% shared",(5,1),.25,"flat"),("swept 10 km, wind wrong, 50% shared",(5,1),.5,"flat"),("speed has no influence",(5,0),1.,"flat"),("detector pattern",(D,0),0.,"flat"),("detector + 25% shake with 10 km wind^2",(D,0),.25,"jet"),("detector + 50% shake with 10 km wind^2",(D,0),.5,"jet"),("detector + 25% shake with surface wind^2",(D,0),.25,"surface"),("detector + 25% air moved by wind only",(D,0),.25,"rest"),("detector + 50% air moved by wind only",(D,0),.5,"rest"))]
        n=14; J=[(c[1],c[2],c[3],c[4],45,100*i+r) for i,c in enumerate(C) for r in range(n)]
        with ProcessPoolExecutor(28) as ex: O=list(ex.map(sim,J))
        print(f"{n*45} simulated tests per row; share confirmed [%]; 'all': claims 1, 3 and 4 confirmed")
        for i,c in enumerate(C):
            o=[x for a in range(n) for x in O[n*i+a]]; f=lambda a,t="confirmed":f"{100*np.mean([x[a]==t for x in o]):4.0f}"; A=np.array([x[4:] for x in o],float); print(f"{np.median(A[:,3]):3.0f} streaks, {np.median(A[:,4]):.0f} nights | {c[0]:44s} claim 1 {f(0)} (not {f(0,'not confirmed')}, control {f(0,'lower than Starlink, but not shown to be lower than the control group')}) | claim 2 follows {f(1,'most of the power follows the satellite')} not {f(1,'most of the power does not follow the satellite')} share {np.median(A[:,1]):+.2f}..{np.median(A[:,2]):+.2f} | claim 3 {f(2)} | claim 4 {f(3)} | all {100*np.mean([x[0]==x[2]==x[3]=='confirmed' for x in o]):4.1f}")
