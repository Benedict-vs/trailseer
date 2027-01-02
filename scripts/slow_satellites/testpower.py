"""Power and false alarms of the five claims on the planned passes, through the statistics of the test script.  usage: testpower.py setup | run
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
    # shapes of motion that is NOT air swept by the satellite, for the planned passes and, with their own geometry, for the Starlink passes
    air=Z.Air(); jd=lambda R:np.array([float(r["jd"]) for r in R]); night=lambda R:np.array([r["night"] for r in R]); ev=lambda R:(jd(R)+.5)%1*24<8
    rb=np.mean([float(r["rate"]) for r in ref])
    def shapes(R):
        g={k:np.array([float(r[k]) for r in R]) for k in Z.G0}; nt,late=night(R),ev(R); rate=np.array([float(r["rate"]) for r in R]); o=dict(flat=np.ones(len(R)),pattern=rate)
        for t,h in (("10 km",1e4),("5 km",5e3),("surface",30.)):
            u,v=(np.array([np.interp(Z.ztf.ZTF_ALT+h,W[a][0 if b else 1][0],W[a][0 if b else 1][c]) for a,b in zip(nt,late)]) for c in (1,2)); s2=u**2+v**2; c2=(u*g["ey"]+v*g["ny"])**2; o[t+" all directions"]=s2; o[t+" along the wind"]=c2; o[t+" half along the wind"]=.5*s2/s2.mean()+.5*c2/c2.mean(); o[t+" along the wind, power ~ wind"]=c2/np.sqrt(s2)
        still=dict(g,gx=g["gx"]*0,gy=g["gy"]*0); rest=np.empty(len(R))
        for n in set(nt):
            for b in (True,False):
                m=(nt==n)&(late==b)
                if m.any(): rest[m]=air.power({k:v[m] for k,v in still.items()},W[n][0 if b else 1],(Z.WINDH,25.))/g["X"][m]
        o["air moved by the wind only"]=rest; o["pattern, fast old satellites the same at any speed"]=np.where([r.get("group")=="C" for r in R],rb,rate); o["_east"]=np.array([float(np.interp(Z.ztf.ZTF_ALT+1e4,*W[a][0 if b else 1][:2])<0) for a,b in zip(nt,late)]); o["_summer"]=np.array([float(n[4:6] in ("06","07","08","09")) for n in nt]); o["light on the satellite"]=(1/np.array([float(r["rho_km"]) for r in R])**2) if "rho_km" in R[0] else (1/(g["X"]*550)**2); return o
    a,b=shapes(L),shapes(ref); rn,rj,rp=night(ref),jd(ref),np.array([r["pass_id"] for r in ref]); by=[]
    for i,r in enumerate(L): k=np.flatnonzero((rn==r["night"])&(np.abs(rj-jd([r])[0])<Z.WIN_D)); by.append([k[rp[k]==p] for p in np.unique(rp[k])])
    return S,({k:v/(1 if k[0]=="_" else b[k].mean()) for k,v in a.items()},{k:v/(1 if k[0]=="_" else v.mean()) for k,v in b.items()},by)
def mixture(G,base,F,extra,add=0.,when="_east",less=0.):
    """log10 of (1-F) x base + F x extra, over the Starlink median of the same mixture; shares are fractions of the mean Starlink power. add: further shared power, only on nights with easterly wind at 10 km ("_east") or from June to September ("_summer"), in the same unit. less: weight taken off the base."""
    a,b,by=G; f=lambda g:np.log10((1-F-less)*g[base]+F*g[extra]+(add*g[when] if add else 0)); s,r=f(a),f(b); return np.array([s[i]-np.median([np.median(r[q]) for q in by[i]]) if len(by[i])>=Z.NREF else np.nan for i in range(len(s))])
def bright():
    B=pickle.load(open("data/work/test/bright.pkl","rb")); return B
def sim(a):
    truth,F,extra,yl,nsim,seed=a; (S,G),P=pickle.load(open(F_,"rb")); B=bright(); rng=np.random.default_rng(seed); g=np.array([r["group"]=="S" for r in S.rows]); ok=np.isfinite(S.ref)&np.isfinite(S.swept[:,0]); dur=np.array([float(r["dur_s"]) for r in S.rows]); rho=np.array([float(r["rho_km"]) for r in S.rows]); small=np.array([r["name"].startswith(("SL-8","COSMOS")) for r in S.rows]); need=np.interp(S.rate,[160,300,580,1600],[27,16,9.5,9.5]); out=[]
    for i in range(nsim):
        snr=np.where(small,rng.choice(B["small"],len(g)),rng.choice(B["other"],len(g)))*(5000/rho)**2*200/S.rate; k=np.flatnonzero(ok&(snr>need)&(rng.random(len(g))<yl)); j,wrong=truth; T=S.swept if not wrong else P[rng.integers(len(P))]
        if j=="night": nj={n:rng.integers(T.shape[1]) for n in set(S.night)}; t=np.array([T[i_,nj[n]] for i_,n in enumerate(S.night)])
        elif isinstance(j,str): t=mixture(G,j,F,*(extra if isinstance(extra,tuple) else (extra,)))
        else: t=T[:,j]
        r=(10**t if isinstance(j,str) and j!="night" else (1-F)*10**t+F)[k]; S2=object.__new__(Z.Setup); S2.night=S.night[k]; S2.lrate=S.lrate[k]; S2.swept=S.swept[k]; S2.table=S.table[k]; S2.turned=S.turned[k]; S2.shake=S.shake[k]; S2.col=S.col[k]; nt={n:rng.normal(0,.12) for n in set(S2.night)}; r=r*10**(rng.normal(0,.2,len(k))+[nt[n] for n in S2.night])
        sd=(r+.5*(need[k]/snr[k])**2)/np.sqrt(4*1.9*dur[k]/Z.SEG/1.5); m=r+rng.normal(0,sd); e=.434*sd/np.maximum(m,.1); o=Z.statistics(S2,np.log10(np.maximum(m,Z.FLOOR)),e,g[k],rng,nperm=2000,nboot=100); v=Z.verdicts(o); out.append((v["claim1"],v["claim2"],v["claim3"],v["claim4"],v["claim5"],o["mean"],o["share"].min(),o["share"].max(),o["n_slow"],o["nights"]))
    return out
if __name__=="__main__":
    if sys.argv[1]=="setup":
        with ProcessPoolExecutor(7) as ex: R=list(ex.map(mk,range(7)))
        pickle.dump((R[0],R[1:]),open(F_,"wb")); S=R[0][0]; g=np.array([r["group"]=="S" for r in S.rows]); print("slow without reference",int((~np.isfinite(S.ref)&g).sum()),"control",int((~np.isfinite(S.ref)&~g).sum())); print("expected log ratio, median [10-90%]"); [print("  ",m,np.nanpercentile(S.swept[g,j],[50,10,90]).round(2),"control",np.nanpercentile(S.swept[~g,j],[50]).round(2)) for j,m in enumerate(Z.MODELS)]
    else:
        D=("pattern",0); N="flat"; C=[(l,t,F,x,y) for y in (.45,.85) for l,t,F,x in [("swept 10 km L0 25",(5,0),0.,N),("swept 10 km L0 25, wind wrong by 5 m/s",(5,1),0.,N),("swept HV-5/7 L0 8, wind wrong",(3,1),0.,N),("swept, another model each night, wind wrong",("night",1),0.,N),("swept 14 km L0 25",(6,0),0.,N),("swept 10 km, wind wrong, 25% shared",(5,1),.25,N),("swept 10 km, wind wrong, 50% shared",(5,1),.5,N),("speed has no influence",(5,0),1.,N),("pattern on the detector",D,0.,N),("light moving on the satellite",("light on the satellite",0),0.,N)]
            +[(f"pattern + {100*F:.0f}% shake, 10 km wind, all directions",D,F,"10 km all directions") for F in (.25,)]+[(f"pattern + {100*F:.0f}% shake along the {h} wind",D,F,f"{h} along the wind") for h,FF in (("10 km",(.1,.25,.5)),("5 km",(.25,)),("surface",(.1,.25,.5))) for F in FF]+[("pattern + 25% shake along 10 km wind, power ~ wind",D,.25,"10 km along the wind, power ~ wind"),("pattern + 25% shake, half along the 10 km wind",D,.25,"10 km half along the wind"),("light on satellite + 25% shake along 10 km wind",("light on the satellite",0),.25,"10 km along the wind")]+[(f"pattern + {100*F:.0f}% air moved by the wind only",D,F,"air moved by the wind only") for F in (.25,.5)]
            +[(f"pattern + 25% shake along the {h} wind, +{100*A:.0f}% shared on {nm}",D,.25,(f"{h} along the wind",A,w)) for h,A,w,nm in (("10 km",.1,"_east","east-wind nights"),("10 km",.4,"_east","east-wind nights"),("10 km",1.,"_east","east-wind nights"),("surface",.4,"_east","east-wind nights"),("10 km",.4,"_summer","Jun-Sep nights"))]
            +[("half pattern, 25% shake along the 10 km wind, +100% shared on east-wind nights",D,.25,("10 km along the wind",1.,"_east",.25))]
            +[(f"pattern, control group the same at any speed{x}",("pattern, fast old satellites the same at any speed",0),F,e) for x,F,e in (("",0.,N),(" + 25% shake along the 10 km wind",.25,"10 km along the wind"),(" + 25% shake along the 10 km wind, +40% shared on east-wind nights",.25,("10 km along the wind",.4)),(" + 25% shake along the 10 km wind, +100% shared on east-wind nights",.25,("10 km along the wind",1.)))]]
        n=14; J=[(c[1],c[2],c[3],c[4],45,100*i+r) for i,c in enumerate(C) for r in range(n)]
        with ProcessPoolExecutor(20) as ex: O=list(ex.map(sim,J))
        print(f"{n*45} simulated tests per row; share confirmed [%]; '1,3,4' and '1,3,4,5': all of these claims confirmed")
        for i,c in enumerate(C):
            o=[x for a in range(n) for x in O[n*i+a]]; f=lambda a,t="confirmed":f"{100*np.mean([x[a]==t for x in o]):4.0f}"; A=np.array([x[5:] for x in o],float); al=lambda cc:f"{100*np.mean([all(x[q]=='confirmed' for q in cc) for x in o]):5.1f}"; none=100*np.mean([x[2]!='confirmed' and x[3]!='confirmed' for x in o])
            print(f"{np.median(A[:,3]):3.0f} streaks, {np.median(A[:,4]):.0f} nights | {c[0]:112s} claim 1 {f(0)} (not {f(0,'not confirmed')}, control {f(0,'lower than Starlink, but not shown to be lower than the control group')}) | claim 2 follows {f(1,'most of the power follows the satellite')} not {f(1,'most of the power does not follow the satellite')} share {np.median(A[:,1]):+.2f}..{np.median(A[:,2]):+.2f} | claim 3 {f(2)} | claim 4 {f(3)} | claim 5 {f(4)} | 1,3,4 {al((0,2,3))} | 1,3,4,5 {al((0,2,3,4))} | 1 without 3 and 4 {none:4.0f}")
