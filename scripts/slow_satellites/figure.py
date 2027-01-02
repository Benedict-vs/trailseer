"""Figure: chance streaks against the two expectations, and what the planned sample would show."""
import pickle, sys, warnings; warnings.simplefilter("ignore")
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path[:0]=["scripts/slow_satellites","src","scripts"]; from model import MOD
M,G=pickle.load(open("data/work/model.pkl","rb")); ng=np.array([m[1] for m in M]); sl=np.array([m[0]!="SL" for m in M]); rate=np.array([m[2] for m in M]); J=[3,5,7,1]
A=np.log10(np.array([m[3][2] for m in M])); E=.434*np.array([m[4][2] for m in M])/10**A; P=np.log10(np.array([g[1][:,0,0] for g in G])); I=[i for i in np.flatnonzero(sl) if np.isfinite(A[i]) and rate[i]>150]; I.sort(key=lambda i:rate[i])
y=np.array([A[i]-np.median(A[(ng==ng[i])&~sl&np.isfinite(A)]) for i in I]); S=np.array([P[i]-np.median(P[(ng==ng[i])&~sl],0) for i in I])[:,J]; r=rate[I]
fig,a=plt.subplots(1,2,figsize=(11,4.3),constrained_layout=True); q=a[0]; q.axhline(0,color="#b2182b",lw=1.5,label="speed has no influence")
q.vlines(r,S.min(1),S.max(1),color="#4393c3",lw=5,alpha=.45,label="air swept by the satellite (range of 4 models)"); q.errorbar(r,y,E[I],fmt="o",color="k",ms=5,lw=1,label="measured, chance streaks"); q.set_xscale("log"); q.set_xticks([200,400,800,1600]); q.set_xticklabels(["200","400","800","1600"]); q.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
q.set(xlabel="speed of the satellite on the sky [arcsec/s]",ylabel="log10 of wobble power at 15–25 Hz,\nrelative to Starlink on the same night",title=f"Already on disk: {len(I)} chance streaks (exploratory)",ylim=(-1.15,.75)); q.legend(loc="upper left",fontsize=8.5,frameon=False)
C,Ds,Du=pickle.load(open("data/work/cand.pkl","rb")); ok=np.isfinite(Ds[:,0]); b=np.arange(-2.,.6,.1); q=a[1]; q.hist(np.median(Ds[ok][:,J],1),b,color="#4393c3",alpha=.6,label="air swept by the satellite"); q.hist(Du[ok],b,color="#b2182b",alpha=.6,label="speed has no influence"); q.set(xlabel="expected log10 of wobble power relative to Starlink",ylabel="rocket bodies",title=f"Proposed: {ok.sum()} rocket-body passes, {len({c[0][0] for c in C})} nights"); q.legend(loc="upper left",fontsize=8.5,frameon=False)
fig.savefig("figures/ztf_slow_satellites.png",dpi=170); print(len(I),"streaks",len({(ng[i],M[i][0]) for i in I}),"satellite-nights",len({ng[i] for i in I}),"nights")
