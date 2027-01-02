"""EXPLORATORY: fit the slow streaks that happen to lie in images on disk. usage: measure.py OUT.pkl RATE_LO RATE_HI [min len px]"""
import csv, pickle, sys, warnings; warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
R=Path("/export/data/bschuber/trailseer_sweep"); sys.path.insert(0,str(R/"src"))
from trailseer import streak, streakfit, quality as Q, spectra, ztf
from astropy.io import fits
from scipy.ndimage import map_coordinates
from scipy.signal import welch
def first(img,geom,L):
    """Gaussian first pass of all 1-px bins at once on a resampled band (start values only)."""
    ny,nx=img.shape; s=np.arange(-int(L/2)-1,int(L/2)+1)+.5; q=geom.centre+s[:,None]*geom.u; ins=(q[:,0]>14)&(q[:,0]<nx-14)&(q[:,1]>14)&(q[:,1]<ny-14); i=np.flatnonzero(ins); s=s[i[0]:i[-1]+1]; q=q[i[0]:i[-1]+1]; p=np.arange(-12,12.1,.5)
    V=map_coordinates(img,[q[:,1][:,None]+p*geom.n[1],q[:,0][:,None]+p*geom.n[0]],order=1); B=np.median(V,1); pr=np.median(V-B[:,None],0); c0=p[np.argmax(pr)]; n=len(s); sg=np.full(n,1.1); mu=np.full(n,c0); A=np.full(n,pr.max())
    for it in range(25):
        z=(p-mu[:,None])/sg[:,None]; e=np.exp(-.5*z**2); J=np.stack([e,A[:,None]*e*z/sg[:,None],np.ones_like(e),A[:,None]*e*z**2/sg[:,None]],-1); r=V-A[:,None]*e-B[:,None]; w=(np.abs(p-c0)<8).astype(float)
        N=np.einsum("kpi,p,kpj->kij",J,w,J); N+=np.einsum("kii->ki",N)[:,None]*np.eye(4)*.05+1e-9*np.eye(4); d=np.linalg.solve(N,np.einsum("kpi,p,kp->ki",J,w,r)[...,None])[...,0]
        A=A+d[:,0]; mu=np.clip(mu+np.clip(d[:,1],-.5,.5),c0-3,c0+3); B=B+d[:,2]; sg=np.clip(sg+np.clip(d[:,3],-.3,.3),.5,3.)
    return streak.BinFits(s,mu,np.full(n,.05),A,sg,B,np.ones(n),np.full(n,24))
def job(c):
    o=dict(c); o["err"]=""
    try:
        h=fits.getheader(c["sci"]); img=fits.getdata(c["sci"]).astype(float); ny,nx=img.shape; a=np.array([float(c["x0"]),float(c["y0"])]); b=np.array([float(c["x1"]),float(c["y1"])]); L=np.hypot(*(b-a)); u=(b-a)/L; n=np.array([-u[1],u[0]])
        s=np.arange(0,L,1.); p=np.arange(-150,150.5,.5); best=(0,)
        for da in np.radians((-.6,-.4,-.2,0,.2,.4,.6)):                                   # small turns of the predicted line
            ua=np.cos(da)*u+np.sin(da)*n; na=np.array([-ua[1],ua[0]]); q=(a+b)/2+(s-L/2)[:,None]*ua; X=q[:,0][:,None]+p*na[0]; Y=q[:,1][:,None]+p*na[1]
            S=map_coordinates(img,[Y[::3],X[::3]],order=1,cval=np.nan); k=np.isfinite(S).mean(1)>.5; S=S[k]; S=S-np.nanmedian(S,1)[:,None]; pr=np.nanmedian(S,0)*1.; sm=np.convolve(np.nan_to_num(pr),np.ones(5)/5,"same"); sd=1.4826*np.nanmedian(np.abs(sm-np.nanmedian(sm))); i=int(np.argmax(sm)); z=(sm[i]-np.nanmedian(sm))/max(sd,1e-9)
            if z>best[0]: best=(z,da,p[i],float(pr[max(i-2,0):i+3].max()))
        o["det"],o["turn"],o["off"],o["peakmed"]=best if len(best)==4 else (0,0,0,0)
        if o["det"]<12: o["err"]="not seen"; return o
        ua=np.cos(best[1])*u+np.sin(best[1])*n; na=np.array([-ua[1],ua[0]]); ce=(a+b)/2+best[2]*na; g=float(h.get("GAIN",6.)); rn=float(h.get("READNOI",8.7))
        for it in range(2):                                                                # line: medians of 50-px blocks, robust straight line
            geom=streak.StreakGeometry(ce,*streak._orient(ua)); f0=first(img,geom,L); ok=np.isfinite(f0.mu); k_,b_=streakfit.streak_line(f0.s[ok],f0.mu[ok]); th=np.arctan(k_); ce=ce+b_*geom.n; ua=np.cos(th)*geom.u+np.sin(th)*geom.n
        geom=streak.StreakGeometry(ce,*streak._orient(ua)); f0=first(img,geom,L); f,prof,info=streakfit.fit_bins(img,geom,mode="hard",gain=g,read_noise_e=rn,start=f0,s_range=(f0.s[0]-.5,f0.s[-1]+.75)); ok=np.isfinite(f.mu); T=prof(np.arange(-5,5.01,.1))
        dt=ztf.ZTF_PIXSCALE/float(c["rate"]); amp=np.where(ok,f.amp,0)*T.max(); sky=np.sqrt(np.nanmedian(f.bkg)/g+(rn/g)**2); cs=streak.centroid_series(streak.BinFits(f.s,np.interp(f.s,f.s[ok],f.mu[ok]),f.sig_mu,amp,f.width,f.bkg,f.chi2,f.npix),pixscale=ztf.ZTF_PIXSCALE,rate_arcsec_s=float(c["rate"]))
        ang=float(np.degrees(np.arctan2(geom.u[1],geom.u[0]))); sig=float(np.nanmedian(f0.width))
        o.update(y=cs["mu"],amp=cs["amp"],dt=dt,angle=ang,sig=sig,miss=float(1-ok.mean()),peak=float(np.median(amp[ok])),sky=float(sky),snr=float(np.median(amp[ok])/sky),sigmu=float(np.nanmedian(f.sig_mu)),clip=cs["n_clipped"]/len(cs["mu"]),seeing=h.get("SEEING"),ncut=int(len(cs["mu"])))
    except Exception as e: o["err"]=f"{type(e).__name__}: {e}"
    return o
if __name__=="__main__":
    S={int(r["NORAD_CAT_ID"]):r for r in csv.DictReader(open(R/"data/work/satcat.csv"))}; lo,hi=float(sys.argv[2]),float(sys.argv[3]); ml=float(sys.argv[4]) if len(sys.argv)>4 else 400
    C=[c for c in csv.DictReader(open(R/"data/work/cross.csv")) if lo<=float(c["rate"])<hi and float(c["len_px"])>ml]
    for c in C: s=S.get(int(c["norad"]),{}); c.update(name=s.get("OBJECT_NAME","?"),type=s.get("OBJECT_TYPE","?"),rcs=s.get("RCS",""))
    C=[c for c in C if not c["name"].startswith("STARLINK")]
    with ProcessPoolExecutor(14) as ex: O=list(ex.map(job,C,chunksize=1))
    pickle.dump(O,open(sys.argv[1],"wb")); print(len(C),"tried; seen",sum(o["err"]!="not seen" for o in O),"fitted",sum(o["err"]=="" for o in O))
    for o in sorted(O,key=lambda o:float(o["rate"])):
        if o["err"]!="not seen": print(f'{o["night"]} {o["dir"][-16:]} {o["name"][:22]:22s} {o["type"]:3s} rcs {o["rcs"]:>7s} rate {float(o["rate"]):6.0f} rho {o["rho_km"]:>6s} el {o["el"]} det {o["det"]:.0f} off {o["off"]:+.0f} ',f'peak {o["peak"]:.0f} snr {o["snr"]:.0f} sigmu {o["sigmu"]:.3f} sig {o["sig"]:.2f} n {o["ncut"]} miss {o["miss"]:.2f} clip {o["clip"]:.3f} T {o["ncut"]*o["dt"]:.1f}s' if not o["err"] else o["err"])
