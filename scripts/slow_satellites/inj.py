"""Response check: streaks with a KNOWN wobble at slow rates, drawn pixel by pixel (satellite image moving through the seeing disc), then the same fit and band powers."""
import sys, warnings; warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0,"scripts/slow_satellites"); sys.path.insert(0,"src")
import measure as M; from ref import bands, BANDS
from trailseer import streak, streakfit
def job(a):
    rate,ang,peak,seed,kind=a; rng=np.random.default_rng(seed); N=1500; n=900; dt=1.012/rate; sub=.2; th=np.radians(ang); u=np.array([np.cos(th),np.sin(th)]); nn=np.array([-u[1],u[0]]); s=np.arange(-700,700,sub); t=s*dt; m=len(s)
    f=np.fft.rfftfreq(2*m,sub*dt); P=np.zeros_like(f); lev={"fast":4.5e-5,"weak":1e-5}[kind]; P[1:]=lev*(25/np.maximum(f[1:],2.))**2; z=(rng.standard_normal(len(f))+1j*rng.standard_normal(len(f)))*np.sqrt(P/(4*2*m*sub*dt))*2*m; y=np.fft.irfft(z,2*m)[:m]/1.012                       # px
    im=np.zeros((N,N)); c=np.array([N/2+.3,N/2-.2]); q=c+s[:,None]*u+y[:,None]*nn; ix,iy=np.round(q[:,0]).astype(int),np.round(q[:,1]).astype(int); sg=.95
    for dx in range(-5,6):
        for dy in range(-5,6): X,Y=ix+dx,iy+dy; np.add.at(im,(Y,X),np.exp(-((X-q[:,0])**2+(Y-q[:,1])**2)/2/sg**2))
    im*=peak/(np.sqrt(2*np.pi)*sg/sub); g,rn=6.2,10.; sky=320.; im=rng.normal(im+sky,np.sqrt((im+sky)/g+(rn/g)**2))
    geom=streak.StreakGeometry(c,*streak._orient(u)); f0=M.first(im,geom,1300.); ft,prof,info=streakfit.fit_bins(im,geom,mode="hard",gain=g,read_noise_e=rn,start=f0,s_range=(f0.s[0]-.5,f0.s[-1]+.75)); ok=np.isfinite(ft.mu); cs=streak.centroid_series(streak.BinFits(ft.s,np.interp(ft.s,ft.s[ok],ft.mu[ok]),ft.sig_mu,ft.amp,ft.width,ft.bkg,ft.chi2,ft.npix),pixscale=1.012,rate_arcsec_s=rate)
    a1,W,_=bands(cs["mu"],dt,ang,float(np.median(f0.width))); k=int(round(1/sub)); yb=y[:m//k*k].reshape(-1,k).mean(1)*1.012; a0,_,_=bands(np.interp(cs["s"],s[:m//k*k].reshape(-1,k).mean(1),yb),dt,ang,0.,W=0.); return np.array(a1)/np.array(a0),W
if __name__=="__main__":
    J=[(r,ang,pk,100*i+j,kd) for r in (190.,350.,550.,900.) for pk,kd in ((500.,"fast"),(120.,"weak")) for j,ang in enumerate((25.,50.)) for i in range(5)]
    with ProcessPoolExecutor(20) as ex: O=list(ex.map(job,J))
    print("measured / true band power, mean +- error (10 streaks each)   bands",BANDS)
    for r in (190.,350.,550.,900.):
        for kd in ("fast","weak"): v=np.array([o[0] for j,o in zip(J,O) if j[0]==r and j[4]==kd]); print(f"rate {r:4.0f} {'peak 500, Starlink-like wobble' if kd=='fast' else 'peak 120, 4.5 times weaker wobble'}: "+"  ".join(f"{np.nanmean(x):5.2f}+-{np.nanstd(x)/np.sqrt(max(np.isfinite(x).sum(),1)):.2f}" if np.isfinite(x).any() else "  nan" for x in v.T))
