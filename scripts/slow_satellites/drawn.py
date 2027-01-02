"""Known wobble through the complete measurement of the test, cuts included: faint, flickering, flashing and partly lit slow streaks drawn pixel by pixel on a noisy sky."""
import sys, warnings; warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path[:0]=["scripts","src"]; import ztf_slow_test as Z
REF=1.0e-4                                                                  # Starlink level at airmass 2 [arcsec^2/Hz at 25 Hz]
CASES={"steady, peak 400":(400,None),"steady, peak 150":(150,None),"steady, peak 80":(80,None),"flicker 60% at 0.4 s":(400,("sin",.6,.4)),"flicker 95% at 1.5 s":(400,("sin",.95,1.5)),"flashes, dark 30% of the time":(400,("flash",.3,1.)),"lit on 60% of the line":(400,("part",.6,0))}
def job(a):
    case,rate,ang,strength,seed=a; peak,mod=CASES[case]; rng=np.random.default_rng(seed); N=1700; dt=1.012/rate; sub=.2; th=np.radians(ang); u=np.array([np.cos(th),np.sin(th)]); nn=np.array([-u[1],u[0]]); s=np.arange(-780,780,sub); t=s*dt; m=len(s)
    f=np.fft.rfftfreq(2*m,sub*dt); P=np.zeros_like(f); P[1:]=REF*strength*(25/np.maximum(f[1:],2.))**2; z=(rng.standard_normal(len(f))+1j*rng.standard_normal(len(f)))*np.sqrt(P/(4*2*m*sub*dt))*2*m; y=np.fft.irfft(z,2*m)[:m]/1.012; b=np.ones(m)
    if mod and mod[0]=="sin": b=1+mod[1]*np.sin(2*np.pi*t/mod[2]+rng.uniform(0,6))
    if mod and mod[0]=="flash": b=(((t/mod[2]+rng.uniform())%1)>mod[1]).astype(float)
    if mod and mod[0]=="part": b=(s<s[0]+mod[1]*(s[-1]-s[0])).astype(float)
    im=np.zeros((N,N)); c=np.array([N/2+.3,N/2-.2]); q=c+s[:,None]*u+y[:,None]*nn; ix,iy=np.round(q[:,0]).astype(int),np.round(q[:,1]).astype(int); sg=.95
    for dx in range(-5,6):
        for dy in range(-5,6): X,Y=ix+dx,iy+dy; np.add.at(im,(Y,X),b*np.exp(-((X-q[:,0])**2+(Y-q[:,1])**2)/2/sg**2))
    im*=peak/(np.sqrt(2*np.pi)*sg/sub); g,rn=6.2,10.; sky=320.; im=rng.normal(im+sky,np.sqrt((im+sky)/g+(rn/g)**2)); off=rng.uniform(-60,60)*nn
    o=Z.fit_streak(im,c+off-600*u,c+off+600*u,rate,g,rn); why=o["cut"] or ("short" if o["dur"]<2. else "flashing" if o["dark"]>Z.DARK_MAX or o["miss"]>Z.MISS_MAX else "grid" if o["bins"]<3 else "noisy" if o["noise"]>Z.NOISE_MAX*REF else "")
    if why: return why,np.nan,np.nan
    n=len(o["y"]); yb=y[:m//5*5].reshape(-1,5).mean(1)*1.012; cc=np.correlate(np.diff(yb),np.diff(o["y"]),"valid") if n<len(yb) else np.array([0]); sgn=1
    k=int(np.argmax(np.abs(cc))); tr=Z.band_power(yb[k:k+n],dt,o["angle"],0.); H=1/np.sinc(20*dt)**2; W0=tr[2]; return "",o["A"]/REF,(tr[0]+W0)/H/REF                  # truth has no noise: its 'white' level is added back; remaining 1-px average removed
if __name__=="__main__":
    J=[(c,r,ang,st,7+i+100*j) for c in CASES for j,r in enumerate((160.,300.,580.)) for st in (1.,.2) for i,ang in enumerate((24.,37.,52.,-61.,31.))]
    with ProcessPoolExecutor(28) as ex: O=list(ex.map(job,J,chunksize=2))
    print("measured and true band power in units of a Starlink streak; kept of 5 per case")
    for c in CASES:
        for st in (1.,.2):
            l=f"{c:30s} wobble {st:.1f}: "
            for r in (160.,300.,580.):
                v=[o for j,o in zip(J,O) if j[:2]==(c,r) and j[3]==st]; k=[o for o in v if not o[0]]; l+=f"| {r:.0f}: {len(k)} kept "+(f"{np.mean([o[1] for o in k]):.2f} / {np.mean([o[2] for o in k]):.2f}, ratio {np.sum([o[1] for o in k])/np.sum([o[2] for o in k]):.2f} " if k else str(sorted({o[0] for o in v}))+" ")
            print(l)
