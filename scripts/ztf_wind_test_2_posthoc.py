"""POST HOC checks of the second wind test (docs/prereg_wind_test_2.md, "After the result"; no weight): the link with free image shaking fitted on every night, and with the winds turned.
Run in the folder of the test: python scripts/ztf_wind_test_2_posthoc.py [number of processes, default 6]"""
import sys,pickle,numpy as np; sys.path[:0]=['scripts','src']; import ztf_wind_test_2 as T; from ztf_wind_test_2 import WC,BAND
from concurrent.futures import ProcessPoolExecutor
R=pickle.load(open(T.D/'wind2_sections_wind2.pkl','rb'))['T']; H=T.night_hours(T.D/'crossings_starlink_wind2.csv'); from collections import Counter
c=Counter(t['key'][0][:8] for t in R); N=sorted(n for n in c if c[n]>=6); R=[t for t in R if t['key'][0][:8] in N]; iN=np.array([N.index(t['key'][0][:8]) for t in R]); part=np.array([T.part_of(t['jd']) for t in R])
prof={(n,i):T.profile(H[n][i]) for n in N for i in (0,1)}; print('profile keys',list(prof[N[0],0])); ih=[int(np.argmin(np.abs(WC.HS-h))) for h in T.HEIGHTS]
def rot(p,a):
    q=dict(p); k=[x for x in p if x in ('u','v')]; assert len(k)==2; q['u'],q['v']=np.cos(a)*p['u']-np.sin(a)*p['v'],np.sin(a)*p['u']+np.cos(a)*p['v']; return q
ANG=np.arange(0,360,10)
def job(a):
    t,n,i=a; return T._pred((t['g'],[prof[n,i]]+[prof[m,i] for m in N]+[rot(prof[n,i],np.radians(x)) for x in ANG]))[:,ih].mean(1)
if __name__=='__main__':
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 6) as ex: A=np.array(list(ex.map(job,[(t,N[j],p) for t,j,p in zip(R,iN,part)],chunksize=8)))
    F15=np.array([t['F15'] for t in R]); q=np.array([t['q'] for t in R]); w=np.array([t['w'] for t in R]); ax=T.axis_column([t['g'] for t in R])
    s=F15[:,None,None] if F15.ndim==1 else F15[:,None]; P=(A*s)[:,:,BAND]; q,w,ax=q[:,BAND],w[:,BAND],ax[:,BAND]
    ar=lambda n:np.array([t['g'][n] for t in R],float); x,y,u,r=ar('xhat'),ar('yhat'),ar('up'),ar('right'); d=lambda a,b:(a*b).sum(1); om=ar('beam10')/(1e4*ar('X'))*206265.; e1=(d(x,u)*d(y,u)-d(x,r)*d(y,r))/om; e2=(d(x,u)*d(y,r)+d(x,r)*d(y,u))/om; nf=q.shape[1]
    am=1/ar('se')-1
    def cols(kind):
        C=[]
        for j in range(len(N)):
            k=(iN==j)[:,None]
            if kind=='reg': C.append(np.where(k,ax,0)); continue
            sets={'free':[e1,e2],'free+am':[e1,e2,e1*am,e2*am],'ev/mo':[e1*(part==0),e2*(part==0),e1*(part==1),e2*(part==1)]}[kind]
            for e in sets:
                for f in range(nf): z=np.zeros_like(q); z[:,f]=e*k[:,0]; C.append(z)
        return C
    ok=np.isfinite(q*w); sw=np.sqrt(np.where(ok,w,0)); Y=np.where(ok,q,0)*sw
    for kind in ('reg','free','free+am','ev/mo'):
        C=cols(kind); Nt,Dt,NR,DR=np.zeros((len(N),len(N))),np.zeros((len(N),len(N))),np.zeros((len(N),len(ANG))),np.zeros((len(N),len(ANG)))
        for j in range(len(N)):
            k=iN==j; M=np.array([(c*sw)[k].ravel() for c in C if np.abs(c[k]).any()]).T; U,S,_=np.linalg.svd(M,full_matrices=False); U=U[:,S>1e-9*S[0]]; yy=Y[k].ravel(); yy=yy-U@(U.T@yy)
            V=(P[k]*sw[k][:,None]).transpose(1,0,2).reshape(P.shape[1],-1); V=V-(V@U)@U.T; n,dd=V@yy,(V*V).sum(1); Nt[j],Dt[j]=n[1:1+len(N)],dd[1:1+len(N)]; NR[j],DR[j]=n[1+len(N):],dd[1+len(N):]
        I=np.arange(len(N)); X,D=Nt[I,I].sum(),Dt[I,I].sum(); G=X*X/D; rng=np.random.default_rng(3); hit=hr=0; n=2_000_000
        for b in range(20):
            p=rng.permuted(np.tile(I,(n//20,1)),axis=1); a,bb=Nt[I,p].sum(1),Dt[I,p].sum(1); hit+=(np.sign(a)*a*a/bb>=G-1e-6).sum(); z=rng.integers(0,len(ANG),(n//20,len(N))); a,bb=NR[I,z].sum(1),DR[I,z].sum(1); hr+=(np.sign(a)*a*a/bb>=G-1e-6).sum()
        g=np.sign(NR)*NR**2/DR; b=ANG[g.argmax(1)]; b=np.where(b>180,b-360,b); print(f'{kind:8s} m {X/D:+.3f} G {G:.0f} nights positive {(np.diag(Nt)>0).sum()}/14, permutations {hit}/{n} = {(hit+1)/(n+1):.1e}, winds of every night turned at random {hr}/{n} = {(hr+1)/(n+1):.1e}; best turn per night {b.tolist()}')
