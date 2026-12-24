"""Null distribution of the OneWeb flicker estimate: 150 synthetic samples that ignore the sweep, level scatter 0.3 dex."""
import sys,pickle
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
ROOT=Path(__file__).resolve().parents[1]; sys.path[:0]=[str(ROOT/'src'),str(ROOT/'scripts')]
import ztf_oneweb_flicker as Z
if __name__=='__main__':
    T,S=Z.setup(False); R0=[r for r in pickle.load(open(Z.D/'oneweb_flicker_blind.pkl','rb')) if r['pass_id'] in T]; tm=Z.star_template(R0); pid=np.array([r['pass_id'] for r in R0]); U=np.unique(pid); rng=np.random.default_rng(99); e=[]
    with ProcessPoolExecutor(8) as ex:
        for k in range(150):
            dl,ds=dict(zip(U,rng.normal(0,.3,len(U)))),dict(zip(U,rng.normal(0,.2,len(U))))
            J=[(r,T[r['pass_id']]['E'],T[r['pass_id']]['Rm'],0.,T[r['pass_id']]['lev']+dl[r['pass_id']],7000000+1000*k+i,tm,ds[r['pass_id']],None) for i,r in enumerate(R0)]
            L=np.array(list(ex.map(Z.simulate,J,chunksize=2))); g=np.isfinite(L[:,0,0]); e.append(Z.estimate(Z.by_pass(L[g],pid[g])[1]))
    e=np.array(e); print('null, level scatter 0.3 dex: mean',e.mean().round(2),'SD',e.std().round(2),'max',e.max(),'share >=1.6:',(e>=1.59).mean(),'>=1.0',(e>=.99).mean())
