import sys, json, time, numpy as np
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from polys4 import POLY, Obj
from scipy.linalg import expm
from scipy.optimize import minimize
iu=np.triu_indices(4,1)
def skew(a):
    S=np.zeros((4,4)); S[iu]=a; return S-S.T
def polish(obj,R1,R2,rounds=4,step=0.02,maxfev=6000):
    best=obj.F(R1,R2)
    f=lambda x: obj.F(expm(skew(x[:6]))@R1c, expm(skew(x[6:]))@R2c)
    for r in range(rounds):
        R1c,R2c=R1,R2
        x0=np.zeros(12); sim=np.vstack([x0]+[x0+step*np.eye(12)[i] for i in range(12)])
        res=minimize(f,x0,method='Nelder-Mead',options=dict(initial_simplex=sim,xatol=1e-12,fatol=1e-14,maxfev=maxfev,adaptive=True))
        if res.fun<best-1e-15:
            R1=expm(skew(res.x[:6]))@R1; R2=expm(skew(res.x[6:]))@R2; best=res.fun
        step*=0.4
    return best,R1,R2
def kicks(obj,R1,R2,n=200,seed=0):
    rng=np.random.default_rng(seed); low=np.inf
    for k in range(n):
        s=10**rng.uniform(-5,-1.5); x=rng.normal(size=12); x*=s/np.linalg.norm(x)
        low=min(low,obj.F(expm(skew(x[:6]))@R1,expm(skew(x[6:]))@R2))
    return low
if __name__=='__main__':
    poly,src=sys.argv[1],sys.argv[2]; idx=[int(a) for a in sys.argv[3].split(',')]
    obj=Obj(POLY[poly]())
    if src.endswith('.npz'):
        d=np.load(src,allow_pickle=False); poses=[(d['F'][i],d['R1'][i],d['R2'][i]) for i in idx]
    else:
        L=[json.loads(l) for l in open(src)]; poses=[(L[i]['F_after'],np.array(L[i]['R1']),np.array(L[i]['R2'])) for i in idx]
    for i,(f0,R1,R2) in zip(idx,poses):
        t=time.time(); f1=obj.F(R1,R2)
        b,S1,S2=polish(obj,R1,R2)
        low=kicks(obj,S1,S2,seed=i)
        print(json.dumps(dict(poly=poly,idx=i,stored=float(f0),recomputed=float(f1),polished=float(b),kick_min=float(low),trivial=bool(b<1+1e-9),secs=round(time.time()-t))),flush=True)
        np.savez('out_%s_%d.npz'%(poly,i),R1=S1,R2=S2,F=b)
