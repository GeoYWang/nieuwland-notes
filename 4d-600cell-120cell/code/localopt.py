import sys, json, numpy as np
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from evalF import F_hull
from scipy.linalg import expm
from scipy.optimize import minimize
iu=np.triu_indices(4,1)
def skew(a):
    S=np.zeros((4,4)); S[iu]=a; return S-S.T
def F_of(x,R1,R2):
    return F_hull(expm(skew(x[:6]))@R1, expm(skew(x[6:]))@R2)[0]
def polish(R1,R2,rounds=6,step=0.02,rng=None):
    best=F_hull(R1,R2)[0]
    for r in range(rounds):
        x0=np.zeros(12)
        sim=np.vstack([x0]+[x0+step*np.eye(12)[i] for i in range(12)])
        res=minimize(F_of,x0,args=(R1,R2),method='Nelder-Mead',options=dict(initial_simplex=sim,xatol=1e-12,fatol=1e-14,maxfev=20000,adaptive=True))
        if res.fun<best-1e-15:
            R1=expm(skew(res.x[:6]))@R1; R2=expm(skew(res.x[6:]))@R2; best=res.fun
        step*=0.5
    return best,R1,R2
if __name__=='__main__':
    d=np.load(''+os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','cell600_run2_top50.npz')+'',allow_pickle=False)
    idx=[int(a) for a in sys.argv[1:]]
    for i in idx:
        f0=d['F'][i]; b,R1,R2=polish(d['R1'][i],d['R2'][i])
        print('pose #%d start %.12f -> polished %.12f'%(i,f0,b),flush=True)
        # random kicks: does any nearby pose go lower?
        rng=np.random.default_rng(i); low=np.inf
        for k in range(400):
            s=10**rng.uniform(-5,-1.5)
            x=rng.normal(size=12); x*=s/np.linalg.norm(x)
            low=min(low,F_of(x,R1,R2))
        print('   min F over 400 random kicks (size 1e-5..3e-2): %.12f (polished %.12f)'%(low,b),flush=True)
