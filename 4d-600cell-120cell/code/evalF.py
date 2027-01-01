import os
import sys, itertools, numpy as np
from scipy.spatial import ConvexHull
from scipy.optimize import linprog
phi=(1+5**0.5)/2
def cell600():
    V=set()
    for i in range(4):
        for s in (1,-1):
            v=[0]*4; v[i]=s; V.add(tuple(v))
    for s in itertools.product((0.5,-0.5),repeat=4): V.add(s)
    base=(phi/2,0.5,1/(2*phi),0.0)
    even=[p for p in itertools.permutations(range(4)) if sum(1 for i in range(4) for j in range(i+1,4) if p[i]>p[j])%2==0]
    for p in even:
        for s in itertools.product((1,-1),repeat=3):
            b=[base[0]*s[0],base[1]*s[1],base[2]*s[2],0.0]
            v=[0]*4
            for k in range(4): v[p[k]]=b[k]
            V.add(tuple(round(x,15)+0.0 for x in v))
    V=np.array(sorted(V)); return V
V=cell600()
def F_hull(R1,R2):
    P=(V@R1.T)[:,:3]; H=(V@R2.T)[:,:3]
    hull=ConvexHull(H); n=hull.equations[:,:3]; b=-hull.equations[:,3]
    return np.max((P@n.T)/b), P, H
def gauge_lp(x,H):
    # min lam s.t. x = H^T mu, sum mu = lam, mu>=0
    m=len(H); c=np.r_[np.ones(m)]
    res=linprog(c,A_eq=H.T,b_eq=x,bounds=[(0,None)]*m,method='highs')
    return res.fun
if __name__=='__main__':
    assert len(V)==120 and np.allclose(np.linalg.norm(V,axis=1),1)
    G=V@V.T; print('vertices',len(V),'nearest-neighbour count per vertex', np.sum(np.isclose(G,phi/2),axis=1)[:3])
