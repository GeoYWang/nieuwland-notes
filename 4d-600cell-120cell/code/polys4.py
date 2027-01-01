import os
import itertools, numpy as np
from scipy.spatial import ConvexHull
PHI=(1+5**0.5)/2
def _even(n=4):
    return [p for p in itertools.permutations(range(n)) if sum(1 for i in range(n) for j in range(i+1,n) if p[i]>p[j])%2==0]
def _signed(base,perms):
    pts=set()
    for p in perms:
        v=[base[p[i]] for i in range(len(base))]
        nz=[i for i in range(len(v)) if v[i]!=0]
        for s in itertools.product((1,-1),repeat=len(nz)):
            w=list(v)
            for si,i in zip(s,nz): w[i]=si*w[i]
            pts.add(tuple(round(x,12)+0.0 for x in w))
    return pts
def cell600():
    allp=list(itertools.permutations(range(4)))
    pts=_signed((1.0,0,0,0),allp)|_signed((.5,.5,.5,.5),[tuple(range(4))])|_signed((PHI/2,.5,1/(2*PHI),0.0),_even())
    V=np.array(sorted(pts)); return V/np.linalg.norm(V,axis=1)[:,None]
def cell120_std():
    p,ip,p2=PHI,1/PHI,PHI**2; allp=list(itertools.permutations(range(4))); ev=_even()
    pts=set()
    for b in [(0,0,2,2),(1,1,1,5**.5),(ip**2,p,p,p),(ip,ip,ip,p2)]: pts|=_signed(b,allp)
    for b in [(0,ip**2,1,p2),(0,ip,p,5**.5),(ip,1,p,2)]: pts|=_signed(b,ev)
    V=np.array(sorted(pts)); return V/np.linalg.norm(V,axis=1)[:,None]
def cell120_centroid():
    V6=cell600(); h=ConvexHull(V6)
    C=np.unique(np.round(np.array([V6[s].mean(axis=0) for s in h.simplices]),12),axis=0)
    return C/np.linalg.norm(C,axis=1)[:,None]
POLY={'cell600':cell600,'cell120std':cell120_std,'cell120cen':cell120_centroid}
class Obj:
    def __init__(self,V):
        self.V=V
    def F(self,R1,R2):
        P=(self.V@R1.T)[:,:3]; H=(self.V@R2.T)[:,:3]
        hh=ConvexHull(H); n=hh.equations[:,:3]; b=-hh.equations[:,3]
        hp=ConvexHull(P); Pv=P[hp.vertices]
        return float(np.max((Pv@n.T)/b))
if __name__=='__main__':
    for k,f in POLY.items():
        V=f(); h=ConvexHull(V); print(k,len(V),'inradius/circ %.6f'%np.min(-h.equations[:,4]))
def tesseract():
    return np.array(list(itertools.product((1.,-1.),repeat=4)))/2
def cell24():
    s=set()
    for i in range(4):
        for j in range(i+1,4):
            for a in (1,-1):
                for c in (1,-1):
                    v=[0.]*4; v[i]=a; v[j]=c; s.add(tuple(v))
    return np.array(sorted(s))/2**.5
POLY.update(tesseract=tesseract,cell24=cell24)
