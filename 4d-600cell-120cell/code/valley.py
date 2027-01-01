"""Exact first-order analysis of F at trivial poses R1 = R2 = R.
Valley directions (C,C) keep F = 1, so only A = A1 - A2 matters; take R1 = exp(eps A) R, R2 = R.
Hole is then fixed; F(eps) = 1 + eps * max_k <a_k, A> + O(eps^2), with a_k over (hull vertex i, incident facet j).
r = min over unit A of max_k <a_k, A> = distance from 0 to the boundary of conv{a_k} (negative if 0 outside).
r > 0  => F > 1 in a punctured neighbourhood transverse to the valley (no passage near this trivial pose)."""
import sys, numpy as np
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from polys4 import POLY
from scipy.spatial import ConvexHull
from scipy.optimize import linprog
from scipy.stats import special_ortho_group
iu=np.triu_indices(4,1)
E=[]
for (a,b) in zip(*iu):
    M=np.zeros((4,4)); M[a,b]=1; M[b,a]=-1; E.append(M)
def gradients(V,R,tol=1e-9):
    Y=(V@R.T)[:,:3]
    h=ConvexHull(Y); n=h.equations[:,:3]; b=-h.equations[:,3]
    G=[]
    W=[(V@(Em@R).T)[:,:3] for Em in E]     # d/d eps of plug shadow vertices along each basis direction
    for i in h.vertices:
        phi=(n@Y[i])/b
        J=np.nonzero(phi>1-tol)[0]
        for j in J:
            G.append([n[j]@W[m][i]/b[j] for m in range(6)])
    return np.unique(np.round(np.array(G),13),axis=0)
def margin(G):
    """Certified lower bound on r: for each of the 12 directions +-e_m, the largest t with t*e_m in conv{a_k}.
    If all t_m > 0, the cross-polytope conv{+-t_m e_m} lies in conv{a_k}, so r >= min t_m / sqrt(6).
    Returns -1 if 0 is not in conv (a strict first-order descent direction exists)."""
    m=len(G)
    res=linprog(np.zeros(m),A_eq=np.vstack([G.T,np.ones(m)]),b_eq=np.r_[np.zeros(6),1],bounds=[(0,None)]*m,method='highs')
    if res.status!=0: return -1.0
    ts=[]
    for d in range(6):
        for sgn in (1,-1):
            # variables lambda (m), t ; maximize t: G^T lambda - t*sgn*e_d = 0, sum lambda = 1
            Aeq=np.zeros((7,m+1)); Aeq[:6,:m]=G.T; Aeq[d,m]=-sgn; Aeq[6,:m]=1
            r=linprog(np.r_[np.zeros(m),-1.],A_eq=Aeq,b_eq=np.r_[np.zeros(6),1],bounds=[(0,None)]*(m+1),method='highs')
            ts.append(-r.fun if r.status==0 else 0.0)
    return float(min(ts)/6**0.5)
if __name__=='__main__':
    name=sys.argv[1]; N=int(sys.argv[2]); seed=int(sys.argv[3])
    V=POLY[name]() if name in POLY else None
    if name=='tesseract':
        import itertools; V=np.array(list(itertools.product((1.,-1.),repeat=4)))/2
    if name=='cell24':
        import itertools; s=set()
        for i in range(4):
            for j in range(i+1,4):
                for a in (1,-1):
                    for c in (1,-1):
                        v=[0.]*4; v[i]=a; v[j]=c; s.add(tuple(v))
        V=np.array(sorted(s))/2**.5
    rng=np.random.default_rng(seed); rs=[]
    for k in range(N):
        R=special_ortho_group.rvs(4,random_state=rng)
        rs.append(margin(gradients(V,R)))
    rs=np.array(rs)
    print('%s: %d random trivial poses; margin r: min %.4f, 1%% %.4f, median %.4f; poses with r<=0: %d'%(name,N,rs.min(),np.quantile(rs,.01),np.median(rs),np.sum(rs<=0)),flush=True)
