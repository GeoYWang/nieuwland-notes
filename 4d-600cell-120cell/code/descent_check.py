import sys,numpy as np; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from valley import gradients, linprog, iu
from polys4 import POLY, Obj
from scipy.linalg import expm
from scipy.stats import special_ortho_group
def skew6(a):
    S=np.zeros((4,4)); S[iu]=a; return S-S.T
name=sys.argv[1]; V=POLY[name](); obj=Obj(V); rng=np.random.default_rng(int(sys.argv[2])); shown=0; tried=0
while shown<int(sys.argv[3]) and tried<400:
    tried+=1
    R=special_ortho_group.rvs(4,random_state=rng); G=gradients(V,R); m=len(G)
    r=linprog(np.zeros(6),A_ub=G,b_ub=-np.ones(m),bounds=[(None,None)]*6,method='highs')
    if r.status!=0: continue
    A=skew6(r.x/np.linalg.norm(r.x)); shown+=1
    vals=[obj.F(expm(e*A)@R,R) for e in (1e-5,1e-4,1e-3,1e-2,3e-2)]
    print('%s pose %d: F along descent direction at eps=1e-5..3e-2:'%(name,tried),' '.join('%.10f'%v for v in vals),flush=True)
print(name,'tried',tried,'with descent',shown)
