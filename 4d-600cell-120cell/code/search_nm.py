"""Independent local search: Nelder-Mead (derivative-free simplex) on the gauge objective,
with three kinds of start: haar (uniform random), axes (both views along symmetry axes, random screen twist),
hop (kicks of 0.05-0.4 rad from a given pose). Time-limited."""
import sys, json, time, itertools, numpy as np
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from polys4 import POLY, Obj, PHI
from polish2 import polish, skew
from scipy.linalg import expm
from scipy.stats import special_ortho_group
def axes600():
    V=POLY['cell600'](); G=V@V.T
    ax=[V]
    E=[(i,j) for i in range(len(V)) for j in range(i+1,len(V)) if abs(G[i,j]-PHI/2)<1e-9]
    ax.append(np.array([V[i]+V[j] for i,j in E]))
    T=[(i,j,k) for (i,j) in E for k in range(j+1,len(V)) if abs(G[i,k]-PHI/2)<1e-9 and abs(G[j,k]-PHI/2)<1e-9]
    ax.append(np.array([V[i]+V[j]+V[k] for i,j,k in T]))
    ax.append(POLY['cell120cen']())
    A=np.vstack(ax); A/=np.linalg.norm(A,axis=1)[:,None]
    return A
def frame_with_last(v,rng):
    # rotation R with R^T e4 = v (so the view direction is v), random otherwise
    M=np.column_stack([v,rng.normal(size=(4,3))]); Q,_=np.linalg.qr(M)
    if Q[:,0]@v<0: Q[:,0]*=-1
    R=np.column_stack([Q[:,1:],Q[:,0]]).T   # rows: screen basis then v
    if np.linalg.det(R)<0: R[0]*=-1
    return R
if __name__=='__main__':
    poly,mode,seconds,seed=sys.argv[1],sys.argv[2],float(sys.argv[3]),int(sys.argv[4])
    obj=Obj(POLY[poly]()); rng=np.random.default_rng(seed); t0=time.time()
    if mode=='axes': AX=axes600() if poly!='tesseract' else None
    if mode=='hop': base=np.load(sys.argv[5],allow_pickle=False); B1,B2=base['R1'],base['R2']
    while time.time()-t0<seconds:
        if mode=='haar':
            R1=special_ortho_group.rvs(4,random_state=rng); R2=special_ortho_group.rvs(4,random_state=rng)
        elif mode=='axes':
            a,b=AX[rng.integers(len(AX))],AX[rng.integers(len(AX))]
            R1=frame_with_last(a,rng); R2=frame_with_last(b,rng)
            K=skew(rng.normal(size=6))*0.02; R1=expm(K)@R1
        else:
            s=rng.uniform(0.05,0.4); x=rng.normal(size=12); x*=s/np.linalg.norm(x)
            R1=expm(skew(x[:6]))@B1; R2=expm(skew(x[6:]))@B2
        f0=obj.F(R1,R2)
        f,S1,S2=polish(obj,R1,R2,rounds=6,step=0.25,maxfev=4000)
        print(json.dumps(dict(poly=poly,mode=mode,F0=float(f0),F=float(f),trivial=bool(f<1+1e-7))),flush=True)
        if f<1-1e-9: np.savez('CANDIDATE_%s_%d.npz'%(poly,int(time.time())),R1=S1,R2=S2,F=f)
        if not (f<1+1e-7) and f<1.06: np.savez('low_%s_%s_%.8f.npz'%(poly,mode,f),R1=S1,R2=S2,F=f)
