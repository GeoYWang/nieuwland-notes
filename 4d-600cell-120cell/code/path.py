import sys, numpy as np
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from evalF import F_hull, V
from localopt import polish, skew
from scipy.linalg import expm, logm
d=np.load(''+os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','cell600_run2_top50.npz')+'',allow_pickle=False)
for i in (0,1):
    R1,R2=d['R1'][i],d['R2'][i]
    b,S1,S2=polish(R1,R2)
    A=np.real(logm(S1@R1.T)); B=np.real(logm(S2@R2.T))
    print('pose #%d: polished F=%.13f; move size |A|=%.4f |B|=%.4f rad'%(i,b,np.linalg.norm(A)/2**0.5,np.linalg.norm(B)/2**0.5))
    ts=np.linspace(0,1,21); Fs=[F_hull(expm(t*A)@R1,expm(t*B)@R2)[0] for t in ts]
    print('   F along the straight path:', ' '.join('%.5f'%f for f in Fs))
    print('   monotone decreasing:', all(np.diff(Fs)<=1e-12))
    # triviality of final pose: plug shadow vertices vs hole shadow vertices
    P=(V@S1.T)[:,:3]; H=(V@S2.T)[:,:3]
    D=np.linalg.norm(P[:,None,:]-H[None,:,:],axis=2)
    print('   max over plug vertices of distance to nearest hole vertex: %.2e'%D.min(axis=1).max())
    # relation between S1 and S2: is S1 = M S2 g with g a 600-cell symmetry? check S2^T diag S1 ...
    Q=S2.T@S1  # plug = Q applied in hole frame
    print('   Q = R2^T R1 last-row/col deviation from block form: %.2e'%max(abs(Q[3,:3]).max(),abs(Q[:3,3]).max()))
