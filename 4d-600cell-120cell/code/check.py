import sys, json, numpy as np
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from evalF import F_hull, gauge_lp, V
d=np.load(''+os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','cell600_run2_top50.npz')+'',allow_pickle=False)
hop=json.loads(open(sys.argv[1]).readline())
R1h,R2h=np.array(hop['R1']),np.array(hop['R2'])
for name,(A,B) in {'R':(R1h,R2h),'R^T':(R1h.T,R2h.T)}.items():
    print('hop pose (reported %.13f), convention %s: F=%.13f'%(hop['F_after'],name,F_hull(A,B)[0]))
for i in range(4):
    R1,R2=d['R1'][i],d['R2'][i]
    print('npz #%d reported %.10f | orth err %.1e %.1e | det %.6f %.6f'%(i,d['F'][i],np.abs(R1@R1.T-np.eye(4)).max(),np.abs(R2@R2.T-np.eye(4)).max(),np.linalg.det(R1),np.linalg.det(R2)))
    for name,(A,B) in {'R':(R1,R2),'R^T':(R1.T,R2.T)}.items():
        F,P,H=F_hull(A,B); print('   conv %s: F=%.12f'%(name,F))
