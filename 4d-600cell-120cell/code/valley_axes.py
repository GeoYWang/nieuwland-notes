import sys,numpy as np; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from valley import gradients, margin
from polys4 import POLY
from search_nm import axes600, frame_with_last
name=sys.argv[1]; V=POLY[name](); rng=np.random.default_rng(3)
A=axes600(); V6=POLY['cell600']()
# one representative per axis type: vertex, edge midpoint, face centre, cell centre
reps={'vertex':A[0],'edge':A[120],'face':A[120+720],'cell':A[-1]}
for lab,a in reps.items():
    row=[]
    for d in (1e-1,1e-2,1e-3,1e-4):
        ms=[]
        for t in range(6):
            w=rng.normal(size=4); w-=w@a*a; w/=np.linalg.norm(w)
            v=np.cos(d)*a+np.sin(d)*w
            ms.append(margin(gradients(V,frame_with_last(v,rng))))
        row.append('%.0e: min %.4f'%(d,min(ms)))
    print(name,lab,'axis, tilt',' | '.join(row),flush=True)
