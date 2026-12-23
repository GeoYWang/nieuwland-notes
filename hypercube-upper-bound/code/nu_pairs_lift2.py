"""Staircase-style lift: from the best (d-1)-dimensional passage (R', v'), with the plug facet-on
(u' = R'^T v' = e_k), build R = (1 (+) R') G(0, k+1, theta) so that v = (sin theta, cos theta v'),
with theta about (smallest entry of v')/3 (the "tripling" seen in d = 5, 6), then polish with SLSQP.
Usage: python3 nu_pairs_lift2.py d prev.npz n_starts seed"""
import sys
import numpy as np
from nu_pairs_opt import polish, lam_pairs

d = int(sys.argv[1]); prev = np.load(sys.argv[2]); n = int(sys.argv[3])
rng = np.random.default_rng(int(sys.argv[4]))
Rp, vp = prev["R"], prev["v"]
k = int(np.argmax(np.abs(Rp.T @ vp)))
vmin = np.min(np.abs(vp[np.abs(vp) > 1e-9]))
out = f"best_pairs_d{d}.npz"
import os
best = float(np.load(out)["lam"]) if os.path.exists(out) else 0
for it in range(n):
    th = vmin / 3 * np.exp(rng.normal(0, 0.5))
    R = np.eye(d); R[1:, 1:] = Rp
    G = np.eye(d); c, s = np.cos(th), np.sin(th)
    G[0, 0] = c; G[k + 1, k + 1] = c; G[0, k + 1] = s; G[k + 1, 0] = -s
    R = R @ G
    v = R[:, k + 1].copy()
    sg = np.sign(v); sg[sg == 0] = 1
    R = sg[:, None] * R; v = np.abs(v)
    R = R + rng.normal(0, 1e-4, R.shape)
    lam0 = lam_pairs(R, v)
    lam, Rb, vb = polish(R, v)
    print(f"start={it} theta={th:.5f} init={lam0:.12f} polished={lam:.13f}", flush=True)
    if lam > best:
        best = lam
        np.savez(out, R=Rb, v=vb, lam=lam)
        print(f"d={d} start={it} lambda={lam:.13f}", flush=True)
print("BEST", d, repr(best))
