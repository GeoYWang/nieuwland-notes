"""Start the nu_opt SLSQP search from staircase rotations (Huber-Shultz-Wetzel / Hervay family)
with jittered angles: plug facet-on (u = e_d), hole turned by a product of plane rotations.
Usage: python3 nu_opt_seeded.py d n_starts seed"""
import sys
import numpy as np
from nu_opt import solve, signs, F_exact

def givens(d, i, j, th):
    G = np.eye(d); c, s = np.cos(th), np.sin(th)
    G[i, i] = c; G[j, j] = c; G[i, j] = -s; G[j, i] = s
    return G

d = int(sys.argv[1]); n = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
best = 0
for it in range(n):
    th = [np.arcsin(min(1, np.sqrt(2) / 2 * 3.0 ** (k + 2 - d))) for k in range(d - 1)]
    th = np.array(th) * (1 + 0.3 * rng.standard_normal(d - 1))
    order = list(range(d - 1))
    if rng.random() < 0.5:
        order = order[::-1]
    R = np.eye(d)
    for k in order:
        R = givens(d, k, k + 1, th[k]) @ R
    if rng.random() < 0.5:
        R = R.T
    v = R[:, -1].copy()  # v = R e_d, so u = R^T v = e_d
    lam0 = 1 / F_exact(R, v, signs(d))
    lam, Rb, vb = solve(d, rng, init=(R, v))
    if lam > best:
        best = lam
        np.savez(f"best_seeded_d{d}.npz", R=Rb, v=vb, lam=lam)
        print(f"d={d} start={it} init={lam0:.10f} lambda={lam:.12f}", flush=True)
print("BEST", d, repr(best))
