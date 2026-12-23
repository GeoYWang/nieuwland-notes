"""Seed the d-dimensional search from the best (d-1)-dimensional passage: embed R_{d-1} in O(d),
compose with one plane rotation by a small angle in a plane that involves the new axis, and polish
with SLSQP. Usage: python3 nu_opt_lift.py d best_prev.npz n_starts seed"""
import sys
import numpy as np
from nu_opt import solve, signs, F_exact

d = int(sys.argv[1]); prev = np.load(sys.argv[2]); n = int(sys.argv[3])
rng = np.random.default_rng(int(sys.argv[4]))
Rp, vp = prev["R"], prev["v"]
S = signs(d)
best = 0
for it in range(n):
    # embed: new axis at position 0 or d-1
    R = np.eye(d); v = np.zeros(d)
    if rng.random() < 0.5:
        R[1:, 1:] = Rp; v[1:] = vp; new = 0
    else:
        R[:-1, :-1] = Rp; v[:-1] = vp; new = d - 1
    a, b = new, rng.integers(0, d)
    while b == a:
        b = rng.integers(0, d)
    th = rng.uniform(-0.6, 0.6)
    G = np.eye(d); c, s = np.cos(th), np.sin(th)
    G[a, a] = c; G[b, b] = c; G[a, b] = -s; G[b, a] = s
    choice = rng.integers(0, 4)
    if choice == 0: R = G @ R
    elif choice == 1: R = R @ G
    elif choice == 2: v = G @ v
    else: R = G @ R; v = G @ v
    w = rng.standard_normal(d) * 0.05
    v = v + w; v /= np.linalg.norm(v)
    lam, Rb, vb = solve(d, rng, init=(R, v))
    if lam > best:
        best = lam
        np.savez(f"best_lift_d{d}.npz", R=Rb, v=vb, lam=lam)
        print(f"d={d} start={it} lambda={lam:.12f}", flush=True)
print("BEST", d, repr(best))
