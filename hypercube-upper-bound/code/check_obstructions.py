"""Numerical checks of the statements in REPORT.md, Section 6 (why averaging stops at 1 + Theta(1/d)).
(a) The configuration u = e_d, R = 45-degree turn in the plane of the last two axes: the exact
    lambda is 1, but every corner test w = proj(R1 s) gives the ratio (d-2+sqrt2)/(d-1).
(b) The extremal configuration of the classical bounds (plug facet-on, hole along the main diagonal):
    best lambda found by local search over the remaining freedom (R with R e_d = v_diag)."""
import itertools
import numpy as np
from scipy.optimize import minimize
from nu_opt import signs, F_exact
from pair_formula_check import lam_pairs

print("(a) sign-test obstruction")
for d in range(3, 9):
    R = np.eye(d); c = s = 1 / np.sqrt(2)
    R[d-2, d-2] = c; R[d-1, d-1] = c; R[d-2, d-1] = -s; R[d-1, d-2] = s
    v = R[:, -1].copy()          # u = R^T v = e_d (plug facet-on)
    lam = lam_pairs(R, v)
    E = np.eye(d); E[-1, -1] = 0
    ratios = []
    for sv in itertools.product([1.0, -1.0], repeat=d):
        sv = np.array(sv)
        lhs = np.abs(sv - sv[-1] * np.eye(d)[-1]).sum()     # ||P_u s||_1 = d-1
        rhs = np.abs(R @ E @ sv).sum() if False else np.abs((np.eye(d) - np.outer(v, v)) @ R @ sv).sum()
        ratios.append(rhs / lhs)
    print(f"  d={d}: exact lambda={lam:.6f}, corner-test ratios in [{min(ratios):.6f}, {max(ratios):.6f}],"
          f" (d-2+sqrt2)/(d-1)={(d-2+np.sqrt(2))/(d-1):.6f}, sqrt(d/(d-1))={np.sqrt(d/(d-1)):.6f}")

print("(b) plug facet-on, hole along the diagonal")
rng = np.random.default_rng(0)
for d in range(3, 8):
    v = np.ones(d) / np.sqrt(d)
    # orthonormal basis B of v-perp; R = [B Q | v] with Q in O(d-1) free (R e_d = v)
    M = np.linalg.qr(np.column_stack([v, rng.standard_normal((d, d - 1))]))[0]
    B = M[:, 1:]
    def neg_lam(x):
        K = np.zeros((d - 1, d - 1)); K[np.triu_indices(d - 1, 1)] = x; K = K - K.T
        from scipy.linalg import expm
        Q = expm(K)
        R = np.column_stack([B @ Q, v])
        return -lam_pairs(R, v)
    best = 0
    for _ in range(60):
        x0 = rng.standard_normal((d - 1) * (d - 2) // 2) * 2
        r = minimize(neg_lam, x0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-10, "fatol": 1e-12})
        best = max(best, -r.fun)
    print(f"  d={d}: best lambda found = {best:.6f}   (classical bounds allow up to {np.sqrt(d/(d-1)):.6f})")
