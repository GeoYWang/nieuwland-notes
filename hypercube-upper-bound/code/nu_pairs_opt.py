"""Optimise the exact pair formula (REPORT.md, Prop. 2) with SLSQP, which costs O(d^3) per
evaluation instead of 2^d, and lift solutions from dimension d-1 to d.
   lambda(R, v) = 1 / max_{i<j} ||v_j g_i - v_i g_j||_1 / (v_i + v_j),  v >= 0,  g_i = row i of R.
Usage: python3 nu_pairs_opt.py d prev.npz n_starts seed"""
import sys, itertools
import numpy as np
from scipy.optimize import minimize

def lam_pairs(R, v):
    worst = 0.0
    for i, j in itertools.combinations(range(len(v)), 2):
        den = abs(v[i]) + abs(v[j])
        if den > 1e-14:
            worst = max(worst, np.abs((v[j] * R[i] - v[i] * R[j]) / den).sum())
    return 1 / worst

def polish(R0, v0):
    d = len(v0)
    P = list(itertools.combinations(range(d), 2)); m = len(P)
    nR = d * d; nE = m * d; nz = nR + d + nE + 1
    sl_R, sl_v, sl_E = slice(0, nR), slice(nR, nR + d), slice(nR + d, nR + d + nE)
    def X(z):
        R = z[sl_R].reshape(d, d); v = z[sl_v]
        return np.array([v[j] * R[i] - v[i] * R[j] for i, j in P])  # m x d
    def ineq(z):
        E = z[sl_E].reshape(m, d); mu = z[-1]; v = z[sl_v]; Xz = X(z)
        tot = np.array([mu * (v[i] + v[j]) for i, j in P]) - E.sum(1)
        return np.concatenate([(E - Xz).ravel(), (E + Xz).ravel(), tot])
    def ineq_jac(z):
        R = z[sl_R].reshape(d, d); v = z[sl_v]; mu = z[-1]
        J = np.zeros((2 * m * d + m, nz)); r = 0
        for sg in (-1.0, 1.0):
            for p, (i, j) in enumerate(P):
                for k in range(d):
                    # E_pk + sg*(v_j R_ik - v_i R_jk)
                    J[r, nR + d + p * d + k] = 1.0
                    J[r, i * d + k] += sg * v[j]; J[r, j * d + k] += -sg * v[i]
                    J[r, nR + j] += sg * R[i, k]; J[r, nR + i] += -sg * R[j, k]
                    r += 1
        for p, (i, j) in enumerate(P):
            J[r, nR + d + p * d: nR + d + (p + 1) * d] = -1.0
            J[r, nR + i] = mu; J[r, nR + j] = mu; J[r, -1] = v[i] + v[j]; r += 1
        return J
    iu = np.triu_indices(d)
    def eq(z):
        R = z[sl_R].reshape(d, d); v = z[sl_v]
        return np.concatenate([(R.T @ R - np.eye(d))[iu], [v @ v - 1]])
    def eq_jac(z):
        R = z[sl_R].reshape(d, d); v = z[sl_v]
        J = np.zeros((len(iu[0]) + 1, nz))
        for r, (a, b) in enumerate(zip(*iu)):
            for k in range(d):
                J[r, k * d + a] += R[k, b]; J[r, k * d + b] += R[k, a]
        J[-1, sl_v] = 2 * v
        return J
    Xz0 = np.array([v0[j] * R0[i] - v0[i] * R0[j] for i, j in P])
    E0 = np.abs(Xz0) + 1e-9
    mu0 = 1 / lam_pairs(R0, v0) + 1e-9
    z0 = np.concatenate([R0.ravel(), v0, E0.ravel(), [mu0]])
    bounds = [(None, None)] * nR + [(0, 1)] * d + [(0, None)] * nE + [(0, None)]
    res = minimize(lambda z: z[-1], z0, jac=lambda z: np.eye(nz)[-1], method="SLSQP",
                   bounds=bounds,
                   constraints=[{"type": "ineq", "fun": ineq, "jac": ineq_jac},
                                {"type": "eq", "fun": eq, "jac": eq_jac}],
                   options={"maxiter": 3000, "ftol": 1e-16})
    R = res.x[sl_R].reshape(d, d); U, _, Vt = np.linalg.svd(R); R = U @ Vt
    v = np.abs(res.x[sl_v]); v /= np.linalg.norm(v)
    return lam_pairs(R, v), R, v

if __name__ == "__main__":
    d = int(sys.argv[1]); prev = np.load(sys.argv[2]); n = int(sys.argv[3])
    rng = np.random.default_rng(int(sys.argv[4]))
    Rp, vp = prev["R"], prev["v"]
    if len(vp) == d:   # polish in place first
        s = np.sign(vp); s[s == 0] = 1
        print("start", lam_pairs(Rp, vp), "polished", polish(s[:, None] * Rp, np.abs(vp))[0], flush=True)
    import os
    out = f"best_pairs_d{d}{sys.argv[5] if len(sys.argv) > 5 else ''}.npz"
    best = float(np.load(out)["lam"]) if os.path.exists(out) else 0
    for it in range(n):
        R = np.eye(d); v = np.zeros(d)
        if len(vp) == d:
            R, v = Rp.copy(), vp.copy()
        elif rng.random() < 0.5:
            R[1:, 1:] = Rp; v[1:] = vp; new = 0
        else:
            R[:-1, :-1] = Rp; v[:-1] = vp; new = d - 1
        th = rng.uniform(-0.7, 0.7)
        a, b = rng.choice(d, 2, replace=False)
        G = np.eye(d); c, s_ = np.cos(th), np.sin(th)
        G[a, a] = c; G[b, b] = c; G[a, b] = -s_; G[b, a] = s_
        k = rng.integers(0, 3)
        R = G @ R if k == 0 else (R @ G if k == 1 else G @ R @ G.T)
        v = np.abs(v + rng.uniform(0, 0.1, d)); v /= np.linalg.norm(v)
        sg = np.ones(d)
        try:
            lam, Rb, vb = polish(R, v)
        except Exception:
            continue
        if lam > best:
            best = lam
            np.savez(out, R=Rb, v=vb, lam=lam)
            print(f"d={d} start={it} lambda={lam:.13f}", flush=True)
    print("BEST", d, repr(best))
