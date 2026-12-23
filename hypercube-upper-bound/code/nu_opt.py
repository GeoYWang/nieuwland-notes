"""Numerical lower estimates of the Nieuwland number nu(d) of the d-cube.

Exact reformulation (see REPORT.md, Section 3): with C = [-1,1]^d,
    nu(d) = sup over R in O(d), v in S^{d-1} of 1 / F(R, v),
    F(R, v) = max over s in {+-1}^d of min over t in R of ||R s + t v||_inf.
(R = R2^T R1 is the relative rotation, v = R2^T e_d the passage direction seen from the hole.)

We minimise F with SLSQP over (R, v, t_s, mu) with constraints |R s + t_s v|_i <= mu,
R^T R = I, |v| = 1, from many random starts, then re-evaluate F exactly.
Usage: python3 nu_opt.py d n_starts seed
"""
import sys, itertools
import numpy as np
from scipy.optimize import minimize


def signs(d):
    S = np.array([s for s in itertools.product([1.0, -1.0], repeat=d) if s[0] > 0])
    return S  # one of each pair +-s


def min_t_inf(a, v):
    """min over t of max_i |a_i + t v_i| (exact, by checking all breakpoints)."""
    ts = [0.0]
    d = len(a)
    for i in range(d):
        for j in range(i + 1, d):
            for sg in (1.0, -1.0):
                den = v[i] - sg * v[j]
                if abs(den) > 1e-15:
                    ts.append(-(a[i] - sg * a[j]) / den)
        if abs(v[i]) > 1e-15:
            ts.append(-a[i] / v[i])
    ts = np.array(ts)
    vals = np.max(np.abs(a[None, :] + ts[:, None] * v[None, :]), axis=1)
    k = np.argmin(vals)
    return vals[k], ts[k]


def F_exact(R, v, S):
    best = 0.0
    for s in S:
        val, _ = min_t_inf(R @ s, v)
        best = max(best, val)
    return best


def solve(d, rng, init=None):
    S = signs(d)
    m = len(S)
    nR = d * d
    nz = nR + d + m + 1

    def unpack(z):
        R = z[:nR].reshape(d, d)
        v = z[nR:nR + d]
        t = z[nR + d:nR + d + m]
        mu = z[-1]
        return R, v, t, mu

    def ineq(z):
        R, v, t, mu = unpack(z)
        X = S @ R.T + t[:, None] * v[None, :]  # m x d
        return np.concatenate([(mu - X).ravel(), (mu + X).ravel()])

    def ineq_jac(z):
        R, v, t, mu = unpack(z)
        J = np.zeros((2 * m * d, nz))
        r = 0
        for sign in (-1.0, 1.0):
            for k in range(m):
                for i in range(d):
                    J[r, i * d:(i + 1) * d] = sign * S[k]
                    J[r, nR + i] = sign * t[k]
                    J[r, nR + d + k] = sign * v[i]
                    J[r, -1] = 1.0
                    r += 1
        return J

    iu = np.triu_indices(d)

    def eq(z):
        R, v, t, mu = unpack(z)
        G = R.T @ R - np.eye(d)
        return np.concatenate([G[iu], [v @ v - 1.0]])

    def eq_jac(z):
        R, v, t, mu = unpack(z)
        J = np.zeros((len(iu[0]) + 1, nz))
        for r, (a, b) in enumerate(zip(*iu)):
            # G_ab = sum_k R_ka R_kb
            for k in range(d):
                J[r, k * d + a] += R[k, b]
                J[r, k * d + b] += R[k, a]
        J[-1, nR:nR + d] = 2 * v
        return J

    if init is None:
        Q, _ = np.linalg.qr(rng.standard_normal((d, d)))
        v = rng.standard_normal(d); v /= np.linalg.norm(v)
    else:
        Q, v = init
    ts = np.array([min_t_inf(Q @ s, v)[1] for s in S])
    mu0 = F_exact(Q, v, S)
    z0 = np.concatenate([Q.ravel(), v, ts, [mu0]])
    res = minimize(lambda z: z[-1], z0, jac=lambda z: np.eye(nz)[-1], method="SLSQP",
                   constraints=[{"type": "ineq", "fun": ineq, "jac": ineq_jac},
                                {"type": "eq", "fun": eq, "jac": eq_jac}],
                   options={"maxiter": 2000, "ftol": 1e-15})
    R, v, t, mu = unpack(res.x)
    # re-orthonormalise and evaluate exactly
    U, _, Vt = np.linalg.svd(R)
    R = U @ Vt
    v = v / np.linalg.norm(v)
    F = F_exact(R, v, S)
    return 1.0 / F, R, v


if __name__ == "__main__":
    d = int(sys.argv[1]); n = int(sys.argv[2]); seed = int(sys.argv[3])
    rng = np.random.default_rng(seed)
    best = (0, None, None)
    for it in range(n):
        try:
            lam, R, v = solve(d, rng)
        except Exception as e:  # noqa
            continue
        if lam > best[0]:
            best = (lam, R, v)
            print(f"d={d} start={it} lambda={lam:.12f}", flush=True)
    lam, R, v = best
    np.savez(f"best_d{d}_seed{seed}.npz", R=R, v=v, lam=lam)
    print("BEST", d, repr(lam))
    print("v=", np.array2string(v, precision=6))
    print("R=", np.array2string(R, precision=6))
