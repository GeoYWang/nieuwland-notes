"""Part 1: rigorous lower bounds nu(RD) >= c_RD and nu(CO) >= c_CO by exhibiting
exact rational rotations (rational quaternions) and checking strict shadow
containment with Fraction arithmetic.

usage: python3 -I lower.py <path to Hervay CO data.json> <path to Hervay RD data.json>
(the data files are only used as starting poses and for a vertex comparison;
everything is re-checked from scratch)."""
import sys, json, os
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import ConvexHull
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geom import CO, RD, quat_matrix, mat_to_quat, exact_max_scale, c_numeric

out = {}

# --- polarity: facets of CO, scaled to offset 1, give the vertices of the polar body
h = ConvexHull(np.array(CO, float))
normals = set()
for eq in h.equations:
    n = -eq[:3] / eq[3]                      # n.x <= 1
    normals.add(tuple(int(round(2 * x)) for x in n))   # scale by 2
print("polar(CO) * 2 vertices:", sorted(normals))
assert sorted(normals) == sorted(RD), "polar dual mismatch"
h2 = ConvexHull(np.array(RD, float))
normals2 = set()
for eq in h2.equations:
    n = -eq[:3] / eq[3]
    normals2.add(tuple(int(round(2 * x)) for x in n))
assert sorted(normals2) == sorted(CO)
print("CO and RD are polar duals: polar(CO) = RD/2, polar(RD) = CO/2  [checked]")

for name, path, V in [("CO", sys.argv[1], CO), ("RD", sys.argv[2], RD)]:
    d = json.load(open(path))
    hv = sorted(tuple(int(round(x)) for x in v) for v in d["vertices"])
    print(name, "vertex set identical to Hervay data.json:", hv == sorted(V))
    R1 = np.array(d["pose"]["R1"]); R2 = np.array(d["pose"]["R2"]); t = d["pose"]["t"]
    for R in (R1, R2):
        assert np.allclose(R @ R.T, np.eye(3), atol=1e-12) and abs(np.linalg.det(R) - 1) < 1e-12
    c0 = c_numeric(R1, R2, V)
    print(f"{name}: Hervay pose t={t}, numeric max scale with t=0: {c0:.12f}  (claimed nu {d['nu']})")

    # local re-optimisation over two quaternions (8 params, scale-free)
    q1 = mat_to_quat(R1); q2 = mat_to_quat(R2)
    def negc(x):
        A = np.array(quat_matrix(list(x[:4]))); B = np.array(quat_matrix(list(x[4:])))
        return -c_numeric(A, B, V)
    x0 = np.concatenate([q1, q2])
    best = (negc(x0), x0)
    rng = np.random.default_rng(1)
    for trial in range(6):
        xs = best[1] + (rng.normal(size=8) * 1e-3 if trial else 0)
        r = minimize(negc, xs, method="Nelder-Mead",
                     options=dict(xatol=1e-13, fatol=1e-15, maxiter=40000, maxfev=40000))
        if r.fun < best[0]:
            best = (r.fun, r.x)
    print(f"{name}: re-optimised numeric max scale: {-best[0]:.12f}")

    # rationalise: quaternion entries -> fractions with denominator 10^9
    x = best[1]
    qa = [F(int(round(v * 1e9)), 10**9) for v in x[:4]]
    qb = [F(int(round(v * 1e9)), 10**9) for v in x[4:]]
    RA = quat_matrix(qa); RB = quat_matrix(qb)
    # exact orthogonality check
    for R in (RA, RB):
        for i in range(3):
            for j in range(3):
                assert sum(R[i][k] * R[j][k] for k in range(3)) == (1 if i == j else 0)
    cex, nout = exact_max_scale(RA, RB, V)
    # pick a short decimal strictly below cex
    cdec = F(int(cex * 10**8), 10**8)
    if cdec == cex:
        cdec -= F(1, 10**8)
    assert cdec < cex
    # direct verification at c = cdec: every inner vertex strictly inside every outer edge
    from geom import hull2d, shadow
    outer = hull2d(shadow(RB, V)); inner = shadow(RA, V)
    minmargin = None
    for k in range(len(outer)):
        p, q = outer[k], outer[(k + 1) % len(outer)]
        n = (q[1] - p[1], p[0] - q[0]); off = n[0] * p[0] + n[1] * p[1]
        nn = (n[0] ** 2 + n[1] ** 2)
        for a in inner:
            slack = off - cdec * (n[0] * a[0] + n[1] * a[1])
            assert slack > 0
            m = float(slack) / float(nn) ** 0.5
            minmargin = m if minmargin is None else min(minmargin, m)
    print(f"{name}: EXACT: rational pose, outer shadow {nout}-gon, exact sup scale = {float(cex):.12f};"
          f" strict containment verified at c = {cdec} with min Euclidean margin {minmargin:.3e}")
    out[name] = dict(q_inner=[str(v) for v in qa], q_outer=[str(v) for v in qb], translation=[0, 0],
                     exact_sup_scale_float=float(cex), exact_sup_scale=str(cex),
                     certified_c=str(cdec), min_margin=minmargin, outer_gon=nout,
                     convention="inner shadow = xy-projection of c*R(q_inner) v, outer = xy-projection of R(q_outer) v, R(q)=M(q)/|q|^2")

json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "certs", "lower_bounds.json"), "w"), indent=1)
print("wrote certs/lower_bounds.json")
