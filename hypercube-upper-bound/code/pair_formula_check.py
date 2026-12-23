"""Check the exact finite formula (REPORT.md, Prop. 2):
   lambda(R, v) = 1 / max_{i<j} || v_j g_i - v_i g_j ||_1 / (|v_i| + |v_j|),  g_i = R^T e_i,
against the vertex formula 1 / F(R, v) used by nu_opt.py, on random and optimised configurations."""
import glob, itertools
import numpy as np
from nu_opt import signs, F_exact

def lam_pairs(R, v):
    d = len(v); worst = 0.0
    for i, j in itertools.combinations(range(d), 2):
        den = abs(v[i]) + abs(v[j])
        if den < 1e-14:
            continue
        x = (v[j] * R[i] - v[i] * R[j]) / den   # R^T(v_j e_i - v_i e_j) / den ; R[i] = R^T e_i
        worst = max(worst, np.abs(x).sum())
    return 1 / worst

if __name__ == "__main__":
    rng = np.random.default_rng(0)
    maxdiff = 0
    for d in (3, 4, 5, 6):
        S = signs(d)
        for _ in range(200):
            R, _ = np.linalg.qr(rng.standard_normal((d, d)))
            v = rng.standard_normal(d); v /= np.linalg.norm(v)
            maxdiff = max(maxdiff, abs(lam_pairs(R, v) - 1 / F_exact(R, v, S)))
    print("random configs, d=3..6, max |pair - vertex| =", maxdiff)
    for f in sorted(glob.glob("best_*.npz")):
        z = np.load(f); R, v = z["R"], z["v"]; d = len(v)
        print(f, "d=%d" % d, "vertex %.12f" % (1 / F_exact(R, v, signs(d))), "pairs %.12f" % lam_pairs(R, v))
