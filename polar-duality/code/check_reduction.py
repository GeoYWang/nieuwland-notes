"""Numerical sanity check of the symmetry reduction (Lemma 4): random (d,Q) are mapped
into the domain D and the numeric max scale c(pose) is unchanged."""
import sys, os, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geom import CO, quat_matrix, mat_to_quat, c_numeric
V = np.array(CO, float)
def cpose(d, Q):
    d = d / np.linalg.norm(d)
    x = np.cross([0.3, 1, 0.2], d); x /= np.linalg.norm(x); y = np.cross(d, x)
    R2 = np.array([x, y, d])
    return c_numeric(R2 @ Q, R2, V)
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return np.array([a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2, a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2])
G = []
for i in range(4):
    e = np.zeros(4); e[i] = 1; G += [e, -e]
for s in itertools.product([1, -1], repeat=4):
    G.append(np.array(s) / 2)
for i, j in itertools.combinations(range(4), 2):
    for si in (1, -1):
        for sj in (1, -1):
            e = np.zeros(4); e[i] = si; e[j] = sj; G.append(e / np.sqrt(2))
assert len(G) == 48
SP = [np.array(m) * np.array(s)[:, None] for m in itertools.permutations(np.eye(3)) for s in itertools.product([1, -1], repeat=3)]
rng = np.random.default_rng(5); worst = 0
for trial in range(2000):
    d = rng.normal(size=3); q = rng.normal(size=4); Q = np.array(quat_matrix(list(q)))
    c1 = cpose(d, Q)
    # reduce d: signed permutation S (det +-1) with S d sorted; if det S = -1 use -S (proper) and d -> -d
    for S in SP:
        e = S @ d
        if 0 <= e[1] <= e[0] <= e[2]:
            break
    if np.linalg.det(S) < 0:
        S = -S            # proper; S d = -e, and projection along -e equals along e
    Q2 = S @ Q
    q2 = mat_to_quat(Q2)
    best = max(G, key=lambda g: abs(qmul(q2, g)[0])); q3 = qmul(q2, best); q3 = q3 / q3[0]
    x, y, z = q3[1:]
    assert max(abs(x), abs(y), abs(z)) <= np.sqrt(2) - 1 + 1e-12 and abs(x)+abs(y)+abs(z) <= 1 + 1e-12
    Q3 = np.array(quat_matrix(list(q3)))
    c2 = cpose(e, Q3)
    worst = max(worst, abs(c1 - c2))
print("2000 random poses reduced into D; max |c(pose) - c(reduced pose)| =", worst)
