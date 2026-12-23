"""Shared geometry: our own construction of the cuboctahedron (CO) and the
rhombic dodecahedron (RD), quaternion rotations, shadows, and the exact
(Fraction) passage check.  Nothing here reads third-party code."""
from fractions import Fraction as F
from itertools import permutations, product
import numpy as np


def signed_perms(base):
    out = set()
    for p in permutations(base):
        for s in product([1, -1], repeat=3):
            out.add(tuple(a * b for a, b in zip(p, s)))
    return sorted(out)


CO = signed_perms((1, 1, 0))                      # 12 vertices
RD = signed_perms((1, 1, 1)) + signed_perms((2, 0, 0))   # 8 + 6 = 14 vertices
assert len(CO) == 12 and len(RD) == 14


def quat_matrix(q):
    """Rotation matrix of quaternion q=(a,b,c,d) (any nonzero scale), exact if
    entries are Fractions/ints: R = M(q)/|q|^2."""
    a, b, c, d = q
    n = a * a + b * b + c * c + d * d
    M = [[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
         [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
         [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]]
    return [[M[i][j] / n for j in range(3)] for i in range(3)]


def mat_to_quat(R):
    R = np.asarray(R, float)
    tr = np.trace(R)
    if tr > 0:
        S = np.sqrt(tr + 1.0) * 2
        q = [0.25 * S, (R[2, 1] - R[1, 2]) / S, (R[0, 2] - R[2, 0]) / S, (R[1, 0] - R[0, 1]) / S]
    else:
        i = int(np.argmax(np.diag(R)))
        if i == 0:
            S = np.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2]) * 2
            q = [(R[2, 1] - R[1, 2]) / S, 0.25 * S, (R[0, 1] + R[1, 0]) / S, (R[0, 2] + R[2, 0]) / S]
        elif i == 1:
            S = np.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2]) * 2
            q = [(R[0, 2] - R[2, 0]) / S, (R[0, 1] + R[1, 0]) / S, 0.25 * S, (R[1, 2] + R[2, 1]) / S]
        else:
            S = np.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1]) * 2
            q = [(R[1, 0] - R[0, 1]) / S, (R[0, 2] + R[2, 0]) / S, (R[1, 2] + R[2, 1]) / S, 0.25 * S]
    return np.array(q)


def hull2d(pts):
    """Convex hull (counter-clockwise, no collinear points), exact for Fractions."""
    pts = sorted(set(pts))
    if len(pts) <= 2:
        return pts
    def cross(o, a, b):
        return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])
    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def shadow(R, V):
    """xy-projection of R v for v in V (exact if R exact)."""
    return [(sum(R[0][k]*v[k] for k in range(3)), sum(R[1][k]*v[k] for k in range(3))) for v in V]


def exact_max_scale(R1, R2, V, t=(0, 0)):
    """For exact rotations R1,R2 and translation t: the largest c such that
    c*shadow(R1 V) + t lies in the closed outer polygon hull(shadow(R2 V)), i.e.
    min over outer edges of (offset - n.t)/h_inner(n).  Every c strictly below the
    returned value gives strict containment in the interior (the inner shadow
    contains 0 in its interior, so h_inner(n) > 0).  Returns (cmax, details)."""
    outer = hull2d(shadow(R2, V))
    inner = shadow(R1, V)
    best = None
    m = len(outer)
    for k in range(m):
        p, q = outer[k], outer[(k + 1) % m]
        n = (q[1] - p[1], p[0] - q[0])            # outward normal for CCW polygon
        off = n[0]*p[0] + n[1]*p[1]
        hin = max(n[0]*a[0] + n[1]*a[1] for a in inner)
        assert hin > 0
        val = (off - (n[0]*t[0] + n[1]*t[1])) / hin
        if best is None or val < best:
            best = val
    return best, len(outer)


def c_numeric(R1, R2, V):
    """float version of exact_max_scale with t=0."""
    V = np.asarray(V, float)
    B = (np.asarray(R2) @ V.T)[:2].T
    A = (np.asarray(R1) @ V.T)[:2].T
    from scipy.spatial import ConvexHull
    h = ConvexHull(B)
    best = np.inf
    for eq in h.equations:                         # n.x + off <= 0
        n, off = eq[:2], -eq[2]
        best = min(best, off / np.max(A @ n))
    return best
