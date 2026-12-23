"""Standalone check of the two lower-bound certificates in certs/lower_bounds.json
and of the polarity CO* = RD/2. Python standard library only (fractions).

For each solid it rebuilds the exact rotations R(q) = M(q)/|q|^2 from the stored
rational quaternions, checks R R^T = I and det R = 1 exactly, and checks that every
vertex of c * pi(R_inner V) lies strictly inside every edge of the exact convex hull
of pi(R_outer V), at the stored certified c. pi drops the z-coordinate; t = 0.

usage: python3 -I code/check_lower.py [certs/lower_bounds.json]
"""
import json
import os
import sys
from fractions import Fraction as F
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geom import CO, RD, quat_matrix, hull2d, shadow  # noqa: E402


def det3(R):
    return (R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1])
            - R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0])
            + R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0]))


def facet_normals(V):
    """Exact facet normals n of conv(V) (0 in the interior), scaled so n.x <= 1."""
    out = set()
    for a, b, c in combinations(V, 3):
        u = [b[i] - a[i] for i in range(3)]
        w = [c[i] - a[i] for i in range(3)]
        n = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])
        if n == (0, 0, 0):
            continue
        off = sum(n[i] * a[i] for i in range(3))
        if off == 0:
            continue
        vals = [sum(n[i] * v[i] for i in range(3)) for v in V]
        if off > 0 and max(vals) == off:
            out.add(tuple(F(x, off) for x in n))
        elif off < 0 and min(vals) == off:
            out.add(tuple(F(-x, -off) for x in n))
    return sorted(out)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "..", "certs", "lower_bounds.json")
    cert = json.load(open(path))

    half_rd = sorted(tuple(F(x, 2) for x in v) for v in RD)
    half_co = sorted(tuple(F(x, 2) for x in v) for v in CO)
    assert facet_normals(CO) == half_rd, "polar(CO) != RD/2"
    assert facet_normals(RD) == half_co, "polar(RD) != CO/2"
    print("polarity: polar(CO) = RD/2 and polar(RD) = CO/2 (exact)")

    for name, V in (("CO", CO), ("RD", RD)):
        d = cert[name]
        qi = [F(x) for x in d["q_inner"]]
        qo = [F(x) for x in d["q_outer"]]
        c = F(d["certified_c"])
        Ri, Ro = quat_matrix(qi), quat_matrix(qo)
        for R in (Ri, Ro):
            for i in range(3):
                for j in range(3):
                    assert sum(R[i][k] * R[j][k] for k in range(3)) == (1 if i == j else 0)
            assert det3(R) == 1
        outer = hull2d(shadow(Ro, V))
        inner = shadow(Ri, V)
        m = len(outer)
        worst = None
        for k in range(m):
            p, q = outer[k], outer[(k + 1) % m]
            n = (q[1] - p[1], p[0] - q[0])          # outward normal (CCW hull)
            off = n[0] * p[0] + n[1] * p[1]
            for a in inner:
                slack = off - c * (n[0] * a[0] + n[1] * a[1])
                assert slack > 0, (name, k)
                worst = slack if worst is None else min(worst, slack)
        print(f"{name}: rotations exactly in SO(3); {len(inner)} inner shadow points strictly inside "
              f"the {m}-gon outer shadow at c = {c} = {float(c):.8f}  =>  nu({name}) >= {c}")
    print("RESULT PASS")


if __name__ == "__main__":
    main()
