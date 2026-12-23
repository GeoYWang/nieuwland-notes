"""Exact (Fraction) verification of a branch-and-bound certificate written by bb.py.
Independent of bb.py's float bound formulas: here g is expanded as an exact
polynomial in the box offsets with a small generic polynomial class.

Checks:
 (1) the leaf + pruned paths form a complete binary subdivision tree of the root box
     [0,1] x [0,1] x [-r,r]^3  (every internal node has both children, consistent split
     dimension, no leaf is a prefix of another)  => the boxes cover the root box;
 (2) pruned 'T' boxes lie in {t > s}; pruned 'Q' boxes lie in {|x|+|y|+|z| > 1};
 (3) every leaf (k, i): for all 12 vertices v_j, the exact lower bound of
        g_ij = c*·<M(q)v_i, d x k> - |q|^2 <v_j, d x k>
     over the box is > 0  (d=(s,t,1), q=(1,x,y,z)).

usage: python3 verify.py <leaves file> [worker_index nworkers]
"""
import sys, os
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geom import CO

NVAR = 5   # S, T, X, Y, Z offsets


class Poly:
    __slots__ = ("t",)
    def __init__(self, t=None):
        self.t = t or {}
    @staticmethod
    def const(c):
        return Poly({(0,) * NVAR: F(c)}) if c != 0 else Poly()
    @staticmethod
    def affine(c0, var):
        e = [0] * NVAR; e[var] = 1
        p = {(0,) * NVAR: F(c0)} if c0 != 0 else {}
        p[tuple(e)] = F(1)
        return Poly(p)
    def __add__(self, o):
        r = dict(self.t)
        for k, v in o.t.items():
            r[k] = r.get(k, 0) + v
        return Poly({k: v for k, v in r.items() if v != 0})
    def __neg__(self):
        return Poly({k: -v for k, v in self.t.items()})
    def __sub__(self, o):
        return self + (-o)
    def __mul__(self, o):
        if not isinstance(o, Poly):
            o = F(o)
            return Poly({k: v * o for k, v in self.t.items()}) if o != 0 else Poly()
        r = {}
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                k = tuple(a + b for a, b in zip(k1, k2))
                r[k] = r.get(k, 0) + v1 * v2
        return Poly({k: v for k, v in r.items() if v != 0})
    __rmul__ = __mul__
    def lower_bound(self, h):
        """rigorous lower bound over |offset_m| <= h_m"""
        lb = F(0)
        for e, c in self.t.items():
            if not any(e):
                lb += c
                continue
            m = F(1)
            for hm, em in zip(h, e):
                if em:
                    m *= hm ** em
            if all(em % 2 == 0 for em in e):
                lb += min(F(0), c * m)        # monomial in [0, m]
            else:
                lb -= abs(c) * m              # monomial in [-m, m]
        return lb


def cross(a, b):
    return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]


def box_from_path(path, r):
    c = [F(1, 2), F(1, 2), F(0), F(0), F(0)]
    h = [F(1, 2), F(1, 2), r, r, r]
    for ch in path:
        code = ord(ch) - 48
        d, side = code // 2, code % 2
        h[d] /= 2
        c[d] += h[d] if side else -h[d]
    return c, h


def check_leaf(path, kint, i, cstar, kscale, r):
    c, h = box_from_path(path, r)
    k = [F(v, kscale) for v in kint]
    s = Poly.affine(c[0], 0); t = Poly.affine(c[1], 1)
    a = Poly.const(1); b = Poly.affine(c[2], 2); cc = Poly.affine(c[3], 3); dd = Poly.affine(c[4], 4)
    M = [[a*a + b*b - cc*cc - dd*dd, (b*cc - a*dd) * 2, (b*dd + a*cc) * 2],
         [(b*cc + a*dd) * 2, a*a - b*b + cc*cc - dd*dd, (cc*dd - a*b) * 2],
         [(b*dd - a*cc) * 2, (cc*dd + a*b) * 2, a*a - b*b - cc*cc + dd*dd]]
    N = a*a + b*b + cc*cc + dd*dd
    d = [s, t, Poly.const(1)]
    # w = d x k  (polynomial vector, linear in s,t)
    w = [d[1]*k[2] - d[2]*k[1], d[2]*k[0] - d[0]*k[2], d[0]*k[1] - d[1]*k[0]]
    vi = CO[i]
    Mv = [M[m][0]*vi[0] + M[m][1]*vi[1] + M[m][2]*vi[2] for m in range(3)]
    inner = (Mv[0]*w[0] + Mv[1]*w[1] + Mv[2]*w[2]) * cstar
    worst = None
    for vj in CO:
        outer = w[0]*vj[0] + w[1]*vj[1] + w[2]*vj[2]
        g = inner - N * outer
        lb = g.lower_bound(h)
        if lb <= 0:
            return False, lb
        worst = lb if worst is None else min(worst, lb)
    return True, worst


def check_tree(paths):
    """paths: list of leaf/pruned path strings. Returns True if they form a complete
    binary subdivision tree."""
    node_dim = {}
    sides = {}
    leafset = set(paths)
    if len(leafset) != len(paths):
        return False, "duplicate path"
    for p in paths:
        for L in range(len(p)):
            pre = p[:L]
            code = ord(p[L]) - 48
            d, side = code // 2, code % 2
            if not (0 <= d < NVAR):
                return False, "bad char"
            if node_dim.setdefault(pre, d) != d:
                return False, f"inconsistent split at {pre!r}"
            sides.setdefault(pre, set()).add(side)
            if pre in leafset:
                return False, f"leaf {pre!r} is also internal"
    for pre, ss in sides.items():
        if ss != {0, 1}:
            return False, f"node {pre!r} missing a child"
    if not paths:
        return False, "empty"
    if "" in leafset and len(paths) > 1:
        return False, "root leaf"
    return True, f"{len(node_dim)} internal nodes"


def main():
    fn = sys.argv[1]
    wi, nw = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, 1)
    import gzip
    lines = (gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)).read().split("\n")
    hdr = lines[0].split()
    cn, cd = map(int, hdr[2].split("/")); kscale = int(hdr[4]); rn, rd = map(int, hdr[6].split("/"))
    cstar = F(cn, cd); r = F(rn, rd)
    assert (r + 1) ** 2 > 2, "r must exceed sqrt(2)-1"
    leaves, pruned = [], []
    for ln in lines[1:]:
        if not ln:
            continue
        f = ln.split()
        if f[0] == "L":
            leaves.append((f[1], [int(f[2]), int(f[3]), int(f[4])], int(f[5])))
        elif f[0] == "P":
            pruned.append((f[1], f[2]))
    print(f"c* = {cstar}, r = {r}, leaves {len(leaves)}, pruned {len(pruned)}", flush=True)
    if wi == 0:
        ok, msg = check_tree([p for p, *_ in leaves] + [p for p, _ in pruned])
        print("tree complete:", ok, msg, flush=True)
        if not ok:
            sys.exit(1)
        for p, why in pruned:
            c, h = box_from_path(p, r)
            if why == "T":
                assert c[1] - h[1] > c[0] + h[0], p
            else:
                assert sum(max(F(0), abs(c[m]) - h[m]) for m in (2, 3, 4)) > 1, p
        print("pruned boxes OK", flush=True)
    bad = 0
    minlb = None
    for n, (p, k, i) in enumerate(leaves):
        if n % nw != wi:
            continue
        ok, lb = check_leaf(p, k, i, cstar, kscale, r)
        if not ok:
            bad += 1
            print("FAILED leaf", p, k, i, float(lb), flush=True)
        if n % (20000 * nw) == wi:
            print(f"  worker {wi}: {n}/{len(leaves)}", flush=True)
    print(f"worker {wi}/{nw}: leaves checked, failures = {bad}", flush=True)
    print("RESULT", "PASS" if bad == 0 else "FAIL", flush=True)


if __name__ == "__main__":
    main()
