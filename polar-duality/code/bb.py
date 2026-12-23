"""Part 2: branch and bound showing that c*·CO does NOT pass through CO.

Pose space (see NOTE.md, Lemmas 1-4):
  outer projection direction d = (s, t, 1),   0 <= t <= s <= 1        (O_h reduction)
  inner rotation Q = R(q), q = (1, x, y, z),  |x|,|y|,|z| <= sqrt2-1, |x|+|y|+|z| <= 1
Exclusion certificate for a box: a constant vector k and a vertex index i such that,
with w = d x k (automatically orthogonal to d),
   g_ij := c*·<M(q) v_i, w> - |q|^2 <v_j, w>  >= 0   on the whole box, for all 12 j,
where M(q) = |q|^2 R(q).  Then c*·h_{QP}(w) >= h_P(w), so c*·shadow(QP) is not inside the
interior of shadow(P) (Lemma 2), and translations do not help (Lemma 1).

g is a polynomial of degree <= 3 in the box offsets; we bound it below by its Taylor
expansion at the box centre (exact expansion, |monomial| <= product of half-widths).
This float search only PROPOSES certificates; verify.py re-checks every leaf exactly.

usage: python3 bb.py <cstar_num> <cstar_den> <outprefix> [nworkers] [maxboxes]
"""
import sys, os, time, json
import numpy as np
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geom import CO

V = np.array(CO, float)                     # 12 x 3
NV = len(V)
EDGE_DIRS = np.array([(0, 1, 1), (0, 1, -1), (1, 0, 1), (1, 0, -1), (1, 1, 0), (1, -1, 0)], float)
R_NUM, R_DEN = 1697, 4096                   # r = 0.41430664... >= sqrt(2)-1 = 0.41421356...
assert (F(R_NUM, R_DEN) + 1) ** 2 > 2      # r + 1 > sqrt 2  <=>  r > sqrt2 - 1
KSCALE = 2 ** 24                            # k is stored as integers / KSCALE


def mraw(q):
    a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
                     [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]], float)


# T[a,b] (3x3 matrices) with Mraw(q) = sum_ab q_a q_b T[a,b], T symmetric in (a,b)
E4 = np.eye(4)
T = np.zeros((4, 4, 3, 3))
for a in range(4):
    T[a, a] = mraw(E4[a])
for a in range(4):
    for b in range(a + 1, 4):
        T[a, b] = T[b, a] = (mraw(E4[a] + E4[b]) - T[a, a] - T[b, b]) / 2
TV = np.einsum('abmk,vk->abvm', T, V)        # (4,4,12,3): T[a,b] v
HP = 2 * TV[1:, 1:]                          # Hessian of Mraw(q)v wrt (x,y,z): (3,3,12,3)


def bounds(C, H, K, I, cstar):
    """C,H: (n,5) centres/half-widths (s,t,x,y,z); K: (n,3) k vectors; I: (n,) vertex idx.
    Returns LB (n,12) lower bounds of g_ij over the box, and per-dim contributions (n,12,5)."""
    n = len(C)
    s0, t0 = C[:, 0], C[:, 1]
    q0 = np.stack([np.ones(n), C[:, 2], C[:, 3], C[:, 4]], 1)        # (n,4)
    TVi = TV[:, :, I, :]                                              # (4,4,n,3)
    Pc = np.einsum('na,nb,abnm->nm', q0, q0, TVi)                     # (n,3)
    dP = 2 * np.einsum('nb,abnm->nam', q0, TVi[1:, :])                # (n,3,3)  [a in xyz]
    HPi = np.transpose(HP[:, :, I, :], (2, 0, 1, 3))                  # (n,3,3,3)
    Nc = 1 + (C[:, 2:5] ** 2).sum(1)
    dN = 2 * C[:, 2:5]                                                # (n,3)
    kP = np.cross(K[:, None, :], Pc[:, None, :])[:, 0]                # (n,3)
    kdP = np.cross(K[:, None, :], dP)                                 # (n,3,3)
    kHP = np.cross(K[:, None, None, :], HPi)                          # (n,3,3,3)
    kv = np.cross(K[:, None, :], V[None, :, :])                       # (n,12,3)
    # K-vector pieces for all j
    Kc = cstar * kP[:, None, :] - Nc[:, None, None] * kv              # (n,12,3)
    dK = cstar * kdP[:, None, :, :] - dN[:, None, :, None] * kv[:, :, None, :]   # (n,12,3a,3m)
    eye = np.eye(3)
    HK = cstar * kHP[:, None] - 2 * eye[None, None, :, :, None] * kv[:, :, None, None, :]  # (n,12,3,3,3m)
    D = np.stack([s0, t0, np.ones(n)], 1)                             # (n,3)
    const = np.einsum('njm,nm->nj', Kc, D)
    linS = Kc[:, :, 0]; linT = Kc[:, :, 1]
    lin = np.einsum('njam,nm->nja', dK, D)                            # (n,12,3)
    bS = dK[:, :, :, 0]; bT = dK[:, :, :, 1]                           # (n,12,3)
    HD = np.einsum('njabm,nm->njab', HK, D)                           # (n,12,3,3)
    hs, ht, hq = H[:, 0], H[:, 1], H[:, 2:5]
    hh = hq[:, :, None] * hq[:, None, :]                              # (n,3,3)
    diag = np.einsum('njaa->nja', HD)
    quad = np.minimum(0, 0.5 * diag * hq[:, None, :] ** 2).sum(2)
    off = np.abs(HD) * hh[:, None]
    quad -= 0.5 * (off.sum((2, 3)) - np.einsum('njaa->nja', off).sum(2))
    cub = 0.5 * (np.abs(HK[..., 0]) * hs[:, None, None, None] + np.abs(HK[..., 1]) * ht[:, None, None, None]) * hh[:, None]
    cubs = cub.sum((2, 3))
    cS = np.abs(linS) * hs[:, None]; cT = np.abs(linT) * ht[:, None]
    cq = np.abs(lin) * hq[:, None, :]
    cbil = (np.abs(bS) * hs[:, None, None] + np.abs(bT) * ht[:, None, None]) * hq[:, None, :]
    LB = const - cS - cT - cq.sum(2) - cbil.sum(2) + quad - cubs
    contrib = np.zeros((n, NV, 5))
    contrib[:, :, 0] = cS + 0.5 * (np.abs(bS) * hs[:, None, None] * hq[:, None, :]).sum(2)
    contrib[:, :, 1] = cT + 0.5 * (np.abs(bT) * ht[:, None, None] * hq[:, None, :]).sum(2)
    contrib[:, :, 2:] = cq + 0.5 * cbil + (np.abs(HD) * hh[:, None]).sum(3)
    return LB, contrib


def candidates(C, cstar, ntop=3):
    """At each box centre: candidate k vectors (outer edge dirs e, inner edge dirs Q0 e),
    score = normalised c* h_A(w) - h_B(w) with w = d x k. Returns top ntop (K_int, I, score)."""
    n = len(C)
    q0 = np.stack([np.ones(n), C[:, 2], C[:, 3], C[:, 4]], 1)
    Mr = np.einsum('na,nb,abmk->nmk', q0, q0, T)                      # (n,3,3)
    Q0 = Mr / (q0 ** 2).sum(1)[:, None, None]
    D = np.stack([C[:, 0], C[:, 1], np.ones(n)], 1)
    kin = np.einsum('nmk,ek->nem', Q0, EDGE_DIRS)                     # (n,6,3)
    Kall = np.concatenate([np.broadcast_to(EDGE_DIRS, (n, 6, 3)), kin], 1)   # (n,12,3)
    Kint = np.round(Kall * KSCALE)
    Kall = Kint / KSCALE
    W = np.cross(D[:, None, :], Kall)                                 # (n,12,3)
    wn = np.linalg.norm(W, axis=2) + 1e-300
    QV = np.einsum('nmk,vk->nvm', Q0, V)                              # (n,12,3)
    inner = np.einsum('nvm,ncm->ncv', QV, W)                          # (n,12c,12v)
    I = inner.argmax(2)
    hA = inner.max(2)
    hB = np.abs(np.einsum('vm,ncm->ncv', V, W)).max(2)
    score = (cstar * hA - hB) / wn
    order = np.argsort(-score, 1)[:, :ntop]
    idx = np.arange(n)[:, None]
    return Kint[idx, order], I[idx, order], score[idx, order], (cstar * 0 + (hB / np.maximum(hA, 1e-300)).min(1))


def c_center(C):
    """numeric max scale c(pose) at box centres (= min over outer edge normals of h_B/h_A);
    approximated by min over the 12 candidate directions (exact for polygons since the
    minimum of h_B/h_A is attained at an edge normal of A or B)."""
    return candidates(C, 1.0, 1)[3]


def run(cstar, outprefix, maxboxes=10**9, log=print):
    t0 = time.time()
    root_c = np.array([0.5, 0.5, 0, 0, 0], float)
    root_h = np.array([0.5, 0.5, R_NUM / R_DEN, R_NUM / R_DEN, R_NUM / R_DEN])
    C = root_c[None].copy(); H = root_h[None].copy(); P = np.array([''], object)
    leaves = []          # (path, kint(3), i)
    pruned = []
    # initial uniform splits (round robin)
    for d in [0, 1, 2, 3, 4, 2, 3, 4, 0, 1, 2, 3, 4]:
        C, H, P = split(C, H, P, np.full(len(C), d))
        C, H, P = prune(C, H, P, pruned)
    fails = []
    processed = 0
    it = 0
    while len(C):
        it += 1
        # process largest boxes first is not needed; process in chunks
        nxtC, nxtH, nxtP = [], [], []
        for st in range(0, len(C), 4000):
            c, h, p = C[st:st+4000], H[st:st+4000], P[st:st+4000]
            processed += len(c)
            Kint, I, score, ratio = candidates(c, cstar, 3)
            best = np.full(len(c), -np.inf); bestc = np.zeros((len(c), 5)); bk = np.zeros((len(c), 3)); bi = np.zeros(len(c), int)
            for r in range(Kint.shape[1]):
                LB, contrib = bounds(c, h, Kint[:, r] / KSCALE, I[:, r], cstar)
                jw = LB.argmin(1)
                lb = LB[np.arange(len(c)), jw]
                kn = np.linalg.norm(np.cross(np.stack([c[:, 0], c[:, 1], np.ones(len(c))], 1), Kint[:, r] / KSCALE), axis=1) + 1e-300
                lbn = lb / kn
                upd = lbn > best
                best[upd] = lbn[upd]
                if r == 0:      # split heuristic: use the candidate with the best centre score
                    bestc = contrib[np.arange(len(c)), jw]
                bk[upd] = Kint[upd, r]; bi[upd] = I[upd, r]
            ok = best > 1e-11
            for m in np.nonzero(ok)[0]:
                leaves.append((p[m], bk[m].astype(np.int64).tolist(), int(bi[m])))
            bad = ~ok
            # a box whose centre admits a passage at c* would be a counterexample
            if np.any(bad & (ratio > cstar)):
                for m in np.nonzero(bad & (ratio > cstar))[0]:
                    fails.append(('PASSAGE_AT_CENTRE', p[m], c[m].tolist(), float(ratio[m])))
                bad &= ~(ratio > cstar)
            tiny = bad & (h.max(1) < 1e-9)
            for m in np.nonzero(tiny)[0]:
                fails.append(('TINY', p[m], c[m].tolist(), float(ratio[m])))
            bad &= ~tiny
            if bad.any():
                # split dim with the largest contribution (relative)
                dims = np.argmax(bestc[bad], 1)
                c2, h2, p2 = split(c[bad], h[bad], p[bad], dims)
                c2, h2, p2 = prune(c2, h2, p2, pruned)
                nxtC.append(c2); nxtH.append(h2); nxtP.append(p2)
        C = np.concatenate(nxtC) if nxtC else np.zeros((0, 5))
        H = np.concatenate(nxtH) if nxtH else np.zeros((0, 5))
        P = np.concatenate(nxtP) if nxtP else np.array([], object)
        log(f"iter {it}: processed {processed}, leaves {len(leaves)}, pruned {len(pruned)}, open {len(C)}, fails {len(fails)}, "
            f"min open hw {H.max(1).min() if len(H) else 0:.2e}, t={time.time()-t0:.0f}s")
        if processed > maxboxes:
            log("maxboxes reached")
            break
    return leaves, pruned, fails, C, H, P


def split(C, H, P, dims):
    n = len(C)
    idx = np.arange(n)
    H2 = H.copy(); H2[idx, dims] /= 2
    Ca = C.copy(); Ca[idx, dims] -= H2[idx, dims]
    Cb = C.copy(); Cb[idx, dims] += H2[idx, dims]
    Pa = np.array([p + chr(48 + 2 * int(d)) for p, d in zip(P, dims)], object)
    Pb = np.array([p + chr(49 + 2 * int(d)) for p, d in zip(P, dims)], object)
    return np.concatenate([Ca, Cb]), np.concatenate([H2, H2]), np.concatenate([Pa, Pb])


def prune(C, H, P, pruned=None):
    out_t = (C[:, 1] - H[:, 1]) > (C[:, 0] + H[:, 0])                # t > s on whole box
    lo = np.maximum(0, np.abs(C[:, 2:5]) - H[:, 2:5]).sum(1)
    out_q = lo > 1                                                    # |x|+|y|+|z| > 1 on whole box
    out = out_t | out_q
    if pruned is not None:
        for m in np.nonzero(out)[0]:
            pruned.append((P[m], 'T' if out_t[m] else 'Q'))
    return C[~out], H[~out], P[~out]


if __name__ == "__main__":
    num, den, outprefix = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    maxb = int(sys.argv[4]) if len(sys.argv) > 4 else 10**9
    cstar = num / den
    logf = open(outprefix + ".log", "w")
    def log(s):
        print(s); logf.write(s + "\n"); logf.flush()
    log(f"c* = {num}/{den} = {cstar}")
    leaves, pruned, fails, C, H, P = run(cstar, outprefix, maxb, log)
    with open(outprefix + ".leaves", "w") as f:
        f.write(f"# cstar {num}/{den} kscale {KSCALE} r {R_NUM}/{R_DEN}\n")
        for p, k, i in leaves:
            f.write(f"L {p} {k[0]} {k[1]} {k[2]} {i}\n")
        for p, why in pruned:
            f.write(f"P {p} {why}\n")
    json.dump(dict(fails=fails[:1000], nfails=len(fails), open=len(C)), open(outprefix + ".fails.json", "w"))
    log(f"done: leaves {len(leaves)}, pruned {len(pruned)}, fails {len(fails)}, open {len(C)}")
