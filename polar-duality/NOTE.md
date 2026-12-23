# Is the Nieuwland number invariant under polar duality? No: cuboctahedron vs. rhombic dodecahedron

Status: computer-assisted proof. Every certificate is checked in exact rational
arithmetic (Python `fractions`). Nothing here is formally verified: there is no Lean, and
the checker is our own ~250 lines of Python. The approach is independent of Bence Hervay's
repository. We used his `data.json` only as a starting pose and to compare vertex lists.

## Question and result

Satheeskumar–Benoit (arXiv:2608.14912, §5) define the Nieuwland number
ν(P) = sup{ c > 0 : c·P passes through P }.
Here c·P passes through P if there are R1, R2 ∈ SO(3) and t ∈ R² with
π_z(R1·cP) + t ⊆ int π_z(R2·P), where π_z drops the z-coordinate. They ask whether every
point-symmetric convex polytope has the same Nieuwland number as its polar dual. ν is
scale-invariant, so the scale of the dual does not matter.

**Theorem.** Let CO be the cuboctahedron, with vertices the permutations of (±1,±1,0). Let RD
be the rhombic dodecahedron, with vertices (±1,±1,±1) and the permutations of (±2,0,0).
Then polar(CO) = RD/2. CO is point-symmetric, and

    1.01461187  ≤  ν(CO)  ≤  1.0147   <   1.02722794  ≤  ν(RD).

So the answer to the question is **no**. (The weaker statement ν(CO) ≤ 1.02 has its own
much smaller certificate.)

Our bounds bracket the exact values claimed by Hervay: ν(CO) = 2√3 − √6 ≈ 1.0146118724
and ν(RD) = √(102 − 6√33)/8 ≈ 1.0272279454. We do not prove those exact values. We only
need ν(CO) < ν(RD).

## Part 1: lower bounds (rigorous, exact arithmetic) — `code/lower.py`

* **Polarity.** The facet normals of CO, scaled so that the facets read n·x ≤ 1, are exactly
  the vertices of RD/2, and the other way round. This is checked in the code.
* **Vertex lists.** Our vertex lists equal those in Hervay's `data.json` files exactly (same
  coordinates, so no rotation or scaling was needed).
* **Poses.** We started from the poses in `data.json` and re-optimised locally (Nelder–Mead
  over two quaternions). The numerical optima are 1.014611872355 for CO and 1.027227945437
  for RD. We used translation t = 0, which is allowed by Lemma 2 below.
* **Exact rotations.** We rounded both quaternions to rationals with denominator 10⁹ and took
  R = M(q)/|q|², which is exactly orthogonal; orthogonality is checked exactly.
* **Exact containment.** We formed the exact outer shadow polygon (convex hull in Fractions).
  The largest admissible scale is then c_max = min over outer edges n of
  h_outer(n)/h_inner(n), computed exactly. We verified that every inner shadow vertex lies
  strictly inside every outer edge at the chosen c.

| solid | exact c_max of the rational pose | certified c (strict containment) | min Euclidean margin |
|---|---|---|---|
| RD | 1.027227944605… | **51361397/50000000 = 1.02722794** | 6.8e-9 |
| CO | 1.014611871488… | **101461187/100000000 = 1.01461187** | 1.8e-9 |

The quaternions and the exact c_max values are in `certs/lower_bounds.json`. The convention
there: the inner shadow is the xy-projection of c·R(q_inner)v, the outer shadow is the
xy-projection of R(q_outer)v, and t = 0.

## Part 2: upper bound ν(CO) ≤ 1.0147 (rigorous, exact verification)

Throughout, P is a convex polytope with P = −P and 0 ∈ int P. π_d is the orthogonal
projection onto d^⊥, and h_X(w) = max_{x∈X} ⟨x, w⟩ is the support function of X.

**Lemma 1 (one projection direction plus one rotation).** c·P passes through P if and only if
there are a unit vector d, a rotation Q ∈ SO(3) and t ∈ d^⊥ with
π_d(cQP) + t ⊆ relint π_d(P).

*Proof.* R2ᵀ is an isometry of R³ that maps the xy-plane onto d^⊥, where d = R2ᵀe_z. It
satisfies R2ᵀ∘π_z = π_d∘R2ᵀ. Applying R2ᵀ to the passage condition turns it into the stated
one with Q = R2ᵀR1. For the converse, pick R2 with R2·d = e_z and put R1 = R2·Q. ∎

**Lemma 2 (translations do not help).** Let A, B be compact convex sets in a plane with
A = −A and B = −B. If A + t ⊆ int B, then A ⊆ int B.

*Proof.* Negating gives A − t ⊆ int B. For a ∈ A, a = ½(a+t) + ½(a−t) lies in int B
because int B is convex. ∎

Shadows of P and of QP are centrally symmetric about 0, so we may take t = 0. This also
gives monotonicity: c·P passes and c' ≤ c imply c'·P passes.

**Lemma 3 (support-function obstruction).** If A is compact, B is convex, and A ⊆ int B in a
plane E, then h_A(w) < h_B(w) for every w ∈ E∖{0}.

*Proof.* Take a ∈ A with ⟨a,w⟩ = h_A(w). For small ε > 0, a + εw ∈ B. Hence
h_B(w) ≥ h_A(w) + ε|w|² > h_A(w). ∎

For w ⊥ d we have h_{π_d X}(w) = h_X(w). Combining Lemmas 1–3: if some w ∈ d^⊥∖{0} has
c·h_{QP}(w) ≥ h_P(w), then the pose (d, Q) gives no passage of c·P, for any translation.

**Lemma 4 (symmetry reduction for CO).** The rotation group of CO is the octahedral group O
(24 rotations). Every pose is equivalent to one with

* d = (s, t, 1), where 0 ≤ t ≤ s ≤ 1, and
* Q = R(q), where q = (1, x, y, z), |x|, |y|, |z| ≤ √2 − 1 and |x| + |y| + |z| ≤ 1.

Here R(q) = M(q)/|q|² is the rotation of the (unnormalised) quaternion q.

*Proof.* There are three moves that preserve "passes":

1. (d, Q) ~ (−d, Q), because π_d = π_{−d}.
2. (d, Q) ~ (g·d, g·Q) for g ∈ O, because π_{gd}(gX) = g·π_d(X) and gP = P.
3. (d, Q) ~ (d, Q·g) for g ∈ O, because gP = P.

Moves 1 and 2 together generate O_h, the group of signed permutation matrices. A signed
permutation S sends d to e with 0 ≤ e_y ≤ e_x ≤ e_z. If det S = −1, use −S ∈ O and then
move 1. Then e_z > 0, and rescaling gives (s, t, 1). (Only the line through d matters.)

For move 3, lift O to the binary octahedral group 2O. It has 48 unit quaternions:
±1, ±i, ±j, ±k; (±1±i±j±k)/2; and (±u±v)/√2 for distinct u, v ∈ {1, i, j, k}. The map
q ↦ R(q) is a homomorphism. In the orbit q·2O, pick an element q′ maximising |Re(q′)|;
the maximum is at least |q|/2 > 0, so we can normalise to q′ = (1, x, y, z). Maximality
gives |Re(q′γ)| ≤ 1 for all γ ∈ 2O:

* γ = (1 ± i)/√2 gives |1 ± x| ≤ √2, so |x| ≤ √2 − 1. Similarly for y and z.
* γ = (1 ± i ± j ± k)/2 gives |1 ± x ± y ± z| ≤ 2, so |x| + |y| + |z| ≤ 1.

∎

`code/check_reduction.py` checks this numerically. It maps 2000 random poses into the
domain and compares the numerical best scale c(pose) before and after; the largest
difference is 8e-16.

The search box is [0,1]² × [−r, r]³ with r = 1697/4096 > √2 − 1. Boxes lying entirely in
{t > s} or in {|x|+|y|+|z| > 1} are discarded.

**Lemma 5 (box certificate).** Fix a box B in (s, t, x, y, z), a constant vector k ∈ Q³ and a
vertex index i. Put w = d × k, which is automatically ⊥ d, and

    g_ij = c*·⟨M(q)v_i, w⟩ − |q|²·⟨v_j, w⟩     (a polynomial of degree ≤ 3).

Suppose g_ij > 0 on all of B for each of the 12 vertices v_j. Then no pose in B allows a
passage of c·CO for any c ≥ c*.

*Proof.* Dividing by |q|² > 0 gives c*⟨Qv_i, w⟩ > ⟨v_j, w⟩ for all j. Hence
c*·h_{QP}(w) > h_P(w) ≥ 0. In particular w ≠ 0 (otherwise both sides would be 0), and
⟨Qv_i, w⟩ > 0. So for every c ≥ c*, c·h_{QP}(w) > h_P(w), and the remark after Lemma 3
applies. ∎

**Positivity on a box.** We expand g_ij exactly around the box centre in the offsets
(S, T, X, Y, Z), with |offset_m| ≤ h_m. Each non-constant monomial is bounded below by
−|coefficient|·∏h_m^{e_m}. A monomial whose exponents are all even is bounded below by
min(0, coefficient·∏h^e). The result is a rigorous lower bound.

**Search and verification.**

* `code/bb.py` is a vectorised float branch and bound that only *proposes* a certificate.
  At each box centre it tries 12 candidate vectors k: the 6 edge directions e of CO (outer
  shadow edge normals d × e) and Q₀e (inner shadow edge normals). For each it uses the
  vertex i that maximises ⟨Q₀v_i, w⟩. Boxes that cannot be certified are bisected.
* `code/verify.py` is an independent exact checker. Polynomials are dicts of Fractions;
  boxes are rebuilt from their bisection paths. It checks three things:
  1. the leaf and discarded paths form a complete binary subdivision tree of the root box,
     so they cover it;
  2. each discarded box really lies outside the domain;
  3. every leaf satisfies Lemma 5 with an exact lower bound > 0 for all 12 values of j.

| c* | leaves | discarded boxes | float search | exact verification |
|---|---|---|---|---|
| 51/50 = 1.02 | 60,140 | 4,296 | 6 s | PASS: 0 failures, tree complete (64,435 internal nodes); ~3 min on 2 cores |
| 10147/10000 = 1.0147 | 1,277,313 | 51,366 | 110 s | PASS: 0 failures, tree complete (1,328,678 internal nodes); ~40 min on 2 cores |

The c* = 1.02 certificate was produced by an earlier version of the split heuristic in
`bb.py`. That affects only which boxes were bisected, not validity, which `verify.py`
checks.

**Negative controls.**

* Re-checking 3000 leaves of the 1.02 certificate with c* = 1 rejects 338 of them.
* A truncated leaf list is rejected as an incomplete tree.
* Running `bb.py` at c* = 1.014 < ν(CO) does not close. It reports box centres whose shadows
  admit c(pose) up to 1.01448, near d ∝ (1,1,1), the same view as Hervay's optimal outer
  direction. This is expected.

## What is rigorous and what is numerical

**Rigorous** (exact rational arithmetic, under the lemmas above):
* ν(RD) ≥ 1.02722794;
* ν(CO) ≥ 1.01461187;
* ν(CO) ≤ 1.02 and ν(CO) ≤ 1.0147. Both verifier logs show `RESULT PASS` (`logs/verify102_w*.log`, `logs/verify10147_w*.log`).

The trusted base is Python's `Fraction`, our `verify.py` (~250 lines), and `geom.py`'s
exact hull and containment check (for the lower bounds).

**Numerical:**
* the exact values from Hervay's repository, which are consistent with our brackets;
* the local re-optimised maxima;
* the reduction self-check in `check_reduction.py` (the reduction itself is proved in
  Lemma 4).

**Not done:**
* no formalisation in Lean;
* no upper bound for ν(RD), which is not needed;
* we did not look at the other dual pairs.

## How to rerun

From `duality/`:

```
python3 -I code/lower.py <hervay>/Polyhedra/Archimedean/Cuboctahedron/data.json \
                         <hervay>/Polyhedra/Catalan/RhombicDodecahedron/data.json   # Part 1, seconds
python3 code/check_reduction.py                                                    # Lemma 4 sanity
python3 code/bb.py 102 100 logs/try102                # proposes certs (writes logs/try102.leaves)
python3 code/verify.py certs/co_upper_c1.02.leaves 0 2 & python3 code/verify.py certs/co_upper_c1.02.leaves 1 2
python3 code/verify.py certs/co_upper_c1.0147.leaves.gz 0 2 & ... 1 2        # ~40 min on 2 cores
```

Certificate format: a header line `# cstar N/D kscale K r a/b`, then one line per box.
* Leaf: `L <path> k1 k2 k3 i`, with k = (k1, k2, k3)/K and i indexing the sorted list of
  CO vertices in `geom.py`.
* Discarded box: `P <path> T|Q`.
* Path: each character `chr(48 + 2·dim + side)` is one bisection, with dims (s, t, x, y, z)
  and side 0 = lower half, 1 = upper half.

Files:
* `code/geom.py`, `code/lower.py`, `code/bb.py`, `code/verify.py`, `code/check_reduction.py`
* `certs/lower_bounds.json`, `certs/co_upper_c1.02.leaves`, `certs/co_upper_c1.0147.leaves.gz` (gzip; verify.py reads it directly)
* `logs/`: run logs, including the exact verification logs.
