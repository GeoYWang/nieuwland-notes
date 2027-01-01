# Nieuwland numbers: polar duality and the hypercube

Results on the Nieuwland number ν(P), the supremum of the scales c > 0 such that c·P passes
through a hole in P (the Rupert problem). This repository contains the proofs, the code and the logs.

1. **Polar duality.** ν is not invariant under polar duality, even for point-symmetric polytopes:
   1.01461187 ≤ ν(cuboctahedron) ≤ 1.0147 < 1.02722794 ≤ ν(rhombic dodecahedron).
   This answers the question in Satheeskumar–Benoit, arXiv:2608.14912, §5, in the negative.
   Computer-assisted proof, every certificate checked in exact rational arithmetic. Not formalised.
2. **Hypercube.** For the d-cube, ν(d) ≤ √(d/(d−1)) for every d ≥ 2, so ν(d) → 1.
   Proved in Lean 4 (kernel-checked, axioms `propext`, `Classical.choice`, `Quot.sound` only),
   stated with Bence Hervay's own Lean definitions.
   **Superseded:** Xiang and Yao (arXiv:2612.43497, 27 December 2026) determine ν(d) exactly (see the update below).
3. **600-cell and 120-cell** (`4d-600cell-120cell/`, added 2027-01). Numerical evidence, not a proof, that neither is
   Rupert: no passage in about 75,000 local searches; best non-trivial values 1.0487152 and 1.0311366; an exact
   first-order test at the trivial poses finds descent for the tesseract and none for the 24-cell, 600-cell and 120-cell.

> **Update, January 2027.** Xiang and Yao, *Polytope skeletons and Nieuwland constants* (arXiv:2612.43497, submitted
> 27 December 2026), prove ν(d) = f(d−1, d), the edge of the largest (d−1)-cube in the unit d-cube, confirming the
> Huber–Shultz–Wetzel conjecture; ν(d) = 1 + (49.69… + o(1))·9^(−d). The bound in item 2 was made public here on
> 23 December 2026 and is kept as an elementary, Lean-checked statement; it is far weaker than their exact value.
> Our numerics for d = 3, …, 6 agree with it, and f(4,5) = ν(5) = 1.00083944685934978860… is computed with a
> certificate in [cube-in-cube](https://github.com/GeoYWang/cube-in-cube) (certificates: doi:10.5281/zenodo.25728249).

Both results lean on Bence Hervay's work ([nopert-nieuwland-lean](https://github.com/bence-hervay/nopert-nieuwland-lean),
commit `d7068ef`, 2026-12-16): see "Credit" below.

## 1. Polar duality: cuboctahedron vs. rhombic dodecahedron (`polar-duality/`)

Satheeskumar and Benoit prove ν(cube) = ν(octahedron) and ask whether every point-symmetric convex polytope has the
same Nieuwland number as its polar dual. Let CO be the cuboctahedron (permutations of (±1,±1,0)) and RD the rhombic
dodecahedron ((±1,±1,±1) and permutations of (±2,0,0)). Then polar(CO) = RD/2, CO = −CO, and

    1.01461187 ≤ ν(CO) ≤ 1.0147 < 1.02722794 ≤ ν(RD).

So the answer is no. (The weaker ν(CO) ≤ 1.02 has its own, much smaller certificate.)

- **Lower bounds.** Two explicit poses with rational quaternions, so the rotations R = M(q)/|q|² are exactly orthogonal.
  In exact `Fraction` arithmetic every vertex of the scaled inner shadow lies strictly inside the outer shadow polygon,
  at c = 101461187/10⁸ for CO and c = 51361397/(5·10⁷) for RD (translation 0). Certificate: `certs/lower_bounds.json`.
  `code/check_lower.py` (standard library only) re-checks it and the polarity; `code/lower.py` is the script that
  produced it.
- **Upper bound ν(CO) ≤ 1.0147.** Four short lemmas (in `polar-duality/NOTE.md`, with proofs): one projection direction d plus one
  rotation Q suffices; translations do not help for centrally symmetric shadows; a support-function inequality in
  one direction w ⊥ d rules a pose out; the octahedral symmetry reduces d to a triangle and Q to the quaternions
  (1, x, y, z) with |x|, |y|, |z| ≤ √2 − 1 and |x| + |y| + |z| ≤ 1. On each box of a subdivision of this 5-dimensional
  domain, a degree-3 polynomial in the box offsets is shown to be positive with an exact lower bound.
  `code/bb.py` (floating point) only proposes the boxes; `code/verify.py` checks, in exact rationals, that the boxes
  form a complete subdivision tree, that discarded boxes lie outside the domain, and that every leaf certificate holds.

| c* | leaves | discarded boxes | exact verification |
|---|---|---|---|
| 51/50 = 1.02 | 60,140 | 4,296 | PASS, 0 failures (`logs/verify102_w*.log`, about 3 min on 2 cores) |
| 10147/10000 = 1.0147 | 1,277,313 | 51,366 | PASS, 0 failures (`logs/verify10147_w*.log`, about 40 min on 2 cores) |

Negative controls: re-checking leaves of the 1.02 certificate at c* = 1 rejects some of them; a truncated leaf list is
rejected as an incomplete tree; `bb.py` at c* = 1.014 < ν(CO) does not close (`logs/try1014.log`).

Our bounds bracket the exact values in Hervay's table, ν(CO) = 2√3 − √6 ≈ 1.0146118724 and
ν(RD) = √(102 − 6√33)/8 ≈ 1.0272279454. We do not prove those exact values; we only need ν(CO) < ν(RD).
The same table gives a second point-symmetric pair with different values (truncated octahedron ≈ 1.0146118724 vs.
tetrakis hexahedron ≈ 1.0112983888), which we did not check independently.

Trusted base: Python's `fractions`, `verify.py` (about 250 lines) and the exact hull in `geom.py`.

## 2. An upper bound for the hypercube (`hypercube-upper-bound/`)

With Hervay's definitions (C = [−1,1]^d, `proj` drops the last coordinate, ν = sup of the c with c·C fitting through C):

**Theorem.** If c·C fits through C in ℝ^d, d ≥ 2, then c²(d−1) ≤ d. Hence ν(d) ≤ √(d/(d−1)) = 1 + 1/(2d) + O(1/d²).
Equality holds for d = 2.

*Proof sketch.* For a corner s, the support inequality in the screen direction w = proj(R₁s), applied at s and −s so
that the translation cancels, gives c(d − ⟨s,u⟩²) ≤ ‖Ns‖₁ with N = R₂ᵀ diag(1,…,1,0) R₁ and u = R₁ᵀe_d. Summing over all
2^d corners gives c·2^d(d−1) on the left, and Cauchy–Schwarz bounds the right side by 2^d√(d(d−1)). ∎
(Equivalently: monotonicity of mean width.)

Lean (`lean/HypercubeUpper/Bound.lean`, Lean v4.34.1, Mathlib v4.34.1):

```lean
theorem nieuwland_le_sqrt (d : ℕ) (hd : 2 ≤ d) :
    (polytope d).nieuwland ≤ √((d : ℝ) / (d - 1))
```

The files under `lean/HigherDimensions/` are unchanged copies of Hervay's definition files (commit `d7068ef`,
Apache-2.0), so the theorem is about exactly his `Polytope.nieuwland`, `FitsThrough` and `Hypercube.polytope`.
`lean/Check.lean` prints the statement, the definitions and the axioms (`logs/lean_check.log`). No `sorry`,
`axiom` or `native_decide`.

When this was posted (23 December 2026), the only upper bound we had found was Hervay's ν(d) ≤ d. Since then Xiang and Yao
(arXiv:2612.43497) have determined ν(d) exactly.
The bound is far from the truth: Hervay proves ν(d) ≥ 1 + 27·9^(−d), and his staircase poses give 1 + (49.69… + o(1))·9^(−d).

**Numerics (lower estimates only, local search).** `code/` also contains an exact finite formula for the best scale of a
given pose (a minimum over the d(d−1)/2 coordinate pairs, checked against the 2^d-corner formula,
`logs/pair_formula_check.log`) and the searches built on it:

| d | best scale found | known value or lower bound |
|---|---|---|
| 3 | 1.0606601718 | 3√2/4 = 1.0606601718 (Nieuwland) |
| 4 | 1.0074347569 | f(3,4) = 1.0074347569 (DeVicci Shultz) |
| 5 | 1.0008394469 | 1 + 27/9⁵ (Hervay) |
| 6 | 1.0000934736 | 1 + 27/9⁶ (Hervay) |

For d = 3, …, 6 these equal the optimum of Hervay's staircase family and agree with ν(d) = f(d−1, d), which Xiang and
Yao have since proved. At d = 7 the search no longer converges. None of this is a proof.
`code/check_obstructions.py` computes the two configurations behind §6 of `hypercube-upper-bound/REPORT.md`: why averaging
arguments of this kind (mean width, intrinsic volumes, volume, circumradius, corner tests) stop at 1 + Θ(1/d)
(`logs/check_obstructions.log`).

## Building and running

Python 3 with `numpy` and `scipy` (only `check_lower.py` and `verify.py` are standard-library only).

```
cd polar-duality
python3 -I code/check_lower.py                                    # lower bounds + polarity, seconds
python3 -I code/check_reduction.py                                # sanity check of the symmetry reduction
python3 -I code/verify.py certs/co_upper_c1.02.leaves 0 2 & python3 -I code/verify.py certs/co_upper_c1.02.leaves 1 2
python3 -I code/verify.py certs/co_upper_c1.0147.leaves.gz 0 2 & python3 -I code/verify.py certs/co_upper_c1.0147.leaves.gz 1 2
python3 -I code/bb.py 102 100 logs/try102                         # regenerate a certificate (float search)
# lower.py needs Hervay's data.json files only as starting poses:
#   python3 -I code/lower.py <hervay>/Polyhedra/Archimedean/Cuboctahedron/data.json \
#                            <hervay>/Polyhedra/Catalan/RhombicDodecahedron/data.json

cd ../hypercube-upper-bound/lean
lake exe cache get && lake build && lake env lean Check.lean
```

Certificate format (`polar-duality/certs/*.leaves`): a header `# cstar N/D kscale K r a/b`, then one line per box.
`L <path> k1 k2 k3 i` is a leaf with k = (k1,k2,k3)/K and vertex index i; `P <path> T|Q` is a discarded box; each
character `chr(48 + 2·dim + side)` of a path is one bisection over (s, t, x, y, z).

## Credit and references

- Bence Hervay, *Nieuwland numbers of 175 convex polyhedra, proved in Lean*,
  [github.com/bence-hervay/nopert-nieuwland-lean](https://github.com/bence-hervay/nopert-nieuwland-lean),
  doi:10.5281/zenodo.24564757. The exact values ν(CO), ν(RD) above are his (Lean, with `native_decide`), so the
  counterexample to the duality question is already implicit in his table; our contribution is to point this out and
  to check it independently. The hypercube definitions, the lower bound 1 + 27·9^(−d) and the staircase construction
  are his.
- K. Satheeskumar, L. Benoit, *On Nieuwland numbers and polar duality*, arXiv:2608.14912 (2026), §5.
- J. Steininger, S. Yurkevich, arXiv:2112.13754 (§4.4) and *The Nieuwland number of the octahedron*, arXiv:2609.10788.
- G. Huber, K. P. Shultz, J. E. Wetzel, *The n-cube is Rupert*, Amer. Math. Monthly 125 (2018) 505–512.
- K. R. Pechenick DeVicci Shultz, *Largest m-cube in an n-cube: partial solution*, KITP preprint 13-142.
- Z. Xiang, R. Yao, *Polytope skeletons and Nieuwland constants*, arXiv:2612.43497 (2026).
- Largest m-cube in the unit n-cube: exact values for (m,n) = (3,5), (3,7) and (4,6), doi:10.5281/zenodo.25799405;
  code [github.com/GeoYWang/cube-in-cube](https://github.com/GeoYWang/cube-in-cube).

Literature checked up to 2026-12-22 for the first version; we found no earlier answer to the duality question and no
earlier upper bound for the hypercube below ν ≤ d. Rechecked 2026-12-30: Hervay's repository (commit 6e5b9fb) still
lists the 600-cell and the 120-cell as open.

## License

Apache-2.0 (see `LICENSE` and `NOTICE`), the same license as Hervay's repository, from which the Lean definition files
are copied.

The upper bound in §1 is a computer-assisted proof whose checkers are our own Python; it is not formally verified.
