# Upper bounds for the Nieuwland number of the hypercube

Date: 2026-12-20.

## 1. Summary

Let ν(d) be the Nieuwland number of the d-cube: the supremum of the scales c such that c·[−1,1]^d passes
through a hole in [−1,1]^d (Hervay's Lean definition, Section 3).

* **Theorem (new, as far as I can find).** For every d ≥ 2,
  **ν(d) ≤ √(d/(d−1)) = 1 + 1/(2d) + O(1/d²).** Equality holds for d = 2.
  The only upper bound I found anywhere is Hervay's ν(d) ≤ d (Lean, Dec 2026).
  The new bound is formalised in Lean 4 on top of Hervay's own definitions: kernel-checked, axioms
  `propext`, `Classical.choice`, `Quot.sound` only, no `sorry`, no `native_decide` (`lean/`).
* **Honest assessment.** Mathematically the bound is the monotonicity of mean width, i.e. an elementary
  argument. Its value is that it is the first upper bound tending to 1, and it is machine-checked. It is
  still far from the truth: the known lower bound is 1 + 27·9^(−d), and numerically ν(d) − 1 behaves like
  ≈ 50·9^(−d). I did **not** find an argument that gets below 1 + Θ(1/d). Section 6 explains why every
  averaging argument I tried stops there, with explicit configurations.
* **Exact finite reformulation (Prop. 2).** For fixed rotations the largest fitting scale is the minimum of
  d(d−1)/2 explicit ratios, instead of a test over 2^d corners. This makes numerics cheap.
* **Numerics** (local search, so lower estimates only): ν(3) ≥ 1.0606601718 = 3√2/4,
  ν(4) ≥ 1.0074347569 (equal to DeVicci's f(3,4) to 12 digits), ν(5) ≥ 1.0008394469,
  ν(6) ≥ 1.0000934736. (At d = 7 the local search no longer converges.) This matches Huber–Shultz–Wetzel's conjecture ν(n) = f(n−1, n)
  wherever f is known, and the 9^(−d) rate of Hervay's staircases.

## 2. What is known (checked 2026-12-20)

| Source | Result on the d-cube |
| --- | --- |
| Huber, Shultz, Wetzel, *The n-cube is Rupert*, Amer. Math. Monthly 125 (2018) 505–512 | Rupert for all d ≥ 3; ν(d) ≥ f(d−1, d) (largest (d−1)-cube in the unit d-cube); conjecture ν(d) = f(d−1, d). No upper bound. |
| Shultz (DeVicci), *Largest m-cube in an n-cube: partial solution* (KITP 13-142) | f(2,3) = 3√2/4, f(3,4) = 1.00743475688… (root of 4x⁴−28x³−7x²+16x+16). f(m, m+1) > 1. |
| Hervay, `nopert-nieuwland-lean`, commit d7068ef (2026-12-16), `HigherDimensions/README.md` | Lean: ν(d) ≥ 1 + 27·9^(−d); the staircase family gives exactly 1 + (C + o(1))·9^(−d), C = 49.6914…; a fitting scale is at most d. README: "An upper bound for the true ν of the hypercube is open." |
| Satheeskumar–Benoit, arXiv:2608.14912 | 3D only; no general upper bounds in the abstract. |

Searches for "Nieuwland" + "n-cube"/"hypercube" + "upper bound", for mean-width or projection-volume
bounds in the Rupert literature, and for later work on f(n−1, n) found nothing newer. So the question
"give a good upper bound" is open, and any bound better than ν ≤ d is an improvement on the published state.

## 3. Setup and two reformulations

Hervay's definitions (copied unchanged in `lean/HigherDimensions/Definitions/`): C = [−1,1]^d;
`proj` drops the last coordinate; P fits through Q if there are R₁, R₂ ∈ SO(d) and t ∈ ℝ^(d−1) with
proj(R₁P) + t ⊆ int proj(R₂Q); ν(P) = sup{c > 0 : cP fits through P}.

**Support functions.** For w ∈ ℝ^(d−1) put ŵ = (w, 0). Since max over x ∈ C of ⟨R x, ŵ⟩ = ‖Rᵀŵ‖₁,
a fit of cC with shift t gives c‖R₁ᵀŵ‖₁ + ⟨t, w⟩ ≤ ‖R₂ᵀŵ‖₁; with −w as well, t cancels:

  (∗)  c‖R₁ᵀŵ‖₁ ≤ ‖R₂ᵀŵ‖₁  for every w ∈ ℝ^(d−1).

Both shadows are centrally symmetric zonotopes, so (∗) for all w is also sufficient (up to the strict
inequality, which does not change the supremum), and the shift can always be taken to be 0.

**Proposition 1.** Write R = R₂ᵀR₁ ∈ SO(d) and v = R₂ᵀe_d (the passage direction seen from the hole).
Then ν(d) = sup over R, v of min over 0 ≠ z ⊥ v of ‖z‖₁ / ‖Rᵀz‖₁.
(Substitute z = R₂ᵀŵ in (∗).)

**Proposition 2 (finite formula).** Let g_i = Rᵀe_i (the rows of R). The largest c that fits for (R, v) is

  λ(R, v) = 1 / max over i < j of ‖v_j g_i − v_i g_j‖₁ / (|v_i| + |v_j|),

where a pair with v_i = v_j = 0 is skipped and a coordinate with v_i = 0 contributes ‖g_i‖₁ ≤ 1/λ.
*Proof.* By Prop. 1, 1/λ = max of the convex function z ↦ ‖Rᵀz‖₁ over the section {z ⊥ v, ‖z‖₁ ≤ 1} of the
cross-polytope, attained at a vertex of the section. The vertices lie on edges [±e_i, ±e_j] of the
cross-polytope, i.e. they are ±(v_j e_i − v_i e_j)/(|v_i| + |v_j|), or ±e_i when v_i = 0. ∎
Checked against the 2^d-corner formula on 800 random configurations (max difference 3·10⁻¹⁶) and on
every optimised configuration (`code/pair_formula_check.py`, `logs/pair_formula_check.log`).
For a facet-on plug (u = Rᵀv = e_d) it says: the d rows r_i ∈ ℝ^(d−1) of an orthonormal frame must satisfy
‖v_j r_i − v_i r_j‖₁ ≤ (|v_i| + |v_j|)/c, a weakening of the condition ‖r_i‖₁ ≤ 1/c that defines
f(d−1, d) (largest (d−1)-cube inside the d-cube). That is exactly the gap in the HSW conjecture.

## 4. The theorem and its proof

**Theorem.** If c·C fits through C in ℝ^d, d ≥ 2, then c² (d−1) ≤ d. Hence ν(d) ≤ √(d/(d−1)).

*Proof.* Let s ∈ {±1}^d be a corner and take w = proj(R₁s) in (∗); only the corners s and −s are used,
so this is the support inequality at a corner. Then ŵ = R₁s − ⟨s,u⟩e_d with u = R₁ᵀe_d, and
⟨c·R₁s, ŵ⟩ = c|proj(R₁s)|² = c(d − ⟨s,u⟩²). Pairing the fit at s and at −s with ±w gives

  c (d − ⟨s,u⟩²) ≤ ‖Ns‖₁,  N = R₂ᵀ E R₁,  E = diag(1, …, 1, 0).

Sum over all 2^d corners, using Σ_s s_j s_k = 2^d δ_jk:
* left side: c·2^d (d − |u|²) = c·2^d (d − 1);
* right side, by Cauchy–Schwarz over the 2^d·d pairs (s, k):
  (Σ_s Σ_k |(Ns)_k|)² ≤ 2^d d · Σ_k Σ_s (Ns)_k² = 2^d d · 2^d ‖N‖_F² = 2^{2d} d (d−1),
  because ‖N‖_F² = tr(E) = d − 1.
So c (d−1) ≤ √(d(d−1)). ∎

Remarks.
* d = 2: the shadow of a square is a segment of length between 2 and 2√2, so ν(2) = √2: the bound is sharp.
* The same bound follows from the monotonicity of mean width (an inclusion K ⊆ L of convex bodies gives
  w̄(K) ≤ w̄(L)): w̄(proj_u C) ∝ Σ_i √(1−u_i²), which lies between d−1 (u = e_d) and √(d(d−1))
  (u along the diagonal). The corner average above is a discrete version of the uniform average over
  directions; it avoids integral geometry, which is what made the Lean proof short.
* Other classical monotone functionals give weaker bounds (Section 6, table).

**Lean.** `lean/HypercubeUpper/Bound.lean` proves

```lean
theorem sq_mul_le_of_fitsThrough_smul (hn : 1 ≤ n) {c : ℝ} (hc : 0 ≤ c)
    (h : ((polytope (n + 1)).smul c).FitsThrough (polytope (n + 1))) : c ^ 2 * n ≤ n + 1
theorem nieuwland_le_sqrt (d : ℕ) (hd : 2 ≤ d) :
    (polytope d).nieuwland ≤ √((d : ℝ) / (d - 1))
```

about Hervay's `Polytope.nieuwland`, `Polytope.FitsThrough` and `Hypercube.polytope`, whose files are
byte-for-byte copies of his commit d7068ef (checked with `cmp`). Lean v4.34.1, Mathlib v4.34.1 (his
versions). `#print axioms` gives `[propext, Classical.choice, Quot.sound]`
(`logs/lean_check.log`). The file has no `sorry`, `axiom` or `native_decide`.

## 5. Numerics

Local search (SLSQP from many starts, lifted from dimension d−1 to d for d ≥ 6), then exact
re-evaluation with both formulas. At d = 7 the margins are about 10⁻⁵ and SLSQP stalls; its best value is
below Hervay's proven lower bound, so that row only shows the limit of this search. These are **lower estimates** of ν(d); local search cannot certify
optimality.

| d | best found (this work) | known lower bound | 1 + C·9^(−d) (staircase limit) | new upper √(d/(d−1)) | volume bound d^(1/(2d−2)) | Hervay upper |
| ---: | --- | --- | --- | --- | --- | ---: |
| 2 | √2 (exact) | | | 1.41421 | 1.41421 | 2 |
| 3 | 1.0606601718 | 3√2/4 = 1.0606601718 (f(2,3)) | 1.0682 | 1.22474 | 1.31607 | 3 |
| 4 | 1.0074347569 | f(3,4) = 1.0074347569 | 1.00757 | 1.15470 | 1.25992 | 4 |
| 5 | 1.0008394469 | 1 + 27/9⁵ = 1.000457 | 1.000842 | 1.11803 | 1.22284 | 5 |
| 6 | 1.0000934736 | 1 + 27/9⁶ = 1.0000508 | 1.0000935 | 1.09545 | 1.19623 | 6 |
| 7 | search did not converge (best 1.0000034, below the proven bound) | 1 + 27/9⁷ = 1.0000056 | 1.0000104 | 1.08012 | 1.17608 | 7 |

The d = 3 and d = 4 optima agree with f(d−1, d) to 12 digits, which is numerical support for the
Huber–Shultz–Wetzel conjecture ν(n) = f(n−1, n) at n = 4 (not a proof). (ν(3) = 3√2/4 is known.)
The ratio (ν − 1)·9^d is 44.2, 48.8, 49.6, 49.7 for d = 3, …, 6, matching Hervay's constant
C = 49.69: the truth is exponentially close to 1, while the best proven upper bound is 1 + 1/(2d).

## 6. Approaches to get below 1 + Θ(1/d), and where they fail

**6.1 Classical monotone functionals.** If λK ⊆ L for the shadows K = proj_u C and L = proj_v C, then
φ(λK) ≤ φ(L) for any monotone functional φ. Computed for the d-cube's shadows:

| functional | value for proj_u C | bound obtained (worst case over u, v) |
| --- | --- | --- |
| mean width V₁ | ∝ Σ √(1−u_i²) | √(d/(d−1)) |
| intrinsic volume V_j | 2^j Σ_{|S|=j} √(1 − Σ_{i∈S} u_i²) | (d/(d−j))^(1/(2j)) ≥ √(d/(d−1)) |
| volume V_{d−1} | 2^(d−1) ‖u‖₁ | d^(1/(2d−2)) |
| circumradius | √(d − t(u)²), t(u) = min_s |⟨s,u⟩| ∈ [0,1] | √(d/(d−1)) |
| inradius | ≥ 1 for K, ≤ √2 for L | √2 |

All of them are worst at the same configuration: plug facet-on (u = e_d) and hole along the main diagonal
(v = (1,…,1)/√d). That configuration is far from being a passage: local search over the remaining freedom
found best scales 1.035, 1.000, 0.894 for d = 3, 4, 5 (`logs/check_obstructions.log`). So no bound of
this kind can go below 1 + 1/(2d) + O(1/d²); a better bound must use more than one number per shadow.

**6.2 Corner tests used exactly.** Instead of averaging, one can use the support inequality at every corner
separately (min over s instead of the mean). This does not help much: for u = e_d and R a 45° turn in the
plane of the last two axes, the true scale is 1, but every one of the 2^d corner tests gives the same ratio
(d − 2 + √2)/(d − 1) = 1 + 0.414/(d−1) (checked for d = 3, …, 8). So corner tests alone can never prove
anything below 1 + (√2 − 1)/(d − 1): at most a constant-factor gain over the theorem. The passage there is
blocked by a different family of tests (axis directions), which is what any improvement has to combine.

**6.3 Averaging the pair inequalities of Prop. 2.** Weighted averages Σ_{ij} w_ij ‖v_j g_i − v_i g_j‖₁
over the C(d,2) pairs, bounded below by entrywise ℓ₁ ≥ nuclear norm (‖LG‖₁ ≥ ‖LG‖_* = ‖L‖_* for
orthogonal G), lose the ℓ₁-versus-ℓ₂ gap that the problem lives on; for v along the diagonal they give
only λ ≤ √d. With ℓ₁ ≥ ℓ₂ pair by pair one only gets λ ≤ √2. Neither recovers even the theorem.

**6.4 Structure near the optimum (not completed).** A large scale forces, by the circumradius bound,
t(u) ≥ √(2c) when λ = 1 + c/d, so the plug must be nearly facet-on in ℓ₁ (‖u − e_d‖₁ small). For the
cylinder-free subproblem f(d−1, d) (rows with ‖r_i‖₁ ≤ 1/λ), a pigeonhole argument on the dominant
column of each row forces two rows to share a column, which suggests a constant-factor improvement
(my unchecked estimate: about 1 + 0.2/d); iterating it is the shape of Hervay's staircase lower-bound argument ("each turn
roughly triples"), which he proved only inside the staircase family. Turning this into a bound for all
rotations, for the cylinder version and for plugs that are only nearly facet-on, needs a stability version
of each step. I did not get it to close, so I make no claim beyond the theorem.

**What a real improvement would need.** An argument that, for arbitrary R, v, finds a pair (i, j) with
‖v_j g_i − v_i g_j‖₁ close to |v_i| + |v_j| (Prop. 2), using the orthogonality of the g_i globally, the
way Hervay's recursion does for staircases. Proving ν(d) ≤ 1 + O(1/d²), let alone 1 + O(κ^(−d)), would be
a genuinely new result; proving ν(d) = f(d−1, d) would settle the HSW conjecture.

## 7. Files

* `lean/` — Lean project: `HypercubeUpper/Bound.lean` (the proof), Hervay's definition files (unchanged
  copies, Apache-2.0), `Check.lean` (statements and axioms), `README.md` (how to build).
* `code/nu_opt.py` — search with the 2^d-corner formula (d ≤ 6); `code/nu_opt_seeded.py`,
  `code/nu_opt_lift.py` — seeded variants.
* `code/nu_pairs_opt.py` — search with the pair formula (Prop. 2), lifting from d−1; `code/lift_chain.sh`.
* `code/pair_formula_check.py` — checks Prop. 2 against the corner formula.
* `code/check_obstructions.py` — the configurations of Section 6.
* `code/best_*.npz` — optimised (R, v) per dimension.
* `logs/` — all outputs.
