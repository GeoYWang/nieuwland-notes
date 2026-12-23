import HigherDimensions.Definitions.Nieuwland
import HigherDimensions.Polytopes.Hypercube.Definition
import Mathlib.Algebra.Order.Chebyshev
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Convex.Basic

/-!
# An upper bound for the Nieuwland number of the hypercube

For the hypercube `[-1, 1]ᵈ` (`Hypercube.polytope d`, with the definitions of Rupertness and of the
Nieuwland number from `HigherDimensions/Definitions/`), we prove

  `ν(hypercube) ≤ √(d / (d - 1))`   for every `d ≥ 2`.

Proof. Suppose `c • cube` fits through the cube with rotations `R₁, R₂` and shift `t`.
1. *Support functions.* For a corner `s` of the cube and a direction `w` of the screen, the point
   `proj (R₁ (c s)) + t` is the shadow of some point `x` of the cube under `R₂`, so its pairing with
   `w` is at most `∑ₖ |(R₂ᵀ (w, 0))ₖ|`. Doing this for `s, w` and for `-s, -w` and adding cancels `t`.
2. *The test direction* `w = proj (R₁ s)` gives, for every corner `s`,
   `c · |proj (R₁ s)|² ≤ ∑ₖ |∑ⱼ N k j sⱼ|`  with `N = R₂ᵀ E R₁`, `E = diag(1, …, 1, 0)`.
3. *Average over all `2ᵈ` corners.* `∑ₛ sⱼ sₗ = 2ᵈ δⱼₗ`. The left side sums to `c 2ᵈ (d - 1)`.
   By Cauchy–Schwarz the right side is at most `√(2ᵈ d · 2ᵈ ∑ₖⱼ N k j²) = 2ᵈ √(d (d - 1))`.
So `c ≤ √(d / (d - 1))`. We work with `d = n + 1`.
-/

open Matrix Finset

namespace Nieuwland.HigherDimensions.Hypercube.UpperBound

open Nieuwland.HigherDimensions

variable {n : ℕ}

/-! ### Sums over the corners `(±1, …, ±1)` -/

lemma mem_vertices {m : ℕ} {s : Fin m → ℝ} :
    s ∈ (polytope m).vertices ↔ ∀ i, s i = -1 ∨ s i = 1 := by
  simp [polytope, Fintype.mem_piFinset]

lemma mul_self_of_mem {m : ℕ} {s : Fin m → ℝ} (hs : s ∈ (polytope m).vertices) (i : Fin m) :
    s i * s i = 1 := by
  rcases mem_vertices.mp hs i with h | h <;> simp [h]

lemma neg_mem {m : ℕ} {s : Fin m → ℝ} (hs : s ∈ (polytope m).vertices) :
    -s ∈ (polytope m).vertices := by
  refine mem_vertices.mpr fun i => ?_
  rcases mem_vertices.mp hs i with h | h <;> simp [h]

lemma card_vertices (m : ℕ) : ((polytope m).vertices.card : ℝ) = 2 ^ m := by
  have h2 : ({-1, 1} : Finset ℝ).card = 2 := Finset.card_pair (by norm_num)
  simp [polytope, Fintype.card_piFinset, h2]

/-- `∑ₛ sⱼ sₗ = 2ᵐ δⱼₗ` over the corners `s` of the cube. -/
lemma sum_mul (m : ℕ) (j l : Fin m) :
    ∑ s ∈ (polytope m).vertices, s j * s l = if j = l then (2 : ℝ) ^ m else 0 := by
  split_ifs with h
  · subst h
    rw [Finset.sum_congr rfl (fun s hs => mul_self_of_mem hs j)]
    simp [card_vertices]
  · have key : ∀ s : Fin m → ℝ,
        s j * s l = ∏ i, ((if i = j then s i else 1) * (if i = l then s i else 1)) := by
      intro s
      rw [Finset.prod_mul_distrib]
      simp
    simp_rw [key]
    rw [show (polytope m).vertices = Fintype.piFinset fun _ => ({-1, 1} : Finset ℝ) from rfl]
    rw [Finset.sum_prod_piFinset ({-1, 1} : Finset ℝ)
      (fun i a => (if i = j then a else 1) * (if i = l then a else 1))]
    refine Finset.prod_eq_zero (Finset.mem_univ j) ?_
    rw [Finset.sum_pair (by norm_num)]
    simp [h]

/-- `∑ₛ (∑ⱼ aⱼ sⱼ)² = 2ᵐ ∑ⱼ aⱼ²` over the corners `s` of the cube. -/
lemma sum_sq (m : ℕ) (a : Fin m → ℝ) :
    ∑ s ∈ (polytope m).vertices, (∑ j, a j * s j) ^ 2 = 2 ^ m * ∑ j, a j ^ 2 := by
  calc ∑ s ∈ (polytope m).vertices, (∑ j, a j * s j) ^ 2
      = ∑ s ∈ (polytope m).vertices, ∑ j, ∑ l, a j * a l * (s j * s l) := by
        refine Finset.sum_congr rfl fun s _ => ?_
        rw [sq, Finset.sum_mul_sum]
        refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun l _ => ?_
        ring
    _ = ∑ j, ∑ l, a j * a l * ∑ s ∈ (polytope m).vertices, s j * s l := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun l _ => ?_
        rw [Finset.mul_sum]
    _ = ∑ j, a j * a j * 2 ^ m := by
        refine Finset.sum_congr rfl fun j _ => ?_
        simp only [sum_mul, mul_ite, mul_zero]
        rw [Finset.sum_ite_eq]
        simp
    _ = 2 ^ m * ∑ j, a j ^ 2 := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun j _ => ?_
        ring

/-! ### The cube is the box, and shadows -/

lemma abs_le_one_of_mem_hull {m : ℕ} {x : Fin m → ℝ} (hx : x ∈ (polytope m).hull) (k : Fin m) :
    |x k| ≤ 1 := by
  have hsub : (polytope m).hull ⊆ Set.univ.pi fun _ => Set.Icc (-1 : ℝ) 1 := by
    refine convexHull_min ?_ (convex_pi fun _ _ => convex_Icc _ _)
    intro v hv i _
    rcases mem_vertices.mp hv i with h | h <;> simp [h]
  exact abs_le.mpr (hsub hx k (Set.mem_univ _))

lemma proj_apply_castSucc (p : Fin (n + 1) → ℝ) (i : Fin n) : proj p i = p (Fin.castSucc i) := rfl

/-- **Step 1.** The support inequality at a corner `s` of the plug in a screen direction `w`. -/
lemma support_ineq {c : ℝ} {R₁ R₂ : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ} {t : Fin (n + 1 - 1) → ℝ}
    (hsub : {proj (R₁ *ᵥ x) + t | x ∈ ((polytope (n + 1)).smul c).hull} ⊆
      interior {proj (R₂ *ᵥ x) | x ∈ (polytope (n + 1)).hull})
    {s : Fin (n + 1) → ℝ} (hs : s ∈ (polytope (n + 1)).vertices) (w : Fin n → ℝ) :
    c * ∑ i : Fin n, (R₁ *ᵥ s) (Fin.castSucc i) * w i + ∑ i : Fin n, t i * w i ≤
      ∑ k, |∑ i : Fin n, R₂ (Fin.castSucc i) k * w i| := by
  have hmem : c • s ∈ ((polytope (n + 1)).smul c).hull := by
    refine subset_convexHull ℝ _ ?_
    simp only [Polytope.smul, Finset.coe_image]
    exact ⟨s, hs, rfl⟩
  obtain ⟨x, hx, hxeq⟩ := interior_subset (hsub ⟨c • s, hmem, rfl⟩)
  have hcoord : ∀ i : Fin n,
      (R₂ *ᵥ x) (Fin.castSucc i) = c * (R₁ *ᵥ s) (Fin.castSucc i) + t i := by
    intro i
    have := congrFun hxeq i
    simpa [proj_apply_castSucc, Matrix.mulVec_smul] using this
  calc c * ∑ i : Fin n, (R₁ *ᵥ s) (Fin.castSucc i) * w i + ∑ i : Fin n, t i * w i
      = ∑ i : Fin n, (R₂ *ᵥ x) (Fin.castSucc i) * w i := by
        rw [Finset.mul_sum, ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [hcoord]
        ring
    _ = ∑ k, x k * ∑ i, R₂ (Fin.castSucc i) k * w i := by
        simp only [Matrix.mulVec, dotProduct, Finset.sum_mul, Finset.mul_sum]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun i _ => ?_
        ring
    _ ≤ ∑ k, |∑ i, R₂ (Fin.castSucc i) k * w i| := by
        refine Finset.sum_le_sum fun k _ => ?_
        calc x k * ∑ i, R₂ (Fin.castSucc i) k * w i
            ≤ |x k * ∑ i, R₂ (Fin.castSucc i) k * w i| := le_abs_self _
          _ = |x k| * |∑ i, R₂ (Fin.castSucc i) k * w i| := abs_mul _ _
          _ ≤ 1 * |∑ i, R₂ (Fin.castSucc i) k * w i| :=
              mul_le_mul_of_nonneg_right (abs_le_one_of_mem_hull hx k) (abs_nonneg _)
          _ = |∑ i, R₂ (Fin.castSucc i) k * w i| := one_mul _

/-- Reordering a fourfold sum. -/
lemma sum4_comm {α β γ δ : Type*} [Fintype α] [Fintype β] [Fintype γ] [Fintype δ]
    (f : α → β → γ → δ → ℝ) :
    ∑ a, ∑ b, ∑ c, ∑ d, f a b c d = ∑ c, ∑ d, ∑ a, ∑ b, f a b c d := by
  calc ∑ a, ∑ b, ∑ c, ∑ d, f a b c d = ∑ a, ∑ c, ∑ b, ∑ d, f a b c d :=
        Finset.sum_congr rfl fun a _ => Finset.sum_comm
    _ = ∑ c, ∑ a, ∑ b, ∑ d, f a b c d := Finset.sum_comm
    _ = ∑ c, ∑ a, ∑ d, ∑ b, f a b c d :=
        Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun a _ => Finset.sum_comm
    _ = ∑ c, ∑ d, ∑ a, ∑ b, f a b c d := Finset.sum_congr rfl fun c _ => Finset.sum_comm

/-- Rows of a matrix with `R Rᵀ = 1` are orthonormal. -/
lemma row_orth {m : ℕ} {R : Matrix (Fin m) (Fin m) ℝ} (hR : R * Rᵀ = 1) (a b : Fin m) :
    ∑ k, R a k * R b k = if a = b then 1 else 0 := by
  have := congrFun (congrFun hR a) b
  simpa [Matrix.mul_apply, Matrix.one_apply] using this

/-- **The bound on the scale.** If `c • cube` fits through the cube of `ℝⁿ⁺¹`, `n ≥ 1`, then
`c² n ≤ n + 1`. -/
theorem sq_mul_le_of_fitsThrough_smul (hn : 1 ≤ n) {c : ℝ} (hc : 0 ≤ c)
    (h : ((polytope (n + 1)).smul c).FitsThrough (polytope (n + 1))) :
    c ^ 2 * n ≤ n + 1 := by
  obtain ⟨R₁, hR₁, R₂, hR₂, t, hsub⟩ := h
  have o₁ : R₁ * R₁ᵀ = 1 :=
    (mem_orthogonalGroup_iff _ _).mp (mem_specialOrthogonalGroup_iff.mp hR₁).1
  have o₂ : R₂ * R₂ᵀ = 1 :=
    (mem_orthogonalGroup_iff _ _).mp (mem_specialOrthogonalGroup_iff.mp hR₂).1
  set V := (polytope (n + 1)).vertices with hV
  -- `N k j = ∑ᵢ R₂ᵢₖ R₁ᵢⱼ`, the sum over the first `n` rows
  set N : Fin (n + 1) → Fin (n + 1) → ℝ :=
    fun k j => ∑ i : Fin n, R₂ (Fin.castSucc i) k * R₁ (Fin.castSucc i) j with hN
  have hNs : ∀ (s : Fin (n + 1) → ℝ) k,
      ∑ i : Fin n, R₂ (Fin.castSucc i) k * (R₁ *ᵥ s) (Fin.castSucc i) = ∑ j, N k j * s j := by
    intro s k
    simp only [hN, Matrix.mulVec, dotProduct, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_
    ring
  -- Step 2: the inequality at each corner
  have hvert : ∀ s ∈ V, c * ∑ i : Fin n, (∑ j, R₁ (Fin.castSucc i) j * s j) ^ 2 ≤
      ∑ k, |∑ j, N k j * s j| := by
    intro s hs
    have h1 := support_ineq hsub hs (fun i => (R₁ *ᵥ s) (Fin.castSucc i))
    have h2 := support_ineq hsub (neg_mem hs) (fun i => -(R₁ *ᵥ s) (Fin.castSucc i))
    simp only [Matrix.mulVec_neg, Pi.neg_apply, neg_mul, mul_neg, neg_neg,
      Finset.sum_neg_distrib, abs_neg] at h2
    simp only [hNs] at h1 h2
    have hsq : ∑ i : Fin n, (∑ j, R₁ (Fin.castSucc i) j * s j) ^ 2 =
        ∑ i : Fin n, (R₁ *ᵥ s) (Fin.castSucc i) * (R₁ *ᵥ s) (Fin.castSucc i) := by
      refine Finset.sum_congr rfl fun i _ => ?_
      simp [Matrix.mulVec, dotProduct, sq]
    rw [hsq]
    linarith
  -- Step 3: sum over the corners
  have hL : ∑ s ∈ V, c * ∑ i : Fin n, (∑ j, R₁ (Fin.castSucc i) j * s j) ^ 2 =
      c * (2 ^ (n + 1) * n) := by
    rw [← Finset.mul_sum, Finset.sum_comm]
    congr 1
    simp only [hV, sum_sq]
    have hrow : ∀ i : Fin n, ∑ j, R₁ (Fin.castSucc i) j ^ 2 = 1 := by
      intro i
      have := row_orth o₁ (Fin.castSucc i) (Fin.castSucc i)
      simpa [sq] using this
    simp [hrow, mul_comm]
  have hF : ∑ k, ∑ j, N k j ^ 2 = n := by
    have expand : ∀ k j, N k j ^ 2 = ∑ i : Fin n, ∑ i' : Fin n,
        (R₂ (Fin.castSucc i) k * R₂ (Fin.castSucc i') k) *
        (R₁ (Fin.castSucc i) j * R₁ (Fin.castSucc i') j) := by
      intro k j
      simp only [hN, sq, Finset.sum_mul_sum]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun i' _ => ?_
      ring
    simp only [expand]
    rw [sum4_comm]
    calc ∑ i : Fin n, ∑ i' : Fin n, ∑ k, ∑ j,
          (R₂ (Fin.castSucc i) k * R₂ (Fin.castSucc i') k) *
          (R₁ (Fin.castSucc i) j * R₁ (Fin.castSucc i') j)
        = ∑ i : Fin n, ∑ i' : Fin n,
          (∑ k, R₂ (Fin.castSucc i) k * R₂ (Fin.castSucc i') k) *
          (∑ j, R₁ (Fin.castSucc i) j * R₁ (Fin.castSucc i') j) := by
          simp only [Finset.sum_mul_sum]
      _ = n := by
          simp only [row_orth o₁, row_orth o₂, Fin.castSucc_inj, mul_ite, mul_one, mul_zero]
          simp
  have hR : (∑ s ∈ V, ∑ k, |∑ j, N k j * s j|) ^ 2 ≤
      ((2 : ℝ) ^ (n + 1) * (n + 1)) * (2 ^ (n + 1) * n) := by
    rw [← Finset.sum_product']
    refine sq_sum_le_card_mul_sum_sq.trans (le_of_eq ?_)
    rw [Finset.sum_product, Finset.card_product]
    simp only [sq_abs]
    rw [Finset.sum_comm]
    simp only [hV, sum_sq]
    rw [← Finset.mul_sum, hF]
    push_cast
    rw [card_vertices]
    simp
  have hsum := Finset.sum_le_sum hvert
  rw [hL] at hsum
  have hpos : 0 ≤ c * (2 ^ (n + 1) * n) := by positivity
  have key : (c * (2 ^ (n + 1) * n)) ^ 2 ≤ ((2 : ℝ) ^ (n + 1) * (n + 1)) * (2 ^ (n + 1) * n) :=
    (pow_le_pow_left₀ hpos hsum 2).trans hR
  have hn' : (1 : ℝ) ≤ n := by exact_mod_cast hn
  have hA : 0 < ((2 : ℝ) ^ (n + 1)) ^ 2 * n := by positivity
  have key' : ((2 : ℝ) ^ (n + 1)) ^ 2 * n * (c ^ 2 * n) ≤ ((2 : ℝ) ^ (n + 1)) ^ 2 * n * (n + 1) := by
    nlinarith [key]
  exact le_of_mul_le_mul_left key' hA

/-- **The Nieuwland number of the hypercube is at most `√(d / (d - 1))`**, for every `d ≥ 2`. -/
theorem nieuwland_le_sqrt (d : ℕ) (hd : 2 ≤ d) :
    (polytope d).nieuwland ≤ √((d : ℝ) / (d - 1)) := by
  obtain ⟨n, rfl⟩ : ∃ n, d = n + 1 := ⟨d - 1, by omega⟩
  have hn : 1 ≤ n := by omega
  refine Real.sSup_le ?_ (Real.sqrt_nonneg _)
  rintro c ⟨hc, hfit⟩
  have h := sq_mul_le_of_fitsThrough_smul hn hc.le hfit
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  rw [show ((n + 1 : ℕ) : ℝ) - 1 = n by push_cast; ring]
  refine Real.le_sqrt_of_sq_le ?_
  rw [le_div_iff₀ hn']
  push_cast
  linarith

end Nieuwland.HigherDimensions.Hypercube.UpperBound
