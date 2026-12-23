import HigherDimensions.Definitions.Polytopes
import Mathlib.LinearAlgebra.UnitaryGroup
import Mathlib.Topology.MetricSpace.Pseudo.Defs

/-!
# Fitting through, Rupert and Nopert polytopes

A polytope in `ℝᵈ` is looked at along the last coordinate axis: its shadow is its orthogonal
projection onto `ℝᵈ⁻¹`, the space of the first `d - 1` coordinates. Turning the polytope first
shows it from any other direction.

`plug` fits through `hole` when some shadow of `plug`, moved within `ℝᵈ⁻¹`, lies strictly inside
some shadow of `hole`: a straight tunnel with that shadow can be cut through `hole`, and `plug`
passes through it. A polytope is Rupert when it fits through itself, and a Nopert when it does not.

For `d = 3` these are the definitions of lean-new's `Definitions.Rupertness` (`proj` is `projXY`
there; `HigherDimensions.Checks`).
-/

open Matrix

namespace Nieuwland.HigherDimensions

/-- `SO(d)`, the rotations of `ℝᵈ`: the real `d × d` matrices `R` with `R * Rᵀ = 1` and
`det R = 1`. -/
scoped notation "SO(" d ")" => Matrix.specialOrthogonalGroup (Fin d) ℝ

/-- The orthogonal projection of `ℝᵈ` onto `ℝᵈ⁻¹` that forgets the last coordinate,
`(x₀, …, x_{d-2}, x_{d-1}) ↦ (x₀, …, x_{d-2})`: it sends a point to its shadow seen along the
last axis. -/
def proj {d : ℕ} (p : Fin d → ℝ) : Fin (d - 1) → ℝ :=
  fun i => p (Fin.castLE (Nat.sub_le d 1) i)

/-- `plug` **fits through** `hole`: there are rotations `R₁, R₂ ∈ SO(d)` and a translation
`t ∈ ℝᵈ⁻¹` such that the shadow of `R₁ plug`, moved by `t`, lies in the interior of the shadow of
`R₂ hole`. -/
def Polytope.FitsThrough {d : ℕ} (plug hole : Polytope d) : Prop :=
  ∃ R₁ ∈ SO(d), ∃ R₂ ∈ SO(d), ∃ t : Fin (d - 1) → ℝ,
    {proj (R₁ *ᵥ x) + t | x ∈ plug.hull} ⊆ interior {proj (R₂ *ᵥ x) | x ∈ hole.hull}

/-- A polytope `P` is **Rupert** if it fits through itself. -/
def Polytope.IsRupert {d : ℕ} (P : Polytope d) : Prop :=
  P.FitsThrough P

/-- A polytope is a **Nopert** if it is not Rupert. -/
def Polytope.IsNopert {d : ℕ} (P : Polytope d) : Prop :=
  ¬ P.IsRupert

end Nieuwland.HigherDimensions
