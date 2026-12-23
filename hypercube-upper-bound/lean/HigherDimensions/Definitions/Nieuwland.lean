import HigherDimensions.Definitions.Rupertness

/-!
# Scaled polytopes and the Nieuwland number

The Nieuwland number of a polytope `P` measures how much room a passage of `P` through itself
leaves: it is the supremum of the scales `c` at which the copy `c P` fits through `P`.

For `d = 3` these are the definitions `Polyhedron.smul` and `Polyhedron.nieuwland` of lean-new's
`Definitions.Polyhedra` and `Definitions.Rupertness`.
-/

namespace Nieuwland.HigherDimensions

open Classical in
/-- The polytope `P` scaled by `c`: its points times `c`. -/
noncomputable def Polytope.smul {d : ℕ} (c : ℝ) (P : Polytope d) : Polytope d where
  vertices := P.vertices.image (c • ·)

/-- The **Nieuwland number** of `P`: the supremum of the scales `c > 0` such that `P` scaled by
`c` fits through `P`. -/
noncomputable def Polytope.nieuwland {d : ℕ} (P : Polytope d) : ℝ :=
  sSup {c : ℝ | 0 < c ∧ (P.smul c).FitsThrough P}

end Nieuwland.HigherDimensions
