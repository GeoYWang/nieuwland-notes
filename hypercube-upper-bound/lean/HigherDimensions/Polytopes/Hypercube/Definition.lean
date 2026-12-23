import HigherDimensions.Definitions.Polytopes
import Mathlib.Data.Fintype.Pi

/-!
# The hypercube

The polytope `Hypercube.polytope d`: the convex hull of the `2ᵈ` points `(±1, …, ±1)` of `ℝᵈ`.
For `d = 3` these are the points of lean-new's `Platonic.Cube.polyhedron`.
-/

namespace Nieuwland.HigherDimensions.Hypercube

open Classical in
/-- The `d`-dimensional hypercube: the convex hull of the `2ᵈ` points whose coordinates are all
`-1` or `1`. -/
noncomputable def polytope (d : ℕ) : Polytope d where
  vertices := Fintype.piFinset fun _ => {-1, 1}

end Nieuwland.HigherDimensions.Hypercube
