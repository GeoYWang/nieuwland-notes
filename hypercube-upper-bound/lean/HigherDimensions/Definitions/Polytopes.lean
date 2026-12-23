import Mathlib.Analysis.Convex.Hull
import Mathlib.Basic.Real.Basic

/-!
# Convex polytopes

A convex polytope in `ℝᵈ` is given by finitely many points; the polytope is their convex hull.
Points of `d`-dimensional space are coordinate vectors `Fin d → ℝ`. For `d = 3` this is
`Nieuwland.Polyhedron` of lean-new's `Definitions.Polyhedra`.
-/

namespace Nieuwland.HigherDimensions

/-- A convex polytope in `ℝᵈ`, given by a finite set of points. The polytope is their convex hull,
`Polytope.hull`. -/
structure Polytope (d : ℕ) where
  /-- The given points. Every vertex of the polytope is one of them. -/
  vertices : Finset (Fin d → ℝ)

/-- The polytope `P` as a subset of `ℝᵈ`: the convex hull of its vertices. -/
def Polytope.hull {d : ℕ} (P : Polytope d) : Set (Fin d → ℝ) :=
  convexHull ℝ (P.vertices : Set (Fin d → ℝ))

end Nieuwland.HigherDimensions
