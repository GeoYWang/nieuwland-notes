# Lean proof: nu(d-cube) <= sqrt(d/(d-1))

- `HypercubeUpper/Bound.lean`: the proof (no `sorry`, no `native_decide`; axioms: propext, Classical.choice, Quot.sound).
- `HigherDimensions/Definitions/*.lean`, `HigherDimensions/Polytopes/Hypercube/Definition.lean`: byte-for-byte copies of
  Bence Hervay's definitions (github.com/bence-hervay/nopert-nieuwland-lean, commit d7068ef, Apache-2.0), so the theorem
  is stated about exactly his `Polytope.nieuwland`, `FitsThrough` and `Hypercube.polytope`.
- Main theorem: `Nieuwland.HigherDimensions.Hypercube.UpperBound.nieuwland_le_sqrt :
  ∀ d, 2 ≤ d → (Hypercube.polytope d).nieuwland ≤ √(d / (d - 1))`.

Build (Lean v4.34.1, Mathlib v4.34.1):
    lake exe cache get && lake build && lake env lean Check.lean
Output of the check: ../logs/lean_check.log
