# The 600-cell and the 120-cell: numerical evidence that neither is Rupert

Status: **numerical evidence, not a proof.** Both questions remain open (Hervay's HigherDimensions README, checked 2026-12-30).
Definitions as in Hervay's `HigherDimensions/Definitions/Rupertness.lean`; t = 0 may be assumed for centrally symmetric P.
Objective F(R1, R2) = max over plug vertices of the gauge of the hole shadow; F < 1 somewhere iff P is Rupert, F = 1 at trivial poses.

## 1. Two searches (2026-12-20)

| | 600-cell | 120-cell |
|---|---|---|
| local optimisations (sequential LP), run 1 + run 2 | 12,493 + 46,600 | 3,776 + 12,200 |
| ending with F < 1 | 0 | 0 |
| best non-trivial local minimum | **1.0487152** | **1.0311366** |

Run 2's saved list showed 1.0229771 and 1.0229880 for the 600-cell. These are **not** local minima: polished with
Nelder–Mead they descend monotonically to F = 1 (a trivial pose, shadow vertices coinciding to 7e-14); `code/path.py`.
The same happens to 3 of the top 8 saved 120-cell poses. After polishing all 50 saved 600-cell poses and the top 8
120-cell poses, none lies below 1.0487152 or 1.0311366 (`logs/p*.log`). The two runs used different 120-cell coordinates
(standard coordinates; cell centroids of the 600-cell) and reach 1.0311366 independently.

Controls: the same searches find the passages of the tesseract and the 16-cell (scale 1.0074348) in most starts, and
none for the 24-cell (proved not Rupert by Hervay).

## 2. Exact first-order test at the trivial poses (2026-12-23)

At R1 = R2 = R, moving both rotations together keeps F = 1, so only A = A1 − A2 ∈ so(4) matters, and
F = 1 + ε·max_k ⟨a_k, A⟩ + O(ε²), the a_k coming from (hull vertex, incident facet) pairs of the shadow.
`code/valley.py` decides by LP whether some A makes all ⟨a_k, A⟩ negative, and otherwise returns a certified lower
bound r on the slope (from the largest cross-polytope inside conv{a_k}).

| polytope | status | random trivial poses | with first-order descent | smallest certified r |
|---|---|---|---|---|
| tesseract | Rupert | 600 | 192, F < 1 confirmed along the direction (`code/descent_check.py`) | — |
| 24-cell | not Rupert (Hervay) | 600 | 0 | 0.014 |
| 600-cell | open | 600 | 0 | 0.007 |
| 120-cell | open | 120 | 0 | 0.007 |

r stays about 0.07–0.09 near edge, face and cell axes of the 600-cell but tends to 0 linearly as the view approaches a
vertex axis (`code/valley_axes.py`). Caveats: random directions only, floating-point LPs, no control of the size of
the neighbourhood.

## 3. Independent search with a different optimiser

Nelder–Mead, 184 starts (600-cell: 63 uniform, 63 with both views along symmetry axes, 46 kicks of 0.05–0.4 rad
from the 1.0487 pose; 120-cell: 12 kicks from the 1.0311 pose): none below 1, none below the known minima. The same
code finds the tesseract passage in 5 of 17 uniform starts (`logs/s*.log`).

## Files
`code/` (run from any folder; inputs in `data/`), `data/` (saved best poses of both original runs),
`poses/` (polished best non-trivial poses), `logs/`. Convention: the shadow of v is the first three coordinates of R v.
