# Verification of the cyclic toroidal count

The release entry is [the self-contained proof](../paper/elementary.pdf) with [source](../paper/elementary.tex). Read [the longer derivation](../paper/toroidal-queens.pdf) for the Fourier analysis, periodic coefficients and normalized cubic uniformity estimates. The earlier checkpoints are records of work at those times. Some describe intermediate estimates subsequently improved or superseded. Numbering is preserved for cross-references.

## Proof checks

* The two independent readings of the short proof are [A](../notes/review_elementary_A.md) and [B](../notes/review_elementary_B.md). The checks cover the Gaussian normalization, determinant, exponential scale, rank argument including cut vertices, and the order of integration and cancellation. Clarifications were incorporated after the reviews.
* The other proof uses a polytope and an independent Fourier calculation. The sequential reviews [one](../notes/referee_cyclic1.md), [two](../notes/referee_cyclic2.md) and [three](../notes/referee_cyclic3.md) address these arguments. They refer to intermediate versions. The smooth potential and direct cancellation appeared later.
* [The explicit estimate](../notes/explicit_queens.md) received a [separate audit](../notes/referee_explicit.md) with independent enumeration at fixed colors. [The hand calculation](../proofs/second.md) also received a [separate check](../notes/review_second.md), which recomputed the graph counts and applied the differential operators symbolically.
* The [arithmetic cutoff](../paper/index.tex), [factorial remainder](../paper/factorial.tex), [cubic approximation](../paper/cube.tex), [quadratic inverse bound](../paper/inverse.tex) and [higher numerical corrections](../paper/numerical.tex) are supplementary. The eight-page proof does not assume any of them.

## Computational checks

The [experiment guide](../experiments/README.md) gives the inputs, algorithms and commands. The direct enumeration through 25 and outside counts for 29 and 31 agree with the counts fixing the origin after restoring the translation factor. The two calculations of the sixth coefficient agree for all 64 divisibility profiles. Sampled counts are recorded only at the four orders with completed exact comparisons.

No general claim of the least possible periods after specialization to full density is needed. The release makes no claim of human review, formal verification or priority.
