# Checkpoint 6 — weighted completions, periods and fourth correction

Recorded 2026-12-29 at 02:49 UTC.

* The leading proof has an independent audit in notes/referee_main_final.md. The inverse result is checked in notes/referee_inverse.md, and two different partial-board calculations have reviews in notes/referee_holes.md and notes/referee_scaled.md. These are AI checks, with no human refereeing implied.
* The full rank-14 table for partial placements through eight positions is complete and passes direct graph checks at nine board sizes. Three separate formulations agree on the leading ten-row coefficient, and an independently generated nine-row value gives the same fourth correction. The supplemental calculation for the fifth degree is in progress.
* The proof in proofs/even.md now includes a signed cancellation of all the tree joins by generating functions. It recovers every entry of the preceding direct computation. On twelve rows it agrees with a separate enumeration of the trivalent pieces. See experiments/lagrange.out and notes/referee_index.md.
* The same review improves the rate in the arithmetic cutoff by using two contracted graphs. The stronger estimate is in paper/index.tex. The first version remains in proofs/index-first.tex.
* The new paper/periods.tex determines the precise period of the coefficients considered as polynomials in a density parameter, including a lower bound by a binary construction. Evaluating at density one gives the full-board coefficients. In general this evaluation could reduce the period. This question is under investigation.
* Current manuscript sources include the weighted theorem and the arithmetic criterion. The tabulation of the higher constants is to be integrated into the manuscript separately. The branch computation for the exact count at order 25 is nearly complete. Final independent audits and publication to the requested repository remain ahead.
