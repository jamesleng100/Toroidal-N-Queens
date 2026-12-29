# Checkpoint 5 — improved inverse bound and the ten-row computation

Recorded 2026-12-29 at 02:11 UTC.

* A new independent audit in notes/referee_main_final.md checks the deformation and connected expansion through the first corrections. We added explicit Gaussian normalization and clarified how positions are fixed in the sparse count. The proof of the arithmetic cutoff now gives the stronger bound $\binom{j+1}{\lfloor (j+1)/2\rfloor}$. All reports are model-assisted checks.
* The section in paper/inverse.tex derives a sharp rank exponent at any fixed inverse polynomial threshold from the fixed-cutoff cubic bound. It works on the actual sum-zero subgroup. The proof counts relevant supports inside a small affine image and uses two bounds for the Fourier sum on each coincidence partition. Independent review is in progress.
* We completed the reading of Pei, including the appendices. See sources/pei.md.
* A rank argument for the lowest possible degree on an even number of rows is in proofs/even.md. It uses the relative rank bound also found independently in notes/fast.md. Two standard Python programs yield the table experiments/even.out. Only fourteen simple unlabelled graphs of order ten are needed after reduction. This is being checked against a second enumeration of active assignments.
* An independent line-intersection calculation in experiments/generic.cpp completed through $H_8$ at degree eleven. It gives $-1411/15$ for the generic third coefficient. Arithmetic partition runs now use small pieces with resumable state, as does the exact search for $T(25)$. The interrupted runs ended with a termination signal before attempting to publish complete results.
* The proofs of the shifted result and cubic expansion have separate audits. A new set of partial-matching results, including prescribed holes, is being developed separately.

