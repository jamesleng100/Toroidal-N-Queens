# Who did what on the toroidal queens project

This is a guide to the work recorded on 29 December 2026. It covers the lead assistant, ten named agent assignments, and the other contributions identifiable by subject or review label. Each link goes to the underlying work. Several assignments produced more than one file, and some reports have no author field. The number of reports therefore cannot establish the number of distinct agents.

The main deliverable was the [eight-page manuscript](paper/elementary.pdf). For labelled boards of cyclic order $n$ coprime to six, the draft claims

$$
T(n)=e^{-3/2}n^3\frac{(n!)^3}{n^{2n}}\left(1+\frac{2}{n}+O(n^{-2})\right).
$$

The [longer manuscript](paper/toroidal-queens.pdf) gives an alternative derivation and higher corrections. Both manuscripts are AI-generated research drafts. The reviews below are AI checks of particular versions. Human peer review, formal verification and priority are unestablished.

## Lead assistant

I coordinated the project, assembled the manuscripts and maintained the [fact graph](graph/README.md). The following table separates my work integrating the argument from the individual contributions credited below.

| Stage | What I did | Written record |
|---|---|---|
| Literature | Reviewed Green's problem 97, the Bowtell–Keevash estimate, and the additive-triples work of Eberhard, Manners and Mrazović. Recorded which parts of Pei's approach had analogues for permutation vectors. | [Literature survey](sources/literature.md) · [Pei reading notes](sources/pei.md) |
| Counting and localization | Formulated the count as a squarefree coefficient. Developed the Gaussian integral and contour argument to control errors relative to the exponentially small permutation density. Combined this with the structural and Fourier estimates. | [Initial construction](checkpoints/root-01.md) · [Assembly](checkpoints/root-02.md) · [Contour proof](proofs/contour.md) |
| Corrections | Organized the connected expansion and arithmetic analysis. Worked out the cancellation on even numbers of rows and the hand calculation giving the relative term $-19/(6n^2)$. | [Connected expansion](proofs/connected.md) · [Arithmetic filtration](proofs/abelian-filtration.md) · [Even rows](proofs/even.md) · [Second correction](proofs/second.md) |
| Computation | Coordinated exact board counts, comparisons of coefficient calculations, a numerical test of the contour Jacobian and sampling checks. Recorded the discarded overflow run and the change to exact division. | [Run history](checkpoints/root-03.md) · [Experiment guide](experiments/README.md) · [Jacobian test](experiments/smooth_integral.out) |
| Final manuscript | Replaced the polytope construction in the short version with a smooth deformation. Integrated cyclic reviewer 3's cancellation argument, incorporated the final reviews and recorded which supplementary results the short proof uses. | [Earlier version](paper/short.tex) · [Revision record](checkpoints/root-12.md) · [Final source](paper/elementary.tex) |
| Release | Organized the proof checks, published the manuscripts and reproducible experiments, then preserved earlier versions, reports and computational attachments with checksums. | [Verification record](checkpoints/final.md) · [Archive guide](archive/README.md) · [Inventory](archive/inventory.tsv) |

## Named agent assignments

### Directly attributed work

These four assignments have an explicit correspondence between the agent's completion report and the files.

| Agent | Contribution and outcome |
|---|---|
| **explicit_ref** | Wrote the [explicit error estimate](notes/explicit_queens.md) and [exact checker](experiments/explicit_queens.py). Tracked numerical constants in the smoothing and determinant estimates. For admissible $n\ge 10^{54}$ the note bounds the relative remainder after the second correction by $10^{30}/n^3$. The threshold is sufficient and very conservative. |
| **explicit_audit** | [Audited the explicit estimate](notes/referee_explicit.md). Repeated the finite calculation with the four colors fixed, checking 77,427 five-row orbits and 2,867,843 six-row orbits. Verified the cancellation of the periodic terms at this order and suggested clarifying the choice of scalar phase. |
| **cyclic_period_new** | Wrote an [archived bound on when primes enter the coefficients](archive/notes/period_new.md) and an [orbit calculation](archive/experiments/period_new_orbits.py). The bound is $2p-2$ for primes $p>3$. The general prime-power question remained open. Separately [checked the hand calculation](notes/review_second.md), recounting the graph colorings and recovering $-19/6$ under the stated input formulas. |
| **cyclic_period_audit** | [Reviewed the first occurrences of divisors](archive/notes/review_period_sign.md). Gave a shorter sign argument, checked the contributions at 23 and 25 and tabulated joint periods through order ten. The report distinguishes the computations rerun from larger enumerations accepted from earlier runs. |

### Inferred assignments

The following six names match the task descriptions and filenames. Attribution to each name is provisional. The linked reports document the work itself.

| Agent | Work associated with the assignment |
|---|---|
| **arithmetic_review** | [Checked the filtration](notes/referee_arithmetic.md) and classified small systems whose ranks drop modulo a prime. Derived the first factorization-dependent change, an extra $8/n^3$ in the relative expansion when five divides $n$. |
| **board_audit** | [Audited the optional-line model](archive/notes/referee_boards.md) and its treatment of repeated pair correlations, with a [Wick expansion check](archive/experiments/board_audit_wick.py). This was a separate board extension. |
| **coeff_fast** | Developed a [fourth-correction calculation](notes/fast.md) using nonzero frequencies satisfying the comparison equations. The [enumerator](experiments/fast.cpp) and [checker](experiments/fast_check.py) accompany the nine-row computation. |
| **cube_audit** | [Checked the normalized cubic uniformity calculation](notes/referee_cube.md), including the phase count and the use of invertible coefficients for composite cyclic orders. |
| **cyclic_ref1** | [Compared both localization proofs](notes/referee_cyclic1.md). Checked the polytope and smooth Jacobians, identified a qualification about the parameters and recommended the smooth version. |
| **cyclic_ref2** | [Reconstructed the cyclic count](notes/referee_cyclic2.md) from the signed row law, checked the truncation and summation, and tested small connected coefficients by integer calculations. |

## Contributions recorded by role

The labels below come from the project files. A label identifies a piece of work. The surviving records do not consistently identify the agent behind it.

### Three initial approaches

| Role | Work and its effect on the project |
|---|---|
| [Fourier](graph/fourier.tsv) | Adapted the projection method for permutation indicators and [bounded sparse supports](proofs/fourier_sparse.md). Ordinary sparse frequency neighborhoods accounted for a factor $n^2$, leaving a missing factor $n$. Derived the [first correction](proofs/fourier_expansion.md) and [audited the contour](proofs/fourier_contour_audit.md). |
| [Structure](graph/structure.tsv) | Translated the [Pei analogy](notes/structure-pei.md) into constraints on phase differences. Proved [derivative covering and stability estimates](proofs/structure-gradient-stability.md) that identify $n^3$ compatible phase orbits. Also developed a [normalized cube estimate](proofs/structure-cube.md) and [checked localization](checkpoints/structure-01.md). |
| [Matching](graph/matching.tsv) | Derived [partial matching estimates](proofs/matching_partial.md) and recorded the [obstruction at perfect matchings](checkpoints/matching-01.md). The [independent audit](proofs/matching_audit.md) gave a sampling construction reducing the logarithm of the covering number at fixed resolution from $O(n^{3/4}\log n)$ to $O(n^{2/3}\log n)$. Ran [small-board checks](experiments/matching_checks.py). |

### Review of the main argument

The first A, B and C reports concern the earlier proof. The two elementary reviews refer to the later eight-page manuscript. The letters alone do not establish common authorship.

| Report | What the reviewer checked or changed |
|---|---|
| [Early A](notes/referee_a.md) | Checked the Gaussian normalization, contour volume and phase selection. Independently enumerated the first correction and suggested an explicit radial inequality. |
| [Early B](notes/referee_b.md) | Checked sparse projection normalization and periodicity. Gave an elementary incidence count for the first correction. |
| [Early C](notes/referee_c.md) | Reviewed the cube estimate, its abelian extension and the independent matching calculation. |
| [Main proof audit](notes/referee_main_final.md) | Tested the exponential size of the error against the required relative scale and checked the coefficient identity and deformation. |
| [Short proof review](notes/referee_short.md) | Reviewed the earlier short manuscript through the $2/n$ correction, including the localization and local summation arguments. |
| [Cyclic reviewer 3](notes/referee_cyclic3.md) | Supplied the simplification adopted in the eight-page proof. Discard entire terms with zero signed integral before grouping the attacks present at each assignment. A greedy basis argument then bounds the remaining sum. See the [saved derivation](archive/proofs/signed-collisions.tex). |
| [Elementary A](notes/review_elementary_A.md) | Checked all eight rendered pages, the simultaneous parameter choices and the determinant bound for composite orders. Flagged a typesetting defect and places needing more detail. |
| [Elementary B](notes/review_elementary_B.md) | Tested cut vertices, the order of integration and cancellation, and compatibility of the support cutoff with the contour. Requested an explicit domain for the finite sum. |

### Arithmetic, coefficients and other checks

| Record | Contribution |
|---|---|
| [Connected review](notes/referee_connected.md) | Checked the rank threshold and summation for connected comparisons and analyzed the small line intersections. |
| [Arithmetic calculation](notes/arithmetic.md) and [wheel review](notes/referee_wheel.md) | Checked the numerical expansion and the small rank drops responsible for the dependence on divisibility by five. |
| [Index review](notes/referee_index.md) | Improved the [original spanning-tree estimate](proofs/index-first.tex) by using two contracted graphs together. The [revised bound](paper/index.tex) limits which arithmetic indices can occur. |
| [Factorial remainder](notes/referee_factorial.md) | Reviewed the error bound when the truncation order grows. |
| [Inverse estimate](notes/referee_inverse.md) | Checked the rank and support bounds for large quadratic correlations and explained the role of a linear twist at the exact threshold. |
| [Missing lines](notes/referee_holes.md) | Checked the [partial and prescribed counts](proofs/holes.md), including the range of allowed omissions. |
| [Fourth correction](notes/referee_fourth.md) | Recomputed the nine-row contribution by a separate enumeration and checked the divisibility corrections at five and seven. |
| [Nine and ten rows](notes/sub10.md) and [degree six](notes/six.md) | Computed successive terms beyond the leading connected contributions on these rows. A [separate degree-six audit](notes/referee_six.md) checked generation, evaluation and extraction. |
| [Eleven and twelve rows](notes/lead12.md) and [subleading terms](notes/sub12.md) | Derived the leading identities and calculated the next terms. An [archived calculation](archive/notes/sub12-balance.md) checked cubic circuits by signed frequencies. |
| [Thirteen and fourteen rows](notes/lead14.md) | Supplied leading terms for the sixth correction. Earlier notes preserve the [structural argument](archive/notes/tq14-structure.md) and [alternative attachment calculation](archive/notes/tq14-short.md). |
| [Period review](notes/periods_review.md) and [sign calculation](archive/notes/period_sign.md) | Distinguished polynomial periods from periods after setting density to one. Found two-term counterexamples to the proposed single-monomial pattern at 23 and 25 and investigated survival of the first possible term. |

### Archived extensions

These reports document work completed before the final focus on cyclic toroidal boards. None is required by the eight-page argument.

| Record | Scope |
|---|---|
| [Shifted count](archive/proofs/shifted.md) and [review](archive/notes/referee_shift.md) | Extended and checked the argument for arbitrary shifts of the two diagonals. |
| [Fixed](archive/notes/referee_smallh.md) and [growing](archive/notes/referee_largeh.md) doubling image, [odd-order review](archive/notes/referee_odd.md) | Checked separate group cases for strong complete mappings, including phase constraints and coset weights. |
| [Multiple directions](archive/notes/referee_directions_contour.md) and [polynomial tests](archive/notes/referee_primebias.md) | Audited the higher-power contour and lifting argument. Recorded a counterexample outside the stated range. |
| [Weighted completion](archive/notes/referee_scaled.md) and [bounded pair densities](archive/notes/referee_general_weighted.md) | Checked the determinant and error terms and studied restrictions to periodic sets and intervals. |

## How to check the record

The [fact graph](graph/root.tsv) locates the final argument at R64–R67, the second correction at R68 and the explicit error at R69. The [comparison table](experiments/compare.csv) separates exact board counts from asymptotic predictions. The [completed sampling table](experiments/samples_report.csv) covers 23, 25, 29 and 31. The archive also records an interrupted run at 35.

The [proof release](https://github.com/jamesleng100/Toroidal-N-Queens/tree/83fc0b27a43f451683f294ebdb3bced1ed0066bf) and [archive release](https://github.com/jamesleng100/Toroidal-N-Queens/tree/dda269475d8604b19466f62a0a2ee1467478a80a) preserve the two repository snapshots used for this account. It indexes all 32 released notes and 15 additional archived notes. Shared copies in the archive are counted once.

## Lean formalization on 30 December 2026

The later [Lean proof](lean/README.md) covers the leading term with relative error $o(1)$. It uses a different proof of coefficient extraction and of the contribution at one phase. The first and higher corrections in the manuscripts remain outside the formalization.

| Contributor | Work | Proof files |
|---|---|---|
| Lead assistant | Formalized the finite counting identities and phase classification, developed the heat equation argument, combined the estimates and checked the final statements. | [Finite count](lean/ToroidalQueens/Basic.lean) · [Comparison](lean/Comparison.md) · [Final theorem](lean/ToroidalQueens/Sharp.lean) · [Stirling form](lean/ToroidalQueens/Stirling.lean) |
| `lean_stability` | Proved quantitative stability and uniqueness of compatible phases, worked on the centered expansion and checked the normalization and heat argument. | [Stability](lean/ToroidalQueens/Stability.lean) · [Centered expansion](lean/ToroidalQueens/LocalExpansion.lean) |
| `lean_pointwise` | Bounded the weighted residual pointwise and constructed a finite set of tests of subexponential size. | [Pointwise estimates](lean/Pointwise.md) · [Test set](lean/ToroidalQueens/PointwiseNet.lean) |
| `lean_local` | Proved the permutation moment estimates, controlled the tail by averaging over orders and derived the factor $e^{-3/2}$ from isolated pairs. | [One phase](lean/Local.md) · [Local limit](lean/ToroidalQueens/LocalLimit.lean) |

The [audit](lean/Audit.lean) states the result with the three bijectivity conditions written out. The [replay script](lean/Replay.lean) checks compiled proof terms in a fresh Mathlib environment.
