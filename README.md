# A sharp asymptotic for toroidal N-queens

**[Read the eight-page proof (PDF)](paper/elementary.pdf)** · [TeX source](paper/elementary.tex) · [Longer proof and corrections (PDF)](paper/toroidal-queens.pdf)

Let $T(n)$ count the permutations $f$ of $\mathbb Z/n\mathbb Z$ for which $f(x)+x$ and $f(x)-x$ are permutations. The boards are labelled. There is no quotient by translations or other symmetries.

For $\gcd(n,6)=1$ the result of the proof is

$$
\boxed{\displaystyle
 T(n)=e^{-3/2}n^3\frac{(n!)^3}{n^{2n}}
       \left(1+\frac2n+O(n^{-2})\right).}
$$

This holds uniformly for primes and admissible composites. Equivalently, the leading term is $(2\pi)^{3/2}e^{-3/2} n^{9/2}(n/e^3)^n$. The count is zero at the other orders. The proof through $2/n$ uses no computational input.

**Status.** This is an AI-generated research draft. The [Lean 4 formalization](lean/README.md) proves the **sharp relative asymptotic** $T(n)\sim e^{-3/2}n^3(n!)^3/n^{2n}$ for all admissible orders. The [theorem](lean/ToroidalQueens/Sharp.lean) has no unproved hypotheses. The $2/n$ correction and higher terms are results of the written drafts and remain outside the Lean proof. Several independent AI reviewers checked the written argument, including [review A](notes/review_elementary_A.md) and [review B](notes/review_elementary_B.md) of the short proof. Human peer review remains outstanding. The [literature review](sources/literature.md) documents the open question and the search for prior results. No worldwide priority claim is made.

## Formal proof

The [Lean proof](lean/README.md) uses a [heat equation and a maximum principle](lean/Comparison.md) for coefficient extraction and [centered permutation moments](lean/Local.md) to evaluate a single phase. The [pointwise estimates](lean/Pointwise.md) include the uniform inverse theorem and the finite test set. [Audit.lean](lean/Audit.lean) restates the result directly in terms of the functions being counted. [Replay.lean](lean/Replay.lean) rechecks the compiled declarations using the Lean kernel.

## Where the constants come from in the paper

1. Form $X(z)=\sum_{x,y}z_1(x)z_2(y)z_3(x+y)z_4(x-y)$. The squarefree coefficient of $X^n$ counts the $n!$ orderings of each board. Its normalized value has scale $\exp(-4n+o(n))$.
2. A complex Gaussian integral extracts this coefficient. The gradient of a smooth convex function moves the contour. A small net of derivatives ensures that the extra logarithmic cost of the Jacobian is $o(n)$. This makes a fixed gap in a pointwise inequality sufficient for exponentially small **relative** error.
3. Near equality requires flat moduli and compatible phases. Taking three differences along the other three kernels forces the character selected at each increment to depend additively on that increment. Two free linear parameters and the polarization identity $(x+y)^2+(x-y)^2=2x^2+2y^2$ leave $n^3$ equal contributions. Ordinary sparse Fourier neighborhoods alone supply only $n^2$ of these.
4. In a single contribution, inclusion-exclusion and a connected expansion reduce the constant to a pair of positions. Four negative three-label coincidences and one positive four-label coincidence give $(-4+1)/2=-3/2$ in the exponent. A rank estimate and cancellation over independent subsets control the remaining sum uniformly in the factorization of $n$.

## Corrections and checks

With $A_n=e^{-3/2}n^3(n!)^3/n^{2n}$, the next terms are

$$
 \frac{T(n)}{A_n}
 = 1+\frac{2}{n}-\frac{19}{6n^2}
   +\frac{-1411/15+8\mathbf 1_{5\mid n}}{n^3}+O(n^{-4}).
$$

The first shift with factorization is $8/n^3$ at multiples of five. [The wheel argument](paper/wheel.tex) proves the shift by hand. [The second correction](proofs/second.md) has a hand derivation using small graphs, checked in [a separate review](notes/review_second.md). [The explicit error proof](notes/explicit_queens.md) and [its audit](notes/referee_explicit.md) give the bound $|T(n)/A_n-1-2/n+19/(6n^2)|\le 10^{30}/n^3$ for admissible $n\ge 10^{54}$. This sufficient threshold is very conservative.

The [long manuscript](paper/toroidal-queens.tex) contains an alternative contour argument and a full expansion with periodic rational coefficients and factorial remainder bounds. Its [numerical appendix](paper/numerical.tex) reports exact finite computations through order six, including the generic part of the cubic coefficient. The [comparison table](experiments/compare.csv) shows why the resulting asymptotic series should be used cautiously at small orders. No coefficients were fitted to the full-board counts.

## Guide to the repository

| Material | Location |
|---|---|
| Lean 4 formalization and build instructions | [Lean project](lean/README.md) and [axiom audit](lean/Audit.lean) |
| Sources, open status and the role of the Type II analogy | [Literature](sources/literature.md) and [reading notes on Pei](sources/pei.md) |
| Fourier contributions, normalized uniformity estimates and inverse theorem | [Sparse projections](paper/sparse.tex), [cubic uniformity](paper/cube.tex), [quadratic correlations](paper/inverse.tex) |
| Arithmetic dependence | [Connected expansion](paper/expansion.tex), [index bounds](paper/index.tex), [coefficient periods](paper/periods.tex) |
| Reproducible counts, code and data | [Experiment guide](experiments/README.md) |
| Proof dependencies and audit trail | [Fact graph](graph/README.md), [checkpoints](checkpoints/), [reviews](notes/) |

The period theorem for the auxiliary density polynomials gives bounds on the periods of full-board coefficients. Whether specialization to density one always preserves the least joint period is a separate question. It is unnecessary for the asymptotic or any of the displayed coefficients.

## Reproduction

For Lean, follow the [build, axiom audit and replay instructions](lean/README.md#run-the-checker).

Run `make papers` to compile both PDFs with pdfLaTeX. Run `make check` for consistency checks using Python 3.11 or newer and SymPy. The [experiment guide](experiments/README.md) gives the slower independent tests and C++ build instructions. Use assertions when running the verification code.

The historical [shorter polytope proof](paper/short.tex) shares sections with the long version. The eight-page proof linked above is the simplest starting point.
