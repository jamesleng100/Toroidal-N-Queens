# Toroidal N-queens in Lean 4

This project formalizes part of the [eight-page draft](../paper/elementary.pdf). **The sharp asymptotic remains open in Lean.** The exact counting results and the phase classification are theorems. The proof of the asymptotic is conditional on two explicit bounds in [Reduction.lean](ToroidalQueens/Reduction.lean).

## Run the checker

The [verification run](https://github.com/jamesleng100/Toroidal-N-Queens/actions/runs/52668584595) built all ten modules and checked the examples. The 18 axiom reports use only Lean's standard `propext`, `Classical.choice` and `Quot.sound`.

From the repository root, with Elan and Git installed, run

```sh
cd lean
lake exe cache get
lake build
lake env lean Audit.lean
```

[lean-toolchain](lean-toolchain) selects Lean 4.19.0. The [Lake manifest](lake-manifest.json) pins Mathlib and its dependencies. The cache command downloads the matching precompiled Mathlib files. The [audit](Audit.lean) checks small examples and prints the axioms used by the main results. The library uses no proof placeholders or project-specific axioms.

To inspect the statements in an editor, open this directory as a Lean project and try

```lean
import ToroidalQueens
open ToroidalQueens

#check polya
#check symmetric_count
#check squarefree_coefficient
#check circlePhaseEquiv
#check split_coefficient
#print relative_of_bounds
```

## Counting labelled boards

For positive $n$, write $G=\mathbb Z/n\mathbb Z$. A board is a function $f:G\to G$ such that $f$, $x\mapsto f(x)+x$ and $x\mapsto f(x)-x$ are bijections. The count $T(n)$ includes every translate. The Lean typeclass `[NeZero n]` excludes zero, since `ZMod 0` is infinite.

| Module | Checked result |
|---|---|
| [Basic](ToroidalQueens/Basic.lean) | `listingEquiv` pairs an ordered listing with its row order and board. The theorem `symmetric_count` gives the four-indicator sum exactly, with the factor $n!$. |
| [Polya](ToroidalQueens/Polya.lean) | `polya` proves $0<T(n)\iff\gcd(n,6)=1$. The proof uses integral moment identities and constructs $f(x)=2x$ in the admissible case. |
| [Translation](ToroidalQueens/Translation.lean) | `count_by_origin` proves $T(n)=n\cdot\#\{f:f(0)=0\}$, where the set ranges over boards. The module also proves $T(1)=1$ and $T(n)\le n!$. |
| [Coefficient](ToroidalQueens/Coefficient.lean) | `squarefree_coefficient` identifies the actual multivariate polynomial coefficient over every commutative semiring. |
| [Tensor](ToroidalQueens/Tensor.lean) | `tensor_bound` proves the squared Cauchy–Schwarz bound for evaluation of this polynomial over $\mathbb C$ when $n$ is odd. |

The polynomial has one variable per direction and label. Put

$$
X=\sum_{x,y\in G} z_{0,x}z_{1,y}z_{2,x+y}z_{3,x-y},
\qquad D=\prod_{d=0}^3\prod_{x\in G}z_{d,x}.
$$

The coefficient theorem is $[D]X^n=n!\,T(n)$. Its proof expands the power over pairs of functions and shows that the exponent of each variable is the number of times its label occurs. This handles the reversal of the difference sign between the polynomial and the board definition.

## Where the factor $n^3$ enters

A normalized phase tuple consists of four functions into $\mathbb R/\mathbb Z$ vanishing at zero. Compatibility means that for every cell,

$$
p_0(x)+p_1(y)+p_2(x+y)+p_3(x-y)=0.
$$

[Circle.lean](ToroidalQueens/Circle.lean) proves that summation along fibers forces every phase value to be killed by $n$. This lets us recover all four functions from residue-valued exponents. In [Phases.lean](ToroidalQueens/Phases.lean), taking the alternating sum on a unit square shows that the two diagonal functions have the same constant second difference. At every odd order, `circlePhaseEquiv` parametrizes the normalized solutions bijectively by $(q,r,s)\in G^3$, using exponents

$$
\big(-2qx^2-(r+s)x,\ -2qx^2+(-r+s)x,\ qx^2+rx,\ qx^2+sx\big).
$$

[Twist.lean](ToroidalQueens/Twist.lean) implements the diagonal substitution by complex phases. Multiplying the cell equations over a single board shows that the product of the multipliers over all variables is one. For $\gcd(n,6)=1$, `coeff_phaseSum` proves that summing the translates of **any** polynomial multiplies its squarefree coefficient by $n^3$.

## What remains to formalize

[Asymptotic.lean](ToroidalQueens/Asymptotic.lean) defines the requested relative asymptotic and the stronger first correction. The theorem `normalized_ratio` equates the ratio for the count with the ratio for the normalized coefficient, exactly at every positive order.

[Reduction.lean](ToroidalQueens/Reduction.lean) defines the truncated polynomial $P_0$ at the constant phase, the sum of its phase translates, and the residual polynomial. Put $p=n!/n^n$, $s=e^{-3/2}p^4$ and $\mathcal C(P)=n^{-2n}[D]P$. The theorem `split_coefficient` yields

$$
\frac{\mathcal C(X^n)}{n^3s}
=\frac{\mathcal C(X^n-\operatorname{phaseSum}(P_0))}{n^3s}
+\frac{\mathcal C(P_0)}{s}.
$$

The remaining task is to choose one cutoff function `cut` and prove **both** of the following bounds uniformly along the admissible integers.

1. `ErrorBound residualError cut` bounds the absolute value of the first term on the right by $C_1/n^2$. The proposed route in the draft uses quantitative stability of nearly compatible phases, derivative nets and contour localization. The exact classification alone does not give this estimate.
2. `ErrorBound localError cut` bounds the absolute difference between the second term and $1+2/n$ by $C_2/n^2$. The draft uses signed collision sums and rank estimates for connected systems.

The theorem `coefficient_of_bounds` combines these hypotheses. The theorem `relative_of_bounds` concludes the requested relative asymptotic from them. Neither hypothesis has been proved in this project.
