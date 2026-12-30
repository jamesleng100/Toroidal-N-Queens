# Toroidal N-queens in Lean 4

[`ToroidalQueens.toroidal_n_queens`](ToroidalQueens/Sharp.lean) proves the sharp relative asymptotic for every sequence of positive integers coprime to six.

$$
T(n) \sim e^{-3/2} n^3\frac{(n!)^3}{n^{2n}}.
$$

The proof supplies a single threshold for each positive relative tolerance, covering primes and admissible composites together. [Audit.lean](Audit.lean) checks the statement directly with the cardinality of the subtype of functions for which $f(x)$, $f(x)+x$ and $f(x)-x$ are all bijections. No estimate is assumed as a hypothesis.

The [paper](../paper/elementary.pdf) also gives a first correction $2/n+O(n^{-2})$. The checked result here is the leading term with relative error $o(1)$. The Lean project states the stronger estimate separately and leaves its proof open.

## Run the checker

The [clean verification run](https://github.com/jamesleng100/Toroidal-N-Queens/actions/runs/52678481123) built all 108 library modules without warnings and checked the expanded statement. Lean's kernel replayed 1,481 declarations, including 1,121 theorem declarations. This count includes automatically generated theorems. The [tested commit](https://github.com/jamesleng100/Toroidal-N-Queens/tree/3d638abc3aa824a2f1d4c99e500731d86e52402a/lean) has the same Lean sources and project configuration as this release.

From the repository root, with Elan and Git installed, run

```sh
cd lean
lake exe cache get
lake build
lake env lean Audit.lean
lake env lean --run Replay.lean
```

[lean-toolchain](lean-toolchain) selects Lean 4.19.0. The [Lake manifest](lake-manifest.json) pins Mathlib and its dependencies. The cache command downloads the matching precompiled Mathlib files.

* [Audit.lean](Audit.lean) checks finite examples, states the whole theorem without project abbreviations, and prints the axioms of the main results. The only dependencies reported are `propext`, `Classical.choice` and `Quot.sound`.
* [Replay.lean](Replay.lean) starts with a fresh Mathlib environment. It rejects any project axiom available to safe code, scans for direct uses of `sorryAx` and submits safe, total declarations to `Lean.Environment.replay`. It never adds any project axiom entries, including compiler-generated helpers, so a proof depending on one would fail. It checks that every replayed theorem is present afterwards. This uses the same Lean kernel as the compiler.

Lean's [compiler](https://github.com/leanprover/lean4/blob/v4.19.0/src/library/compiler/eager_lambda_lifting.cpp#L238-L246) uses auxiliary declarations such as `_elambda_2` for code generation. These can appear as unsafe axiom entries in the compiled module data. Replay excluded all 88 unsafe axiom entries. The 37 reports from `#print axioms` list the dependencies of the mathematical statements.

To inspect the results in an editor, open this directory as a Lean project and try

```lean
import ToroidalQueens
open ToroidalQueens

#print toroidal_n_queens
#print axioms toroidal_n_queens
#check sharp_asymptotic
#check ratio_tendsto
#check asymptotic_equivalent
#check exponential_asymptotic
```

[Admissible.lean](ToroidalQueens/Admissible.lean) proves that the limiting filter is nontrivial, using $1+6k$ as witnesses. It also provides `boardCount`, the real-valued count with the unused index zero set to zero. [Stirling.lean](ToroidalQueens/Stirling.lean) gives the equivalent form $(2\pi)^{3/2}e^{-3/2}n^{9/2}(n/e^3)^n$.

## Proof map

The formal proof uses a heat equation and centered permutation moments. These arguments differ from the contour integration and connected expansion used in the draft. Three guides explain the estimates and link them to their Lean implementations.

| Guide | Main theorem | Role |
|---|---|---|
| [Pointwise control and finite tests](Pointwise.md) | [`pointwise`](ToroidalQueens/Pointwise.lean), [`pointwise_net`](ToroidalQueens/PointwiseNet.lean) | Quantitative rigidity, exponential savings and a finite set of directions of subexponential size |
| [Coefficient extraction](Comparison.md) | [`localization_of_pointwise`](ToroidalQueens/HeatLocalization.lean) | Turn the pointwise bound into an exponentially small residual coefficient |
| [One phase](Local.md) | [`local_limit`](ToroidalQueens/LocalLimit.lean) | Evaluate the local coefficient by isolated pairs and control all degrees through a proportional cutoff |

The arrows show how the main results depend on one another. The exact coefficient and phase identities are used at finite order, before the final passage to the limit.

```mermaid
flowchart TD
  S["stability_bound and near_unique"] --> P["pointwise"]
  P --> H["localization"]
  N["pointwise_net"] --> H
  C["Heat.Params.Valid.compare"] --> H
  X["squarefree_coefficient"] --> R["normalized_ratio"]
  F["coeff_phaseSum"] --> D["split_coefficient"]
  I["Local.local_identity"] --> L["local_limit"]
  M["Permutation moment and tail bounds"] --> L
  R --> T["sharp_asymptotic"]
  D --> T
  H --> T
  L --> T
  T --> E["toroidal_n_queens"]
  T --> A["asymptotic_equivalent"]
  A --> B["exponential_asymptotic"]
  Z["Mathlib Stirling formula"] --> B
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

## Combining the estimates

[Asymptotic.lean](ToroidalQueens/Asymptotic.lean) defines the requested relative asymptotic and the stronger first correction. The theorem `normalized_ratio` equates the ratio for the count with the ratio for the normalized coefficient, exactly at every positive order.

[Reduction.lean](ToroidalQueens/Reduction.lean) defines the truncated polynomial $P_0$ at the constant phase, the sum of its phase translates, and the residual polynomial. Put $p=n!/n^n$, $s=e^{-3/2}p^4$ and $\mathcal C(P)=n^{-2n}[D]P$. The theorem `split_coefficient` yields

$$
\frac{\mathcal C(X^n)}{n^3s}
=\frac{\mathcal C(X^n-\operatorname{phaseSum}(P_0))}{n^3s}
+\frac{\mathcal C(P_0)}{s}.
$$

For $m=\lfloor\delta n\rfloor$ and every fixed sufficiently small $\delta>0$, the two terms on the right tend to zero and one respectively. The [sharp reduction](ToroidalQueens/SharpReduction.lean) chooses the same $\delta$ for both estimates, using the smaller of the two available upper bounds. The proof of the relative limit in [Sharp.lean](ToroidalQueens/Sharp.lean) is then

```lean
theorem localization : Localization :=
  localization_of_pointwise pointwise pointwise_net

theorem sharp_asymptotic : RelativeAsymptotic :=
  relative_of_limits localization local_limit
```

The earlier conditional theorem `relative_of_bounds` in [Reduction.lean](ToroidalQueens/Reduction.lean) concerns the stronger first-correction estimates. It is independent of this proof.
