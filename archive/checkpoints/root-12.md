# Focused cyclic proof and verification

Checkpoint at 05:50 UTC on 29 December 2026.

The main entry is [A sharp asymptotic for toroidal n-queens](../paper/elementary.tex), an eight-page proof of the full relative asymptotic with error $O(n^{-2})$ after including $2/n$. No computation enters. The earlier, longer route is preserved as an independent check. Both arguments apply to every sequence of cyclic orders coprime to six. The nonexistence and the affine construction outside and inside that set are included.

## Two improvements in the short proof

1. For a net $E$ of derivatives write $\Psi(r)=L^{-1}\log\mathbb E_{s\in E}e^{L(r,s)}$, $L=4\log(2|E|)/\tau$, and $y=D\nabla\Psi$. The Gaussian contours are $(r+ty,\overline{\varepsilon r+ty})$. The Jacobian at $t=1$ is the determinant of $\operatorname{diag}(I,\varepsilon I)+UHU^*$ with $H$ a positive real covariance matrix times $DL$. Its trace is $O(\log|E|)=o(n)$, so the determinant costs $\varepsilon^{4n}e^{o(n)}$, addressing the volume in one step. The previous contour with a polytope is in [the long paper](../paper/localization.tex). It has a separate Jacobian calculation. See [the first review](../notes/referee_cyclic1.md) and [the third](../notes/referee_cyclic3.md) for checks of both approaches, and [the second](../notes/referee_cyclic2.md) for a check of the arithmetic summation.
2. The third reviewer found a simpler estimate for the actual connected coefficients. First the signed integral of any connected system on $m$ vertices vanishes below rational rank $\lceil 3m/2-1\rceil$, by a cut-vertex factorization and vertex ordering. Discard these entire integrals. On a fixed assignment, an alternating sum on the attacks that are present reduces to a sum over independent subsets by the greedy basis algorithm. Use total variation in two offsets per row. The arithmetic cost for $r$ independent equations is at most $(2/n)^r$ by a nonzero determinant. Hence $|C_m|/m!\le C^m(m/n)^{\lceil m/2-1\rceil}$ at all $m\le n/(8e)$. This proof is separate from the Fourier support and the frozen polynomial proofs.

Two fresh reviews of the combined eight-page manuscript are in [review A](../notes/review_elementary_A.md) and [review B](../notes/review_elementary_B.md). Both found the estimates valid. I incorporated the requested clarifications, in particular the combined positive gain, normalization, domains, order of the graph operations, tail and corrected cross-references. These are mathematical checks by AI, separate from human review and formal verification.

## Numerical controls

The numerical quadrature in [smooth_integral.py](../experiments/smooth_integral.py) checks all monomials with exponents at most three in each of two complex coordinates. The largest error including a fixed test combination is below $4\cdot10^{-10}$ at order 34, while retaining the initial constant Jacobian would give an error above 0.2. This diagnostic tests the pullback at fixed dimension.

A further test for full boards is [sample.py](../experiments/sample.py) and [sample.cpp](../experiments/sample.cpp). The exact suffix and importance weights are independent of the predicted asymptotic. The fixed sample sizes use pilot timings and variances with different seeds. Only the final report evaluates the asymptotic. The first two comparisons to exact counts at orders 23 and 25, with 400,000 trials each, were within 0.63 and 1.65 estimated standard errors. Larger orders are running. These experiments address only the toroidal problem and are separate from the exact finite data for the expansion.
