# Audit of the weighted completion theorem

I checked the 165-line version of `paper/completion.tex` against the localization, rigidity and sparse-support arguments in the draft. I found no counterexample or unresolved gap. In particular the ordinary-pair term, the sign and power of the determinant, the use of the original group in the phase count, and the uniform relative error \(O(1/m)\) all survive the checks below. This is a model-assisted mathematical review. The independent finite calculations check identities needed for the leading constant. They do not establish the uniform error estimate by themselves.

The places I considered most vulnerable were the possible loss of an exponential factor after changing the tensor norm, the prevalence of binary positions with no saving in powers of \(m\), and the effect of dropping inequalities among fibers before summing the signs. I also tried to change the normalization by multiplying the weights by line factors.

## Balancing and the exact scale

Every pair of labels specifies at most one cell since \(2\) is a unit on the odd group. Thus every nonempty row has at most \(m\) entries. The upper and lower bounds on its total give \(\|T(0)\|_\infty\le 2\alpha\). In the radius \(10\alpha\) ball each derivative in another slot is an expectation under a measure of maximum atom at most
\[
 \rho/m,\qquad \rho=\frac{1+\alpha}{1-\alpha}e^{60\alpha}.
\]
Subtract the uniform measure on the input slot, which does not affect mean-zero variations. The new row has absolute sum at most \(2(\rho-1)\), including any missing cells. Summing three slots and centering the output costs at most \(12(\rho-1)\). This is less than \(1/2\) for small enough \(\alpha\). The image of the ball has radius at most \(4\alpha+5\alpha\). There is no need for strictly positive individual weights.

At the fixed point write \(f_i+T_i=\lambda_i\). Summing the \(m\) row totals \(m e^{\lambda_i}\) gives \(m^2Z\) in each direction, hence \(e^{\lambda_i}=Z\). In particular
\[
 (1-\alpha)e^{-40\alpha}\le Z\le (1+\alpha)e^{40\alpha},
 \qquad m^2 w_e\le\frac{1+\alpha}{1-\alpha}e^{80\alpha}.
\]
Choose this last bound at most \(1+\sigma\). Then \(-1\le K_{ij}\le \sigma\). The row and column sums are zero and the normalized absolute sums are at most \(\theta=2\sigma\). Cauchy–Schwarz using at most \(m^2\) possible cells and the bound on a single atom give \(1\le D_2\le1+\sigma\). Pair injectivity gives
\[
 m^{-2}\sum_{x,y}K_{ij}(x,y)^2
 =m^2\sum_e w_e^2-1=D_2-1 .
\]
Consequently \(\operatorname{tr}\mathsf K^2=12(D_2-1)\) and \(\|\mathsf K\|_{\rm op}\le3\theta<1\). The constant vector in each slot lies in the kernel of \(\mathsf K\), so the full determinant agrees with its restriction to the mean-zero spaces after adding the identity. In particular
\[
 |\log\det(I+\mathsf K)|
 \le\frac{\operatorname{tr}\mathsf K^2}{2(1-3\theta)}
\]
by the zero trace and the real symmetric spectrum. This bound is independent of the dimension.

Every cover uses every line once. Hence its balancing factor is exactly one before the common normalization, giving
\[
 \Pr_w(I_m)=m!(m^2 Z)^{-m}\sum_M\prod_{e\in M} c_e.
\]
Multiplication by \(p_m^4(m^2 Z)^m/m!\) on the normalized probability side gives precisely \((m!)^3 Z^m/m^{2m}\). As a separate check, under \(c_e\mapsto Cc_e\exp(\sum_i a_i(L_i(e)))\), the recentered solution \(f_i-a_i+\overline a_i\) keeps \(w\) fixed and multiplies \(Z\) by \(C\exp(\sum_i\overline a_i)\). Its \(m\)-th power is the exact change in every cover weight. Here \(\overline a_i\) denotes the mean on \(E_i\). Two balanced laws from the same weights necessarily agree since the sum of \((w_e-w'_e)\log(w_e/w'_e)\) on the common positive support vanishes by equal marginals and each summand is nonnegative.

## Localization and uniform choices of constants

The norm of \(X_w\) is at most \(1+\sigma\) by grouping two disjoint pairs of labels, extending the two sums of squares to whole pair alphabets and applying the atom bound. For the derivative nets, use the sampling parameter \(s\) of the original entropy argument in dimension \(m\). Within an output entry distinct cells use disjoint samples in each of the other three slots. Summing variances still costs at most
\[
 4(3/s+3m/s^2+m^2/s^3).
\]
Only the upper bounds on the sizes of pair and single fibers enter. Halving the input mesh absorbs the factor two in the derivative norm bound. The subexponential covering estimate is uniform for fixed accuracy. In the polytope argument the normals have norm at most two. The sum of their coefficients remains \(2(r,y)_{\mathbb R}/\tau\) since every active inequality has the same right side. The sampling error for their mean is at most \(4/a\) in mean square. Thus the shifted Gaussian volume estimate on the ball is unchanged. The contour identity and the Jacobian inequalities use only the projection geometry and polynomial structure. In particular neither step raises an inflated derivative norm to the power \(m\).

For odd order, halving and directional differencing are available. The fourth-moment argument for near characters and the exact symmetry of the resulting bicharacter use no lower bound on a prime divisor other than oddness for the polarization step. The nontrivial mean bound needed to identify the product phase is now \(1/\sqrt3\) by the kernel index, including on \(G^2\). This is still separated from one. Distinct tuples have some inner product of modulus at most \(1/\sqrt3+2\alpha\) after restriction, since removing a fraction at most \(\alpha\) changes the average of a bounded phase by at most \(2\alpha\). Scalar rotations cannot identify two different restricted tuples. There are \(\exp(O((\log n)^3))=\exp(o(m))\) tuples. The old use of \(3\nmid n\) in preserving the squarefree product is replaced exactly by compatibility. In particular one cannot discard compatibility merely from oddness.

The padded cell law on \(G^2\) has distance in \(\ell^1\) at most \(2((1+\sigma)/(1-\alpha)^2-1)\) from uniform. Write
\[
 \xi=\kappa+2(1+\sigma)\sqrt\kappa+
             2((1+\sigma)/(1-\alpha)^2-1).
\]
If \(M(u)\le\kappa\) and \(|X_w(u)|\ge1-\kappa\), replacing inputs by their flat phases costs at most \(2(1+\sigma)\sqrt\kappa\) by telescoping. The modulus of the full tensor on any flat extensions, normalized in dimension \(n\), is at least \(1-\xi\). The full rigidity estimate gives a tuple at angular distance at most \(100\sqrt\xi\). Passing to optimal scalar rotations before restricting gives
\[
 d_h(u)\le\sqrt\kappa+100\sqrt{2n\xi/m}.
\]
The factor \(\sqrt2\) here converts squared angular distance into squared distance between unit vectors up to phase. Small enough \(\kappa\), then \(\sigma,\alpha\), make this strictly less than \(\eta\).

At a listed tuple the derivative in slot \(i\) is exactly \(h_i\) by the uniform marginal. For two orthogonal unit substitutions \(a,b\), remove the phases by setting \(a'=a\overline{\phi_i}\), \(b'=b\overline{\phi_j}\). Their means are zero. The value is
\[
 m\sum_{x,y}w_{ij}(x,y)a'(x)b'(y)
 =m^{-1}\sum_{x,y}K_{ij}(x,y)a'(x)b'(y),
\]
of modulus at most \(\theta\) by the row and column bounds. Near a tuple the remainder is therefore bounded by \(\beta=6\theta\eta^2+32\eta^3\). In the binomial tail after division by \(V^m\) the exponent per position is at most \(-\delta\log2+5\gamma+2\beta\). The factor two on \(\beta\) fits the stated choice \(\beta<\delta(\log2)/10\). In the far estimate the bound \(2+\sigma+2\gamma\le3\) suffices. Away from all tuples one has either the direct \(1-\kappa\) bound, a radial loss of \(1/4\), or a geometric-mean loss of \(\kappa/4\). The extra cost \(\log(1+\sigma+\gamma)+8\gamma\) can be made smaller than either of the latter losses. On the outer region the bracket with \(5\rho^8\) tends to zero at \(R=\epsilon^{-3/4}\). The squarefree normalization \(m^{-2m}\) exactly cancels the \(m^{2m}\) from \(X_w^m\). Dividing the analytic error by \(p_m^4|\mathcal H|\) preserves exponential decay since \(p_m\ge e^{-m}\).

One explicit order of choices satisfies the sparse and analytic arguments together.

1. Fix a common absolute \(C\) for the combinatorial estimates, keeping the \(\theta\) powers separate. Take \(0<\delta<1/2\) small enough that \(C\delta^{1/240}<1/2\), the entropy estimate for the far terms holds, and \(32\eta^3<\delta(\log2)/20\) with \(\eta=\delta^{2/5}\).
2. Choose \(\kappa\) for the preceding rigidity argument. Choose \(\sigma>0\) small compared to \(\kappa\), with \(6\theta\eta^2<\delta(\log2)/20\), \(3\theta<1\) and \(C\theta^{1/4}<1/2\). Then choose \(\alpha\) for the cap, balancing, separation and rigidity.
3. Choose \(\gamma\) for the remaining gains, then \(\epsilon,R,\tau\) as in the original localization argument. A sufficiently fine fixed volume net absorbs any remaining fixed portion of the gain.

All parameters are fixed before taking \(n\) large. The proof gives an existence constant which can be very small.

## Binary positions and the order argument

In the interpolation, integrating a coordinate against the uniform product law kills any term using that position, by centering in each active column separately. The cell law kills a position with a single active column. For two active columns we may replace their joint law with \(K_{ij}/m^2\) while fixing every other position. The centering identity holds for all assignments, so the replacement is valid even when other binary positions already use signed kernels. Absolute values enter only after all these replacements.

For a fixed residual assignment let \(d_v=1-\mathbb E z_v+(k_v-t_v)/2\). Ordinary vertices with \(t_v\le2\) give at least \(1/2\). At least three repetitions witnessed by at least two neighbors give \(\mathbb E z_v\le 5/6\), since three distinct witnesses give \(3/4\) and multiplicities two and one give \(2/3+1/6\). A vertex with just one neighbor and at least three repetitions contributes \((k_v-t_v)/2\). If this vanishes, its neighbor must be ordinary. Two such exceptional vertices cannot be adjacent after removing the isolated pairs. Two sharing the same neighbor would have overlapping active columns and hence an additional adjacency. This gives an injection into nonexceptional ordinary vertices and total at least \(g/12\). At a binary vertex the contribution is the sum over repeated incident fibers of \(1/2-1/|B|\), giving at least \(j/6\) in total.

Put \(L=g+j\). The identity for \(W_*\) follows from \(z_v=2-R_v+(R_v-2)_+\) and \(\sum R_v=\sum_B(|B|-1)\). The large fibers use at most \(4g+2j\) incidences, so
\[
 W_*\le g+(4g+2j)/2\le3L,\qquad
 \sum R_v\le r-s/2+3L .
\]
For \(L>0\) the expectation lower bound \(L/12\) and this deterministic upper bound imply \(\Pr(W_*\ge L/24)\ge1/71\). Rounding is valid because \(r+h-Z_*\) is an integer at least \(W_*\). When \(L=0\) one has \(W_*=0\) and \(s\) is even, so an odd \(s_i\) forces at least two odd columns and \(h-s/2\ge1\). When \(L\le r/10\),
\[
 U_*\ge r-g-\tfrac12(r+3L)\ge r/4 .
\]

Fix the residual positions and their active columns before averaging orders. Each old-column pattern with zero, one or at least two old labels has ordinary mass at most \(1,r/m,2(r/m)^2\), respectively. A binary position has corresponding absolute mass at most \(\theta,\theta r/m,(r/m)^2\). This applies even if its pair does not correspond to a cell of positive weight. A removed pair uses one common cell by pair injectivity and costs \(D_2/m^2\). The good fraction of orders is bounded below uniformly for each assignment, so averaging the nonnegative masses costs at most the factor \(71\), with no extra ordering factorial.

The projection formula gives \((q/m)^h C^q\) by applying the singleton recurrence separately to each slot. For \(r>0\) the remaining conversion is
\[
 \frac{m^r}{r!}(r/m)^{2r-Z_*}(q/m)^h
 \le e^r(q/r)^{(Z_*-r)_+}(q/m)^{r+h-Z_*}
 \le e^{r+q/e}(q/m)^d .
\]
The case \(r=0\) never enters this error class. Extracting \(q/m\) in the two ranges leaves geometric factors \(\delta^{r/240-1}\) and \(\theta^{r/4}\), respectively. With \(q=2a+r\), the \(a!\) in the denominator absorbs every remaining exponential in \(a\), even with an extra fixed power of \(q\). This verifies the first \(O(1/m)\) estimate.

## Relaxation, cancellation and the determinant

For \(g=j=0\) there are \(2r\) binary incidences with \(s\) singletons and \(r-s/2\) pairs. Thus there are \(r+s/2\) free binary labels and the measure factor is \(m^{-r+s/2}\). Each of the \(a\) ordinary pairs independently contributes \(D_2/m^2\) and a cell drawn proportionally to \(w_e^2\). An active label of that cell has maximum atom at most \((1+\sigma)/(mD_2)\) by the cap and the uniform marginal. Two distinct fibers of one column always arise from independent choices in the relaxed law, even though different columns within an ordinary pair may be dependent.

Any forbidden extra equality therefore has probability \(O(1/m)\) before inserting kernels. Remove kernels incident to its binary variables, at most four. The remaining graph on free variables has maximum degree two and no loops, with parallel edges allowed. A matching has size at least \((r-4)/3\) by greedy deletion. Those factors have independent uniform inputs, independent of the extra equality. Dropping all other kernels by \(\|K_{ij}\|_\infty\le1\) bounds the total error within the expectation by \(Cq^2\theta^{(r-4)/3}/m\). The fixed factor \(\theta^{-4/3}\) is harmless, including when the actual kernels vanish. For each fixed support the number of binary partitions is at most \(C^r r^{r-s/2}\) by choosing singleton incidences and pairing the rest. Since all \(s_i\) are even,
\[
 \frac{r^{r-s/2}q^{s/2}}{r!}
 \le e^r(q/r)^{s/2}\le e^{r+q/e}
\]
for \(r>0\), with value one for \(r=0\). This is precisely the bound needed after cancelling the \(m\) powers with the projection estimate. The error is summable.

In the relaxed sum, a singleton label occurs in just one kernel and gives zero by conditioning on all other choices. For \(s=0\), evaluating the projection polynomials at \(z=1\) gives one sign per pair fiber. The error bound follows from \(0\le\log U_i\le q^2/m\) for \(i\le q\le m/2\), and the sum of the absolute coefficients of \((2z-1)^k\) is \(3^k\). The bound \(1-(m)_q/m^q\le q(q-1)/(2m)\) follows by a union bound. These errors are summable using the matching of size \(r/3\) in the unconstrained graph. After replacement the tail in \(q\) is exponentially small since \(\sum_{a,r}C^{2a+r}\theta^{r/3}e^{b(2a+r)}/a!\) is finite for a sufficiently small fixed \(b>0\).

An ordinary pair contributes \(D_2(-4+1)/2!\) to the logarithm. In a binary cycle adjacent colors must differ, exactly the zero diagonal blocks of \(\mathsf K\). Integrating the \(l\) independent labels supplies \(m^{-l}\), as required by the normalized blocks. For \(l\ge3\) the number of undirected cycles on \(l\) labelled positions is \((l-1)!/2\). For \(l=2\) the two colored edges form an unordered pair and the two positions contribute their own \(2!\), giving divisor four relative to the oriented trace. The resulting logarithm is
\[
 -\frac32D_2+\frac14\operatorname{tr}\mathsf K^2
 -\frac16\operatorname{tr}\mathsf K^3
 +\frac18\operatorname{tr}\mathsf K^4-\cdots
 =-\frac32D_2-\frac12\log\det(I+\mathsf K).
\]
Absolute convergence follows from the spectral bound and the bound on the trace of the square. The exponential stays uniformly bounded away from zero. This justifies converting the absolute error on the normalized probability to a relative error.

## Independent calculations for the local coefficients

Marking every active position by \(z\), the component argument predicts for fixed \(q\)
\[
 b_q=[z^q]\frac{\exp(-3D_2 z^2/2)}{\sqrt{\det(I+z\mathsf K)}}+O_q(m^{-1}).
\]
Let \(H_t\) be the probability that \(t\) independent draws from \(w\) are disjoint in every direction. Direct interpolation, completing each remaining column independently, gives
\[
 b_q=\binom mq\sum_{t=0}^q(-1)^{q-t}\binom qt U_t^4 H_t .
\]
For two draws, equality in any two columns forces identical cells. Thus \(H_2=1-4/m+3D_2/m^2\). For three draws, put \(S_3=\sum_e w_e^3=O(m^{-4})\). Two prescribed attacks with one common draw have probability \(\mathbb E_{e\sim w}(4/m-3w_e)^2\). Three mutual attacks either share a common color or use three distinct colors around a triangle. The former has probability \(4/m^2-3S_3\). The 24 assignments of distinct colors give \((24+\operatorname{tr}\mathsf K^3)/m^3\) by summing the three pair laws. Each assignment includes the all-identical event, which must be removed, and no other overlaps are possible. Inclusion-exclusion now gives
\[
 H_3=1-\frac{12}m+\frac{44+9D_2}{m^2}
 -\frac{24+72D_2+\operatorname{tr}\mathsf K^3}{m^3}
 +54 S_3 .
\]
Consequently \(b_2=3D_2/2-3+O(1/m)\) and \(b_3=-\operatorname{tr}\mathsf K^3/6+O(1/m)\). This independently tests the double-edge factor, the sign of the odd cycles and the absence of a cubic ordinary term.

I also ran `python3 -B experiments/scaled_audit.py` using about 1.3 CPU seconds. The test uses \(G=\mathbb F_7\times\mathbb F_p\) with \(p>256\) prime, all labels allowed, and a uniform cell on the second factor. On \(\mathbb F_7\) use a uniform cell with probability \(1-6b\) and a uniform point on \(y=2x,\ y=3x,\ y=4x+1\) with respective probabilities \(b,2b,3b\). All four marginals are uniform and the theorem applies at sufficiently small positive \(b\) with \(c_e=m^2w_e\), \(Z=1\). The deformation has \(D_2=1+84b^2\). The matrix \(\mathsf K/b\) acts on the 28 residue coordinates and kills their orthogonal complement. Its traces in degrees two through four are \(1008,4968,96504\).

For an independent computation of \(H_t\) through \(t=4\), the script enumerates four coincidence partitions with Möbius signs, quotienting only by simultaneous draw permutations. The ranks of the homogeneous constraints on the \(p\) part are constant for \(p>256\) by the row norm bound on every minor. On the 7 part each possible choice of affine lines gives an exact augmented rank calculation. The result is a polynomial in \(b\) and \(u=1/m\). The program checks that the finite difference for \(q\) has zero coefficients below \(u^q\). The coefficients of \(u^q\), equal to the limits of \(q!b_q\), were
\[
 1,\quad 0,\quad -3+252b^2,\quad -4968b^3,\quad
 27-4536b^2+480024b^4 .
\]
They agree with the determinant formula including the square of the two-position term and the connected four-cycle. This example keeps the pair correlations at fixed size as \(p\) grows.

## Corollary and suggested clarifications

On an admissible board the full label product is one for each tuple. Removing any prescribed cell divides this product by one. If \(k\le cn\) queens have been prescribed, an unoccupied line loses at most \(3k\) cells to the other three directions and at most \(cn\) more to exclusions. Thus at least \((1-4c)n\ge(1-\alpha)m\) remain when \(4c\le\alpha\). Also \(m=n-k\ge(1-\alpha)n\). The count is then positive uniformly for sufficiently large \(n\).

For readability I would insert the \(1/71\) good-order fraction, the explicit \(\xi\) bound for the transfer of rigidity, and the two-draw check \(b_2=3D_2/2-3+O(1/m)\). Each short calculation addresses a place where losing a factorial, a square root or a double-edge multiplicity would change the claimed result. I found no need to change the theorem or the corollary.
