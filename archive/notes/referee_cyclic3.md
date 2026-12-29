# Independent cyclic review of the short proof

I reviewed the theorem for \(G=\mathbb Z/n\mathbb Z\) as \(n\) runs through all integers coprime to six. I read `short.tex` and all its inputs, including `preamble.tex`, `localization.tex`, `rigidity.tex`, `interpolation.tex`, `connected.tex`, `greedy.tex`, `disks.tex` and `first.tex`. I also checked `smooth.tex` as a replacement for `localization.tex`. I used the displayed arguments and independent calculations. I have not checked historical priority or the bibliography.

**Verdict.** I found no fatal gap in either localization argument, in the uniform rigidity assertion, or in the passage from local coefficients to
\[
 T(n)= e^{-3/2} n^3\frac{(n!)^3}{n^{2n}}
       \left(1+\frac2n+O(n^{-2})\right).
\]
I would use the smooth deformation. Its volume bound follows directly from a covariance trace estimate and cancels the Gaussian normalization exactly. I give an independent simplification of the local calculation. It proves the first correction as well as the leading term, with uniform bounds at composite moduli. It avoids freezing the arithmetic, estimating the coefficients of the arrangement polynomials and working on shrinking complex disks. The original argument for all three steps also passes my checks.

## A direct local calculation for cyclic boards

Keep the localization, the interpolation, the identities for \(b_m,W_m,H_m\), and the formal definition of \(C_m\). The only further ingredients are the explicit evaluations of \(H_2,H_3,H_4\) and one bound on the connected coefficients. Write
\[
 q_m=\left\lceil\frac{3m}2-1\right\rceil .
\]
I obtain, for some absolute \(A\), all \(m\ge2\) with \(m\le n/(8e)\), and all admissible \(n\),
\[
 \boxed{\displaystyle
 \frac{|C_m|}{m!}\le A^m (m/n)^{q_m-m}.}
 \tag{1}
\]
The key is to discard whole attack systems whose signed integral is zero **before** taking absolute values. Then group subsets of the attacks actually present in a sampled array. The rational rank in this grouping can always refer to the original \(2m\) coordinates of the cells, even when the four labels are sampled independently.

### The rank required for a nonzero signed integral

An attack \(e=(a,b,i)\) is equality of the labels of rows \(a,b\) in column \(i\). Its row of coefficients in the cell coordinates is
\(v_e=(e_a-e_b)\otimes\ell_i\), with
\(\ell_i=(1,0),(0,1),(1,1),(1,-1)\), respectively.
Write \(r(S)\) for the rational rank of these vectors for a subset \(S\) of the \(N=4\binom m2\) attacks. Put
\[
 D(S)=\int\prod_{e\in S}\mathbf1_e\,d\mu^{\otimes m}.
\]
Expanding the product of \(1-\mathbf1_e\) over the attacks and decomposing each subset into its connected components on the labelled rows gives
\[
 C_m=n^m\sum_{S\ {\rm connected}}(-1)^{|S|}D(S).
 \tag{2}
\]
Indeed the integrals, signs and powers of \(n\) all multiply over components. This proves the identity directly by the exponential formula for labelled sets.

If \(S\) is connected and \(D(S)\ne0\), then \(r(S)\ge q_m\). Here is a proof using just the two-coordinate marginals and translation invariance of \(\mu\).

Complete every equality class in each column to a clique. This keeps the test and its rational rank unchanged, since each added difference is a sum of differences along a path in that column. Every row must occur in at least three distinct columns of comparisons. Otherwise integrating that row uses only a marginal of \(\mu\) on at most two columns, which is zero. For \(m=1\) the integral is zero, and for \(m=2\) any two of the required directions give rank two.

If the completed graph has no cut vertex and \(m\ge3\), use an order with an earlier and a later neighbor at every internal vertex. Such an order starts with a cycle opened into a path. Each connected component left outside the ordered vertices has at least two attachments, since a unique attachment would be a cut vertex. Insert a path through the component between two attachments and iterate. For each vertex count the distinct columns linking it to earlier vertices, say \(a\), and keep \(\min(2,a)\) corresponding independent rows. The selected rows are jointly independent by looking at the last vertex occurring in a proposed linear relation. In the reverse order the analogous count is \(\min(2,b)\). An internal vertex gives at least three in the sum of both counts, since \(a,b\ge1\) and \(a+b\ge3\). Each endpoint gives at least two. The larger total is at least \(q_m\).

If \(v\) is a cut vertex, each of its incident columns attaches to just one part of the graph with \(v\) removed, by clique completion. Pick a part \(A\) attached in \(d=1\) or \(2\) columns, possible because there are at most four columns. Let \(B\) be its complement including \(v\). Both induced graphs are connected. Integrating the rows of \(A\) with the labels at \(v\) fixed gives a function of the \(d\) boundary labels. The integral is unchanged by a common translation by \(L(x,y)\) of all the rows in \(A\) accompanied by the corresponding change of the boundary labels. Both \(\nu\) and \(\nu_0\) have this invariance. Since those \(d\) coordinates of \(L(x,y)\) range over \(G^d\), the function is constant. Average the boundary labels independently to evaluate it. Within each attaching column all its neighbors in \(A\) have already been equated by the completed graph. Thus
\[
 D(S)= n^{-d}D(S_A)D(S_B).
\]
Also \(r(S)=r(S_A)+r(S_B)+d\). One cross equation per attaching column suffices modulo the internal rows, and these \(d\) equations are independent there, as seen by translating just the cell variables in \(A\) over \(\mathbb Q^2\). Both internal signed integrals must be nonzero. Induction now gives
\(r(S)\ge 3|A|/2-1+3|B|/2-1+d\ge3m/2-1\), as required.

One can alternatively keep the graph proof in `connected.tex`. Its successful exposures yield independent rational equations, including one equation at each joining edge of the tree. The argument above avoids the Fourier assignment entirely in this step.

### Cancellation among the attacks actually present

In (2) restrict to \(r(S)\ge q_m\) by the previous argument. This restriction is imposed on the sum of **integrals**. Next fix an array of labels and let \(E_*\) consist of all attacks present. The integrand is now
\[
 \sum_{\substack{S\subseteq E_*\\ S\ {\rm connected}\\ r(S)\ge q_m}}
        (-1)^{|S|}.
\]
Order the list once and assign to each \(S\) its greedy independent basis \(B\), scanning the vectors \(v_e\). The graph of \(B\) has the same components as \(S\). Indeed every vector in the span of \(B\) has block sum zero on each component of \(B\), whereas an edge crossing components has a nonzero block sum there. Hence both restrictions are constant on all subsets with a given basis. These subsets consist of \(B\) and an arbitrary subcollection of the other present attacks whose vectors belong to the span of earlier members of \(B\). Their signs sum to zero or to \((-1)^{|B|}\). The absolute value of the integrand is therefore bounded by the number of independent subsets of \(E_*\) of size at least \(q_m\). This step requires no implication between the observed attacks and their rational linear consequences at the sampled array.

To integrate this bound, realize one signed row by
\[
 (x,y,x+y+s,x-y+t),\qquad
 (x,y)\sim U_{G^2},\qquad
 (s,t)\sim\sigma=\delta_{(0,0)}-U_{G^2}.
\]
This gives exactly \(\nu-\nu_0\), since uniform independent \(s,t\) make the last two labels uniform and independent conditionally on \(x,y\). The total variation mass of \(\sigma\) is at most two. For any fixed offsets, an independent \(r\)-subset gives \(r\) affine congruences in the cell coordinates. Fix all variables outside a nonsingular \(r\)-column minor. For its integer matrix \(M\), the conditional probability is at most \(|\det M|/n^r\le (2/n)^r\). Indeed the Euclidean algorithm by unimodular row operations makes \(M\) triangular, and a diagonal entry \(a\ne0\) gives at most \(\gcd(n,a)\le |a|\) choices in back substitution. The determinant bound follows from row norms at most two. This is valid for arbitrary composite \(n\), irrespective of prime powers in the determinant.

Taking total variation in the offsets and averaging the cell variables proves
\[
 \frac{|C_m|}{m!}\le
 \frac{(2n)^m}{m!}\sum_{r\ge q_m}\binom{2m(m-1)}r(2/n)^r
 \le 2(2en/m)^m (4em/n)^{q_m}.
\]
Here \(r\ge q_m\ge m\), so the sum is bounded by a geometric tail of ratio \(4em/n\le1/2\). Since \(q_m\le 3m/2\), this implies (1).

### Summing the local coefficients

Take \(\delta\) sufficiently small for localization, (1), \((1-\delta)^{-3}\le2\) and \(8A\sqrt\delta<1\). Put \(M=\lfloor\delta n\rfloor\). For a series in \(t\) use the norm \(\|f\|_8=\sum_j8^j|[t^j]f|\). Then
\[
 \sum_{m=5}^M8^m\frac{|C_m|}{m!}
 \le n^{-2}\sum_{m\ge5} m^2(8A)^m
          \delta^{\lceil m/2-1\rceil-2}
 =O(n^{-2}).
\]
This uses only the actual coefficients at the given board size. With
\(F_M(t)=\exp(\sum_{a=2}^M C_a t^a/a!)\)
we have \([t^m]F_M=W_m/m!\) through \(m=M\). Using the small counts in `first.tex` gives, in this norm,
\[
 F_M(t)=e^{-3t^2/2}
  \left(1+n^{-1}(2t^2+8t^3-17t^4)\right)+O(n^{-2}).
\]
The norm is submultiplicative, so exponentiating the preceding tail bound is legitimate. In particular \(\|F_M\|_8=O(1)\). For the leading term alone, (1) gives a norm bound \(O(n^{-1})\) for the whole exponent from \(m=3\) on. Only the two-cell count \(H_2\) is needed in that case.

For \(m\le M\), ordinary real Taylor expansion gives
\[
 U_m^3=1+\frac{3m(m-1)}{2n}
           +O(2^m m^4 n^{-2}).
\]
Indeed on \(0\le x\le1/n\) the product \(\prod_{i<m}(1-ix)^{-3}\) is at most \(2^m\), and the first two logarithmic derivatives are \(O(m^2)\) and \(O(m^3)\). The displayed error sums to \(O(n^{-2})\) against the coefficients of \(F_M\). Extending the two main sums past \(M\) costs \(O(e^{-c n})\) by the norm bound. Thus
\[
 \sum_{m\le M}b_m
 =F_M(1)+\frac{3}{2n}F_M''(1)+O(n^{-2})
 =e^{-3/2}\left(1+\frac{-7+9}{n}+O(n^{-2})\right).
\]
The localization error remains \(O(e^{-(4+b)n})\) before normalization, and \(O(e^{-bn})\) after division by \(p^4 n^3\). This route never sums absolute values of a tail of the *full* interpolation at \(t=1\).

## Checks on the original proof

### Counting and normalizations

The ordered lists counted by the squarefree coefficient have \(n!\) orderings per labelled board. The sign convention \(x-y\) agrees with the column \(f(x)-x\) after negation. With \(d=4n\),
\[
 \mathcal C(X^n)=n^{-2n}n!T(n)=p^4 R(G),\qquad
 R(G)=n^{2n}T(n)/(n!)^3.
\]
The necessity of Pólya's criterion uses oddness first. Summing the two square identities gives \(2\sum_x x^2=0\bmod n\), after which division by two is valid. At an odd multiple of three the factor \((n-1)(2n-1)\) is a unit modulo three, so the sum of squares cannot vanish modulo \(n\).

Each two-column projection of the cell array has determinant \(\pm1\) or \(\pm2\). Thus all pairs are independent uniform labels, even if \(n\) contains a large power of a small prime. Cauchy–Schwarz applied to any two complementary pairs yields the exact multilinear norm bound with counting measure. No factor of \(n\) enters here.

### Entropy and rigidity

In `rigidity.tex`, lines 17–32, two different terms for a fixed output use disjoint sampled coordinates in each of the other three slots. There is no need for independence between different outputs. The three kinds of variance terms are bounded by \(3/m\), \(3n/m^2\), \(n^2/m^3\) respectively. After division by \(\alpha^2\) they are bounded by \(3/B,3/B^2,1/B^3\) when \(\alpha\ge n^{-1/2}\). With error threshold \(\alpha/3\), Markov and the six size or norm constraints give total failure probability at most \(9/100+6/20<1\). Rounding the sampled inputs costs at most \(3\alpha/10\). Mesh centers outside the derivative image cause no issue because the localization proof first halves the covering radius and recenters in the image. For fixed positive \(\alpha\) the bound is \(o(n)\) on the logarithmic scale, uniformly in \(n\).

In lines 78–85, the normalization \(f_i=\sqrt n\,u_i\) makes \(X(u)\) the inner product under probability measure of \(f_1 f_2\) and \(\overline{f_3 f_4}\) pulled back to the cells. Both norms are one, so the best scalar phase gives distance \(\sqrt{2-2|X(u)|}\). Replacing the four \(f_i\) by their phases costs at most \(\sum_i\|f_i-V_i\|_2\le2\sqrt\kappa\). This telescoping uses independence inside each pair, so spikes or zeros do not spoil the estimate. For each fixed \(i\), the map \(L_i\) on \(\ker L_j\) is a bijection for every other \(j\). Three kernel differences therefore allow *every* triple of increments, with no exceptional set depending on \(n\). Each difference doubles the previous distance at most, since both functions compared are unimodular.

The integration of the derivative equations also checks out. For \(f=\Delta_a V\), averaging the second differences gives \(\sum_\chi|\widehat f(\chi)|^4\ge1-\lambda^2/2\). Parseval gives a frequency of squared coefficient at least that large. Its best scalar multiple has squared distance \(2-2|\widehat f|\le\lambda^2\). The exact cocycle identity forces equality of frequencies because \(3\lambda<\sqrt2\). In the cyclic case alone this already yields \(B(a,b)=e_n(cab)\) for a single \(c\), automatically symmetric. Division by \(e_n((c/2)x^2)\) leaves a function whose first differences all have means of squared modulus at least \(1-\lambda^2/2\). Applying the same fourth moment calculation again gives the residual character. No error is iterated along a generator of order \(n\).

The mean gap is important at composite sizes. For a nontrivial quadratic polarization the squared mean is at most the relative size of its kernel, at most \(1/5\). The same argument works on the two-dimensional cell space. A nontrivial linear phase has mean zero. For example \(\kappa\le10^{-6}\) simultaneously gives \(32\sqrt\kappa\le1/10\) and \(1-(132\sqrt\kappa)^2/2>1/\sqrt5\). Thus the pulled-back product of the four normalized phases must be constant, and it equals one at the origin. Comparing the mixed and pure polarizations forces the coefficients of \(x^2,y^2,(x+y)^2,(x-y)^2\) to be \((-2t,-2t,t,t)\). The remaining character coefficients are \((-a-b,-a+b,a,b)\). These \(n^3\) tuples are distinct even modulo independent scalar phases, since each is normalized at zero and their polarizations and linear parts recover the parameters. The proof gives \(d_h(u)\le65\sqrt\kappa\). One can take \(\kappa\le\min(10^{-6},(\eta/101)^2)\) for strict inclusion in the requested neighborhood.

Substitution by the normalized phases fixes \(X\) pointwise and takes \(A_h\) to \(A_0\) with the paper's inner product convention. Each character has product one by pairing \(x,-x\). For the quadratic part the product \(P\) satisfies \(P=P^4\) and \(P^n=1\), hence \(P=1\). Equivalently \(n\mid\sum_{x=0}^{n-1}x^2\) for these moduli. This rules out residual root-of-unity cancellation among the \(n^3\) local terms. Finally \(n!\ge(n/e)^n\) ensures normalization by \(p^4\) retains exponential decay.

### Smooth localization

In `smooth.tex`, lines 42–75, the symmetry of the net forces \(\Psi\ge0\) with minimum at zero. Convexity gives the supporting-plane inequality \(\Psi(r)\le(r,y)_{\mathbb R}/D\). The gap between the maximum and \(\Psi\) is at most \(\log|E|/L\le\tau/4\). On \(\|z\|\le R\), both \(\|r\|\) and \(\|y\|\) are at most \(R\), hence \((r,y)_{\mathbb R}/D\le\tau/4\). The remaining net error is at most \(\tau/2\). Phase rotations in the derivative sets convert the resulting real bounds to modulus bounds. The inclusion \(h_i\in\mathcal D_i\) follows from equality in the unit-ball estimate with \(X(h)=1\). Thus telescoping is valid for both tensors.

The trace estimate uses the sum of the variances, bounded by \(\mathbb E\|s\|^2\le1\). This avoids a factor of the dimension. \(D\) and \(\varepsilon^{-1}\) can be extremely large but are fixed independently of \(n\). Consequently \(\varepsilon^{-1}DL=o(n)\) for the nets used here.

In lines 77–107 I checked the orientation and determinant independently. The matrix \(U\) converts real coordinates to \((r,\bar r)/\sqrt2\), so the factors \(\sqrt2\) cancel on conjugating the real derivative \(H\). The derivative in paired coordinates of \((z,\overline W)\) is indeed
\[
 B+UHU^*,\qquad B=\operatorname{diag}(I,\varepsilon I).
\]
Grouping the \(r_j\) first instead of interleaving them with \(\bar r_j\) applies the same permutation on the inputs and outputs. The two permutation signs cancel. The matrix \(B+UHU^*\) is Hermitian positive definite, so its determinant is real and positive. Factoring by \(B^{1/2}\) gives the upper bound \(\varepsilon^d\exp(\varepsilon^{-1}\operatorname{tr}H)\). At the initial contour the determinant is \(\varepsilon^d\) and the single-coordinate moment is \(\sqrt n\,\varepsilon/(n\varepsilon)=n^{-1/2}\), exactly as required. The Jacobian cancels the full Gaussian volume \(\varepsilon^{-d}\) up to \(\exp(o(n))\).

For the homotopy \(z_t=r+t y\), \(w_t=\overline{\varepsilon r+t y}\), the real part of \(z_t\cdot w_t\) is
\(\varepsilon\|r\|^2+t(1+\varepsilon)(r,y)_{\mathbb R}+t^2\|y\|^2\). Hence the lateral boundary vanishes by Gaussian decay for each fixed \(n\), since both \(y\) and its first derivatives are bounded. The parametrized integral uses pullback alone, so no global inverse assertion for \(r\mapsto z\) is needed. At the final contour
\[
 \Re\langle z,W\rangle-\varepsilon\|z\|^2
  =(1-\varepsilon)(\|y\|^2+(r,y)_{\mathbb R})\ge0,
 \qquad \|W\|\le\|z\|.
\]
The outer integral against half the Gaussian in \(r\) costs \(2^d\exp(o(n))\). The supremum over \(\rho>R=\varepsilon^{-3/4}\) tends to zero after multiplication by \(2^k\), since the factor \(e^{-1/(2\sqrt\varepsilon)}\) dominates each fixed power of \(\varepsilon^{-1}\).

An optional elementary proof of the contour identity can replace Stokes. Put \(x\in\mathbb R^{2d}\), \(f=f(t,x)=(z_t,w_t)\), and let \(A\) have columns \(f_{x_j}\). Write \(A_j\) for this matrix with column \(j\) replaced by \(f_t\), now denoting the partial derivative. For the entire integrand \(\Phi(z,w)=P(z)Q(w)e^{-nz\cdot w}\), the ordinary product and chain rules give
\[
 \partial_t(\Phi(f)\det A)
     =\sum_j\partial_{x_j}(\Phi(f)\det A_j).
\]
Terms containing mixed spatial derivatives cancel in pairs by alternating columns. Terms differentiating \(\Phi\) agree by the determinant identity \(\sum_j(\det A_j) f_{x_j}=(\det A) f_t\). Integrating in real coordinates, the boundary terms vanish by the same Gaussian bound. The constant converting the real-coordinate determinant to the paired determinant is independent of \(t\). All derivatives needed here exist with bounds at fixed \(n\), since the smooth maximum is a finite log sum of exponentials with bounded slopes.

### Original projection and the estimates common to both arguments

In `localization.tex` the real projection residual \(y\) belongs to the cone generated by the active normals. The sum of its coefficients equals \(2(r,y)_{\mathbb R}/\tau\), so approximating the corresponding convex combination with a fixed number of samples gives \(\exp(o(n))\) possibilities at each fixed accuracy. On every full-dimensional projection cell \(D_{\mathbb R}y=H\) is an orthogonal projection. The complex compression \(T^*HT\) is positive semidefinite with eigenvalues at most one and rank at most the real rank of \(H\). This gives both claimed Jacobian bounds. The inverse of \(v=r+(1+c)y\) follows by staying in the same normal cone. At shared faces the restrictions of the deformation agree, allowing cancellation of the boundary integrals in Stokes' theorem. In the remaining Gaussian estimate the net radius \(\beta\) is held fixed while taking the upper limit in \(n\), then sent to zero. This suffices for the stated upper bound.

For either proof, \(\eta=\delta^{2/5}\) satisfies both \(\delta\log(1/\delta)=o(\eta^2)\) and \(\eta^3=o(\delta)\). Terms with one or two perpendicular substitutions vanish by pairwise independence, giving \(|B_h(u)|\le 2^k\eta^3\) near a maximizer. Away from it the product \(|A_h(u)|\le e^{-\eta^2/2}\) overcomes the binomial entropy. These two estimates use the same cutoff, including nonintegral \(\delta n\). They bound the difference between the full and truncated powers near a maximizer, which is essential at the scale \(e^{-4n}\).

For the remaining \(X^n\) term, if all \(\rho_i\ge1/2\), then
\(\sqrt{M(w^*)}\ge\sqrt{M(u)}-4\gamma\), using the Lipschitz property of coordinatewise modulus and the joint bound \(\|W-y\|\le\gamma\). This justifies the strict gain for nonflat moduli. If a \(\rho_i\) vanishes the radial loss already applies and no direction needs to be recovered there. The parameters may be selected in the order \(\delta,\eta,\kappa,\gamma,\varepsilon,R,\tau\), with all fixed before \(n\) grows. The polynomial number \(n^3\) of terms and the subexponential net and volume factors can all be absorbed in the strict exponential gain.

### Interpolation, connected coefficients and arithmetic

For the constant tuple \(A_0=n^{-2}\prod_i\sum_x z_i(x)=n^2\int\prod z_i\,d\nu_0\). The corresponding identity for \(X\) holds with \(\nu\). The factor \(n^{2n}\) in the \(n\)-th power cancels the coefficient normalization. The remaining coefficient imposes injectivity separately in every column, giving \(p^4\) times the interpolation. This works as a polynomial equality for complex \(t\), so no positivity assumption on \(\nu_0+t\mu\) is used.

Given \(m\) marked positions with distinct labels in each column, the unmarked positions extend one column with probability \((n-m)!/n^{n-m}\). Division by \(p\) gives \(U_m\) per column. Multiplying \(U_m^4 n^{-m}\) by \(\binom nm\) gives \(U_m^3/m!\), verifying the exponent three. When just \(j\) of the marked positions are true cells, the remaining marked positions contribute \((U_j/U_m)^4\). These two computations verify both formulas for the signed coefficients independently.

For the original connected-pattern proof, the cycle-partition weights have the claimed signs and total absolute mass \((m!)^4\). The Fourier transform of \(\mu\) on each row is the indicator of the annihilator of the cell subgroup with the zero frequency deleted. This gives positivity of each equality integral, even though \(\mu\) itself is signed. Each surviving row has at least three active directions. In the graph built from one assignment, summing the row equations over a part left by deleting a cut vertex gives a nonempty relation among the distinct directions at that vertex leading into that part. A direction cannot lead to two such parts, because the active supports in one block form a clique. Pairwise invertibility rules out one- and two-direction relations, so two parts would require at least six directions. The subsequent exposure order therefore exists. Conditioning only on the internal active equalities preserves independence between components and simultaneous translation invariance within each one. Each successive leaf of a chosen joining tree costs \(1/n\) even if several tree edges reuse labels of a parent. This establishes the stated integer exponent for the connected bound.

In the original arithmetic argument, the nonzero Smith factors compute the probability of each homogeneous system and their product divides every nonzero minor of maximal rank. The saturated lattice in `greedy.tex` is a direct summand of the ambient integer lattice. Its quotient by the rows has precisely those nontrivial invariant factors. The allowed homomorphisms vanishing on a basis consequently number at most \(2^r\). For fixed lattice and homomorphism, the greedy-basis classes are full intervals of subsets of the allowed list, giving the advertised signed bound even when a prime dividing \(n\) divides the determinant. Counting just rationally independent attack sets with probability \(n^{-r}\) would be unsafe here.

For a fixed \(m,n\), a common multiple of six and every pertinent nonzero Smith factor yields infinitely many \(n'\) with identical gcd factors. All the frozen Laurent expressions through index \(m\) agree with the actual evaluations for sufficiently large \(n'\). A nonzero lower Laurent coefficient would contradict the connected bound on this progression. No bound uniform in the progression length is needed. The exponentiation giving polynomial \(W_m\) is then justified before applying the coefficient norms. In particular, when \(m>n\) the frozen polynomial is defined by the formal construction. Its use in Taylor coefficients does not divide by a vanishing \((n)_m\) at the original size.

The absolute coefficient norm in `disks.tex` gives an exponential bound in \(m\) after division by \(m!\), including the loss \(m^m/m!\le e^m\) from the shift by \(z^{-m}\). The composition count in the logarithm is at most \(2^{m-1}\). The degree lower bound for \(C_a\) then makes the series of bounds at radius eight in \(t\) convergent for sufficiently small fixed \(\rho\). The denominator costs at most \(2^m\) on \(|z|\le\rho/m\). The error \(O(4^{-m}m^2/n^2)\) uses \(m/n\le\rho/2\) and is summable. Evaluating the first two powers of \(z\) at \(t=1\) is now justified coefficientwise. Nothing requires the full infinite series in \(t\) to converge at a common nonzero \(z\).

### First correction and independent numerical checks

Two nonattacking centers have 12 distinct cross intersections because each choice of different directions has unit determinant, and a repeated intersection would be one of the centers. For three centers and a common cross point none of the centers can equal that point. The three directions are distinct. The linear map in `first.tex` has determinant two and permutes the four directions cyclically, so the normalization of the ordered centers is valid even at prime powers. After \(a\ne0\) and \(b\notin\{0,a,-a\}\), the exclusions \(0,a,a/2,b,b/2\) on \(c\) collide just for \(b=2a,a/2\). Their distinctness and admissibility use that both two and three are units, with no division by \(a\).

Expanding independently gives
\[
\begin{aligned}
 H_3&=1-12u+53u^2-96u^3+54u^4,\\
 H_4&=1-24u+242u^2-1296u^3+3807u^4-5568u^5+2838u^6,\\
 W_2&=-3+4u-u^2,\\
 W_3&=48u-240u^2+352u^3-192u^4+32u^5,\\
 W_4&=27-480u+2400u^2+O(u^3).
\end{aligned}
\]
Thus \(C_4=W_4-3W_2^2=-408u+2334u^2+O(u^3)\). The \(t\)-series in the paper gives \(2+8-17=-7\) from the exponent at \(t=1\), and the finite-population factor gives \(3g''(1)/(2g(1))=9\). The net coefficient \(2\) checks.

For an independent finite test I indexed every cell by a bit and precomputed the set \(A(v)\) of cells nonattacking with \(v\). With the first center at zero the ordered four-cell count is
\(\sum_{v\in A(0)}\sum_{w\in A(0)\cap A(v)} |A(0)\cap A(v)\cap A(w)|\).
The actual integer counts matched \(n^{2m-2}H_m\) for \(m=2,3,4\) at
\(n=5,7,11,13,17,19,23,25,29,31,35,49,55,77\).
Selected values with the first center fixed follow.

| \(n\) | Two cells | Three cells | Four cells |
|---:|---:|---:|---:|
| 5 | 8 | 24 | 48 |
| 25 | 528 | 233904 | 86289888 |
| 35 | 1088 | 1047744 | 889797408 |
| 49 | 2208 | 4475616 | 8313360576 |
| 55 | 2808 | 7309224 | 17611857648 |
| 77 | 5624 | 29981544 | 151397075280 |

I also enumerated all unordered partial placements containing the origin for \(n=5,7,11,13\), extending each in increasing cell index by intersecting the allowable sets. A count for \(m\) cells becomes \(H_m\) after multiplication by \((m-1)!/n^{2m-2}\). Rational arithmetic in the two interpolation identities then gave \(\sum_{m=0}^n b_m=n^{2n}T(n)/(n!)^3\) exactly, with \(T(n)=10,28,88,4524\), respectively. These tests check finite identities only.

## Attempts to break the bounds

* **Extra maximizers.** A uniform unit vector supported on a proper subgroup \(K\), used in every slot, attains \(X=1\). Here \(M=8(1-\sqrt{|K|/n})\), bounded away from zero since a proper subgroup has index at least five. The monomial penalty is therefore essential. The separate flatness test in both deformations rules these examples out.
* **A fixed quotient in growing orders.** For every admissible multiple of five the phase \(e_5(x^2)\) has mean of modulus \(1/\sqrt5\), as follows by squaring the mean and averaging its differences. This includes \(n=5^j\) and mixed composites. Thus the uniform gap is sharp, and any requirement that all nonconstant quadratic correlations tend to zero would fail. The proof uses only the fixed gap.
* **Small phase perturbations.** For \(n\ge5\), set three slots constant flat and twist the first by \(e^{is\cos(2\pi x/n)}\). Then \(M=0\), \(1-|X|=s^2/4+O(|s|^3)\) and \(d_{h_0}^2=s^2/2+O(|s|^3)\). The square-root scale in rigidity is necessary for such examples.
* **Sharp rank.** For \(m=2k\), pair rows and equate their first three labels within each pair. Join the pairs in a tree using fourth-column equalities. Each pair has rational rank two and signed integral \(n^{-2}-n^{-3}\), the squared mass sum of the signed three-label marginal. Each joining equality adds rank one and multiplies the integral by \(n^{-1}\) by translation invariance. The rank is \(3k-1=q_m\), so the cutoff in (1) is genuinely attained. Mere incidence in three columns would be insufficient without a nonzero integral. For instance, take a central row attached in three separate columns to three disjoint such pairs. There are seven rows and rank \(6+3=9<q_7=10\). Integrating each attached pair leaves a constant, and the central row then has signed mass zero.
* **The far end of interpolation.** Large-\(m\) terms of the original, untruncated interpolation need not be small. At \(n=13\) the exact calculation gives \(b_{13}\) about \(1613.24\) and \(R(G)\) about \(1718.73\). The proof controls the local Taylor sum only up to \(\delta n\). The contour accounts for the remaining maximizers collectively at the required exponential scale.

I would retain the distinction between the full interpolation and whichever local estimate is used. Beyond that, my suggested changes are optional simplifications. This report is a mathematical check of the stated cyclic result, with finite tests for selected identities. It supplies no formal verification.
