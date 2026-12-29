# Independent adversarial check of the toroidal-queens argument

## Verdict

I tried to break the proof in the TeX sources, starting with the coefficient identity and the deformation in localization.tex. I found no fatal gap in the route to either leading asymptotic, the coefficient \(2/n\), or the uniform first correction for abelian groups of order coprime to six. In particular I get the same normalization \(n^2|\mathcal B(G)|\), with value \(n^3\) for cyclic groups. I also checked the fixed-order expansion and arithmetic bounds. My main conclusions do not require the higher-order numerical evaluations.

This is a separate AI review of a draft, with independent calculations in the shared workspace. It does not establish that the result has been peer reviewed. I read the paper before doing the checks and did not consult earlier audit notes or the authors' computational implementations. I did not use external literature to assess the novelty of the result. The numerical tests below check identities in small dimensions. The asymptotic judgment rests on the arguments below.

## Where an exponential loss could enter

Write \(d=kn\), use the realification of \(\mathbb C^d\), and let \(K,r,y,v,W\) denote the polytope, projection, residual and two deformed variables of localization.tex. The two most plausible failures were a wrong Jacobian in the contour identity and the potential cost of a cover in real dimension \(2d\). I get the stated bounds in both cases.

### Pullback and changes of variables

1. For a single circular Gaussian with density \((n/\pi)e^{-n|z|^2}\), pairing \(z^a\) with \(\sqrt n\,\bar z\) gives \(n^{-1/2}\mathbf1_{a=1}\). Thus the undeformed pairing costs \(n^{-d/2}\) on the required monomial. This is important here because the scale of the target is already \(\exp(-kn+o(n))\).

2. The complex differential form in localization.tex, lines 72–84, is a closed form of complex degree \(2d\) on \(\mathbb C^{2d}\). Integrate its pullback on a real \((2d+1)\)-dimensional cylinder. Each \(dz_j\) occurs, so the coefficient on the graph is precisely \(\det_{\mathbb C}\partial_{\bar z}\overline W\), with the same orientation as \(\prod_j dx_j\,dy_j\) because \((i/2)dz_j\wedge d\bar z_j=dx_j\wedge dy_j\). No Hermitian area factor occurs. The polytope has finitely many faces for each fixed \(n\). On common cell walls the restrictions of the maps agree, hence also their tangential derivatives and the restrictions of the pullbacks. Boundary integrals cancel there. One may take generic outer radii tending to infinity. On that boundary, \(s\ge\epsilon\) gives decay at least \(e^{-n\epsilon\|z\|^2}\) against a polynomial bound, including the parameter derivative \(r\). This limit is taken at fixed \(n\).

3. There is another check by smoothing. Convolve \(y\) on the real space with a smooth compactly supported approximate identity. The residual map is 1-Lipschitz, as follows by adding the two projection inequalities for two different inputs. Smoothing at radius \(a\le1\) perturbs \(y\) by at most \(a\), leaves the derivative bounded by 1, and gives the same derivative in the limit inside every full-dimensional cell. On the homotopy \(sz+(1-s)y_a\), the real part of the exponent's quadratic pairing is bounded below by \(\epsilon\|z\|^2-a\|z\|\). This gives an integrable majorant at fixed \(n\) and a vanishing outer boundary. Smooth Stokes and dominated convergence recover the identity independently of any choice of polyhedral subdivision.

4. Inside one cell the projection onto the active affine span has derivative the orthogonal projector onto its tangent space. Thus \(H=D_{\mathbb R}y\) is the orthogonal projector onto the orthogonal complement. Put \(A=I+cH\) with \(c=\epsilon^{-1}-1\). Then \(D_{\mathbb R}v=A\). The eigenvalues of \(A\) are between \(1\) and \(1/\epsilon\). The complex matrix \(\partial_z v\) is the compression \(T^*AT\) with \(Ta=(a,-ia)/\sqrt2\). For real block entries \(A_{ij}\), this is
   \[
   \frac{A_{11}+A_{22}+i(A_{21}-A_{12})}{2}.
   \]
   This directly checks the sign and factor \(1/2\). Therefore \(J=\epsilon^d\det(T^*AT)\) is positive and at most 1. As a separate determinant argument, diagonalize \(A\) and expand the compressed determinant by Cauchy–Binet. It is a convex combination of products of \(d\) eigenvalues, since the squared minors of the isometry in the eigenbasis sum to 1. Every product is bounded by the product of all \(2d\) eigenvalues, because every eigenvalue is at least 1. This gives \(J\le\epsilon^d\det_{\mathbb R}A\). The argument also works for positive contractions \(H\). It verifies the estimate even on a cell whose real normal space is far from complex linear.

5. The map \(z\mapsto v=r+\epsilon^{-1}y\) is one-to-one and onto. The nearest-point inequality survives any positive rescaling of the displacement from \(r\). Hence the inverse is \(v\mapsto r(v)+\epsilon y(v)\). Both maps are Lipschitz, so cellwise real change of variables loses no multiplicity. The real determinant enters only as an upper bound with the factor \(\epsilon^d\).

### The Gaussian volume estimate

For \(\|z\|\le R\), the nonnegative coefficients of a normal-cone representation of \(y\) sum to \(2(r,y)_{\mathbb R}/\tau\le 2R^2/\tau=:B\). All active constraints have right-hand side \(\tau/2\), even when their normals have norm below 1. Adding the zero vector to the list allows \(y/B\) to be a probabilistic mean. Averaging \(a>B^2/\beta^2\) independent samples gives squared error at most \(B^2/a\) in expectation. Thus there is a net of size at most \((|E|+1)^a\). Both \(B\) and \(a\) are fixed with respect to \(n\). There is no enumeration of faces.

In the \(v\) coordinates \(r=v-y/\epsilon\). If \(\|y-u\|\le\beta\), then
\[
 \epsilon\|v-u/\epsilon\|^2
 \le \epsilon\|r\|^2+2R\beta+\beta^2/\epsilon.
\]
In particular, denoting the integral on the left of the paper's volume bound by \(I_n\), I get explicitly
\[
 I_n\le e^{n(2R\beta+\beta^2/\epsilon)}
 \sum_{u\text{ in net}}\left(\frac{n\epsilon}{\pi}\right)^d
 \int_{\mathbb C^d} e^{-n\epsilon\|v-u/\epsilon\|^2}\,d^{2d}v
 \le e^{n(2R\beta+\beta^2/\epsilon)}(|E|+1)^a.
\]
Each shifted Gaussian has mass one in real dimension \(2d\). Taking the upper limit of \(\log I_n/n\) first and then \(\beta\downarrow0\) proves the bound. Equivalently one fixed sufficiently small \(\beta\) absorbs the cost into half of any previously fixed gain. The derivative entropy is needed only for fixed scales. This avoids a potentially serious but unnecessary uniformity requirement on nets of decreasing radii.

### The exponential gap on the deformed graph

The absolute bound on each residual pairing follows from approximating the phase rotation of a derivative that makes its scalar product with \(r\) positive real. The error is \(R\tau/(2R)=\tau/2\). Each \(h_i\) is also a derivative by equality in Cauchy–Schwarz at \(h\). Telescoping therefore has error \(k\tau R^{k-1}\), and division by \(V=\prod_i(\rho_i+\gamma)\) costs at most \(\gamma^{-k}\).

For a distant center, the gain has exponent \(-\eta^2/3+o(\eta^2)\) per position as \(\delta\downarrow0\). For a nearby center, terms with one or two perpendicular substitutions vanish. The weighted binomial tail has exponent at most \(-\delta\log2 + 5\gamma+2^{k+1}\eta^3\). With \(\eta=\delta^{2/5}\), one has both \(\delta\log(1/\delta)=o(\eta^2)\) and \(\eta^3=o(\delta)\). Disjointness suffices to subtract the nearby polynomial just once. No cancellation between distant polynomials is assumed.

The remaining factor satisfies
\[
 e^{-\|y\|^2} V^2
 \le \exp\left(-k+2k\gamma-\sum_i(\rho_i-1)^2\right).
\]
Here one \(V\) comes from \(|Q|^{1/n}\) and one from the tensor or its local replacements. If some \(\rho_i<1/2\), the radial loss is at least \(1/4\). Otherwise \(\rho_i\ge1/2\) makes the normalized \(W_i\) differ from \(u_i\) by at most \(4\|W_i-y_i\|\). In particular \(\sqrt{M(W^*)}\ge\sqrt{M(u)}-4\gamma\). The geometric-mean loss on that side is at least \(M(W^*)/2\) in the exponent. This controls the case of a large tensor value outside all neighborhoods. After extracting \(e^{-n\|y\|^2}\), the remaining Gaussian magnitude is at most \(e^{-n\epsilon\|r\|^2}\) because \((r,y)_{\mathbb R}\ge0\).

The order of choices is consistent. First fix \(\delta\), then its rigidity gap, then \(\gamma\), then \(\epsilon\) with \(R=\epsilon^{-3/4}\), then \(\tau\) and any volume-net precision. The outer bound has a logarithmic cost \(O_k(\log(1/\epsilon))\) and a negative term \(-1/(2\sqrt\epsilon)\) per position. For the multiplier variant the truncation loss leaves at least \(\delta n/2\) in the tail, and the exceptional factor costs at most \((C_0(R/\gamma)^k)^l\) on the ball. A sufficiently small fixed \(l/n\) works after the other choices.

## Two attempts to make the analytic theorem fail

**An exact family with two flat maximizers.** Take \(k=4\), \(n=2m\), orthonormal real vectors \(a,b\) given by the constant flat vector and the flat vector with \(m\) plus signs and \(m\) minus signs. Use
\[
 X(z)=\prod_i\langle z_i,a\rangle+\prod_i\langle z_i,b\rangle.
\]
The derivative spaces have fixed dimension. Hölder and equality in the comparison of the 4-norm with the 2-norm on the pair of coefficients force both extremal directions, up to phase, and the compact two-coordinate problem gives a uniform gap. Direct extraction gives
\[
 \mathcal C(X^n)/p^4
 =\sum_{r=0}^m \binom mr^4/\binom{2m}{2r}^3 .
\]
Indeed the elementary symmetric sums of the signs have generating function \((1-t^2)^m\). The two truncations are the two ends of this sum. In the middle Stirling gives at most \(\exp(-nH(\delta)+O(\log n))\) in total, in agreement with localization. Replacing \(a,b\) by normalized indicators of complementary halves leaves no flat maximizer. Only the middle term of the binomial expansion can contribute then, and I get the ratio \(4^n/\binom n{n/2}^3=O(n^{3/2}2^{-n})\). This tests the case of highly structured nonflat maximizers.

**A non-complex-linear projection.** I wrote and ran experiments/referee_main_contour.py. For \(n=2,\ k=1\), it projects onto a rotated asymmetric real box mixing \(x_1\) and \(y_2\). The box is chosen to test the contour identity, which holds for any such polytope containing zero. The polynomial has a \(z_1z_2\) term of coefficient 1 and additional terms that must integrate to zero. Piecewise Gauss–Legendre quadrature at order 18 gave \(0.499999996363+0.000000000640i\) against the exact \(1/2\). Omitting \(J\) produced about \(1.11349-0.04155i\), and replacing it by its upper bound produced about \(1.19141+0.03957i\). Thus this test is sensitive to actual Jacobian errors. The numerical tolerance is a diagnostic only.

## From the board to the local polynomial

* Each pair of labels determines the underlying point. The four-tensor norm bound follows with counting-measure norms and no power of \(n\). In a fixed derivative entry, different summands use disjoint random samples in every sampled input. Cross-entry independence is unnecessary. The total sampling variance is bounded by \(3/m+3n/m^2+n^2/m^3\). For \(\alpha\ge n^{-1/2}\) the choice of \(m\) in rigidity.tex bounds this by \(\alpha^2(3/B+3/B^2+1/B^3)\). The failure probabilities for the support, norm and error requirements sum to at most \(6/20+9/100<1\). Mesh discretization costs the claimed \(o(n)\) in the logarithm for fixed precision.
* For \(f_i=\sqrt n\,u_i\), replace the factors within each pair by unimodular phases at total \(L^2\) cost at most \(2\sqrt\kappa\), using independence within each pair. Near equality of the two pair products costs \(\sqrt{2\kappa}\). A difference in each of the three other kernels can prescribe arbitrary increments independently because each pair of labels is invertible. The uniform triple-difference error is at most \(32\sqrt\kappa\).
* The fourth-moment identity for each first difference gives a character with squared Fourier coefficient at least \(1-\lambda^2/2\). The character attached to a sum of increments agrees with the product character because their scalar multiples are within \(3\lambda<\sqrt2\). Commuting two differences gives a character ratio within \(4\lambda<\sqrt2\) of one for every increment, forcing symmetry. Dividing by \(q_B\) and applying the fourth-moment identity again yields the stated phase approximation. This step uses uniform estimates for every increment.
* The product of the approximating phases is within \(132\sqrt\kappa\) of a unit constant. Any nontrivial normalized quadratic on \(G^2\) has mean of modulus at most \(1/\sqrt5\), by averaging a difference and using the kernel index of its polar form. The product is consequently identically 1. Polarizing across the two axes forces \(B_3=B_4\), and on each axis gives \(B_1=B_2=B_3^{-2}\). The characters obey the two stated linear constraints. Orthogonality against the constant after division by a compatible phase gives the two required vanishing orders.
* There are \(n^2\prod_{i\le j}\gcd(d_i,d_j)\) distinct normalized choices. Scalar phases do not identify different normalized choices since every phase takes value 1 at zero. Doubling proves \((\prod_x q_B(x))^3=1\) and the group order annihilates this product. Admissibility forces the product to be 1. The rotations therefore preserve the squarefree coefficient, including its sign.
* Direct extraction gives \([\prod z_i(x)]X^n=n!T(G)\), hence \(\mathcal C(X^n)=p^4R(G)\). Division by \(p^4\ge e^{-4n}\) preserves the exponential gain. The constant center has \(A_0=n^2\int\prod z_i\,d\nu_0\), so the truncated coefficient is exactly \(p^4\sum_{m\le\delta n}b_m\).

## Sparse estimate

The support identity and absolute bound in sparse.tex require care about the order of integration. Holding every other position fixed, any active projection centers that variable. Thus \(\nu_0\) kills every position with at least one active column. The law \(\nu\) also kills those with just one or two. The absolute-value bound is applied only to the surviving supports.

The conditional expectation of the normalized indicator on \(A'\) is \(U_{|A'|}\) times injectivity. Inclusion–exclusion over the possible representatives of each fiber gives the sign and factors in the projection formula. The identity \(n(U_{j+1}-U_j)=jU_{j+1}\) yields the stated recurrence. In the induction for \(h_{j+1}\) the previous two terms cost at most \(2/36+4/6<1\) of the proposed majorant. Thus singleton fibers indeed give \((m/n)^{\lceil s/2\rceil}\), before counting the collision patterns.

I checked the difficult case where one witness can supply several repeated labels. After removing the specified two-vertex components, every vertex with three repeated labels and two neighbors can choose three witnesses with at least two different neighbors. The two multiplicity profiles give expected residual costs at most \(3/4\) and \(5/6\). A vertex with all its labels repeated at a single neighbor is the sole zero-saving case. Two such vertices with the same neighbor share an active column, so they would be adjacent to each other as well. Two adjacent zero-saving vertices would already have been removed. This proves the injection and the total saving \(r/12\).

For fixed remaining positions and supports, the integer \(Z\) has expectation at most \(r+s/2-r/12\). Rounding down and using Markov at the next integer retains an inverse-polynomial fraction of orders. In a fixed order, two previously seen labels prescribe the cell, giving at most \(n^{z_v}r^{2-z_v}\) choices including the choices of old labels. The resulting \(C^r n^{2r}(r/n)^{2r-B}\) bound has no extra \(r!\). One averages over orders. Each removed pair has at most \(n^2\) choices and the selection of pair positions already contributes \(1/(2^aa!r!)\) after using \(n^m\) as an upper bound on \((n)_m\). When \(B>r\), changing \(r\) to \(m\) in the base costs at most \((m/r)^r\le e^{m/e}\). The integer exponent left is at least \(\lceil r/12\rceil\), and summing the factorial and geometric weights gives the claimed exponential bound. The estimates use only pair invertibility.

## Connected equalities and uniform summation

The factor \(U_m^3\) is correct because \(\binom nm n^{-m}U_m^4=U_m^3/m!\). Independent completion of the last \(m-j\) marked positions yields \((U_j/U_m)^4\). Möbius weights multiply over connected components, so the formal logarithm isolates precisely connected patterns.

For a fixed pattern its signed integral has a nonnegative character expansion. Every row factor is zero or one, with the zero frequency row removed. Consequently one may dominate this integral by the unsigned probability under \(\nu\). Choosing one contributing assignment is sufficient. At least three frequencies occur in each row, since every pair of directions is invertible on the dual group as well.

I tried to build a pattern with many two-row components or a cut vertex to defeat the exponent. Removing a cut vertex partitions its incident nonzero frequencies by the remaining components, since every block's nonzero rows are a clique. Summing the two row equations on each part shows that each part would require at least three directions at the removed row. Two parts already exceed four. Each component of size at least three therefore admits the ordering built by adding paths to a cycle. In an order and its reverse, every internal row costs in total at least three independent label powers, and each endpoint at least two. The better order costs \(\lceil(3s-2)/2\rceil\) powers, valid also for a pair. With \(h\) components the cost before using remaining equalities is at least \(3m/2-h\).

The spanning-tree step still works when different cross-component equalities involve the same label. Condition only on the within-component equalities used so far. Each component has its own free common translation by \(G^2\), hence each one chosen label is uniform. Integrating at a leaf gives exactly \(1/n\) conditional on all other components and leaves no further restriction on the parent. Iterating recovers \(h-1\) powers. After multiplying by \(n^m\), rounding and summing absolute weights, the bound is \((m!)^4n^{-\lceil m/2-1\rceil}\).

At \(L=\lceil A_q\log n\rceil\) the two-step ratio of the weighted majorants \(2^m(m!)^3 n^{-\lceil m/2-1\rceil}\) is at most \(4L^6/n\). Thus the logarithmic tail starting at \(2q+3\) really is \(O_q(n^{-q-1})\) in the weighted norm. Exponentiation is bounded on the resulting norm ball. The Cauchy disk of radius \(1/[4(1+m)^2]\) gives the claimed Taylor bound for \(U_m^3\) uniformly for \(m\le L\). The exponential weight absorbs fixed powers of \(m\), and taking \(A_q\) sufficiently large absorbs both the sparse and the analytic tails. These estimates are uniform over all the abelian groups in question.

## Direct recalculation of the first correction

Two nonattacking crosses have 12 distinct intersections because a repeated intersection would identify a center on a line of the other center. For three nonattacking crosses, ordering the directions through an intersection gives 24 choices. In the representative \((a,0),(0,b),(c,c)\), two of the five forbidden values of \(c\) coincide only at \(b=2a\) or \(b=a/2\). Both occur separately because 2 and 3 are invertible. This gives the stated \(H_3,H_4\), including for groups of unbounded generator rank.

I separately evaluated the signed sums and subtracted connected decompositions. I obtain
\[
 C_2=-3+4u-u^2,\quad C_3=48u-240u^2+O(u^3),\quad
 C_4=-408u+2334u^2+O(u^3).
\]
Writing \(g(t)=e^{-3t^2/2}\), the first relative term is
\[
 2t^2+8t^3-17t^4+\frac{3t^2g''(t)}{2g(t)}
 =-\tfrac52t^2+8t^3-\tfrac72t^4.
\]
Its value at \(1\) is 2. In the logarithm truncated at \(L\), all connected sizes at least five together contribute \(O(n^{-2})\) uniformly. In particular this part of the abelian theorem does not need the Smith calculations, the wheel classification, or any finite enumeration.

For a separate check, I enumerated cliques of compatible cells after fixing the first point to zero. With a bit mask \(M\) of later compatible cells, the recursion uses \(C(M,1)=|M|\) and sums \(C(M_{>v}\cap N(v),k-1)\) over \(v\in M\) otherwise. Multiplying by \((m-1)!\) gives \(n^{2m-2}H_m\). I obtained the following integers without the slope reduction used in the paper.

| Group | \(m=2\) | \(m=3\) | \(m=4\) | \(m=5\) | \(m=6\) |
|---|---:|---:|---:|---:|---:|
| \(\mathbb Z/5\) | 8 | 24 | 48 | | |
| \(\mathbb Z/7\) | 24 | 264 | 1200 | | |
| \((\mathbb Z/5)^2\) | 528 | 233904 | 86289888 | | |
| \(\mathbb Z/11\) | 80 | 4080 | 126720 | 2257920 | 21265920 |
| \(\mathbb Z/13\) | 120 | 9960 | 554064 | 19875600 | 437967360 |

The first three columns agree with the uniform formulas. Using the last two columns for the interpolation and \(Q_m(1)=0\) gives \([u^2]C_5=31680\), \([u^2]C_6=-269760\) for trivial arithmetic factors, and \(P_2(1)=-19/6\).

## Additional checks on the extensions

* The independence argument for \(n^{-r}h_A(G)\) first separates powers of \(n\) by varying a fresh prime, then separates elementary divisors by a multivariable polynomial on an infinite grid. Appending arbitrary elementary \(p\)-groups forces the bound \(r-w(A)\) term by term after collecting coefficients. This is essential for groups of high rank. The direct calculation above already verifies the first correction without this independence argument.
* The odd minor bound follows by expanding diagonal rows and counting the admissible choices of the \(x\)-part. The switch between axes and diagonals is invertible over \(\mathbb Z[1/2]\). In the contraction step a nonconstant rational solution provides an edge with distinct endpoints, so adding a second independent direction on the edge preserves the old saturation quotient by injection. The two rows give two unit pivots if the extra direction is chosen with determinant \(\pm1\). Both rank and vertex count then decrease by one relative to the old system. Iteration gives the claimed index bound \(F_*(r-v+h)\). Splitting a \(\nu_0\) row increases the component count by at most one. The exceptional product \(F_*(4)^2>F_*(7)\) is covered because the allowed orders at most six are 1 and 5.
* In the wheel argument the residual cases \((5,8),(6,9)\) follow from \(\sum |B|\le2e\) and the minimum of three active colors. The alternating rim imposes \(2^{i+k}+2^{j+\ell}=0\) modulo \(p\). Only the sum \(1+4\) contributes at \(p>3\), in two assignments. The six-vertex contraction cannot create a fourth active color at the merged vertex, since the original shared color was used just once at either endpoint. The extensions have total weights \(-20\) per outside vertex and \(-4\) per outside pair. The term \(1440g_5u^8-28800g_5u^9\) in \(H_6\) cancels against \(6(1-5u)^4 H_5^{\rm ar}\) through degree nine. Thus I agree with the \(2g_5u^3\) contribution, which can have effective order two on noncyclic groups.
* I also traced the factorial and cube sections for interactions with this argument. The greedy-basis cancellation controls the absolute coefficient of \(H_m\) before division by \(z^m\), and divisibility lets the connected exponential be bounded on \(|z|\le\rho/m\). In the mixed cube averages the fixed phases are flat, so near equality for the reduced tensor forces a full compatible completion. The cases with every phase fixed follow by direct averaging. The exposure order and its reverse give the claimed sparse exponent for the cube, and a strict inequality at a single position removes that realization from the leading matching contribution. These results are downstream of the core localization proof.

## Suggestions for the draft

The two places where an extra line would most improve verifiability are the explicit shifted-Gaussian inequality for \(I_n\) above and an explicit statement in the sparse count that the identities of the residual positions are fixed before averaging over orders. The first makes the exact cancellation of the \(\epsilon\) powers transparent. The second makes clear why there is no second ordering factorial. Both are expository suggestions. I found the corresponding inequalities valid as written.
