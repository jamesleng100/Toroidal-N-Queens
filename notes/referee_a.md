# Independent referee report on the four-direction count

I checked [localization](../proofs/contour.md) (C), [the two structural lemmas](../proofs/structure-gradient-stability.md) (S), [the sparse sum](../proofs/fourier_sparse.md) (F), and [the expansion](../proofs/fourier_expansion.md) (E). Line references identify the reviewed proofs alongside equation numbers and section names. I used the arguments in those files directly. I also computed the first correction independently by a different finite enumeration, detailed below.

## Verdict

I find the leading argument sound, including the exponential remainder in C, for \(n\to\infty\) with \((n,6)=1\). The argument also supports
\[
 T(n)=n^3\frac{(n!)^3}{n^{2n}}e^{-3/2}
 \left(1+\frac2n+O(n^{-2})\right)
\]
and E's fixed-order expansion with periodic coefficients. I found no counterexample or necessary change to a claimed exponent, constant, or range. The points most worth making explicit before publication are the cancellation of the real and complex volume factors, the order of the small constants, and the use of ordered residual positions in E. The checks and proposed clarifications follow. This review concerns correctness of the supplied argument. It does not establish priority.

## 1. Normalization and the exact identity

**C 7–34, 168–182, F 7–19.** A labeled cell is uniform on \(n^2\) choices. Thus \(n^{-2}X\) is its probability polynomial and \(n^{-2}A_{h_0}=n^{-4}\prod_i\sum_x z_i(x)\) generates independent uniform labels. With \(\mu\) and \(\nu\) those two laws, the row law in the generating polynomial of C 172 is \(\nu+s(\mu-\nu)\). The squarefree coefficient imposes four permutation events, each indicator equal to \(p\sum_A P_A F\).

For fixed supports, integrate one row conditionally on all other rows. If it lies in the union of the supports, at least one projected factor has conditional mean zero in its own label. Under \(\nu\) this kills the entire product by column independence. The row therefore contributes \(s\mu\) in place of the signed law. If outside the union, integrating against \(\mu-\nu\) gives zero on a constant. This proves the polynomial identity by linearity even for complex \(s\), and truncating its coefficients is exactly the operation defining \(P_{h_0}\). In particular the exponent of \(s\) counts the union, without multiplicities. Under \(\mu\) either one or two active labels also give zero by the array property. The star restriction in F is justified before any absolute values are taken.

For each \(h\), the phases multiply to one on each cell by the identity \((a+b)^2+(a-b)^2=2a^2+2b^2\) and the stated linear constraints. The substitution by \(\sqrt n h_i(x)\) fixes \(X\), sends \(A_h\) to \(A_{h_0}\) using the conjugate in the inner product, and multiplies the target monomial by one by the first two power sums. Thus all the truncated coefficients are equal even if the chosen polytope lacks rotation symmetry. Distinct triples yield distinct phase orbits by S2.

Every legal set of cells has \(n!\) orderings. Consequently \(\mathcal C(X^n)=n!T(n)/n^{2n}\). Dividing the absolute error \(e^{-(4+b)n}\) by \(n^3p^4\) costs at most \(n^{-3}e^{4n}\), since \(\log(n!)\ge n\log n-n\). This leaves an exponentially small error in the normalized expansion.

## 2. The structural inputs and their uniformity

**S 5–38, C 38–65.** Each pair of forms is invertible over the ring in question. Pairing two against two in Cauchy–Schwarz gives the norm-one multilinear bound, with counting measure on the slots. For C's linear-first convention the representing vector is \(\overline{D_i}\). Conjugation and phase rotation preserve the sets of derivative outputs. Equality at \(h\) forces that representing vector to be \(h_i\) when the other slots are the indicated phases.

In S1's thinning construction the Bernoulli indices include the slot. Distinct summands at a fixed output coordinate use disjoint indices by invertibility of \((L_i,L_j)\). The expected squared norm is a sum over output coordinates, so dependencies across different output coordinates cause no extra terms. With one bounded slot the variance is at most
\[
 K^2/(n\rho^3)=\varepsilon^2/B^3.
\]
The union bound for the error and the three support sizes costs at most \(256/B^3+1/4<1\) for \(B\) large. The remaining term with three large slots has support sizes at most \(qn\) without thinning. Each approximating input has norm at most \(1/\rho\), giving output discretization error at most \(3\rho^{-2}(\varepsilon\rho^2/48)=\varepsilon/16\). Seven thinning errors and eight discretization errors fit the stated budget. The log of the number of triples for all eight terms is \(O(\rho n\log(2n/\varepsilon))\). If \(\rho\) would be too large, the unit-ball net satisfies the same bound. Replacing centers by points of the image after halving the mesh is important for the norm bound in C.

For C 50–65 the nearest-point condition tested at zero gives \((r,y)_{\mathbb R}\ge0\). This bounds the lengths of both parts by \(R\). For each derivative direction, rotate it to give the absolute value in the real pairing and approximate that rotation by the net. The error is at most \(R\alpha=\tau/2\), proving the complex inner-product bound used in (1). The same argument applies to \(h_i\). The sum of the coefficients of active normals generating \(y\) is \(2(r,y)_{\mathbb R}/\tau\le B\). Padding with the zero atom turns \(y/B\) into a convex combination. The mean of \(k\) independent atoms has expected squared error at most \(1/k\). Thus the entire image on the ball has a \(\beta\)-net of size \((1+|\mathcal E|)^k\) with \(k>B^2/\beta^2\) fixed as \(n\) grows. Neither the number of faces nor their dimensions enter this entropy bound.

**S 42–111.** Write \(\lambda\) for the tolerance in S2 and \(\eta_0=3\sqrt{2\lambda}\). The norm estimates pass to the unit phases even at zero entries. The squared distance of the two paired products is at most \(2-2|X|\). Pairwise independence bounds the cost of replacing the four inputs by phases by \(2\sqrt{2\lambda}\). This proves the claimed product error \(\eta_0\).

Each difference along a kernel kills the corresponding phase, and each desired shift of the remaining slot is achievable individually since the relevant two forms are invertible. Translation invariance yields the third-difference error \(8\eta_0\) for every triple of shifts. For \(f=\Delta_h U_i\), the fourth-moment identity and Parseval give \(\max|\widehat f|^2\ge1-32\eta_0^2\). The distance to a unit multiple of the selected character is at most \(8\eta_0\). The three errors in the cocycle relation total \(24\eta_0<\sqrt2\), forcing exact additivity by orthogonality. Removing the quadratic phase preserves the modulus of the selected derivative coefficient at frequency zero, so the second fourth-moment argument gives the claimed linear phase. The total error per slot is at most \(\sqrt{2\lambda}+8\eta_0<50\sqrt\lambda\) for positive \(\lambda\).

The combined quadratic phase is within \(33\eta_0\) of a constant in \(L^2\), so its mean has modulus at least \(1-(33\eta_0)^2/2>1/\sqrt5\) throughout the stated range. A nonzero Hessian has image of size at least five even with zero divisors, by the smallest prime divisor of \(n\). The shift average therefore excludes every nonzero quadratic part. Orthogonality excludes a remaining nonzero linear part. The same argument on one slot gives the separation between distinct phase orbits. C can take \(\kappa=\min(10^{-6},\eta^2/(2\cdot10^4))\) to ensure a strict angular bound. Two angular balls of radius \(\eta\) cannot overlap when \(2\sqrt2\,\eta<\sqrt{2-2/\sqrt5}\).

## 3. Contour and volume

**C 67–84, equation (2).** For precision, take \(P\) to be a holomorphic polynomial in the \(z\) variables. At \(W=z\), each independent circular Gaussian kills all but the first power of its variable against \(\sqrt n\,\bar z_j\). The surviving factor is \(n^{-1/2}\) per coordinate, hence \(n^{-2n}\) in total.

In the pullback of \(\bigwedge_j(dz_j\wedge dw_j)\) all \(dz\)-terms of the \(dw_j\)'s vanish upon wedging. The remaining alternating sum gives the determinant of \(\partial\bar W/\partial\bar z\). Its sign is fixed by \((i/2)dz_j\wedge d\bar z_j=dx_j\wedge dy_j\) in each complex coordinate. This checks the choice of determinant in (2).

The integrand is a closed holomorphic top form in \(2d\) complex variables. Stokes applies to its pullback on each real cell times the interval. For full detail one may use a common polyhedral subdivision of the closures, and a sequence of cutoff spheres transverse to all faces at fixed \(n\). The restrictions of the graph maps to any common facet agree, so their tangential pullbacks cancel with opposite orientations. The homotopy need not be injective. On the side at radius \(M\) the \(z\) derivatives of the graph are bounded and its interval derivative is at most \(M\). The side integral is \(O_{n,P}(M^{O_{n,P}(1)}e^{-n\epsilon M^2})\) since
\[
 \operatorname{Re}\langle z,y+s r\rangle
 =s\|z\|^2+(1-s)(z,y)_{\mathbb R}\ge\epsilon\|z\|^2 .
\]
Taking \(M\to\infty\) before varying \(n\) suffices. The same bound ensures absolute convergence of both endpoint integrals.

**C 67, 86–101, equations (3)–(4).** On a full-dimensional cell the projection map is projection onto the affine span of the corresponding face, so \(H=D_{\mathbb R}y\) is a real orthogonal projector almost everywhere. Put \(T=2^{-1/2}(I,-iI)^{\mathsf T}\) in block notation. Then
\[
 \partial_z y=T^* H T
  =\tfrac12(H_{xx}+H_{yy}+iH_{yx}-iH_{xy}).
\]
It is Hermitian with spectrum in \([0,1]\), of complex rank at most \(k=\operatorname{rank}_{\mathbb R}H\). Its conjugate has the same spectrum. In particular
\[
 0<J\le1,\qquad
 J\le\epsilon^d(1+c)^k=\epsilon^d\det_{\mathbb R}(I+cH).
\]
This also covers real tangent spaces not closed under multiplication by \(i\). The rank comparison bounds the complex determinant without a factor exponential in \(d\).

The substitution \(v=z+cy\) preserves \(r\) by positive scaling of the normal cone. It has the stated inverse, and its Jacobian on the cells is \((1+c)^k\), so no overlap factor arises. Write \(I_n\) for the left side of (4) and \(N_\beta\) for the net size above. With \(v=r+y/\epsilon\), replacing \(y\) by its net center changes the scaled squared distance by at most \(2R\beta+\beta^2/\epsilon\). Thus
\[
 I_n\le e^{n(2R\beta+\beta^2/\epsilon)} N_\beta
 \left(\frac n\pi\right)^d\epsilon^d
 \left(\frac{\pi}{n\epsilon}\right)^d.
\]
The last three factors cancel exactly since \(v\) has \(2d\) real coordinates. Take the upper limit of \(n^{-1}\log I_n\) first, then send \(\beta\) to zero. This proves the needed upper bound. The covering of \(y\) concerns the original ball, which is enough because each Gaussian is extended from its assigned part of the transformed ball to the whole space.

## 4. Separation and choices of constants

**C 105–166, equations (5)–(9).** Here is a quantitative way to handle the possible dependence of the ball radius on \(\gamma\). First fix the cutoff \(\delta>0\) small enough for F and E, put \(\eta=\delta^{2/5}\), require the disjointness condition above, and impose
\[
 H(\delta)+\delta\log3\le ((1-\delta)/3-1/5)\eta^2,
 \qquad 10\eta^3\le\delta(\log2)/4.
\]
These hold for every sufficiently small fixed \(\delta\). Take \(\kappa\) as above, then \(0<\gamma\le10^{-3}\min(\delta,\kappa,\eta^2)\). Finally let \(R=\epsilon^{-3/4}\) with \(\epsilon\) sufficiently small and \(\tau=\gamma^5/(8R^3)\). In particular \(\epsilon R=\epsilon^{1/4}\le\gamma\).

The division by \(V\) is safe even when some \(y_i=0\), because \(V\ge\gamma^4\) and the errors from (1) are bounded by \(\gamma^5\) for \(X,A_h\). When \(d_h\ge\eta\) the product of the four projection lengths is at most \(e^{-\eta^2/2}\), and \(e^{-\eta^2/2}+\gamma\le e^{-\eta^2/3}\). The entropy estimate (7) follows by the first displayed choice. For \(d_h<\eta\), divide the residuals by their corresponding \(h_i\)'s. The resulting functions have zero mean since \(1/h_i=n\bar h_i\). All terms with one or two residuals vanish by pairwise independence. The five remaining multilinear terms have total modulus at most \(5\eta^3\). The complementary binomial tail has exponent at most \(-\delta\log2+10\eta^3+5\gamma\le-\delta(\log2)/2\), including when \(\delta n\) is nonintegral.

An explicit bound strengthening (9) follows from \(\log x\le x-1\). For \(r\ge0\),
\[
 2\log(r+\gamma)-r^2\le -1+2\gamma-(r-1)^2,
 \quad
 e^{-\|y\|^2}V^2\le \exp\!\left(-4+8\gamma-\sum_i(r_i^*-1)^2\right).
\]
This gives a loss of at least \(1/4\) in the exponent before \(8\gamma\) whenever any \(r_i^*<1/2\). In the remaining case the normalized directions of \(W_i\) differ from \(u_i\) by at most \(2\|W_i-y_i\|/r_i^*\) per slot, hence at most \(4\gamma\) in the combined norm. When no close \(h\) exists and \(|X(u)|\ge1-\kappa\), the combined modulus discrepancy of the \(W_i\) directions is therefore at least \(\sqrt\kappa-4\gamma\ge\sqrt{\kappa/2}\). Applying \(\log x\le x-1\) coordinatewise gives C's \(e^{-\kappa/4}\) factor for \(|Q|^{1/n}/V\), with zeros automatic. If \(|X(u)|<1-\kappa\), the factor \(1-\kappa+\gamma\) suffices. These losses each dominate \(8\gamma\) and the possible further factor \(1+\gamma\) from \(X\).

In the close case, combine \(X^n-P_h\) with the other, far \(P_{h'}\)'s. In the far case handle \(X^n\) as just described and use (7) for every \(P_h\). The factor \(n^3\) is absorbed by reducing the fixed positive exponential gain. The inequality
\[
 \operatorname{Re}\langle z,W\rangle
 =\|y\|^2+\epsilon\|r\|^2+(1+\epsilon)(r,y)_{\mathbb R}\ge\|y\|^2+\epsilon\|r\|^2
\]
leaves exactly the Gaussian in (4) on the ball. On its complement the global bound \(J\le1\) applies. For \(\epsilon<1/64\) the maximum of \(\rho^8e^{-\epsilon\rho^2/2}\) over \(\rho\ge R\) occurs at \(R\). The tail bracket in C 163–165 is then \(48\epsilon^{-10}\exp(-1/(2\sqrt\epsilon))\), which tends to zero. Hence the choices above meet all constraints, with every net accuracy fixed independently of \(n\). The argument supplies an asymptotic for fixed cutoffs. It gives no small numerical threshold for \(n\).

## 5. Sparse estimate

**F 39–67, equations (3)–(5).** Conditioning on \(|B'|\) prescribed labels costs \(n^{|B'|}/(n)_{|B'|}\) when they are injective. Inclusion-exclusion selects at most one index per equal-symbol fiber, giving precisely the displayed sign in (3). On monomials \(n(U_{j+1}-U_j)=jU_{j+1}\) for \(U_j=n^j/(n)_j\), hence the recurrence for \(h_t\). With \(x=m/n\le1/2\), multiplying the two previous bounds by \(2x\) and \(4x\) produces the required power \(x^{\lceil(t+1)/2\rceil}\) or higher. The constants satisfy \(2\cdot6^{t-1}+4\cdot6^t\le6^{t+1}\). Each singleton requires one copy of \(z-1\), and summing the four rounded exponents gives at least \(\lceil s/2\rceil\). If every fiber is a pair, all constant terms in the expansion about \(z=1\) are one, and every higher term gains \(m/n\). This confirms (4) and (5).

**F 69–97, equations (6)–(7).** With at most two repeated active labels, \(z_i=2-R_i\) and each repeated label has an earlier witness with probability at least \(1/2\). With at least three repeated labels and at least two neighbors one can choose a witness for each of three labels with two distinct witnesses among them. Otherwise all witness sets would equal the same singleton. Three distinct witnesses give mean cost at most \(3/4\). Two witnesses of multiplicities \(2,1\) give mean cost \(2/3+1/6=5/6\). A degree-one vertex with all its labels repeated is exceptional, with \(d_i=0\). Adjacent exceptional vertices would be one of the removed full pairs. Exceptional vertices sharing a neighbor would share a label in their overlapping active sets, creating a second neighbor. Thus at most half the residual vertices are exceptional, giving the \(r/12\) gain.

The good exposure orders may depend on the assignment. This causes no loss of a factorial. For \(B<2r\), integrality and the denominator \(12\) give a good fraction at least \(1/(12(B+1))\) by Markov's inequality. For a fixed order, summing over the previously seen column subsets gives at most \(16^r n^B r^{2r-B}\) good assignments because \(r\le n\). Average over orders and divide by the minimum good fraction. This proves (7), including its use with the singleton count \(s\) fixed.

**F 99–120, equations (1)–(2).** The powers of \(n\) from choosing positions, pair assignments, residual assignments and probability normalization combine to \(n^{m+2a+2r-2m}=n^r\). The factorial \(r!\) pays for the replacement by \((r/n)^{r-B}\). If that exponent is negative the correction is at most \((m/r)^r\le e^{m/e}\), since \(B\le2r\). The resulting exponent \(r-B+\lceil s/2\rceil\) is at least \(\lceil r/12\rceil\). The polynomial number of singleton counts fits the exponential constant. The \(r>0\) terms sum to \(O(1/n)\) by the geometric and factorial bounds in F 113.

For \(r=0\) each pair has one active set \(J\) and contributes the sign \((-1)^{|J|}\). A specified crossing collision costs a factor at least \(n\) against the upper bound \(n^{2a}\), since fixing a label leaves at most \(n\) points and two prescribed common labels determine a partner. This absolute bound also works for nonidentical arrays having few compatible points. The corresponding error and the cost of replacing matchings by powers sum to \(O(1/n)\) using \(\sum_a a^2 C^a/a!<\infty\). For identical arrays, the four negative choices and one positive choice produce \(-3\) per edge. The exponential is \(\exp(-3(n-1)/(2n))\) up to the factorial tail. This proves the claimed leading constant after localization.

## 6. Higher orders

**E 25–50, equation (10).** For \(r>12q\), the estimate in F's proof *at fixed \(r\)* gives \(O_q(n^{-q-1})\) after summation. E 27 should refer specifically to F 101–113, since the displayed statement of F (1) sums over \(r\). For \(r\) bounded, any two active sets overlap in at least two columns. Equality on two shared columns determines an identical board point, so the exact pattern determines the grouping. A distinct witness group can account for only one column of an exposed group. Taking one witness per shared column therefore gives a uniform rank in the random order, yielding exactly the list \(2,3/2,1,3/4,3/5\) as upper bounds. For multiplicity one the smallest gain is \(1/4\) at three shared columns. For multiplicity two, zero shared columns requires at least one singleton since full pairs were removed, so the gain is at least \(1/2\). Higher multiplicities give \(g_i-2\ge g_i/4\). The minimum \(D\) is at most the mean. This proves (10). The integer exponent \(r-D+\lceil s/2\rceil\) is at least \(q+1\) when \(r>4q\), with polynomial factors in \(m\) summable against \(C_q^m/a!\).

**E 52–64, equation (11).** To avoid a potential ordering ambiguity, take the residual positions in increasing order. For each ordered pattern there are \(\binom nr\) choices for those positions and \((n-r)_{2a}/\prod_J(2^{a_J}a_J!)\) allocations of the typed unordered pairs. No further symmetry factor belongs to the residual partitions. Each isolated full pair shares one point since its two active sets coincide and have at least three slots. Pair points are uniform before imposing the exact avoidance conditions. Their factor \(n^{2a}n^{-2m}\) combines with \((n)_m\) to give \((n)_m n^{-m}n^{-r}\). This recovers all powers, signs, and factorials in (11).

**E 66–92.** I checked the three expansions and the error upon multiplying them.

* For \((n)_m/n^m\), the difference in the order-\(b\) elementary symmetric polynomial as \(m\) increases by one is \(m\) times the previous-order polynomial. This gives degree at most \(2b\). Bonferroni bounds the omitted terms by the next elementary symmetric polynomial evaluated on \(i/n\).
* For the four \(U\) factors the total moment order is at least \(s+\sum_j\ell_j\). A moment of order \(h\) has no terms before \(n^{-\lceil h/2\rceil}\). Thus the degree in \(\mathbf a\) at order \(b\) is at most \(2b-s\). Terms with total moment order greater than \(2B\) gain at least \((m/n)^{B+1}\) by F's moment bound. The absolute coefficient sum before this gain is at most \(C^m\). All retained moments have bounded order and rational Taylor expansions near \(1/n=0\).
* For \(n^{-D}N\), condition on the residual assignment and expose a tree in each connected component of pair points. A component with \(k\ge2\) vertices costs \(n^{-(k-1)}\), and a singleton with a residual anchor costs \(n^{-1}\). Thus a given forbidden event set on \(v\) pair points has probability at most \(n^{-\lceil v/2\rceil}\) even after summing at most \(n^D\) residual choices and normalizing. Bonferroni through \(4\binom{2B}2+8Br\) levels includes every event set on at most \(2B\) points. Every discarded set in those levels and every set in the next level gains \(n^{-B-1}\). Their count is polynomial in \(m\) for fixed \(B,q\).

For a retained event set, the exact residual inequalities can be expanded by inclusion-exclusion. All equations are homogeneous over \(\mathbb Z/n\mathbb Z\). A Smith reduction by integer unimodular row and column operations gives the claimed \(n^{l-k}\prod_i\gcd(n,d_i)\). The probability bound applies **after** recombining the residual inequalities. On any residue class with admissible \(n\) the resulting finite Laurent polynomial must start at order \(\lceil v/2\rceil\) or higher. Choosing the incident vertices by type gives degree at most \(v\) in \(\mathbf a\). These facts prove the third coefficient bound.

The factor \(n^{D-r}\) costs at most \(n^r\), so \(B=q+2r+2\) is sufficient. All polynomial factors in \(m\) fit \(C_q^m\) before summation against the typed factorials. Extending the sums in \(\mathbf a\) is valid for fixed \(\delta>0\) since the factorial tail then beats every fixed power of \(n^{-1}\). At order \(d\), the degree bound in \(t\) is
\[
 r+4(d-r+D)-2s=4d-3r+4D-2s\le4d .
\]
Also \(v\le2b_3\le2(d-r+D)-s\), giving \(r+2v\le4d\). Each matrix has at most \(8d\) columns and rows of norm at most two. A nonzero maximal-rank minor is divisible by every nonzero Smith factor, proving the \(2^{8d}\) bound via Hadamard's inequality. These estimates support all fixed orders without a convergence claim for a series in \(d\).

## 7. Independent calculation of the first correction

**E 94–113, equation (12).** I checked the small probabilities by direct clique counting and interpolation. The following argument justifies using seven small admissible sizes for all admissible \(n\), avoiding reliance on a particular choice of modular pivots.

For \(1\le k\le4\), expand the indicator that all directions are injective by inclusion-exclusion of equalities. Encode each selected equality by an edge colored with its form among \(x,y,x+y,x-y\). Parallel edges with different colors identify their two points by pair invertibility. Contract the points and remove loops and duplicate equations. At an isolated vertex there are \(n^2\) choices. At degree one there are \(n\). At degree two with different colors there is exactly one. For two edges of the same color at a degree-two vertex impose equality in that color between its neighbors and take \(n\) choices. These steps show each system has a pure power of \(n\) solutions unless a simple \(K_4\) remains.

If two incident colors in \(K_4\) coincide, use transitivity to replace one edge by an edge of that color between the two neighbors. This introduces a duplicate or an identification and returns to the preceding reductions. In a proper coloring, each repeated color occurs on an opposite pair of edges. There are at least two such pairs because there are six edges and at most four colors. Use the forms \(A,B\) of these pairs as coordinates. The four points form a possibly degenerate rectangle in these coordinates. After taking out an arbitrary translation, write its two side parameters as \(a,b\). The remaining equations on the opposite edges reduce to
\[
 a+cb=0,\qquad a-db=0
\]
since each remaining form has both coefficients units in the \(A,B\) basis. If their colors coincide, \(c=d\) and \(2c\) is a unit. For distinct colors the following table lists \(c+d\) for each basis. Reversing a basis replaces both ratios by their reciprocals, which preserves the zero or unit alternative.

| \(A\) | \(B\) | \(c+d\) |
| --- | --- | --- |
| \(x\) | \(y\) | \(0\) |
| \(x\) | \(x+y\) | \(-3/2\) |
| \(x\) | \(x-y\) | \(-3/2\) |
| \(y\) | \(x+y\) | \(-3/2\) |
| \(y\) | \(x-y\) | \(3/2\) |
| \(x+y\) | \(x-y\) | \(0\) |

Hence the last two equations allow either \(n\) choices or one, uniformly for \((n,6)=1\). Every system is translation invariant and contains all constant point tuples. It therefore has \(n^j\) solutions with \(2\le j\le 2k\) for a fixed \(j\) independent of \(n\). Thus \(H_k\) for \(1\le k\le4\) is a polynomial in \(1/n\) of degree at most \(2k-2\).

Fix the first point at the origin. Form the set \(V\) of points whose four labels are nonzero, and let \(N(v)\) consist of points of \(V\) differing from \(v\) in every label. The three counts are \(|V|\), \(\sum_v|N(v)|\), and \(\sum_v\sum_{w\in N(v)}|N(v)\cap N(w)|\). I used bit sets for these neighborhood intersections. The first seven rows suffice for interpolation and the last two check composite moduli.

| \(n\) | \(n^2H_2\) | \(n^4H_3\) | \(n^6H_4\) |
| ---: | ---: | ---: | ---: |
| 5 | 8 | 24 | 48 |
| 7 | 24 | 264 | 1200 |
| 11 | 80 | 4080 | 126720 |
| 13 | 120 | 9960 | 554064 |
| 17 | 224 | 38304 | 4914240 |
| 19 | 288 | 65376 | 11539296 |
| 23 | 440 | 159720 | 47405424 |
| 25 | 528 | 233904 | 86289888 |
| 35 | 1088 | 1047744 | 889797408 |

Exact interpolation gives all three polynomials in E 106–108. For a prescribed \(k\)-set of positions, summing over supports contained in it amounts to conditional expectation of \(F\) in each column, whose product averages to \((n^k/(n)_k)^4 H_k\). Boolean inversion gives E (12). Expanding it for \(m=0,\ldots,4\), I get constant coefficients \(1,0,-3/2,0,9/8\) and coefficients of \(1/n\) equal to \(0,0,-5/2,8,1/4\). Multiplication by \(e^{3t^2/2}\) through degree four yields
\[
 P_1(t)=-\tfrac52t^2+8t^3-\tfrac72t^4.
\]
The unit-circle error permits coefficient extraction and periodicity extends the result to every admissible residue class. This independently confirms \(P_1(1)=2\).

## 8. Additional group extension

**S 121–162.** I also checked the finite abelian variant. The cocycle gives a homomorphism into the dual group. Commuting two differences bounds the discrepancy of \(B(h,k)\) and \(B(k,h)\) by \(32\eta_0<\sqrt2\) uniformly. Their ratio as a function of \(k\) is a character, so orthogonality forces symmetry. The derivative of \(q_B(x)=B(x,x/2)\) in direction \(h\) is \(q_B(h)B(x,h)\). This removes precisely the selected frequency. The combined polarization on \(G^2\) has trivial off-diagonal part only when \(B_3=B_4\), and the two axes then force \(B_1=B_2=B_3^{-2}\). The same shift average as in S2 excludes nontrivial polarization. Doubling gives \((\prod_x q_B(x))^3=1\) and its \(n\)-th power is one, so the target monomial is fixed. The independent upper-triangular generator values count the claimed \(\prod_{i\le j}\gcd(d_i,d_j)\) symmetric bicharacters. The total log multiplicity is \(o(n)\) uniformly and the sparse leading estimate uses only the array property. This verifies the stated leading asymptotic in that extension.
