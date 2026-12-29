# Independent referee notes on polynomial tests and lifting

I audited the 04:56 UTC versions of [primebias.tex](../paper/primebias.tex) and [directions.tex](../paper/directions.tex), 29 December 2026. Equation labels and local line numbers refer to those versions. I found no fatal gap in the stated results. My checks below include some suggestions for clarification. The later sections develop additional arguments and a counterexample beyond the stated range. I have not independently refereed the extra results in those sections.

## What is being compared

Write \(H=G^n\), \(S\) for permutations of the group \(G\) of size \(n\), \(F=1_S/\Pr_H(S)\), \(L_s=\sum_{|A|\le s}\Pi_A F\). A normalized phase \(\theta\) has \(\theta(0)=1\). Write \(\mathcal P_j(G)\) for the normalized degree \(\le j\) phases and
\[
 A_\theta(x)=\frac{\prod_i\theta(x_i)}{\prod_{z\in G}\theta(z)},\qquad
 D_j=\sum_{\theta\in\mathcal P_j(G)} A_\theta.
\]
Thus \(D_j\) is real, nonnegative and constant of size \(|\mathcal P_j(G)|\) on the moment set. In particular \(D_1=n1_{\sum x_i=\sigma}\) with \(\sigma=\sum_{z\in G}z\). All Fourier transforms use normalized averages and conjugate characters. I use additive notation for the dual groups.

The main assertions in primebias.tex require \(\min_{p\mid n}p\ge n^\epsilon\). This includes prime powers of bounded exponent as the prime tends to infinity. The logarithmic bound in the linear lemma concerns the weaker hypothesis that the Fourier support lies inside a subgroup of cardinality at most \(n^m\). Its lower example is appropriate for that hypothesis. It does not establish an obstruction of that size for a bounded number of linear phases. In fact the latter has a different sharp worst case, proved below.

## Checks on the dependencies in directions.tex

### Contour and mixed slots

I used the following checks on the contour argument because only the mixed version with the prescribed product constants correctly reduces the norm of the residual.

* With inner product \(n^{-1}z\cdot\overline w\) the Gaussian covariance in the coefficient extraction is one per scalar complex coordinate. For the real Hessian in gradient coordinates the usual Euclidean matrix of second derivatives must be multiplied by \(n\). The displayed trace bound has exactly that normalization. The pullback of \(\bigwedge dz_i\wedge dw_i\) retains the determinant of \(\partial\bar W/\partial\bar z\), up to the displayed scalar orientation. The compression by \(T=(I,-\mathrm i I)^{\mathsf T}/\sqrt2\) yields the Wirtinger derivative or its conjugate, with the same real positive determinant. There is no square of the determinant. The homotopy stays in Gaussian decay by the convexity and evenness of the smoothed potential. Stokes may be applied at each fixed dimension before any estimates uniform in \(n\).
* For \(p=2k\) the derivative representers are bounded in normalized \(L^2\), by Jensen for the conditional mean and Hölder with exponents \(k-1\). Truncation in \(L^{2(k-1)}\) is uniform. The two conditionally sampled cells used to bound the variance of the sparse estimator agree in another column with probability \(\le(k-1)/n\). Bernoulli second moments contribute at most \(q^{-(k-1)}\). The choice \(q=n^{-1/(2(k-1))}\) gives \(O_{k,M}(n^{-1/2})\) mean square error. Rounding the retained entries costs \(o(1)\) in the product and \(o(n)\) bits at the stated mesh.
* The active normal representation for \(s\) only needs the finite polyhedron at the specified radius. Infeasibility of a conical representation would give a separation vector preserving all active inequalities for a sufficiently short step and improving the objective. Each active inner product is \(\tau/2\), so the mass of coefficients is at most \(4R^p/\tau\). Averaging independently sampled normals gives nets of size \(\exp(o(n))\) at every fixed accuracy. Even if the original polyhedron is unbounded the minimizing \(r\) remains bounded on fixed balls by the displayed \(L^p\) inequality.
* Convolution of the upper bounds for symmetric second differences is valid using the minimizing \(y\) at the center only, with all limits at fixed \(n\). Smoothing at radius depending on \(n\) gives the required uniform \(1/n\) accuracy on the specified compact set. The compressed positive matrix with \(\lambda H_F\) removed has determinant at most \(\varepsilon^{kn}\det_{\mathbb R}(I+H_\sigma/\varepsilon)\), by eigenvalue comparison and the lower bound one on the unused real eigenvalues after rescaling. Inserting \(\lambda H_F\) costs at most \(\exp(\lambda\operatorname{tr}H_F/\varepsilon)\). Maximizing \(p\lambda t^{p-2}/\varepsilon-\lambda t^p/2\) gives \(O_p(\lambda\varepsilon^{-p/2})\). These quantities have the claimed scale for \(\lambda=\varepsilon^p\).
* The real change of variables \(v=z+s_\sigma/\varepsilon\) has the full real Jacobian above and is globally invertible by strong convexity. The sum over translated Gaussians has logarithm at most \(o(n)+n(2k^{1/2-1/p}R\beta+\beta^2/\varepsilon)\). One takes the upper limit first with \(\beta\) fixed. On the exterior, \(\lambda R^p=\varepsilon R_2^2=\varepsilon^{-1/2}\) dominates fixed multiples of \(\log(1/\varepsilon)\) from the other factors.
* For each compatible tuple the first two orders in the orthogonal deviations vanish by pair independence after division by the compatible phases. The total interpolation exponent for \(l>4\) deviations is \((4p-2l)/(p-2)\ge3\). The interior gain uses both \(\eta^3=o(\delta)\) and \(\delta\log(1/\delta)=o(\eta^2)\). They hold for \(\eta=\delta^{2/5}\). The budget works in the order fixed in the proof, with the radial correction \(\exp(pk\gamma n)\) and the Hessian term \(\exp(O_k(\varepsilon^{p/2})n)\).
* In the mixed proof with just one variable slot, one may take the net for that slot from the **full** derivative family in the earlier proof, to keep arbitrary rotations. This dispenses with any implicit rotational invariance of a singleton restricted family. Orthogonal deviations in the fixed slots are zero. The \(a=0\) case follows by the phase gap. For \(a>0\) the multiplier \(Y\) has normalized growth at most \((4^k(R/\gamma)^a)^l\) inside. The choice of \(\alpha\) after the contour constants and of \(\lambda_0\) after \(\alpha\) absorbs both this growth and the number of choices. Mixed inclusion-exclusion imposes exactly \(|A_i|>s\) in a difference slot, since completions sum to the same global phase factor in every mixed term. The rotation of each variable slot contributes \(\overline{\prod_g\phi_i(g)}\), as is seen by substituting \(z_i\phi_i\) into the squarefree coefficient. These signs agree with the prescribed slots.

### Rigidity and cube normalization

The quantitative rigidity proof gives an \(L^2\) conclusion for **uniformly** small highest differences. In this application every increment is prescribed as the image of a shift along a kernel of another form. Pair surjectivity supplies all such shifts independently. No conversion of a single high average into pointwise control of increments is assumed.

Normalizing a derivative at zero gives \(U_{a+b}(x)=U_a(x+b)U_b(x)/U_a(b)\) for a genuine phase. The induction produces the same equality for the approximants because a normalized nonconstant polynomial phase stays a fixed \(L^2\) distance from every scalar. Then the relation \(D_bD_a=U_a(b)^{-1}D_{a+b}\) makes conjugation an ordinary representation. The averaged rank-one projection is invariant and has one eigenvalue at least \(1-O_d(\lambda)\), the rest totaling \(O_d(\lambda)\). Projecting its top eigenvalue equation orthogonally to the original line gives \(O_d(\lambda)\) distance in norm. Transitivity and unit \(L^2\) norm make the resulting vector unimodular. The count bound follows by specifying normalized derivatives for at most \(\log_2 n\) generators and then one character.

On the \(D\)-cube, Möbius inversion for \(\psi_S=\prod_{\omega\supseteq S}\phi_\omega\) gives a product of differences indexed by \(S\). Setting increments outside \(S\) to zero identifies each constraint successively. The empty constraint is one. For \(|S|=1\) the phase is constant and normalized. Every other \(\psi_S\) is an independent choice of degree at most \(|S|-1\). Taking all increments zero and multiplying over base labels checks the product constant. This yields the claimed
\[
 N_D=\prod_{j=2}^D|\mathcal P_{j-1}(G)|^{\binom Dj}.
\]
The cyclic difference-at-step-one recurrence counts exactly \(n\) integrations per normalized derivative, including for small primes. It gives \(n^{1+(D-2)2^{D-1}}\).


### Sparse cube terms and an alternative proof for growing cutoffs

I checked the rank argument for the stated first correction and residual. There is a way to use a single order simultaneously for all Sylow subgroups, including when the support cutoff grows. Here is a direct proof.

Put \(\rho_0(J)=1+\lceil\log_2 |J|\rceil\) for nonempty \(J\subseteq\{0,1\}^D\), with \(\rho_0(\varnothing)=0\). The augmented matrix of \(J\) has a minor of order \(\rho_0(J)\), including the constant column, of determinant \(\pm1\). Induct on dimension. Split along a varying coordinate, use the larger side projected onto the remaining coordinates, and augment the chosen minor by the split coordinate and one row from the opposite side. Subtract a multiple of the constant column from the new column to compute the determinant. If the larger side gave more than the required number of rows, the induction can choose any smaller positive order with the same property. The one-point case is immediate. Thus in a new row required to hit earlier active values in the columns \(P\), the probability is at most \((m/n)^{\rho_0(P)}\). In dimension three increase \(\rho_0\) from three to four on four-sets of binary rank four. The required unit minor follows by the determinant check below. Denote the resulting bound by \(R\), with \(R=\rho_0\) at other dimensions.

Let \(\alpha=(D-1)/2^D\), \(\beta=(D+1)/2^D\). Then \(R(J)\ge\beta|J|\) always, \(R(J)=|J|\) for sizes at most three and \(R(J)\ge2+\alpha|J|\) for sizes at least four. These follow by checking the right endpoints \(2^j\) of the power-of-two intervals. In an active row with \(b=|J|\ge4\) let \(P,Q\) be its earlier and later repeat sets, \(e=|P\cap Q|\), \(d=b-|P\cup Q|\). We have
\[
 R(P)+R(Q)+d\ge 2+\alpha b+\beta e.
\]
If the larger set has at least four elements, apply the bound with 2 to that set and \(\beta\) to the other. The slack is at least \((1-\alpha)d+(\beta-\alpha)(\min(|P|,|Q|)-e)\). If both sizes are at most three, the left side is \(b+e\), strictly larger than the displayed right side since \(\alpha\le1/4\), \(\beta\le3/4\). Thus a singleton forces strictness. Two nonempty sides force strictness relative to \(2+\alpha b\), even when they overlap. In the manuscript's submodularity proof one can explicitly mention that when \(e_*>0\) and every support has size \(2r\), the \(e_*\) term already forces strictness. For instance \(P=Q=J\) can give equality in submodularity itself.

Take the better order out of an order and its reverse, or count all good orders, at least half. Let \(S=\sum_iR(P_i)\), \(a_0=\sum_\omega\lceil s_\omega/2\rceil\) where \(s_\omega\) counts singleton fibers. The row inequality yields exactly the lower bound in equation dstrict, using the parity count there. In particular \(S+a_0-m\ge M=(D-1)(\lfloor s/2\rfloor+1)\) if every support exceeds \(s\). Also \(R(P)+R(Q)+d\ge3\), so \(S+a_0-m\ge\lceil m/2\rceil\) in the better order. These hold in the **same** order. For each fixed order one needs only the \(P_i\), the supports, and the integer \(a_0\). Their number is \(C_D^m\) after the positions are chosen. There is no need to prescribe the identities of the witnesses or to sum over set partitions. Multiply the exposure probability above by the bound \(C_D^m(m/n)^{a_0}\) for the absolute product of the projections and \(\binom nm\le(en/m)^m\). Averaging orders now gives
\[
 \sum_{\substack{|\cup A_\omega|=m\\ |A_\omega|>s\ \forall\omega}} |B(\mathbf A)|
 \le C_D^m(m/n)^{\max(\lceil m/2\rceil,M)}\qquad(1\le m\le\delta n).
\]
The restriction \(b\ge4\) is legitimate since any three distinct cube labels are independent by the same minor argument. Conditional expectation over a row used in one to three columns is zero by separate centering.

For small enough \(\delta\) and \(s=o(n)\), sum first over \(m\le2M\), then bound the tail by a geometric series from \(2M\) using the ratio of \(C_D^m(m/n)^{m/2}\). This gives the useful quantitative extension
\[
 \|F-D_{D-1}L_s\|_{U^D}^{2^D}
 \le N_D\left(\frac{C_D(s+1)}{n}\right)^M+O_D(e^{-c_D n}).
\]
The dependence of \(D_{D-1}\) on degree here follows primebias.tex. For fixed \(s\) this proof also excludes every non-pair pattern at the leading exponent. Choose an order putting two distinct witnesses on opposite sides of a row when applicable. In the fixed-pattern proof one can afford to prescribe all equalities and use this specific order and its reverse. If equality persists, every row has exactly one partner and all active labels repeat with that partner. The allowed active sets are full cubes or, only for \(D=3\), binary planes.

For the first correction at \(m=2\), four augmented rows of binary rank four have an odd minor on the constant column and three ordinary columns. Flips and subtraction reduce to a \(3\)-by-\(3\) zero-one determinant, of absolute value at most two. Thus the odd minor is a unit. For binary rank three and rational rank four all four-row minors are even. Some minor including the constant column is nonzero, hence of absolute value two. This suffices for the fourth Smith factor, even without bounding the minors omitting the constant column. Three rows have a unit minor. The matching probability in this case is \(n^{-3}/|2G|\). In the rational rank-three case unit projection of three rows determines the fourth. An affine function on the square taking binary values at the four vertices is constant, a coordinate or its complement. This gives exactly the disjoint flip description. Five or more hits cost at most \(n^{-4}\). Lower numbers of hits plus factors \(1/(n-1)\) for the mismatches give the displayed error after choosing the two rows.

For \(D=3\), of the fourteen binary planes the exceptional two are exactly the parity pair. Opposite planes must occur with equal multiplicities by Walsh orthogonality. The \(j,j\) multiplicities give \(w^{2j}/(4^j(j!)^2)\), counting ordered choices of pairs first and then dividing by \(2^{2j}(2j)!\). The contribution of full cubes is the exponential with linear coefficient \(1/2\). At \(D=2\), as a normalization check, \(N_2=n\) and the leading correction to the fourth power is \(1/2\). For \(s=0\) this agrees with the leading residual after removing \(D_1\).

### From cubes to polynomial correlations

The sum of absolute Fourier coefficients of \(L_s\) is at most \((s+1)n^s\). The signed cycle expansion of the conditional injectivity density costs \(n^m m!/(n)_m\) at one support of size \(m\), since each equality indicator is a subgroup with Fourier norm one. Centering deletes frequencies. The correlation argument at order \(d+1\) therefore gives the stated ambient bound. For any \(j\)-linear phase, its average is the probability of a trivial character in the last variable. Restricting any one argument to a subgroup can only increase the average. Taking independent arguments and then restricting to diagonals proves the bias product inequality, also for quotients by conjugation. For a nontrivial \(j\)-linear phase, at each of the first \(j-1\) choices the conditional probability of retaining a nontrivial form is at least \(1/2\). This proves the repeated-site gap \((1-2^{1-j})^n\). It proves uniqueness only for the top derivative, as claimed. The field input in the lifting and regularization steps is consistent with [Cohen and Moshkovitz, Theorem 1](https://arxiv.org/pdf/2102.10509#page=3). In particular the field threshold there is allowed to depend on the bound for analytic rank.

The growing-cutoff bound above gives a variant on **every** finite abelian group. If \(d\ge2\), \(a\) is fixed, and \(|\mathbb E_S\varphi|\ge n^{-a}\), one can choose
\(s=O_d(1+a+(\log n)^{d-1})\) and obtain an ambient correlation at least
\[
 \frac{n^{-a-s}}{2(s+1)|\mathcal P_d(G)|}
\]
with a degree-\(d\) diagonal modulation and a character of support \(\le s\) with trivial product. Indeed \(\log N_{d+1}=O_d((1+\log n)^d)\), so a sufficiently large constant in the choice of \(s\) suffices after taking the \(2^{d+1}\)-st root. Only characters with trivial product occur in \(L_s\) by simultaneous translation invariance. The logarithm of the reciprocal of the displayed correlation is \(o(n)\), so top derivative uniqueness still applies.


## Linear lemma, logarithmic factor and an additional distinction

The \(U^2\) residual in directions.tex at \(K=2r-2\) is \(O_r(n^{(1-r)/4})\) uniformly over \(G\). Since \(D_1L_K\) has zero Fourier coefficients outside distance \(K\) of the diagonal, summing over \(n^m\) characters there costs \(O(n^{m-B})\) for \(r>4B+1\). For \(n>2K\) the remaining cosets have at most one representative of support \(\le K\). The sign of the diagonal grouping can also be checked in even order. In additive notation,
\[
 \widehat{gD_1}(\eta)=\sum_{\chi\in\widehat G}\chi(\sigma)\widehat g(\eta+\operatorname{diag}\chi),\qquad
 \mathbb E_S(\eta+\operatorname{diag}\chi)=\chi(\sigma)\mathbb E_S\eta.
\]
Here the second expression evaluates the character on a permutation. The expectation of \(\eta\) on \(S\) is real by inversion of the group labels. The conditional density on the exact support is \(u_t=n^t/(n)_t\) times injectivity. Its partition expansion has coefficient \(w(\pi)n^{-r(\pi)}\) after factoring out \(u_t\). The block equations force zero total frequency and exclude singleton blocks. This proves the formula linsupport and the matching truncation by \(L_{2l}\).

Write \(U=V+\operatorname{diag}(\widehat G)\). Since \(|U|\le n^{m+1}\), the union \(Z\) of the supports of the elements of \(U\) of weight at most \(K\) has size \(O_{m,K}(\log n)\) by adding generators one at a time. The large-prime hypothesis gives a constant bound instead. A subgroup \(W\) supported on a proper subset meets the diagonal trivially. Thus \(\mathbb E_{W^\perp}D_1=1\), and the sum of \(\widehat{gD_1}\) over a coset of \(W\) has modulus at most one. Inclusion-exclusion gives \(2^t\) for the sum restricted to exact support. This suffices to discard \(t>2\lfloor a\rfloor\) even with \((\log n)^K\) choices.

For the inverse conclusion, the weighted count of relevant frequencies is bounded. In line 75 it would be clearer to write explicitly that the count only concerns \(T\subseteq Z\), since the trivial subgroup \(W_{T,\pi}\) exists even when those positions never occur. The subgroups smaller than \(n^{r(\pi)-1/2}\) have total normalized size \(O(n^{-1/2}(\log n)^K)\). For the rest each coordinate in \(T\) has projection of size at least \(\sqrt n\) since fixing its value leaves at most \(n^{r(\pi)-1}\) possibilities by solving the block equations. Greedy adjunction at new coordinates gives at most \(2(m+1)\) steps. Thus summing the normalized sizes over these groups and the empty support costs \(O_{m,K}(1)\). Keeping the maximum individual coefficient gives the claimed lower bound.

For the logarithmic upper bound, the threshold \((\log n)^{1/2}\) limits the selected subgroups to \(2(m+1)M_n\) and their union \(Z_0\) to \(O_{m,K}(M_n)\) sites. Fix the actual sites \(S_0\) inside \(Z_0\), the partition pattern with the remaining positions sorted, and the inclusion-exclusion subset of \(S_0\). Setting all the prescribed external frequencies to zero yields the same kernel \(W\) independently of the actual set \(R\) of outside sites. The ambient membership condition is in the same \(U\) throughout. For the probability measure \(D_1\) on \(W^\perp\) relative to its uniform measure, a character is orthogonal to another unless their difference belongs to \(W+\operatorname{diag}(\widehat G)\). Outside \(Z\) this would force the diagonal character zero and outside \(Z_0\) the two prescriptions equal. Exact support on \(R\) prevents repetitions. Consequently Bessel applies simultaneously to every such outside prescription. The count of prescriptions is \(O_{m,K}((\log n)^{3u/2})\) for \(u=|R|\). The square root is \(O_{m,K}(M_n^u)\), and the choices of \(S_0\) bring the total to \(O_{m,K}(M_n^t)\). The two initial omitted sizes \(2l+1,2l+2\) both have \(r(\pi)\ge l+1\), and larger fixed sizes save a power of \(n\) absorbing the remaining logarithms.

For the lower example take \(n=5^h\) and \(b=\lfloor M_n/4\rfloor\). Then \(c\mid n\) for sufficiently large \(h\) since \(b^2\le c\le 5b^2\) and \(c\) is a power of five. We have \(b\log c\le(1/2+o(1))\log n\), and the union bound gives \(\mathbb E_Hg\ge1-\binom b2/c>1/2\). The equality \(\mathbb E_H gD_1L_{2l}=\mathbb E_H gL_{2l}\) uses \(b+2l<n\) individually on each term. In line 87 I would write “at every point where \(g(x)=1\)” for clarity. There the conditional density on any subset of \(j\) of the first sites is \(u_j\), and the projection of \(F\) at \(t\) such sites is \(\Delta^t u_0\). The series for \(u_j\) counts weakly increasing larger ends of the ordered pairs. Binomial inversion retains precisely the lists using all \(t\) labels, because the relative order of the labels is preserved by restriction. Hence each omitted term is nonnegative. At \(t=2l+2\), lists of \(l+1\) pairs covering all labels are exactly perfect matchings, each with one order of increasing larger ends. Their contribution times \(\binom b{2l+2}\mathbb E_H g\) has the asserted scale.

### A sharper logarithmic law for functions of a fixed number of characters

For a bounded function of \(m\) linear phases, the upper bound in the general linear lemma improves to
\[
 O_{l,m}\!\left((\omega(n)/n)^{l+1}\right),
\]
where \(\omega(n)\) counts the distinct prime divisors of \(n>1\). The order is attained on a sequence with \(\omega(n)\asymp M_n\) even for \(m=1\).

Indeed \(V\) is generated by \(m\) elements. The subgroup \(A\) generated by the elements of \(U\) of weight at most \(K\) injects into \(U/\operatorname{diag}(\widehat G)\) since \(Z\) is proper. The latter is a quotient of \(V\). Hence each Sylow subgroup \(A_p\) can be generated by at most \(m\) elements. For example its subgroup killed by \(p\) has dimension at most \(m\), which equals \(\dim A_p/pA_p\). The \(p\)-primary components of the original sparse generators still have support at most \(K\) and span \(A_p\), so one can choose at most \(m\) of them spanning modulo \(p\). They generate \(A_p\) by iterating the congruence modulo \(p\). Thus the support \(Z_p\) of \(A_p\) has size at most \(Km\).

For any exact-support \(\eta\) satisfying the block equations, in each block join positions sharing a nonzero \(p\)-primary component for some prime \(p\), labeling the edge by one such prime. Every vertex has a neighbor by the block equation. A spanning forest in each block covers every vertex and uses at most \(|B|-1\) edges in block \(B\). There are boundedly many choices of the forests on the \(t\) abstract positions. Each of the at most \(r(\pi)\) edges has \(\omega(n)\) choices of prime and \((Km)^2\) of its ordered pair of sites. Thus at most \(O_{m,K}(\omega(n)^{r(\pi)})\) choices of supports occur for each pattern. Apply the \(2^t\) bound and sum.

For the lower bound, let \(n=\prod_{i=1}^h p_i\) for distinct primes between \(h^2\) and \(h^4\), with \(G\) cyclic. Such a selection is possible for large \(h\), for example by \(\binom{2k}k\ge4^k/(2k+1)\) and the bound \(p^{v_p(\binom{2k}k)}\le2k\) from Legendre's formula. Thus \(\pi(2k)\gg k/\log k\), enough here. We have \(M_n\asymp h\). Let \(g\) require that each pair \((x_{2i-1},x_{2i})\) differ modulo \(p_i\). It is a function of the single character \(\prod_i e_{p_i}(x_{2i-1}-x_{2i})\) by coprimality. Here \(e_q(z)=\exp(2\pi\mathrm i z/q)\). Its ambient mean is \(\prod_i(1-1/p_i)=1-o(1)\).

The frequencies with exact support on a union of \(j\) pairs have coefficients summing to \((-1)^j\mathbb E_Hg\). Indeed the one-pair factor has constant coefficient \(1-1/p_i\) and coefficient \(-1/p_i\) on every nonzero difference character modulo \(p_i\). Different primes force each whole pair into one block of any contributing partition. Thus the leading partition on these sites has \(j\) two-blocks with weight \((-1)^j\), and the mergers save at least \(1/n\) for fixed \(j\). Diagonal translates do not alter the small-support calculation since \(2h+K<n\). For \(j=l+1\), the first omitted layer contributes
\[
 \binom h{l+1}\mathbb E_Hg\ n^{-l-1}(1+O_l(1/n)).
\]
The remaining tail is \(O_l((h/n)^{l+2})\) by the upper bound just proved at \(l+1\). The elementary inequality \(n\ge(\omega(n)+1)!\) gives \(\omega(n)=O(M_n)\) for all large \(n\). This resolves the distinction between bounded generator count and polynomial subgroup size for linear observations.


## Prime powers and the nonlinear reduction

### Integration, restriction and heights

The additive top derivative \(B\) of order \(j\) is symmetric and additive in each argument. On a list of summands from different primes its values vanish in \(\mathbb R/\mathbb Z\), since they are killed by coprime powers. For arguments on summands of a single prime \(p\), write its values as \(b_{p,\alpha}/p^{h_\alpha}\) modulo one, using one fixed ordering for each multiplicity vector \(\alpha\). The additive \(b_{p,\alpha}\) is multilinear over \(\mathbb Z/p^{h_\alpha}\) on the reduced vectors, by cyclicity on each scalar coordinate. The precise reconstruction formula for the term indexed by \(\alpha\) is
\[
 P_{p,\alpha}(x)=\frac{b_{p,\alpha}
 (x_{p1},\ldots,x_{p1},x_{p2},\ldots)}{\prod_i\alpha_i!}
 \pmod {p^{h_\alpha}},
\]
with \(\alpha_i\) copies in the arguments, followed by the phase \(e_{p^{h_\alpha}}\). Its \(j\)-th derivative on the same ordered summands is the specified restriction, since each of the \(\prod_i\alpha_i!\) assignments of differences to matching copies survives. The full derivative agrees by multilinearity over the direct sum. Equivalently one sums over **ordered** lists before dividing by \(j!\) as in line 102. I would make that ordering explicit. If one grouped a single representative of \(\alpha=(1,1)\) and still divided by \(2!\), one would recover half the desired mixed coefficient. The subsequent line 141 uses exactly the correct grouped divisor.

Iterating after division by these phases gives the asserted normal form, including on groups whose summands at the same prime have different exponents. On a single site the coefficient of each highest-degree monomial can be isolated by coordinate differences, with multiplier \(\prod_i\alpha_i!\) invertible. Induction then proves independence. For a permutation, the moment indexed by \(p,\alpha\) is unchanged under rescaling an occurring summand by a unit with \(\alpha_i\)-th power different from one modulo \(p\). The multiplier minus one is a unit modulo all the powers in question. This proves exact vanishing. The bound \(\sum_{p,i}e_{pi}\le1/\epsilon\) follows by taking logarithms of the order, so the number of types is bounded and \(|\mathcal P_d(G)|\) has the claimed polynomial bound.

### Regularization

The parameter \(b\) in polartop can be fixed first. From the polynomial bound for \(N_{j+1}\), taking \(r=O_{d,\epsilon}(1+b)\) in dKs gives error \(o(n^{-b})\) after the norm root. The \(L_{2r-2}\) cost and the protected modulation count only reduce the correlation to \(n^{-O_{d,\epsilon}(1+b)}\). Cauchy–Schwarz at degree \(j\ge2\) removes all linear characters when passing to the top form. The ambient version uses no modulation.

In the stopping proof, choose the highest degree \(j\) of a nonlinear auxiliary with a nontrivial character. A higher nonzero protected part is trivial on \(S\). On \(H\) its top derivative at its own degree \(j'>j\) has bias at most \((1-2^{1-d})^n\), by the independent sites and the uniqueness of the polynomial coefficients. In line 135 write \(U^{j'}\) for this application. With higher protected terms thus disposed of, the argument really is at degree \(j\), irrespective of any cancellation in the actual phase.

Choose a multidegree containing an active auxiliary and restrict the derivative to that ordered list of argument summands. Only this type now occurs. Bias cannot decrease because each variable restriction is to a subgroup. A coefficient \(a\) at height \(h\) becomes \(p^{h_\alpha-h}a\) at full height \(h_\alpha\). Let \(u\) be the minimum valuation over these coefficients including the protected one, capping the valuation of zero at \(h_\alpha\). We have \(u<h_\alpha\). Raising the whole multilinear phase to \(p^{h_\alpha-u-1}\) restricts one argument by the corresponding multiplication map with uniform image. In particular it cannot decrease bias, even if this map has a large kernel. Division by the common \(p^u\) in the additive coefficients and passage to the residue field now represents **exactly** this new phase. If solely the protected coefficient remained nonzero in \(\mathbb F_p\), the resulting bias would be
\[
 (1-(1-1/p)^{j-1})^n
\]
since the scalar multiplying each product of \(j\) homogeneous coordinates is a unit. This is exponentially small for fixed \(j\), contradicting the lower bound. Hence a nonzero auxiliary coefficient survives. This reasoning also covers an identically zero polarized sum with a nonzero coefficient vector, for which the replacement rule has zero partition products.

The analytic rank over \(\mathbb F_p\) is at most \(C_{d,\epsilon}(1+b(L))/\epsilon\) by \(\log p\ge\epsilon\log n\). The quoted large-field estimate concerns precisely the form after this reduction. Each partition product is multilinear on two complementary nonempty sets of slots. Identifying arguments within each group of equal types produces two multihomogeneous polynomials of strictly positive total degrees whose multidegrees add to \(\alpha\), possibly with zero product. Dividing by \(\prod_i\alpha_i!\) proves the advertised residue relation.

Solving for an auxiliary of **minimum participating height** makes every other needed value available at that same height. The protected moment always has sufficient height. A lifted factor only involves summands with exponent at least \(h_\alpha\), since its multidegree is bounded coordinatewise by \(\alpha\). Thus the lifting works on mixed-exponent summands as well. The discrepancy belongs coefficientwise to \(p(\mathbb Z/p^h)\), and dividing by \(p\) defines coefficients modulo \(p^{h-1}\). Equality modulo \(p\) of functions is enough for coefficientwise equality here, since all individual degrees are below \(p\). No low-height unknown digit is inferred from its reduction. For example, solving for \(X\) of height two given only \(X\equiv Y\bmod p\) and \(Y\) of height one could lose the next digit if one lifted \(Y\) as an integer value. The stated rule excludes this error.

The decreasing tuple has fixed dimension for fixed \(d,\epsilon\). The number of child **count tuples** is finite at each tuple, bounded from the current \(L\) alone including the bounded number of protected generators. The tree may be taken to include all choices of types up to the uniform exponent bound and all counts permitted by the linear bound on the partition rank. Finitely many initial possibilities and the absence of an infinite strictly decreasing lexicographic chain give a finite common tree. The rank constant is independent of the field-size threshold, so that threshold can indeed be imposed after bounding the tree.

### Final use, sharpness and a further loss example

Conditional on the protected generators vanishing, extend the test as a bounded function of the auxiliary values to the full product of their value groups. This introduces no assumption that all value tuples occur. The extension is used only in an identity on the moment set, and in a Fourier expansion multiplied by \(D_d\) or evaluated on \(S\). Uniform averaging of the nonlinear arguments gives \(g\) with Fourier support inside the subgroup generated by the linear auxiliary characters, of cardinality at most \(n^L\). There are at most \(n^L\) terms in the auxiliary expansion, another factor \(n^L\) for the protected characters and \((2l+1)n^{2l}\) for \(L_{2l}\). The hypotheses of the stopping lemma apply with every linear twist. For the remaining higher protected products the repeated-site phase gap applies even after the linear twist. The normalization \(\mathbb E_H D_d=1+O_d(e^{-c_dn})\) follows directly, since linear-only terms other than the trivial one have mean zero. This justifies the total variation comparison for \(l=0\).

For a single phase the exact expression remains multiplicative in the degree-\(d\) arguments, since their replacements are linear there and all products introduced use lower-degree arguments. The \(p\) times discrepancy of lower height at degree \(d\) is also linear in the new degree-\(d\) value. A nontrivial degree-\(d\) auxiliary character would make the uniform average zero and hence contradict the lower bound on \(S\). This gives the top protected factor on **all** of \(H\), needed to pass to \(D_{d-1}\). The error \(O(n^{2L-b(L)})\) is below the scale of the linear inverse bound. Expanding \(D_{d-1}\) then divides by \(|\mathcal P_{d-1}(G)|\). The uniqueness gap applies to any two such resulting correlations.

The sharpness examples in the manuscript work even at integer \(a\). At \(t=\lfloor a\rfloor\ge2\), the factor \(t!\) gives strict room for sufficiently large primes. At \(t=1\) the exact modulus \(1/(n-1)\) suffices.

A variant proves necessity of the whole factor \(|\mathcal P_{d-1}(G)|\) at \(a=0\) on the stated high-minimum-prime groups, including noncyclic groups. For each protected moment of degree at most \(d-1\), choose a distinct site \(i(p,\alpha)\) and a surjective character-coordinate homomorphism \(c_{p,\alpha}:G\to\mathbb Z/p^{h_\alpha}\) by reducing any occurring summand. Use the phase
\[
 \prod_{p,\alpha}e_{p^{h_\alpha}}
  \big(c_{p,\alpha}(x_{i(p,\alpha)})M_{p,\alpha}(x)\big).
\]
It has degree at most \(d\) and equals one on \(S\). Condition on the selected sites. On all but boundedly many remaining sites any diagonal modulation and bounded-support character leave a common one-site phase. A nonconstant residual yields exponentially small mean by the gap. For the residual to be constant all degree-\(d\) coefficients must be zero and all lower coefficients must match the respective independent uniform values \(c_{p,\alpha}\). This has probability \(1/|\mathcal P_{d-1}(G)|\). The resulting upper bound matches the claimed order.

For primes one can multiply the same construction by a quadratic phase \(e_n(\sum_{i\in I}(x_i^2+u_i x_i))\) on \(r\) disjoint new sites. Averaging the squared modulus of its permutation mean over the \(u_i\) gives \(1/(n)_r\) by orthogonality. Some twist therefore attains \(n^{-r/2}\). When all coefficients match, the independent quadratic factors have mean of modulus \(n^{-r/2}\) even after any further linear twist, by the elementary square-completion Gauss calculation. This attains the loss times the starting scale at every fixed \(a=r/2\).


## Further results for small prime divisors

These arguments arose while looking for counterexamples to extending primebias.tex beyond its hypothesis. They are supplemental to the referee assessment. All use the cube estimate above. Here are the conclusions, with proofs below.

1. The bound
   \[
    |\mathbb E_S\varphi-\mathbb E_H\varphi D_3 L_{2l}|
    \ll_l n^{-l-1}
   \]
   holds for every **single** polynomial phase of degree at most three on every finite abelian group. One can replace \(D_3\) by \(D_2\) for degrees at most two.
2. For a bounded function of a fixed number \(m\) of cubic phases, one has \(O_{m,l}(n^{-l-1}(\log n)^{C(l+1)})\) for an absolute \(C\), on every finite abelian group. The presence of a logarithmic loss for arbitrary functions is necessary already for a single linear observation, in the sense proved above.
3. In the single cubic inverse assertion one can still require support \(\le 2\lfloor a\rfloor\) and trivial product, with lower bounds \(n^{-a}(\log n)^{-O_a(1)}\) against \(D_2\) and \(n^{-a}(\log n)^{-O_a(1)}/|\mathcal P_2(G)|\) without it. Both bounds can require a logarithmic loss on \(G=\mathbb F_5^k\). The corresponding sharp inverse bounds for a single quadratic phase hold on all finite abelian groups without logarithmic loss.

I give an elementary proof throughout. The trilinear step relates to the general inverse problem for biased multilinear maps over finite abelian groups, as in [Eberhard, *Biased multilinear maps of abelian groups*](https://arxiv.org/abs/2108.01580). I make no priority claim.

### A trilinear restriction lemma

Let \(T:X\times Y\times Z\to S^1\) be a trilinear phase on finite abelian groups of bias at least \(\delta>0\). There are subgroups \(X',Y',Z'\) on whose product \(T=1\), each of index \(\le\exp(O(\log^2(2/\delta)))\).

For a bilinear phase \(B\), let \(r(B)\) be the order of the image of its homomorphism to the dual of the second group. This is the index of its left radical, and also of its right radical by averaging in the other order. Its bias equals \(1/r(B)\). The function \(r\) is submultiplicative on products, does not increase on powers or restrictions, and falls by a factor at most \(I_1 I_2\) upon restriction to subgroups of indices \(I_1,I_2\). The last statement follows from loss of image size at most \(I_1\) and restriction of characters with kernel of size \(I_2\). More generally the bias of a multilinear phase of order at least two can increase by at most the index upon restriction of any one argument, because the average over all other arguments is real nonnegative at every fixed value of this one.

Put \(B_x=T(x,\cdot,\cdot)\). Then \(\mathbb E_x 1/r(B_x)\ge\delta\), so the set \(A=\{x:r(B_x)\le2/\delta\}\) has density at least \(\delta/2\). Greedily choose \(x_j\in A\) with witnesses \(y_j,z_j\) in the common left and right radicals of all previous slices, respectively, such that \(B_{x_j}(y_j,z_j)\ne1\). Stop when impossible.

To bound the length \(t\) of any such list, let \(x\) be uniform, \(b_j\) independent fair bits, and \(x'=x+\sum b_jx_j\). At fixed \(x\), for \(j\) decreasing from \(t\) to 1 consider the group generated by the rows
\[
 (B_{x'}(y_u,z_v))_{v\ge j}\qquad(u\ge j)
\]
in the torus under multiplication, of order \(R_j\). Set \(R_{t+1}=1\). Its entries depend only on bits \(b_i\) with \(i\ge j\). Changing \(b_j\) toggles only the \((j,j)\)-entry, between distinct values. Always \(R_j\ge R_{j+1}\), by projection onto the old columns. For at least one value of \(b_j\), \(R_j\ge2R_{j+1}\). Indeed if the new row projects outside the old generated group the projected order already doubles. Otherwise subtract a fixed old row combination giving that projection, in additive group notation. The remainder has only its new coordinate, nonzero for at least one bit value. The projection kernel then has order at least two. Conditional on the later bits this proves \(\mathbb E_{b_j}R_j^{-1}\le(3/4)R_{j+1}^{-1}\). As \(r(B_{x'})\ge R_1\) and \(x'\) is uniform when \(x\) also varies, we get
\[
 \delta\le(3/4)^t.
\]
Taking \(X'=\langle A\rangle\) and \(Y',Z'\) the final common radicals proves the lemma. In particular for a symmetric top derivative on a single group one may take the intersection of the three subgroups.

### Cubic spectra on affine subgroups

Write \(C\) for absolute positive constants whose values may change. For a phase \(\Phi\) of degree at most three on an affine group \(x_0+H_0\), fix a subgroup \(K\le H_0\) on which the third derivative \(T\) is trivial in all three arguments. Then \(\Phi\) restricts to a quadratic on each coset \(c\in(x_0+H_0)/K\). Its polar form \(B_c\) on \(K\) varies affinely in \(c\) because
\[
 B_{c+h}(y,z)/B_c(y,z)=T(h,y,z)\qquad(y,z\in K).
\]
Quadratic Fourier coefficients on the coset, identified by a choice of origin with \(K\), are supported exactly on the characters extending the first derivative character on the radical of \(B_c\), and have common modulus \(r(B_c)^{-1/2}\). Indeed the squared modulus at a character is the average over increments of the twisted derivative. The average over base points vanishes off the radical, whereupon character orthogonality on the radical gives the formula. This works even in characteristic two.

Suppose \([H_0:K]\le\exp(U)\), and a collection of such cosets satisfies \(r(B_c)\le\exp(U)\) with \(U\ge1\). All Fourier supports of the restricted quadratics, as subsets of \(\widehat K\), belong to one affine subgroup of size at most \(\exp(C U^3)\). For the proof assume the collection is nonempty and choose one base coset and at most \(U/\log2\) more whose differences generate the affine span \(J\) of the collection. The intersection \(K'\le K\) of these chosen radicals has index \(\le\exp(C U^2)\). It lies in the radical of \(B_c\) throughout \(J\) by affineness. For \(y\in K'\), \(\Delta_y\Phi(x)\) is constant in \(x\) on each coset \(c\in J\), and is a character of \(y\), denoted \(\lambda_c\). The map \(c\mapsto\lambda_c\in\widehat{K'}\) is polynomial of degree at most two on \(J\), since the fourth differences of \(\Phi\) are trivial. There are \(O(U)\) generators of the translation group of \(J\). In additive notation, all differences \(\lambda_c-\lambda_{c_0}\) belong to the subgroup generated by the first and second differences at \(c_0\) in those generators. This follows by repeated telescoping using constancy of the second differences. If the translation group has exponent \(e\le\exp(U)\), those second differences have order dividing \(e\) by bilinearity. Summing first differences in one direction \(g\) over \(e\) steps gives
\(e\Delta_g\lambda_{c_0}+\binom e2\Delta_g^2\lambda_{c_0}=0\), so the first differences have order dividing \(2e\). Thus this difference subgroup has size \(\le\exp(C U^3)\). Pulling its translate back under restriction \(\widehat K\to\widehat{K'}\) costs \([K:K']\), proving the assertion.

In particular the spectrum of a cubic phase on a finite abelian group at threshold \(\delta\in(0,1]\) lies in an affine subgroup of size \(\le\exp(C\log^6(2/\delta))\). Any such coefficient forces \(\operatorname{bias}T\ge\delta^8\) by three differences. Use the trilinear lemma to get \(K\) with \(\log[H_0:K]\le C\log^2(2/\delta)\). Each large coefficient has one coset where the twisted mean is at least \(\delta\) in modulus, so \(r(B_c)\le\delta^{-2}\). Apply the previous paragraph and pull back to the original dual. The same conclusion holds for a cubic phase supported on one affine subgroup, extended by zero. If there is a large coefficient, the density of the affine subgroup is at least \(\delta\), so pulling back the restricted spectrum costs at most \(1/\delta\).


### A dimension-free bound for sums over exact supports

Let \(H=\prod_{i\in I}U_i\times Y\) with finite abelian coordinate groups, and an ignored group \(Y\). Let \(f\) vanish off an affine subgroup \(x_0+H_0\) and equal a polynomial phase of degree at most three there. For \(T\subseteq I\), put
\[
 C_T(f)=\mathbb E_H f(x)\prod_{i\in T}(|U_i|1_{x_i=0}-1).
\]
This is the sum of its Fourier coefficients with exact support \(T\), including zero frequency on \(Y\). For \(t\ge1\), I claim
\[
 \#\{T:|T|=t,\ |C_T(f)|\ge\delta\}
 \le (C(t+\log(2/\delta)))^{Ct}\quad(0<\delta\le1),\qquad
 \sum_{|T|=t}|C_T(f)|\le(Ct)^{Ct}. \tag{1}
\]
Neither bound depends on the groups or number of coordinates.

Write \(L=t+\log(2/\delta)\), and call a set in the first count large. It suffices to find a set of at most \(C L^C\) positions meeting every large set. With this in hand choose such a position \(i\) of \(T\). Inclusion-exclusion gives
\[
 C_T(f)=C_{T\setminus\{i\}}(f|_{x_i=0})-
 C_{T\setminus\{i\}}(f),
\]
where in the second term the \(i\)-th coordinate is moved to the ignored factor. Both functions satisfy the same hypotheses, allowing the identically zero function. One of the two contributions has modulus at least \(\delta/2\). Iterate to the empty set with at most \(2 C L^C\) choices per step, increasing the constant if necessary since the final logarithm is at most \(\log(2/\delta)+t\log2\). This gives the first bound. For the second use \(|C_T|\le2^t\), the first bound at threshold one, and integrate it for \(0<\delta<1\). With \(v=-\log\delta\) the integral of \((t+1+v)^{Ct}e^{-v}\) is at most \((C't)^{C't}\), by using the larger of \(2(t+1)\) and \(2v\) inside the power and the factorial integral for an integer exponent.

Here is the proof of the hitting set assertion. For \(J\subseteq I\), let \(V_J=\{x:x_i=0,\ i\in J\}\). By expansion, for each large \(T\) some \(W\subseteq T\) has
\[
 |\mathbb E_{V_W} f|\ge \zeta=\delta/2^t .
\]
Hence \(V_W\) maps to a subgroup of order at most \(1/\zeta\) in \(H/H_0\), since the density of the affine support in \(V_W\) is at least \(\zeta\). If no two large sets are disjoint, one such set meets every other, or there are none. Otherwise two disjoint \(W\)'s from disjoint large sets give \(V_W+V_{W'}=H\), whence \([H:H_0]\le\zeta^{-2}\).

For any subgroup \(M\le H\), there is a set \(Z(M)\) of at most \(\log_2[H:M]\) positions such that \(M\) projects onto all coordinates outside \(Z(M)\) jointly. Take enough coordinate groups to generate \(H/M\) together with the image of the ignored factor \(Y\), greedily adding whenever the subgroup grows. This proves the surjection by correcting an arbitrary lift with elements on the chosen positions and \(Y\).

Set aside \(Z(H_0)\) for the hitting set. If there are no four mutually disjoint large sets avoiding it, a maximal family of at most three such sets added to it suffices. Otherwise take four such sets \(T_1,\ldots,T_4\). Let \(\Phi\) be the phase on \(x_0+H_0\) with top derivative \(B\). The restricted mean for each \(W\subseteq T_i\) chosen above gives bias of \(B\) on \((H_0\cap V_{T_i})^3\) at least \(\zeta^8\), by taking three differences on the affine intersection with \(V_W\) and restricting. Let
\[
 E_i=H_0\cap\bigcap_{j\ne i}V_{T_j}.
\]
Then \(H_0=\sum_i E_i\), since \(H_0\) projects onto all four coordinate sets jointly. For three independent arguments each written as a sum of independent uniform elements of the four \(E_i\)'s, expand \(B\) into \(4^3\) factors. Each uses at most three indices and hence omits some \(T_j\). It is a restriction of the corresponding form of bias at least \(\zeta^8\). The bias product inequality gives \(\operatorname{bias}B\ge\zeta^{8\cdot4^3}\). The trilinear lemma gives \(K\le H_0\), with \(\log[H:K]\le C L^2\), on which the phase restricts to a quadratic on every coset.

Set aside \(Z(K)\) as well. Consider only large \(T\)'s avoiding both chosen sets of positions. For each such \(T\), at least one coset \(c\in(x_0+H_0)/K\) has
\[
 \left|\mathbb E_{x\in c}\Phi(x)\prod_{i\in T}(|U_i|1_{x_i=0}-1)\right|\ge\delta .
\]
Call this a good pair \((T,c)\). Because \(K\) projects jointly onto the remaining coordinates, the same expansion as before yields a quadratic mean of modulus at least \(\zeta\) on the intersection of \(c\) with some \(V_W\), \(W\subseteq T\). Thus for the polar \(B_c\) on \(K\) the restriction to \(K_T=K\cap V_T\) has \(r(B_c|_{K_T^2})\le\zeta^{-2}\).

Choose \(O(L^2)\) good pairs whose cosets affinely generate the cosets of all good pairs, and let \(Z_1\) be the union of their \(T\)'s. If there are none, we are done. For every good coset \(c\), the form on \(K_{Z_1}\) has \(r\le\exp(C L^3)\). Indeed the chosen forms have \(r\le\zeta^{-2}\) there and every other is a product of powers of these by affineness. Repeat the choice among good pairs avoiding \(Z_1\), getting \(Z_2\) disjoint from \(Z_1\). Add both sets to the hitting set. For each remaining good pair, \(T,Z_1,Z_2\) are disjoint outside \(Z(K)\). The form \(B_c\) now has \(r\le\exp(C L^3)\) on the full \(K\). To see this, use the same subgroup-sum argument as for the third derivative, with the three sets \(T,Z_1,Z_2\) and just two arguments. Each of the \(3^2\) factors omits one of the sets and hence has bias at least \(\exp(-C L^3)\).

The affine-spectrum argument above now contains all the restricted quadratic Fourier supports for the remaining good cosets in one affine subgroup of \(\widehat K\) of size \(\le\exp(C L^9)\). The dual of the product of the coordinates outside \(Z(K)\) injects into \(\widehat K\) by surjectivity. Expanding the centered factors in the good-pair inequality as sums of nonzero characters shows that some character of exact support \(T\) maps into this affine subgroup, up to inversion. Translation of the coset only changes the individual Fourier coefficients by scalars. Thus all those \(T\)'s occur as supports of elements in an affine subgroup of size \(\le\exp(C L^9)\) on the remaining positions. Pick one such element and greedily generate differences from it using only these weight-\(t\) elements. At most \(C L^9\) more are needed. The union of their supports, of size at most \(Ct(1+L^9)\), meets all the remaining large sets. This proves (1).

Two variants will be used. For a partition pattern \(\pi\) on the ordered \(t\) positions impose the additional Fourier equations \(\sum_{i\in B}\eta_i=0\) for its blocks, with all coordinate groups equal to \(G\). The second bound of (1) still holds with another absolute \(C\). Color the positions independently and uniformly by the \(|\pi|\) blocks, introduce one independent ignored variable \(y_b\in G\) for each color, and pull \(f\) back by \(x_i\mapsto x_i+y_{\mathrm{color}(i)}\). This preserves the affine support and degree hypotheses. For every \(T\) whose ordered colors match \(\pi\), orthogonality in the ignored variables gives precisely the required constrained sum. Taking expectations loses at most \(t^t\).

For the affine hyperplane \(H_\sigma=\{\sum x_i=\sigma\}\) with normalized measure \(D_1\), let a phase be supported on an affine subgroup of \(H_\sigma\), extended by zero there. Use any one of the first \(t+1\) positions outside \(T\) to eliminate the sum constraint. For each choice the other \(n-1\) variables are independent under the hyperplane measure, with the same type of affine support and degree after substitution. Summing the preceding bound over the \(t+1\) choices proves it for \(\widehat{fD_1}\) at \(t<n\).


### Single cubic and quadratic phases on arbitrary finite abelian groups

Fix \(l\ge0\), \(s=\lceil(\log n)^3\rceil\) and \(\tau=\exp(-(\log n)^5)\). For a phase \(\varphi\) of degree at most \(d=2\) or 3, the growing-cutoff cube bound and Cauchy–Schwarz yield
\[
 \mathbb E_S\varphi=\mathbb E_H\varphi D_dL_s+O_A(n^{-A})
\]
for every fixed \(A\). Here \(\log N_{d+1}=O((\log n)^3)\) and the norm residual has an exponent at most \(-c(\log n)^4\). We can similarly discard individual ambient Fourier coefficients smaller than \(\tau\) in any expansion with \(\exp(O((\log n)^3))\) summands, since \(\|L_s\|_{\text{Fourier }\ell^1}\le (s+1)n^s\). The same estimates hold for \(L_{2l}\).

Group \(D_d\) by cosets of \(\mathcal P_{d-1}(G)\). At most one coset contains \(\theta\) for which \(\varphi A_\theta\) has an ambient Fourier coefficient of modulus \(\ge\tau\), even at unrestricted support. Otherwise the top derivatives of two twisted phases have bias at least \(\tau^{2^d}\), so their quotient has bias at least \(\tau^{2^{d+1}}\). A nontrivial top derivative repeated on \(n\) independent sites contradicts this. If no coset qualifies, the approximation with \(L_{2l}\) follows at once. Otherwise write \(\Phi=\varphi A_\theta\) for such a representative. In both averages we can replace \(\varphi D_d\) by \(\Phi D_{d-1}\) up to superpolynomially small errors.

For \(d=2\) the remaining phase on the affine hyperplane \(H_\sigma\) is quadratic. For \(d=3\) the next step replaces \(\Phi D_2\) by \(D_1 f\), where \(f\) is a single cubic phase on an affine subgroup of \(H_\sigma\), extended by zero. This replacement is valid coefficientwise with error at most \(|\mathcal P_2(G)|\tau\). I include the argument for groups of even order too.

Let \(H_0=\ker\sum x_i\). The third derivative of \(\Phi\) has bias at least \(\tau^8\), so by the trilinear lemma and intersection with \(H_0\) there is \(K\le H_0\) of index \([H:K]\le\exp(O((\log n)^{10}))\) killing that derivative on \(K^3\). Index the quadratic modulations on \(H_\sigma\) by \(q\in\mathcal P_2(G)/\mathcal P_1(G)\), identified with the corresponding subgroup of symmetric bicharacters on \(G\). Denote the modulation by \(A_q\). This is well-defined since \(A_\chi=1\) on \(H_\sigma\) for a linear \(\chi\). The explicit formula, with a fixed ordering of \(G\), is
\[
 A_q(x)=\frac{\prod_{g<g'}q(g,g')}{\prod_{i<j}q(x_i,x_j)}
 \quad(x\in H_\sigma).
\]
Indeed for a normalized quadratic \(\theta\) of polar \(q\), the identity \(\theta(a+b)=\theta(a)\theta(b)q(a,b)\) telescopes over both lists with the same sum. In particular this formula is multiplicative in \(q\) and needs no division by two.

On \(c\in H_\sigma/K\), \(\Phi A_q\) has polar \(B_c B_q^{\rm diag}\) on \(K\), with \(B_q^{\rm diag}(y,z)=\prod_i q(y_i,z_i)\). For \(q\ne1\) its diagonal form alone has \(r\ge2^n/[H:K]^2\) by restriction. Call \((c,q)\) good if \(r(B_c B_q^{\rm diag}|_{K^2})\le\tau^{-2}\). In the affine group \(H_\sigma/K\times(\mathcal P_2/\mathcal P_1)\), take the affine span of the good pairs. If empty, take \(f=0\). Otherwise the span is generated by a base pair and \(O((\log n)^{10})\) other good pairs. Every pair in it still has \(r\le\exp(O((\log n)^{15}))\) by affineness of the polar and submultiplicativity under products of powers. Two different \(q\)'s at the same \(c\) in this span would contradict the lower bound for the diagonal form of their quotient. The span is therefore the graph of an affine map \(c\mapsto q(c)\) on an affine subgroup \(J\) of \(H_\sigma/K\).

Keep the summand \(\Phi(x)A_{q(c)}(x)\) on the preimage of \(J\), zero elsewhere in \(H_\sigma\). This is the desired \(f\). The displayed formula for \(A_q(x)\) gives degree at most three there, because evaluation of a bicharacter is trilinear in \(q,x_i,x_j\) and \(q(c)\) is affine. All discarded summands on any coset have quadratic Fourier coefficients of modulus at most \(\tau\), so their total contribution to each ambient Fourier coefficient is at most \(|\mathcal P_2(G)|\tau\). This proves the replacement. For \(d=2\) simply set \(f=\Phi|_{H_\sigma}\).

Now expand \(L_s-L_{2l}\) by exact supports and the partitions in linsupport. For a fixed \(t\) the sum of absolute partition multipliers \(|w(\pi)|\) over patterns is at most \(t!\) by counting cycles. The improved support bound (1) with block equations gives the total estimate
\[
 \left|\mathbb E_H fD_1(L_s-L_{2l})\right|
 \le \sum_{2l<t\le s} u_t (Ct)^{Ct} n^{-\lceil t/2\rceil}
 \ll_l n^{-l-1}.
\]
Indeed \(u_t\le2\) in this range for large \(n\), and the ratio of the remaining majorants two steps apart is at most \((C'(s+2))^{C'}/n=o(1)\). This proves the single-phase approximation with the claimed error.

For the inverse implication choose \(l=\lfloor a\rfloor\). Suppose \(|\mathbb E_S\varphi|\ge n^{-a}\). Among terms at \(t\le2l\) one may discard individual Fourier coefficients below \(\delta_0=n^{-a-2l-3}\) at negligible cost by the Fourier norm of \(L_{2l}\). The Fourier coefficients of \(D_1 f\) above this threshold live in an affine subgroup of size \(\exp(O_a((\log n)^6))\). To see this apply the cubic spectrum bound on \(H_\sigma\) and pull back its dual across the sum equation, at cost \(n\). Greedily generating differences of its sparse elements gives \(O_a((\log n)^6)\) sites in total and hence \((\log n)^{O_a(1)}\) choices of supports. On a fixed partition the \(n^{-r(\pi)}\) factor cancels the trivial cardinality bound \(n^{r(\pi)}\) for the block equations. Thus some \(\widehat{D_1 f}(\eta)\) with trivial product and support \(\le2l\) has modulus at least \(n^{-a}(\log n)^{-O_a(1)}\). The replacement error is negligible. At \(d=3\) this gives the first inverse conclusion against \(D_2\), and expanding \(D_2\) costs \(|\mathcal P_2|\) for the second. Top uniqueness still follows by the exponential gap.

At \(d=2\) we can remove this logarithmic loss. On \(H_\sigma\) the polar has \(r=h\), and all nonzero coefficients have modulus \(h^{-1/2}\). The preceding inverse bound already gives \(h\le n^{2a+1}\) for large \(n\). The ambient Fourier support of \(D_1f\) lies in an affine subgroup of size \(nh\), contained in a subgroup of size at most \(n^2h\) by adjoining one representative. Apply the weighted cardinality bound from the linear lemma to this subgroup and the partition terms through \(2l\). This gives a coefficient \(\gg_a n^{-a}\) and \(h\ll_a n^{2a}\). Expanding \(D_1\) costs \(n\). These deductions also apply to nonclassical quadratic phases.


### Bounded functions of cubic phases

For completeness the single-phase argument also yields a joint estimate with a power of a logarithm. I give deliberately loose exponents. Keep \(s=\lceil(\log n)^3\rceil\), \(\tau=\exp(-(\log n)^5)\) and put \(N=\log n\). Normalize the \(m\) phases at zero, absorbing constants into the function of their values. Each then has order dividing \(n^3\). Indeed a polynomial phase of degree at most \(j\) on a group of exponent dividing \(n\), divided by its value at zero, has order dividing \(n^j\). For a bound on its derivative in direction \(h\), the quotient \(\Delta_h\varphi(x)/\Delta_h\varphi(0)\) has order dividing \(n^{j-1}\) inductively. Taking products of the derivative along \(n\) consecutive steps gives \(\Delta_h\varphi(0)^{n^j}=1\), which suffices as \(h\) varies.

Thus one may Fourier expand the bounded function \(\Gamma\) on the value group of \(m\) independent \(n^3\)-rd roots of unity, with dual \(U\), \(|U|=n^{3m}\). Extend it by zero if necessary. Denote by \(P_u\) the product of the \(m\) phase powers indexed by \(u\in U\). The \(U^4\) approximation error still decays faster than every inverse power after expansion. On the affine hyperplane \(H_\sigma\), set
\[
 R=U\times(\mathcal P_3(G)/\mathcal P_1(G)),\qquad
 \Phi_{u,\theta}=P_u A_\theta.
\]
These phases multiply according to \(R\) on this hyperplane. They satisfy the exact ambient identity
\[
 fD_3=D_1\sum_{(u,\theta)\in R}\widehat\Gamma(u)\Phi_{u,\theta}
\]
for the original test \(f\), with \(\log |R|=O_m(N^3)\).

First retain the subgroup \(R_0\le R\) generated by all pairs whose phase on \(H_\sigma\) has some Fourier coefficient of modulus at least \(\tau\), using normalized hyperplane measure. At most \(O_m(N^3)\) such generators are needed by greedy adjunction. Each has third derivative of bias at least \(\tau^8\) on \(H_0=\ker\sum\). By the trilinear lemma and intersection there is a common \(K\le H_0\), \(\log[H:K]=O_m(N^{13})\), killing all these third derivatives on \(K^3\). The same then holds throughout \(R_0\). Terms outside \(R_0\) have total Fourier error at most \(|R|\tau\) per coefficient after the \(D_1\) weighting.

On each coset \(c\in H_\sigma/K\), let \(B_{z,c}\) be the quadratic polar on \(K\) of the phase indexed by \(z\in R_0\). Let \(R_c\) be the subgroup generated by those \(z\in R_0\) with \(r(B_{z,c})\le\tau^{-2}\). The terms in \(R_0\setminus R_c\) contribute error at most \(|R|\tau\) per Fourier coefficient, by the quadratic formula on each coset and averaging over cosets. Every element of \(R_c\) has \(r(B_{z,c})\le\exp(O_m(N^8))\), by generating \(R_c\) with \(O_m(N^3)\) of the low-image elements.

Projection \(R_c\to U\) is injective. A kernel element would be a diagonal modulation whose third derivative is trivial on \(K^3\). Its ambient third derivative has bias at least \([H:K]^{-3}\) by the upper bound on the gain from restriction. A nontrivial single-site third derivative is ruled out by the exponential gap. A quadratic modulation surviving in the kernel must also have trivial single-site second derivative, since otherwise its diagonal polar has \(r\ge2^n/[H:K]^2\) on \(K\). That leaves only the trivial class modulo linear phases.

Define on \(H_\sigma\)
\[
 g(x)=\sum_{(u,\theta)\in R_c}\widehat\Gamma(u)\Phi_{u,\theta}(x),\qquad x\in c .
\]
Then \(|g|\le1\). For fixed \(x\), the summand phases as functions of \(u\) are a character of the projected subgroup of \(U\), by the injection. Every character of this subgroup extends to \(U\), for instance by duality and counting annihilators. The sum is the average of \(\Gamma\) over the coset of the annihilator giving that character.

We next bound the logarithm of the Fourier support size of \(D_1g\) by a power of \(N\). This requires simultaneous control of the forms and of the linear terms as \(c\) varies. The family of forms \(B_{z,c}\), even for all \(z\in R_0\), generates a group of order \(\le\exp(O_m(N^{17}))\). Indeed these bicharacters multiply in \(z\) and vary affinely in \(c\). Take \(O_m(N^3)\) generators of \(R_0\) and a base and \(O_m(N^{13})\) translation generators of \(H_\sigma/K\). The resulting \(O_m(N^{16})\) forms generate the family, and each has order dividing \(n\). Thus all the forms with \(r\le\tau^{-2}\) are generated by \(O_m(N^{17})\) forms from this low-image collection itself. Intersect their radicals, obtaining \(K'\le K\) with \(\log[H:K']=O_m(N^{22})\). Every \(B_{z,c}\) with \(z\in R_c\) annihilates \(K'\) in either argument.

For such pairs \((z,c)\) the function \(y\mapsto\Delta_y\Phi_z(x)\), \(y\in K'\), is a character independent of the representative \(x\in c\). All these characters lie in a group of size \(\le\exp(O_m(N^{30}))\). To check this, choose fixed lifts to \(H_0\) of the \(O_m(N^{13})\) translation generators of \(H_\sigma/K\) and a base point of \(H_\sigma\). Each coset has a representative obtained by adding integer multiples of the lifts to the base. Consider for now the functions of \(y\in K'\) given by \(\Delta_y\Phi_z(x)\) for any \(z\in R_0\), without imposing the radical condition. These multiply in \(z\) and are polynomial of degree at most two in \(x\). Thus at the chosen representatives they lie in the group generated by evaluations at the base and first and second differences there in the lifted directions, for the chosen generators of \(R_0\). This needs \(O_m(N^{29})\) functions, each of order dividing \(n^3\) by the phase order bound. The asserted characters form a subset of this group, so the subgroup of characters they generate has at most that size.

Take \(K''\le K'\) annihilated by all these characters. Then \(\log[H:K'']=O_m(N^{30})\), and \(D_1g\) is invariant under translation by \(K''\). In particular its Fourier support lies in the subgroup \((K'')^\perp\). The coefficientwise error in replacing \(fD_3\) by \(D_1g\) is at most \(2|R|\tau\), negligible against \(L_s\) and \(L_{2l}\). The subgroup of \((K'')^\perp\) generated by elements of weight \(t\) uses at most \(O_m(t N^{30})\) positions by greedy adjunction. The sum of the coefficients of \(D_1g\) on each block-equation subgroup supported on \(t<n\) sites is bounded by one, by orthogonality and \(|g|\le1\). Inclusion-exclusion imposing exact support costs at most \(2^t\). Thus the total difference satisfies
\[
 \left|\mathbb E_S f-\mathbb E_H fD_3L_{2l}\right|
 \le O_A(n^{-A})+\sum_{2l<t\le s}
 2( C_m t^2 N^{30})^t n^{-\lceil t/2\rceil}
 \ll_{m,l} n^{-l-1}(\log n)^{60(l+1)} .
\]
Here \(t!\le t^t\) bounds the pattern weights, and as before the ratio two steps apart is \(o(1)\). This proves the claimed joint result. In particular at \(l=0\) it applies to total variation for all the moment constraints of degree at most three. The normalization \(\mathbb E_H D_3=1+e^{-\Omega(n)}\) with an absolute constant in the error bound follows from the single-site phase gap and the bound on \(|\mathcal P_3|\).


### Why the sharp cubic inverse bound can fail at small primes

Here is a counterexample to extending the exact constants in the two inverse bounds in primebias.tex to **all** finite abelian groups. It does not contradict the stated restriction \(p\ge n^\epsilon\).

Take \(G=\mathbb F_p^k\) with \(p=5\) fixed and \(n=p^k\). Choose three disjoint sets of sites of size \(\lfloor n/8\rfloor\) and let \(u,v,w\in G\) be their respective sums. Reserve another \(2k\) sites as pairs, with differences \(z_i\in G\), \(1\le i\le k\). Leave the remaining sites unused. Put \(a=(1,0,\ldots,0)\) and fix any nonzero \(b\in G\). Use \(h=\lfloor\log_p(k/3)\rfloor\), \(Q(w)=\sum_{i=1}^h w_{2i-1}w_{2i}\). For all sufficiently large \(k\), these choices are possible and \(\mathbb E e_p(Q(w))=p^{-h}\in[3/k,3p/k)\) under uniform \(w\). Consider the cubic phase
\[
 \Phi=e_p\left(\sum_{i=1}^k u_i\langle v,z_i\rangle+
         \langle a,u\rangle+
         (1-\sum_{i=1}^k u_i)\langle b,v\rangle+Q(w)\right).
\]
All brackets here are the usual dot product over \(\mathbb F_p\).

For any fixed sparse support cutoff, the ambient Fourier coefficients of \(\Phi\) vanish unless all three sites-of-sums blocks have zero frequency everywhere and the pairs have opposite frequencies \(q_i,-q_i\). Indeed invariance under zero-sum shifts inside each block forces its frequencies constant, hence zero by size. The unused positions also have zero frequency. Orthogonality in the \(z_i\)'s gives the exact coefficient
\[
 \widehat\Phi(\eta)
 =p^{-h}n^{-2}
   \sum_{u,v:\ u_i v=q_i\ \forall i}
 e_p\big(\langle a,u\rangle+(1-\textstyle\sum_i u_i)\langle b,v\rangle\big).
 \tag{2}
\]
When all \(q_i=0\), the solutions have \(u=0\) or \(v=0\), giving the sum \(-1\) since each full branch sums to zero and the intersection was counted twice. Otherwise any nonzero \(q_i\) fixes \(v\) once the nonzero scalar \(u_i\) is specified, and \(v\) determines \(u\). The sum has modulus at most \(p-1\). Thus every sparse coefficient is \(O_p(n^{-2}/k)\).

Moreover for **any** \(\theta\in\mathcal P_3(G)\), nontrivial diagonal modulations \(A_\theta\) have exponentially small correlations with \(\Phi\) after any bounded-support twist, by the linearly many unused sites and the one-site gap. Since \(\log|\mathcal P_3|=O((\log n)^3)\), it follows that
\[
 \max_{\theta\in\mathcal P_3(G),\,|\operatorname{supp}\eta|\le4}
 |\mathbb E_H\Phi A_\theta\overline\eta D_2|
 \ll n^{-2}/k.
 \tag{3}
\]
There is at most one modulation in the expansion of \(A_\theta D_2\) giving the trivial phase.

Yet \(|\mathbb E_S\Phi|\ge n^{-2}\) for large \(k\). To compute it, use the single-phase approximation above with \(l=2\). Only the trivial modulation in \(D_3\) matters up to exponentially small error at these supports. The empty term gives \(-p^{-h}n^{-2}\). For the exact support of one pair \(i\), sum (2) over \(q_i\ne0\), with the remaining \(q_j=0\). Writing \(u=t e_i\), \(t\ne0\), the sum over \(v\ne0\) is \(n1_{t=1}-1\). The resulting total is
\[
 p^{-h}n^{-2}\big(ne_p(a_i)-p1_{a_i=0}+1\big).
\]
Each such coefficient has permutation multiplier \(-1/(n-1)\). For two pairs there are \(O_p(n)\) possible nonzero rank-one frequency matrices on those rows, each coefficient \(O_p(p^{-h}n^{-2})\) and each permutation multiplier \(O(n^{-2})\) by the partition formula. The aggregate of this layer is \(O_p(k^2 p^{-h}n^{-3})\). Odd support sizes are absent. Hence
\[
 \mathbb E_S\Phi=-p^{-h}n^{-2}\big(k+O_p(1)\big)+O_p(k^2p^{-h}n^{-3}+n^{-3}).
\]
This proves the lower bound and contradicts the extension of sharpambient to these groups at \(a=2\), by (3).

One can force the same obstruction for sharpambient2. Use all ordinary monomials \(M_\alpha(x)=\sum_i x_i^\alpha\) of degrees one and two in the \(k\) scalar directions, with \(x_i^\alpha\) here the monomial in the \(k\) coordinates of the site \(x_i\). The number is \(m=k+\binom{k+1}2\). They form independent coordinates for \(\mathcal P_2(G)\), of size \(p^m\), by polarization since \(p>3\). All vanish on \(S\). Pick \(m\) previously unused distinct sites and let \(c_\alpha\) be their respective first coordinates. Put
\[
 \widetilde\Phi=\Phi\,e_p\left(\sum_\alpha c_\alpha M_\alpha(x)\right).
\]
This is still cubic, unchanged on \(S\) and on the support of \(D_2\). In the ambient correlation of \(\widetilde\Phi A_\theta\) with a sparse character, condition on the chosen \(m\) sites. The common residual modulation on the other unused sites is either nonconstant, giving exponential decay, or all degree-three coefficients vanish and the \(m\) coefficients \(c_\alpha\) exactly cancel the lower modulation. This last event has probability at most \(p^{-m}\), and leaves the original \(\Phi\) on its own sites up to a scalar. By (2),
\[
 \max_{\theta\in\mathcal P_3(G),\,|\operatorname{supp}\eta|\le4}
 |\mathbb E_H\widetilde\Phi A_\theta\overline\eta|
 \ll \frac{n^{-2}}{k|\mathcal P_2(G)|}.
\]
This proves the stated obstruction, even when the product of the component characters is unrestricted.


