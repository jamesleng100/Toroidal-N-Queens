# Referee report on normalized cubic uniformity

I checked the December 29 draft of `paper/cube.tex` against the coefficient extraction, localization, rigidity and sparse projection arguments. I found **no substantive defect** in the mixed formula, either exponential approximation, the first two moment estimates, or the inverse corollary. This is a proof audit. No numerical hypotheses or primality assumptions enter my checks.

Two wording points would help.

* Say that the cutoff \(s\) is an integer. The deduction after (cubesparse) uses \(m>s\Rightarrow m\ge s+1\). For real \(s\) the stated estimate is still true by the stronger argument below, but this particular inference needs an integer cutoff.
* In the fourth-order equality discussion, distinguish positions from cube vertices and distinguish a label realization from a support pattern. The probability \(n^{-6}\) concerns the two full coincidences in a particular support pattern. Its complete projection expectation is \((n-1)^{-6}\). The difference is among the lower-order terms that the proof already bounds.

There is a short alternative to the small-order Fourier analysis. Pairing each exposure order with its reverse gives the same constants and a sharp leading term for **every fixed cutoff**. I give that proof at the end.

## 1. Coefficient scale and the exceptional positions

Fix the phases and the sets \(A_i\) in the prescribed slots, and write \(I\) for the remaining \(k\) slots. The unnormalized coefficients of all the free variables in the single-position expectation carry \((\sqrt n)^k\). The fixed inputs \(\phi_i/\sqrt n\) leave precisely \(\phi_i\). The exceptional factor \(Y\) contains \(l\) such positions and the regular power contains \(n-l\). Thus the factor \(n^{kn/2}\) cancels the \(n^{-kn/2}\) in \(\mathcal C\), including when \(k\) is odd. For these choices one obtains exactly
\[
 p^{-k}\mathcal C(YX^{n-l})=
 \mathbb E\left[\prod_{i\in I}F(X^{(i)})
 \prod_{i\notin I}\left((\Pi_{A_i}F)(X^{(i)})
             \prod_{a=1}^n\phi_i(M_i(u_a))\right)\right].
\]
Each monomial tests that the \(n\) labels of every free slot are distinct. The positions are labelled already, so no additional \(n!\) occurs. The expansion of \(D_0\) gives coefficient one for every \((q,r)\) by the two character orthogonality identities.

With \(l=|\bigcup_{i\notin I}A_i|\), the bound on the product of prescribed projections is \(4^{\sum_{i\notin I}|A_i|}\le 4^{|J|l}\). After taking absolute values, the remaining integrand factors by position. The single-position estimate there is the multilinear norm bound applied to the entrywise absolute values, valid for both tensors. This proves the required bound on \(Y\) with \(C_0=4^{|J|}\) even when the prescribed sets overlap. It uses no derivative estimate on \(Y\).

At any completing tuple, substitute \(z_i(t)\mapsto\phi_i(t)z_i(t)\) in the variable slots. The coefficient is preserved because \(\prod_t\phi_i(t)=1\) for each slot. This uses both moment sums modulo \(n\) and holds for every \(n\) coprime to six. The phase product cancels identically on each position, including those of \(Y\). In \(A_h\), the conjugation in \(\langle z_i,h_i\rangle\) turns the rotated factor into the uniform mean of \(\sqrt n\,z_i\).

For clarity, let \(\nu_I\) be the joint law restricted to the free labels, \(\nu_{0,I}\) their product law, and \(E\) the exceptional set. The summand of degree \(j\) in the difference tensor is the sum over \(D\subseteq[n]\setminus E\) of size \(j\) using the following measures.

* The full joint law, weighted by the prescribed projections, is used on \(E\).
* The signed law \(\nu_I-\nu_{0,I}\) is used on \(D\).
* The product law \(\nu_{0,I}\) is used on \([n]\setminus(E\cup D)\).

The binomial coefficient counts those subsets exactly once. Expand the free normalized indicators in \(\Pi_A F\). Centering forces \(D=(\bigcup_{i\in I}A_i)\setminus E\). On this surviving subset the subtracted product law vanishes on integration, and on inactive positions the joint and product laws give identical integrals. Consequently \(j\le\delta n-l\) is equivalent to the stated union cutoff. This is also valid when \(X-A_h=0\) after rotation, as can occur for one, two or three free labels. In these cases the nonzero terms necessarily have no new active positions outside \(E\).

The count of compatible tuples is over **all** choices of prescribed phases and their completions. Each full compatible tuple appears once for any fixed lists of prescribed supports, giving \(n^3\) or \(n^5\). In the all-prescribed case, every incompatible tuple costs at most \(4^{|J|l}5^{-(n-l)/2}\). In the other cases \(p^{-k}\le e^{kn}\), so the loss in extracting normalized indicators is exactly covered by the \(k\) in the localization exponent. One can first fix \(\delta\) satisfying localization and both sparse estimates, then take minima over the two systems and \(1\le k\le 8\) in the multiplier corollary. Finally shrink \(\lambda_1\) until \(|J|\lambda_1\le\lambda_0\), the all-prescribed bound is exponentially small, and \(|J|H(\lambda_1)\) is below half the smallest remaining exponent. The polynomial factor \(n^{2|J|}\) is harmless. Inclusion-exclusion introduces at most \(2^8\) errors. On taking an eighth root in the cubic estimate, one should decrease the common exponent \(c_\lambda\), which the theorem permits.

## 2. Analytic localization

I checked the contour deformation and the multiplier corollary independently of the cube geometry.

* The active-normal representation of \(y=z-r\) has sum of nonnegative coefficients \(2(r,y)_{\mathbb R}/\tau\). All the normals have norm at most one, so bounded averages of fixed length suffice at any fixed precision. This gives the required subexponential net at fixed \(R,\tau,\beta\), irrespective of the number of faces. Nets for restricted derivative sets can be recentered in those sets by halving the net radius first.
* On each full-dimensional projection cell \(H=D_{\mathbb R}y\) is an orthogonal projector. In real-imaginary block order the complex-linear part is \(T^*HT\) with \(T=(I,-\mathrm i I)^{\mathsf T}/\sqrt2\), interpreting this as the two-block column map. Its eigenvalues lie in \([0,1]\) and at most \(\operatorname{rank}_{\mathbb R}H\) are nonzero. Thus \(0\le J\le 1\) and \(J\le\epsilon^d(1+c)^{\operatorname{rank}_{\mathbb R}H}\). The last power is the real Jacobian for \(v\). The map is bijective because scaling the normal displacement from \(r\) by \(1+c>0\) preserves the projecting face and the projected point.
* The wedge product in the pullback gives the complex determinant of the antiholomorphic derivatives of \(\bar W\), with no squared modulus. At the initial graph \((\mathrm i/2)\,dz\wedge d\bar z=dx\wedge dy\), giving the declared orientation. Piecewise Stokes is legitimate for fixed \(n\). The cells are finite in number and the shared graphs agree, and the outer boundary has Gaussian decay uniform over the deformation parameter.
* The shifted Gaussian estimate uses \(r=v-y/\epsilon\), so the cost is \(2R\beta+\beta^2/\epsilon\) per \(n\), tending to zero after the upper limit in \(n\). The factor \(\epsilon^d\) in the Jacobian is needed for exact mass one. There is no exponential ambient-volume loss.
* For \(N=n-l\), \(j\le\delta n-l\) implies \(N-j\ge(1-\delta)n\). The far-center bound is unchanged. The complementary tail costs at most
  \[
  2^{-\delta n/2}(1+5\gamma+2^{k+1}\eta^3)^N
  \]
  for \(l\le\delta n/2\). Its exponent is strictly negative for sufficiently small \(\delta\), then small \(\gamma\), since \(\eta=\delta^{2/5}\). The off-center \(|X(u)|\) gain uses \(N\ge n/2\), and the radial and nonflat gains still use the full \(n\) from the coefficient pairing. The bounded-ball penalty is at most \((C_0(R/\gamma)^k)^l\). Choose \(\epsilon,R,\tau\) with the tail factor \(3C_0\) first, then \(\lambda_0\) to absorb this penalty. There is no circular choice of constants.

## 3. Rigidity, derivative entropy and composite orders

Every rationally independent subset of cube rows extends to four cube rows with determinant \(\pm1\) or \(\pm2\). In particular the independent labels are jointly uniform over \(\mathbb Z/n\mathbb Z\), every consistent prescription on a rank-\(r\) set has probability \(n^{-r}\), and a linear equation among its columns has at most \(n^{|J|-r}\) solutions. For the probability equality, use a maximal independent subset and extend it to a full basis. All other prescribed rows have coordinates in that span with denominators dividing two. This also explains why the exact solution count on a plane is \(n-1\) with all four frequencies nonzero. The plane is a parallelogram and its relation has coefficients \(1,1,-1,-1\) in appropriate order. A rank computed over \(\mathbb Q\) without the unit-minor check would be insufficient.

The normalized single-position tensor of the cube is the unweighted sum over \(u\in G^4\), since \((\sqrt n)^8=n^4\). Given a complementary basis decomposition, the two products in the near-equality argument have \(L^2\)-norm one. Replacing their factors by unit phases costs at most \(\sqrt{8\kappa}\) in total, so the product phase lies within \(3\sqrt{2\kappa}\) of a scalar. Each fixed multiplicative difference doubles this bound at most. The three opposite-face shifts on a chosen vertex have increments \(\pm b_a\), and they kill all other factors. Hence the derivative lemma applies with \(24\sqrt{2\kappa}\), uniformly in every shift. Its character-map step is exact since distinct unit multiples of characters have distance \(\sqrt2\), and the symmetry step follows by averaging the squared distance of a character from one.

The normalized product phase is now within \(O(\sqrt\kappa)\) of a unit constant. A nontrivial bicharacter has kernel index at least five on \(G^a\), which gives the uniform phase gap. Thus the product is identically one. Polarization is valid since \(2\) is a unit. Evaluating squarefree monomials on the Boolean cube gives a unimodular triangular matrix, leaving one free quadratic coefficient and four linear ones. This proves the count \(n^5\) and excludes extra solutions from zero divisors. A prescribed normalized phase cannot move to a distinct normalized phase even up to a scalar, as their distance is at least \(\sqrt{2-2/\sqrt5}\). Thus the only possible centers in a restricted tensor are exact completions, with a uniform gap even when the completion set is empty.

For the cube derivative, the only covariances in a fixed output entry require a repeated label in a sampled slot \(j\). If \(a,b\) are the fixed labels at \(i,j\), extend \(i,j\) to a basis with \(k,l\) and call its complementary basis \(C\). The square of the inner sum is bounded by
\[
 \left(\sum_{u:M_i=a,M_j=b}|z_k(M_k)z_l(M_l)|^2\right)
 \left(\sum_{u:M_i=a,M_j=b}\prod_{\omega\in C}|z_\omega(M_\omega)|^2\right).
\]
The first factor is at most one for each \(a,b\), and the second sums to at most one over \(a,b\). The sampled slot supplies \(K^2/n\). Consequently the total expected squared error per expansion term is at most \(7n^{-7/16}\). A mesh of size \(c\alpha\rho^6\) on radius-\(\rho^{-1}\) support balls gives the asserted net by telescoping the seven factors. The support and variance estimates can be imposed simultaneously by Markov's inequality. The \(128\) terms only change the constant. For the four-form sampling lemma the three contributions \(3/m,3n/m^2,n^2/m^3\) are bounded respectively by \(3\alpha^2/B,3\alpha^2/B^2,\alpha^2/B^3\) in its stated range. These bounds are all uniform under fixing some inputs.

## 4. Checks of the draft's moment computations and inverse statement

In the original random-order argument the witness count with multiplicity is legitimate because the selected slots are distinct and any three are independent, even when their labels have a common witness position. At \(m=4\), strictness in a single position gives an order with integer \(S=\sum_i q_i>(12-s')/2\). Therefore \(S+\lceil s'/2\rceil-4\ge3\), with either parity of \(s'\). The common-witness argument works when the omitted witness alone is earlier, because at most two among the selected slots can then be seen. The two disjoint planes in the residual force each slot to have exactly two active positions. There are \(3\cdot12=36\) assignments, with the first pair distinguished for example by the least position.

For \(m=2\), each plane contributes \(\binom n2(n-1)^{-3}\). For all eight slots together, there are \(n^4+O(n^3)\) allowed frequency tuples since deleting any one row still leaves rank four. For \(m=3\), the second-row set \(B=(V\setminus J)\cup A\) is correct. Entries outside it are determined as either zero or the negative of a first-row frequency. The sum of ranks is at least six even for composite \(n\), by the unit-minor argument above. This leaves \(O(n^{2+a})\) choices and gives \(O(n^{-3})\) after the projection factors and choice of positions. The terms of order \(n^{-2}\) inside the residual sum are \(1/2\) from \(m=2\) and \(3/2\) from \(m=4\). Multiplication by \(n^5\) gives \(2n^3+O(n^2)\). The corresponding full-cube correction is \(6/n\).

The inverse corollary uses the absolute \(U^3\) error, which is essential at the exponential threshold. One can conjugate the test first since \(F,F_s\) are real. This explains the signs \(M-qI\) and \(\ell-r\mathbf1\). After conditioning on \(x_A\), let \(P=N_{BB}\) and \(b=(\ell-r\mathbf1)_B+2N_{BA}x_A\). The squared absolute mean of the remaining phase equals
\[
 n^{-|B|}\sum_{h\in\ker P} e_n(b\cdot h)
   =|\operatorname{im}P|^{-1}\mathbf1_{b\in\operatorname{im}P}.
\]
Indeed \(2\) is invertible and \((\ker P)^\perp=\operatorname{im}P\) by the perfect pairing and symmetry. A nonzero summand gives the stated full-row image condition by moving the \(x_A\) term to the other side. If all such summands fail the image-size bound, the total is at most \(n^2\exp(-3\eta n/8)\) with the chosen \(\lambda\), contradicting \(e^{-cn}/2\) for \(c<\min(c_\lambda,\eta/4)\). For diagonal \(M\) the additional exceptions number at most \(\eta n/(2\log 5)\) on applying the corollary with \(\eta/2\). This makes the total less than \(\eta n\). No rank over a composite ring is implicitly assumed.

## 5. Alternative proof and a sharper fixed-cutoff result

The following strengthening is optional. For any fixed \(s\ge0\), put \(r=\lfloor s/2\rfloor+1\). Then the same mixed localization gives
\[
 \boxed{\displaystyle
 \|F-F_s\|_{U^3}^8
 = n^{5-2r}\left(C_r+O_s(n^{-1})\right),\qquad
 C_r=[z^r]\exp(z/2)
 \left(\sum_{j\ge0}\frac{z^j}{4^j(j!)^2}\right)^6 .}
\]
In particular \(C_1=2\) and \(C_2=61/32\). The proof also gives the original full-cube \(6/n\) term directly.

### Reverse the order of exposure

Fix a surviving support and a realization of the \(m\) underlying cells. At position \(i\) let \(J_i\) be its set of \(k_i\ge4\) active slots. Write \(T=\sum_i k_i=\sum_\omega |A_\omega|\). For an exposure order \(\sigma\) let \(P_i\) be the slots whose active label at \(i\) also occurs earlier, and let \(Q_i\) be those for which it also occurs later. Let \(d_i=|J_i\setminus(P_i\cup Q_i)|\). Put
\[
 S(\sigma)=\sum_i\operatorname{rank}P_i,\qquad
 e=\sum_i |P_i\cap Q_i|
   =\sum_{\omega}\sum_{\text{active fibers }D}(|D|-2)_+ .
\]
The last expression is independent of the order. Let \(s_\omega\) denote the number of singleton fibers in slot \(\omega\), let \(s'=\sum_\omega s_\omega=\sum_i d_i\), let \(p_o\) count the odd \(s_\omega\), and let \(o\) count the odd \(|A_\omega|\). The fiber estimate before pooling the slots bounds the absolute weight by
\[
 C^m(m/n)^h,\qquad
 h=\sum_\omega\lceil s_\omega/2\rceil=(s'+p_o)/2 .
\]
Each odd support has an odd number of singleton fibers or at least one odd fiber of size at least three, so \(p_o+e\ge o\).

By submodularity of rational rank and \(\operatorname{rank}D\ge |D|/2\) for every subset of the cube,
\[
 \operatorname{rank}P_i+\operatorname{rank}Q_i+d_i
 \ge \operatorname{rank}J_i+\tfrac12|P_i\cap Q_i|.
\]
Also \(\operatorname{rank}J_i\ge3\) and \(\operatorname{rank}J_i\ge 2+k_i/4\). In each pair of opposite orders choose the one maximizing \(S\). Since the reversed order exchanges \(P_i,Q_i\), at least half the orders satisfy
\[
 S+h-m\ \ge\
 \max\left(\tfrac m2,\ \tfrac T8+\tfrac e4+\tfrac{p_o}2\right)
 \ \ge\ \max\left(\tfrac m2,\ \tfrac{T+2o}{8}\right).
 \tag{1}
\]
For a fixed order, specifying the subsets \(P_i\) gives at most \(m^{S}n^{4m-S}\) assignments exactly as in the draft. Sum over these specifications, the supports, and the \(O(m+1)\) possible values of \(h\), then divide by \(n^{4m}\) and include \(\binom nm\). The factor two for good orders is absorbed into \(C^m\). Thus one may use any common lower bound for the integer \(S+h-m\) in (1) as the exponent of \(m/n\) in the sparse estimate.

For a residual support every slot has size \(>s\). Then
\[
 |A_\omega|+2\mathbf1_{|A_\omega|\text{ odd}}\ge2r,
\]
with equality only at \(|A_\omega|=2r\). Therefore the exponent is at least \(2r\), and at least \(2r+1\) if any support size differs from \(2r\). For \(m\ge4r+1\) the original \(m/2\) bound already gives \(O_s(n^{-2r-1})\) after summation, since \(C\sqrt\delta<1\) may be imposed. We henceforth need only finitely many \(m\le4r\).

### Equality forces matched pairs

For fixed \(m\) a single order with \(S+h-m>2r\) suffices to contribute \(O_s(n^{-2r-1})\), since summing over all \(m!\) orders costs only a constant. Assume all eight supports have size \(2r\). Strictness in \(\operatorname{rank}J_i\ge 2+k_i/4\) already supplies such an order. Thus every \(J_i\) is a four-vertex plane or the full cube. Each of these sets retains its rank on deleting a single slot, so \(d_i>0\) gives
\(\operatorname{rank}(P_i\cup Q_i)+d_i>\operatorname{rank}J_i\).
It remains to consider positions where every active label repeats.

If a position has two distinct witness positions, take an order with one witness before it and one after. Then \(P_i,Q_i\) are both nonempty with union \(J_i\), and their ranks sum to strictly more than \(\operatorname{rank}J_i\). For a plane this follows because all triples are independent. For the full cube, either one set has at least five elements, giving rank four already, or both sets have size four and each has rank at least three. Choosing the better order of this reversed pair gives strictness in (1) at the threshold \(2r\).

Consequently every leading realization has each position sharing all its active labels with one single other position. The partner has the identical active set and shares no active label with any third position. The realization determines a unique matching, whose pairs are labelled by planes or the full cube.

### Evaluate the matching contribution

Let \(\mathcal P\) consist of the twelve planes and \(V\). Suppose there are \(a\) pairs with assigned sets \(J_1,\ldots,J_a\in\mathcal P\), covering each cube vertex exactly \(r\) times. The probability of the required coincidences is \(n^{-\sum_j\operatorname{rank}J_j}\). Conditioned on these coincidences, labels in different pairs are independent and each common label is uniform, by translation invariance or conditioning on the first cell. Excluding additional coincidences across pairs in the same active slot costs relative \(O_s(n^{-1})\). Each active fiber has size two, so the projection in each slot equals
\[
 (-1)^r\mathsf U((2z-1)^r)=(-1)^r(1+O_s(n^{-1})).
\]
The product over eight slots is \(1+O_s(n^{-1})\). Since \(\sum_j(\operatorname{rank}J_j-2)=\sum_j|J_j|/4=2r\), choosing the matching on positions in \((n)_{2a}/(2^a a!)\) ways gives the coefficient
\[
 C_r=[\prod_{\omega\in V}x_\omega^r]
       \exp\left(\frac12\sum_{J\in\mathcal P}\prod_{\omega\in J}x_\omega\right).
\]
Here matching pairs are ordered by their least positions when assigning the sequence of sets. Different matchings for the same supports yield disjoint leading realizations by uniqueness of the partners.

The twelve planes form six complementary pairs, with indicators \((1\pm\chi)/2\) for the six distinct Walsh characters of weights one and two on \(\{0,1\}^3\). For constant coverage, orthogonality forces equal multiplicity for the two planes in each complementary pair. A full-cube pair contributes one unit of coverage and weight \(1/2\). Using both planes of a fixed direction \(j\) times contributes \(j\) units and weight \(1/(4^j(j!)^2)\). This gives the univariate coefficient displayed above. Multiplying by \(n^5\) in the mixed formula proves the claimed expansion.

For \(r=1\), one full-cube pair contributes \(1/2\), and two complementary plane pairs contribute \(6/4=3/2\). For the original full cube, the empty supports contribute one. All \(m\ge3\) give \(O(n^{-2})\) by (1). At \(m=2\) the only order-\(n^{-1}\) possibilities are a single coincident plane pair, by the same rank and singleton test at threshold one. Their contribution is \(12\binom n2 n^{-3}=6/n+O(n^{-2})\). This recovers both moments in the draft without separate frequency counts.
