# Independent referee audit of the cyclic proof

I read the 324-line version of `paper/elementary.tex` with SHA-256
`2a0a31a0a961c66dbb5aed134050352db790aae04132db9d700ac2f31e383ff9`.
I also inspected the preamble and all eight rendered pages. Line numbers refer
to that version. I used no other draft, review or external source. This audit
covers the mathematics and typesetting. The historical and bibliographic
claims were outside its scope.

**Verdict.** I found no mathematical gap in the argument for
\[
 T(n)=e^{-3/2} n^3\frac{(n!)^3}{n^{2n}}
       \left(1+\frac2n+O(n^{-2})\right),\qquad (n,6)=1.
\]
In particular, the Gaussian integral has the required normalization, the
deformation costs only a subexponential factor after normalization, the rank
argument works for signed measures, and the determinant bound is uniform over
composite orders. The proof is quite compressed. I give explicit checks
below, including simultaneous choices of all the small parameters. I found
one concrete typesetting defect and a few places where stating an extra
identity would help a reader audit the argument. This is an informal
mathematical review.

## 1. Board counts and derivative nets, lines 16–49

* Let \(S_j=\sum_{x\in G}x^j\). The first diagonal gives \(2S_1=S_1\),
  hence odd order. The diagonal square sums give \(4S_2=2S_2\). For odd
  \(n\), this implies \(S_2=0\). If \(3\mid n\), the factor
  \((n-1)(2n-1)/6\) in \(S_2/n\) is nonintegral. For the allowed orders
  the integer sums of first and second powers are both divisible by \(n\).
  The sign change between \(x-y\) and \(f(x)-x\) is harmless.
* For any division into two pairs, the determinants of the two label maps
  are units. In the unnormalized cell sum, the squared norm of the product
  on slots \(i,j\) is exactly \(\|z_i\|^2\|z_j\|^2\). This accounts for
  the absence of a power of \(n\) in the Cauchy–Schwarz bound. Squarefree
  extraction from \(X^n\) counts all \(n!\) orders of each board once.
* In the sparse sampling step fix one output coordinate \(t\). Distinct
  cells with \(L_i=t\) have different labels in each other slot, so their
  sampled summands are independent even if some numerical inputs agree.
  Correlations between different \(t\)'s never enter the expected squared
  Euclidean norm. If \(b_j=|a_j|^2\) for the three entries of a cell,
  the variance of its sampled product is at most
  \(\prod_j(b_j+1/m)-\prod_jb_j\). Summing over cells gives the stated
  \(3/m+3n/m^2+n^2/m^3\). The last term is \(B^{-3}\). It need only be
  small at fixed mesh.
* The six bad support and norm events have combined probability at most
  \(6/20\). The bad output event has probability at most \(16/\alpha^2\)
  times the variance bound, which can be made less than \(1/2\). The
  sampled inputs can have norm larger than one. The homogeneous
  multilinear bound gives an output change at most
  \(3R_0^2\alpha/(12R_0^2)=\alpha/4\) upon rounding within the support
  balls. The real dimension per support is at most \(40m\), and
  \(R_0=O_B(n^{1/6})\). The lists of possible rounded inputs are
  deterministic and common to all target derivatives. Recentring the
  occupied output balls doubles the \(\alpha/2\) radius and ensures unit
  norm bounds at the centres. Thus a fixed, arbitrarily small mesh still
  gives \(\log|E|=O_\alpha(n^{2/3}\log n)=o(n)\).

## 2. Rigidity and multiplicity, lines 52–88

* For \(V_i\) as in the draft, set
  \(s_i=\||u_i|-n^{-1/2}\mathbf1\|\). Replacing the scaled product in
  slots 1 and 2 by \(V_1V_2\) costs at most \(s_1+s_2\) in probability
  \(L^2\), by pair independence. The other pair costs at most \(s_3+s_4\).
  Near equality in Cauchy–Schwarz costs \(\sqrt{2\kappa}\), with the second
  product conjugated. Multiplying the resulting comparison of unit phases
  by \(V_3V_4\) gives total cost
  \((2+\sqrt2)\sqrt\kappa<4\sqrt\kappa\).
* All differences are taken on unit phases. Each shift increases the
  distance by at most a factor two. For every specified increment of
  \(L_i\), the required shift in \(\ker L_j\) exists by bijectivity of
  \((L_i,L_j)\). The three choices are independent of one another, so the
  bound \(32\sqrt\kappa\) is uniform in the three increments. This
  uniformity justifies the pointwise additivity argument for \(\omega\).
* Write \(\widehat f(\xi)=\mathbb E_x f(x)e_n(-\xi x)\). Then
  \(\mathbb E_x\Delta_bf(x)=\sum_\xi|\widehat f(\xi)|^2e_n(\xi b)\).
  The fourth moment follows on averaging its squared modulus. With
  \(\sum_\xi|\widehat f(\xi)|^2=1\), the maximal squared modulus is at
  least the fourth moment. The squared distance to the best scalar
  multiple of the corresponding character is bounded by
  \(2-2\sqrt{1-\lambda^2/2}\le\lambda^2\). Two distinct frequencies with
  arbitrary scalar phases have distance \(\sqrt2\). The three errors in
  the cocycle identity total at most \(3\lambda\). Thus \(\omega\) is
  additive and has the form \(2q_i a\) on this cyclic group. Removing
  \(q_i x^2\) identifies the modulus of the chosen Fourier coefficient
  exactly with \(|\mathbb E_x\Delta_aW(x)|\), so the second use of the
  fourth moment is valid.
* A nonzero quadratic part has a nonzero linear map of gradients of
  differences since 2 is a unit. Its image has at least five elements
  because the prime divisors of \(n\) are at least five. The squared
  phase mean is bounded by the kernel proportion, even for coefficients
  that are zero divisors. A nonconstant linear phase has zero mean. Hence
  a phase closer than \(\sqrt{2-2/\sqrt5}\) to a constant unit phase
  must be constant. Absorbing the four arbitrary scalar phases into the
  comparison constant leaves a polynomial phase with value one at zero.
* Vanishing of the mixed coefficient gives \(2(q_3-q_4)=0\), and the
  pure quadratic terms give \(q_1=q_2=-q_3-q_4\). The two linear terms
  give \(r_1=-r_3-r_4,\ r_2=-r_3+r_4\). These coefficient tests are
  justified by second and first differences over the ring. The normalized
  phases in slots 3 and 4 recover the three parameters uniquely, even up
  to constant phase multiples, by evaluation at zero and differencing.
  This proves the count \(n^3\). Distinct tuples differ in some slot by
  at least \(\sqrt{2-2/\sqrt5}\) even after phase rotations. Two
  neighbourhoods of radius \(\eta\) intersecting would force this distance
  below \(2\sqrt2\,\eta\). Finally the distance to the four projection
  lines is at most \((\sum_i(s_i+\lambda)^2)^{1/2}\le\sqrt\kappa+2\lambda\).
* A replacement \(v_i\perp h_i\) has \(\mathbb E_x(v_i(x)/h_i(x))=0\).
  Two such ratios on distinct labels are independent. This checks the
  vanishing of the linear and bilinear transverse terms used later.

## 3. Gaussian extraction, lines 92–142

I checked the orientation, normalization and dimension separately.

1. The embedding has real parameter dimension \(2d\) and target complex
   dimension \(2d\). The holomorphic top form is closed. In paired
   coordinates \((i/2)\,dr_j\wedge d\overline r_j\) is positive area.
   Grouping all first components and all second components in the
   determinant applies the same permutation to rows and columns. At
   \(t=0\) the matrix is \(\operatorname{diag}(I_d,\varepsilon I_d)\).
   With its determinant the Gaussian density is exactly
   \((n\varepsilon/\pi)^d e^{-n\varepsilon\|r\|^2}\).
2. In a single variable, the angular integral of
   \(r^a\sqrt n\,\varepsilon\overline r\) vanishes unless \(a=1\).
   Then the expectation is
   \(\sqrt n\,\varepsilon/(n\varepsilon)=n^{-1/2}\).
   The product is \(n^{-d/2}=n^{-2n}\), as required by the coefficient
   definition. There is no additional factorial.
3. For fixed \(n\), the entire homotopy has
   \[
   \operatorname{Re}(z\cdot w)
   =\varepsilon\|r\|^2+t(1+\varepsilon)(r,y)_{\mathbb R}
       +t^2\|y\|^2\ge\varepsilon\|r\|^2.
   \]
   Convexity with \(\Psi(0)=0\) and evenness give \((r,y)_{\mathbb R}\ge0\).
   The lateral integral on radius \(s\) is bounded by a polynomial in
   \(s\) times \(e^{-n\varepsilon s^2}\), since \(y,H\) are bounded at
   fixed \(n\). Stokes applies to the pulled back form on the product
   of the ball and the interval. No injectivity hypothesis or uniform
   limit in \(n\) is needed.
4. Put \(x=(\operatorname{Re}r,\operatorname{Im}r)\) as a real column.
   Then \(d(r,\bar r)=\sqrt2 U\,dx\) and
   \(d(y,\bar y)=\sqrt2 U H\,dx\). Substitution gives \(UHU^*\) for
   the additional matrix in the complex differential basis, with both
   \(\sqrt2\) factors cancelling. The covariance is real positive
   semidefinite, so \(B+UHU^*\) is Hermitian positive definite. In
   particular the determinant has no unknown phase. The bound is
   \[
    \log(J/\varepsilon^d)
      \le \operatorname{tr}(B^{-1}UHU^*)
      \le \varepsilon^{-1}\operatorname{tr}H
      \le \varepsilon^{-1}DL_*.
   \]
   The last step uses \(\operatorname{tr}\operatorname{Cov}(s)
   =\mathbb E\|s\|^2-\|\mathbb E s\|^2\le1\). This avoids a dimension
   factor in the trace. With all parameters fixed before \(n\) grows,
   the right side is \(o(n)\) uniformly in \(r\).

## 4. Uniform gap and tail, lines 144–198

On \(\|z\|\le R\), positivity of \((r,y)_{\mathbb R}\) gives
\(\|r\|,\|y\|\le R\). The maximal real pairing with a net point is at
most \(\Psi(r)+(\log|E|)/L_*\le R^2/D+\tau/4=\tau/2\). One can rotate
the desired derivative first, since the whole derivative set is closed
under phases. The approximation costs at most \(R\tau/(2R)=\tau/2\).
This establishes the bound on the *complex modulus* of each pairing.
The derivative at the complementary \(h_j\)'s is \(h_i\) by equality
in Cauchy–Schwarz and \(X(h)=1\). The telescoping estimates for \(X\)
and \(A_h\) each have four terms of size at most \(\tau R^3\). Dividing
by \(V\ge\gamma^4\) gives ratio errors \(\gamma,\gamma,2\gamma\) for
\(X,A_h,B_h\), including the case of a zero block of \(y\).

For a far tuple write \(a_i=1-|\langle u_i,h_i\rangle|^2\). Then
\(|A_h(u)|=\prod_i\sqrt{1-a_i}\le e^{-\eta^2/2}\). Choose
\(\gamma\le e^{-\eta^2/3}-e^{-\eta^2/2}\) and \(\gamma\le1/2\).
The two bounds on the normalized factors are \(e^{-\eta^2/3}\) and
\(3\). Since \(\mathsf h(\delta)+\delta\log 3=o(\eta^2)\), the asserted
gain \(\eta^2/5\) in the exponent follows. For a near tuple the pure
projection term is exactly \(A_h(u)\). At most five terms involving
three or four perpendicular vectors remain once the vanishing terms
are removed. Even the stated looser bound \(16\eta^3\) works. For
\(j>\lfloor\delta n\rfloor\) the weight \(2^{j-\delta n}\) is at
least one. Summing the weighted binomial gives the gain
\(\delta\log 2/2\) provided \(5\gamma+32\eta^3\le\delta\log 2/2\).
The integer cutoff does not alter this bound.

For a unit vector \(a\), the mean of \(\sqrt n|a(x)|-1\) is exactly
\(-\||a|-n^{-1/2}\mathbf1\|^2/2\). The logarithmic inequality therefore
gives the geometric mean bound, also by continuity at zero entries.
If every \(\rho_i\ge1/2\) and \(\gamma<1/2\), then all \(W_i\ne0\) and
\[
 \sqrt{M(w^*)}\ge\sqrt{M(u)}
     -\left(\sum_i\|w_i^*-u_i\|^2\right)^{1/2}
 \ge\sqrt{M(u)}-4\|W-y\|\ge\sqrt{M(u)}-4\gamma.
\]
Hence \(4\gamma\le(1-1/\sqrt2)\sqrt\kappa\) suffices for the claimed
\(M(w^*)\) gain when \(M(u)>\kappa\). If a block is small, the radial
penalty is at least \(1/4\) and no normalization of that block is needed.

Here is a direct bound combining the cases, which could replace the
compressed transition at line 186. Put
\[
 b_*=\min\{\eta^2/5,\ \delta\log2/2,\ \kappa/4,\ 1/4\}.
\]
After choosing \(\gamma\) as above, require \(9\gamma\le b_*/4\).
Each far \(P_h\) and the near residual \(X^n-P_h\), when present, has a
gain at least \(b_*\) before the radial correction. If all tuples are
far, the remaining \(X^n\) has one of the three gains
\(\kappa,\ 1/4,\ \kappa/4\), up to an additive error \(\gamma\) in the
exponent. These follow respectively from
\(1-\kappa+\gamma\le e^{-\kappa+\gamma}\), a small radial block, or the
geometric mean estimate. In the latter two cases use \(1+\gamma\le
e^\gamma\). The radial estimate contributes \(8\gamma\) in all cases.
Thus
\[
 |P(z)Q(\bar W)|e^{-n\|y\|^2}
 \le (1+n^3)e^{(-4-b_*+9\gamma)n}
 \le e^{-(4+b_*/2)n}
\]
for large \(n\). The remaining Gaussian integrates to one after including
\((n/\pi)^d\varepsilon^d\). The extra factor \(e^{o(n)}\) is absorbed
by reducing the gain.

On the tail, \(\|W\|\le\|z\|=\rho\) and
\[
 \operatorname{Re}\langle z,W\rangle-\varepsilon\rho^2
 =(1-\varepsilon)\big((r,y)_{\mathbb R}+\|y\|^2\big)\ge0.
\]
Use \(\rho\ge\|r\|\), reserve half the Gaussian, and integrate it to
get \(2^d=(2^4)^n\) after normalization. The polynomial factors satisfy
\(|P|\le(1+n^3)3^n\rho^{4n}\) and \(|Q|\le\rho^{4n}\). Once
\(\varepsilon<1/64\), the critical point \(\sqrt{8/\varepsilon}\)
lies below \(R\). The bracket at line 196 equals
\(48\varepsilon^{-6}\exp(-1/(2\sqrt\varepsilon))\), which tends to
zero. This bound applies even where \(r\) is small and \(y\) is large.

### A simultaneous choice of constants

One can use the following very conservative choices to check every
dependency. They have no practical significance for finite \(n\).
\[
 \delta=e^{-100},\quad \eta=e^{-40},\quad
 \kappa=(\eta/128)^2,\quad \gamma=e^{-110},\quad
 \varepsilon=\gamma^4,\quad R=\gamma^{-3},\quad
 \tau=\gamma^5/(4R^3).
\]
Then \(\lambda=\eta/4\), \(\sqrt\kappa+2\lambda<\eta\), and the phase
mean test and separation inequalities hold. The entropy bound follows
from \(\mathsf h(\delta)\le\delta(1+\log(1/\delta))\). The two
ratios \(\delta/\eta^2\) and \(\eta^3/\delta\) both equal \(e^{-20}\).
The above restrictions on \(\gamma\) hold, \(\varepsilon R=\gamma\),
and the tail bracket is below \(e^{-5}\). With \(C=512\) in the
connected estimate below, \(8C\sqrt\delta<1\). Only after fixing these
constants does \(n\) tend to infinity. This shows the large constants
in the net and in the Jacobian cause no circularity. For example
\(b=b_*/4\) works for large enough \(n\).

## 5. Transfer to signed rows, lines 200–227

For the phase substitution the cell product is one, and
\(\langle\phi_i z_i,h_i\rangle=n^{-1/2}\sum_x z_i(x)\).
The squarefree monomial picks up
\(\prod_i e_n(q_i S_2+r_i S_1)=1\). All \(n^3\) main coefficients are
equal. Since \(p\ge e^{-n}\), dividing the absolute error by \(n^3p^4\)
retains an exponential saving.

Under the two row laws the products of entries have means \(X/n^2\)
and \(A_0/n^2\). Their \(n\) row factors cancel the \(n^{-2n}\)
prefactor exactly. Given \(m\) fixed injective rows the probability of
completing one independent label column is
\[
 (n-m)!/n^{n-m}=p U_m.
\]
This holds for each fixed label array before integration against the
signed rows. The factor in front of \(W_m\) is therefore
\(\binom nm n^{-m}U_m^4=U_m^3/m!\). Likewise a partial completion from
\(j\) to \(m\) in one column has probability
\(\prod_{i=j}^{m-1}(1-i/n)=U_j/U_m\) for \(m\le n\). Expanding the
signed factors gives (4.2) with the displayed signs.

The exponential identity (4.3) is coefficientwise finite. A fixed graph
has factorized sign, integral and normalization on its connected
components, including any isolated vertex whose integral is zero.
There is no convergence requirement at this step. It would be useful to
define \(U_m\) explicitly only for \(0\le m\le n\). The other two
quantities \(H_m,W_m\) are naturally zero for \(m>n\), so the infinite
formal power series for \(W_m\) is well-defined.

## 6. Connected ranks, lines 229–246

I checked the argument on the completed coloured graph. Completion
preserves the equality event and the rational span by telescoping along
paths. It is used only in the rank proof. The signs in the original
inclusion–exclusion continue to refer to the original attack sets.
Every marginal of \(\mu\) on at most two labels is zero as a measure.
Integrating out a vertex incident to at most two colours kills the whole
integral, even if it has many neighbours of those colours.

* In the case without a cut vertex, begin with an ordered pair of
  adjacent vertices. A component of the unordered remainder must have
  at least two distinct attachments to the ordered set. Removing a sole
  attachment would disconnect it from at least one remaining ordered
  vertex. A simple path between two attachments through the component
  can be oriented according to their order, and its interior inserted
  between them. Previous internal vertices retain both an earlier and a
  later neighbour. The size-two case already has the required order.
* In a linear dependence consider the last vertex incident to a vector
  with a nonzero coefficient. Only the vectors selected at that vertex
  can contribute to its coordinate block. There are at most two,
  in distinct directions that are independent over \(\mathbb Q\).
  The forward and reverse counts sum to at least
  \(3(m-2)+4=3m-2\), so the larger count is at least \(q_m\). Colours
  that occur both earlier and later are allowed in this inequality.
* At a cut vertex \(v\), the completed cliques force the incident colour
  sets of distinct components of \(S-v\) to be disjoint. Some component
  \(A\) therefore uses only \(d'=1\) or 2 boundary colours. For fixed
  boundary labels, integrate over all rows in \(A\) including their
  attachments. Translation of all those rows by a common \(L(x,y)\)
  preserves both summands of \(\mu\) and all internal comparisons.
  Such translations act transitively on the \(d'\) boundary labels,
  including arbitrary prescribed labels of \(v\) outside the support of
  \(\nu\). The resulting function is constant. Averaging the boundary
  labels against independent uniforms evaluates this constant as
  \(n^{-d'}D(S_A)\), since the neighbours in each attaching colour are
  already equal inside \(A\). Integrating the remaining rows gives the
  formula \(D(S)=n^{-d'}D(S_A)D(S_B)\).
* In the rational comparison space, two crossing comparisons of the
  same colour agree up to sign modulo internal comparisons. Testing on
  translations of every row of \(A\) by the same rational vector, with
  \(B\) fixed, shows that the \(d'\) representatives are independent
  modulo the internal span. Internal spans of \(A,B\) have disjoint
  supports. Both restricted integrals are nonzero, excluding singleton
  factors. The induction gives
  \(r(S)\ge 3m/2-2+d'\ge3m/2-1\), and integrality gives the ceiling.

## 7. Cancellation and composite orders, lines 248–271

There are two sensitive order-of-operations issues here. The draft
handles both correctly.

1. Each low-rank connected term vanishes **after** signed integration.
   It can be dropped from the sum of integrals. Then fix the labels and
   sum over high-rank connected subsets of the present attacks. Scanning
   in one fixed total order gives an independent set \(B\) spanning the
   scanned subset. A comparison crossing two components of \(B\) would
   have nonzero vector sum over one component, while every member of the
   span has zero vector sum there. Connectivity and rank therefore
   depend only on \(B\). All subsets yielding \(B\) consist of \(B\)
   together with any subset of
   \[
     R_B=\{e\in E_*\setminus B:\ 
             v_e\in\operatorname{span}_{\mathbb Q}
               \{v_f:f\in B,\ f<e\}\}.
   \]
   Induction over the scan proves both inclusions. Their signed sum is
   \((-1)^{|B|}(1-1)^{|R_B|}\), interpreted as \((-1)^{|B|}\)
   when \(R_B=\varnothing\). This explains why bounds by independent
   subsets survive the connectivity restriction. Restricting the
   fixed-label sum further to individually nonzero integrals would
   require a new argument and is unnecessary.
2. After this cancellation, take variation in the signed offsets. The
   law with independent uniform offsets is exactly \(\nu_0\), since
   conditional on \(x,y\) the last two labels are independent uniforms.
   The variation factor is at most \(2^m\). For fixed offsets, an
   independent attack set of size \(r\) gives a rationally full row rank
   integer matrix. Fixing the variables outside a nonsingular minor
   leaves a uniform vector in \(G^r\). Unimodular integer row operations
   are invertible modulo every \(n\). Triangularization and back
   substitution bound the solution count by the product of the absolute
   diagonal entries, equal to the absolute determinant. This argument
   allows all pivots to be nonunits. Every row of the original minor
   has length at most 2, so Hadamard bounds the determinant by \(2^r\).
   The resulting probability bound \((2/n)^r\) is uniform in both the
   offsets and the factorization of \(n\).

The number of attacks is \(4\binom m2=2m(m-1)\). For \(r\ge q_m\ge m\),
the binomial estimate gives a geometric majorant \((4em/n)^r\).
Its ratio is at most \(1/2\) in the stated range. With
\(m!\ge(m/e)^m\) the resulting bound is
\[
 2(2e)^m(4e)^{q_m}(m/n)^{q_m-m}.
\]
Here \(q_m-m=\lceil m/2-1\rceil\) and \(q_m\le3m/2\).
Thus \(C=512\) suffices in (4.4) for every \(m\ge2\) in range.

## 8. The small integrals, lines 273–289

Each line through a centre has \(n\) points and any two meet only at the
centre. Its blocked set has size \(4n-3\). For two nonattacking centres,
equal directions give disjoint parallels. The 12 unequal ordered pairs
give distinct points. A coincidence would put a point on two lines of
one centre, forcing that centre onto a line of the other. Thus the third
cell has \(n^2-8n+18\) choices. With three nonattacking centres the count
for a fourth cell is \(n^2-12n+45\) minus the triple intersection.

A point in that intersection cannot itself be a centre. The directions
from it to the centres are unique and pairwise distinct. Hence there are
exactly \(24n^2\) choices of the point and the ordered directions, with
no multiplicity for a fixed point and triple of centres. The map
\((x,y)\mapsto(x-y,x+y)\) has determinant 2 and cycles horizontal,
positive diagonal, vertical and negative diagonal directions. Translation,
a power of this map and relabelling reduce any ordered choice to the
three directions in the text.

For \((a,0),(0,b),(c,c)\), the first two centres require
\(a\ne0,\ b\notin\{0,a,-a\}\). The other conditions exclude
\(0,a,a/2,b,b/2\) for \(c\). The only possible overlaps are
\(a=b/2\) and \(a/2=b\). Either overlap is allowed, and they cannot
occur together, since \(3a\ne0\). This uses only the units 2 and 3.
For each \(a\) there are \((n-3)(n-5)+2\) pairs \((b,c)\).
The divisor for an ordered four-cell probability is \(n^8\). Thus the
subtracted term is
\[
 \frac{24n^2(n-1)((n-3)(n-5)+2)}{n^8}
 =24u^3(1-u)(1-8u+17u^2).
\]

I independently counted ordered nonattacking cells with the first cell
fixed at zero. For each cell \(v\) form the bit set \(A_v\) of cells
sharing none of its four labels. The counts are
\[
 N_2=|A_0|,\quad N_3=\sum_{v\in A_0}|A_0\cap A_v|,\quad
 N_4=\sum_{v\in A_0}\sum_{w\in A_0\cap A_v}|A_0\cap A_v\cap A_w|.
\]
They equal \(n^{2m-2}H_m\) by translation invariance. All of
\(n=1,5,7,11,13,17,19,25,35,49,55\) agreed with the polynomial formulas.
The composite examples were as follows.

| \(n\) | \(N_2\) | \(N_3\) | \(N_4\) |
|---:|---:|---:|---:|
| 25 | 528 | 233,904 | 86,289,888 |
| 35 | 1,088 | 1,047,744 | 889,797,408 |
| 49 | 2,208 | 4,475,616 | 8,313,360,576 |
| 55 | 2,808 | 7,309,224 | 17,611,857,648 |

I expanded (4.2) symbolically and obtained
\[
\begin{aligned}
 H_3&=1-12u+53u^2-96u^3+54u^4,\\
 H_4&=1-24u+242u^2-1296u^3+3807u^4-5568u^5+2838u^6,\\
 W_2&=-3+4u-u^2,\\
 W_3&=48u-240u^2+352u^3-192u^4+32u^5,\\
 W_4&=27-480u+2400u^2+O(u^3).
\end{aligned}
\]
The only disconnected nonzero contributions through four vertices are
the three pairings at order four. Subtracting \(3W_2^2\) gives
\(C_4=-408u+2334u^2+O(u^3)\).

## 9. Completing the asymptotic, lines 291–310

Write \(\|F\|_8=\sum_m8^m|[t^m]F|\). This algebra norm controls both
evaluation and the second derivative at \(t=1\) since
\(\sup_m m(m-1)8^{-m}<\infty\). For \(a\ge5\), the exponent
\(\lceil a/2-1\rceil\ge2\), so the discarded connected contribution
is at most
\[
 n^{-2}\sum_{a\ge5}a^2(8C)^a\delta^{\lceil a/2-1\rceil-2}.
\]
The series converges if \(8C\sqrt\delta<1\). The exponential can
therefore be expanded in this norm with error \(O(u^2)\). The
coefficient of \(u\) in the exponent is
\(2t^2+8t^3-17t^4\). In particular \(\|F_M\|_8=O(1)\) uniformly.

For \(m\le M\) and \(0\le x\le u\), let
\(A(x)=\prod_{j<m}(1-jx)^{-3}\), with \(j\) starting at zero.
Then
\[
 A\le(1-\delta)^{-3m}\le2^m,\quad
 (\log A)'=3\sum_{j<m}\frac j{1-jx}=O(m^2),\quad
 (\log A)''=3\sum_{j<m}\frac{j^2}{(1-jx)^2}=O(m^3).
\]
Thus \(A''=O(2^m(1+m)^4)\) and \(A'(0)=3m(m-1)/2\).
The summed Taylor remainder is bounded by a constant times
\(u^2\|F_M\|_8\sup_m (1+m)^4/4^m\). The two extended sums beyond \(M\)
cost \(O(4^{-M}\|F_M\|_8)\), exponentially small for fixed \(\delta\).
Only the coefficients of \(F_M\) are extended. There is no appeal to the
rank estimate outside its range or to values of \(U_m\) beyond \(n\).

Since \(g''(1)=6g(1)\), the relative coefficient is
\(2+8-17+9=2\). Finally
\[
 \frac{n^{2n}}{n!}\,n^3p^4
    = n^3\frac{(n!)^3}{n^{2n}}.
\]
This verifies the leading constant, symmetry factor, sign of the correction
and size of the relative error.

## 10. Suggested edits

1. **Correct the cross-references.** On pages 4, 5 and 7 the PDF calls
   Lemma 2.1, Proposition 3.1 and Lemma 4.1 “Theorem” in the running
   text. The corresponding lines are 145, 152, 198, 202 and 254.
   I tested replacing the relevant automatic references in a temporary
   copy by `Lemma~\ref{lem:stable}`,
   `Proposition~\ref{prop:loc}` and `Lemma~\ref{lem:rank}`.
   A two-pass build gave the intended names and no overfull boxes.
2. **State the domain of \(U_m\)** on line 210. Keeping \(H_m,W_m\)
   defined for all \(m\ge0\) makes the formal identity unambiguous.
3. **Make the gain explicit** near line 186. The bound with \(b_*\)
   in section 4 above and the one-line estimate for \(\sqrt{M(w^*)}\)
   would show directly that all the fixed small parameters are compatible.
   The numerical choices are unnecessary in the paper.
4. **Clarify the order of the graph operations** around lines 234 and
   254. The cliques are only used to prove the rank lemma. The fixed-label
   cancellation keeps every high-rank connected set, including those
   whose individual signed integrals vanish.
5. **Consider showing one intermediate normalization** at line 218 and
   one tail estimate at line 303. The identities
   \(\binom nm n^{-m}U_m^4=U_m^3/m!\) and
   \(\sum_{m>M}(1+m^2)|[t^m]F_M|=O(4^{-M}\|F_M\|_8)\)
   would make two easy-to-misread steps immediately verifiable.

None of these edits changes the mathematical conclusion.

