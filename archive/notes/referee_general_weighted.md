# Independent check of the pair-density theorem and applications to periodic and interval restrictions

I checked Sections 1–9 of [the weighted argument](referee_directions_contour.md), the underlying contour in [directions.tex](../paper/directions.tex), and the parallel computation in [completion.tex](../paper/completion.tex). I find the asymptotic, including the sign of the determinant and the relative \(O(n^{-1})\) error, justified under the stated uniform hypotheses. I give details of the sensitive steps below. All the further results here use the in-repository contour and phase arguments.

The applications include the following.

* One can restrict \(f(x)-2x\) to **any interval of length at least \(\epsilon n\)** on the cyclic board, for primes and composites alike. The leading constant has a convergent product formula depending only on the interval density.
* With a fixed divisor \(q\) of the board order, one can prescribe counts of \(f(x)-2x\) in residue classes modulo \(q\), including some zero counts. The congruences on these counts come from three moments.
* A separate version of the contour with several kinds of rows counts boards in **arbitrary fixed periodic masks**, including masks where the covariance in the weighted theorem is singular. Even two allowed residue classes can be treated. In that example a phase multiplicity \(\gcd(q,n/q)\) cancels a restriction on the allowed profiles. There is a small exhaustive check at the end.

## 1. Audit of the general weighted result

Use the notation (A)–(M) of the weighted argument. I treat \(k,M\) and all uniformity parameters as fixed.

### Phase gap and contour

The conditional probability of two independent rows with the same \(i\)-label agreeing in any other label is at most \((k-1)M/n\). This is exactly the event on which the sampled products can have nonzero covariance. With retention probability \(n^{-1/(2(k-1))}\) the expected squared error after truncating the inputs is \(O(n^{-1/2})\). Conjugating the conditional product of the other compatible phases gives the specified phase in the remaining slot. Thus fixed-radius nets in the derivative sets and uniform separation give \(\log|\mathcal H|=o(n)\), including finiteness.

On the subspace of real centered block functions \(I+\mathsf K\) is the covariance of the sum. Any sequence of normalized eigenvectors with eigenvalues tending to zero is bounded in maximum norm, by the eigenvector equation and the bound on each entry of \(\mathsf K\). Taking \(\exp(i t f_i)\) for a small **fixed** positive \(t\) then contradicts stability and separation simultaneously. The squared distance to the identity, modulo scalar rotations, is comparable to \(t^2\), uniformly along the sequence. In particular one gets a positive spectral lower bound before choosing the interpolation disk.

For \(p=2k\) use \(d^2=\sum_i(1-|\mathbb E u_i|^2)\) after reducing to the identity. For unit \(L^p\) inputs one has \(\sum_i\|u_i-\mathbb E u_i\|_2^2\le d^2\). The product of the means after block rotations is \(1-d^2/2+O(d^4)\). The \(l\ge3\) insertion bound survives with \(M\) by applying Hölder to the pairs. For \(l>4\) the total \(L^2\) exponent is \((4p-2l)/(p-2)\ge3\). If the loss in the full tensor were \(o(d^2)\), ordinary \(k\)-factor Hölder and the \(2k\)-moments give \(\||u_i|^k-1\|_2=o(d)\). The identity
\[
 2\operatorname{Re}(u_i-1)=|u_i|^2-1-|u_i-1|^2
\]
implies \(\|\operatorname{Re}(u_i-\mathbb E u_i)\|_1=o(d)\). The real-real contributions to the pair term are therefore \(o(d^2)\) by (A). The imaginary part of the full pair term costs only \(O(d^4)\) in the modulus expansion. With \(y_i=\operatorname{Im}u_i\) the remaining loss is
\[
 \tfrac12(d^2+\langle y,\mathsf K y\rangle)+o(d^2)
 \ \ge\ \tfrac12\beta d^2+o(d^2)
\]
for \(\beta\le1\). This proves the quadratic gap. Since \(B=O(d^2)\), the complex neighborhood in (C) has fixed positive width.

One should choose the width, \(1/L\) and the auxiliary integration radius \(\xi\) before the degree cutoff \(\delta\). Take \(\eta=\delta^{2/5}\) in the angular comparison and then choose \(\gamma\) small compared with \(\delta\log\rho\) and all fixed angular gains. This order still permits the graph estimates below. For the inner comparison on \(|w|=\rho\) apply the weak bound to \((1-\zeta)A+\zeta X\) as a single tensor before taking the modulus. The error on dividing by \(V\) is at most \(5\gamma\). The model coefficients for \(j\) deviations are multiplied by numbers in \([0,1]\) because \(\zeta\) has nonnegative Taylor coefficients and \(\zeta(1)=1\). Thus the tail, the far models and the outer part of the contour have the claimed bounds. The Gaussian volume estimate uses the net of the gradient of the minimum potential. The additional \(\lambda G\) is paid for in the compressed Jacobian via the positive Hessian trace estimate. It never has to be approximated by this net.

### Projection, paths and cycles

The two moments giving the auxiliary transforms are
\[
 \mathbb E(n/Y)^j=\frac{n^j(n-j)!}{n!},\qquad
 \int e^{i j\theta}\,d\varpi(\theta)=\frac{n!}{(n-j)!\,n^j}.
\]
They are used on columns and on the set of active rows respectively. At a binary row the term omitting either of the two endpoints in the conditional expectation expansion integrates to zero. If all binary endpoints are present, every ordinary fiber of size \(a\) has either zero retained sites or one in \(a\) ways, the latter possible only when its label is absent from the binary string. This gives (E), including its outer sign. The truncated inverse-gamma moments follow by the recurrence for \(h_j\) in (G). For odd powers on the discarded region use \(|Z-1|^j\le \xi^{-1}|Z-1|^{j+1}\). In the error of truncating the original transforms the loss \(\exp(O(\delta\log(1/\delta))n+O(\log n))\) can be made smaller than either exponential tail gain.

Each pin is distinguishable by its color and ordinary label. After inclusion-exclusion on the free endpoints its exact match contributes one fixed vertex. A free vertex of degree \(d\) carries signed weight \((-1)^{d-1}(d-1)!\) before ordering its stubs, and one unnormalized restricted uniform average. Listing the edges with orientation costs \(2^b b!\). For a given pairing of distinct stubs the same number of listings cancels this factor, leaving the factorials of the three lists of free vertices and of their stub orders. This continues to count correctly when two free blocks receive the same label.

A free degree-two vertex has sign \(-1\). For a path the order of its stubs cancels the factor \(2!\), using the endpoint stubs to prescribe the path direction. A path between distinct stubs at the same vertex is included. A pure cycle of length \(\ell\) gives the factor \(1/(2\ell)\). In particular a double edge contributes \(\operatorname{tr}(A^2)/4\) by direct counting, with two pairings and divisor \(2!(2!)^2\). The cycle series has logarithm \(-\frac12\operatorname{tr}\log(I+tA)\), since \(\operatorname{tr}A=0\). For a path of length \(\ell\) the \(\ell-1\) internal averages give the factor \(n\) when the kernels with \(1/n\) included are used. The signed sum starts with
\[
 nt B-nt^2 B\mathsf S B+nt^3 B\mathsf S B\mathsf S B-\cdots .
\]
This is exactly (I). Conditional restrictions on free labels appear on the internal averages. The two outer kernels still have their full zero sums, which is essential in (J).

All these manipulations work as formal Taylor identities at zero. For \(\Theta,Z_i\) in (F), the eigenvalues of \(A\) remain in a fixed compact subset of \((-1,\infty)\). The stated choice of \(L,\xi\) gives uniformly bounded inverses at every \(t=\Theta\zeta(w)\) on the disk. A uniform determinant estimate uses the trace cancellation and the Hilbert–Schmidt bound. For a path, the two outer rows have norms \(O(n^{-1/2})\) and each direct entry of \(B\) is \(O(n^{-1})\). These estimates also apply to the differentiated factors, with the trace cancellation for derivatives of \(tA\). This verifies continuation and the first two derivative bounds even if the Taylor series in \(t\) itself has radius less than one.

### Error bounds and normalization

With \(R=p+h+\tau\) as in Section 5 of the weighted argument, the number of paths is \(R/2+v_*\) and the residual power of \(n\) is \(n^{h-R/2}\). Each free leaf produces a factor at most \(Cp/n\), by replacing its complement average by a negative average over the pinned set. This works simultaneously for two free leaves on the same path. The factorials \(h!,v_*!\) absorb \(p^h,R^{v_*}\) up to an exponential in \(R\), leaving \(C^R(R/n)^{R/2}\). The ratio of successive even-\(R\) bounds is at most \(C^2 e(R+2)/n\) when \(R>0\). In applying the cutoff it suffices to require \(q+R/2+v_*\le N\), since every collapsed path uses at least one original edge. Longer terms with higher Taylor degrees in the resummed functions cannot influence the required coefficients.

For \(s-j\) unpinned singleton factors, an even total is handled by absolute moments. For an odd total, freeze the rest of the integrand at \(Z_i=1\) in a column with an odd singleton count, and use the first derivative to bound the remainder. The signed moment in that column and the absolute moment of order one higher both pay the missing half power. Summing the graph estimate from the first even \(R\ge j\) then gives at least \(\lceil j/2\rceil+\lceil(s-j)/2\rceil\ge\lceil s/2\rceil\) powers. When \(s=0\), requiring \(R>0\) pays \(O(1/n)\).

The ordinary residual argument uses only one- and two-label upper bounds. Exceptional vertices pointing to a common neighbor have disjoint sets of active columns, giving the factor \(\lfloor k/3\rfloor\) in \(\beta_k\). For the removed pairs, the mass at a fixed active label after multiplying by \(n^2\) is at most \(M/n\). Thus extra collisions cost \(O(C^{2a}a^2/n)\) before the pairing factorial. Each remaining pair carries one negative sign per active column and the factor \(D_S\). Summing gives \(\exp(E)\). The analytic errors of size \(O(1/n)\) on \(|w|\le\rho\) retain that order after Taylor truncation at one. The leading integral has bounded mixed second derivatives and its auxiliary measures have mass and means one before restriction, with absolute second deviations \(O(1/n)\). This verifies the final replacement by one. Both the leading constant and its inverse stay bounded.

### Sections 7–9

The kernel-difference step for abelian systems only needs surjectivity of each pair. For a cube any three vertices give three surjective coordinates jointly by translating one vertex to zero with coordinate flips, then selecting a unimodular two-row minor of the other two binary vectors. In large characteristic the count of compatible tuples follows from the triangular binary support matrix. The exponent simplifies by
\(\sum_{i=2}^d(i-1)\binom di=(d-2)2^{d-1}+1\).

In the perturbation formula, subtracting each block mean projects the derivative of the fixed point map onto the centered subspace. Each error block against uniform averaging has absolute row and column sums \(O(\eta)\), the latter from the hypothesis in the other coordinate and the pointwise denominator bound. This gives the claimed \(L^2\) contraction as well as the supremum contraction. The first-order term in \(c_\phi-\mathbb E g_\phi\) is \(O(\eta\Delta_\phi)\) by Cauchy–Schwarz, since both \(H_i(0)-1\) and \(f_i\) have \(L^2\) norm \(O(\sqrt{\eta\Delta_\phi})\). The quadratic error has the same bound. Thus the damping and telescoping estimate of Section 8 follow. Under the substitution by \(b_i\) the squarefree coefficient is multiplied by \(P_\phi\), since \(\sum_x f_i(x)=0\), which explains the reciprocal in (M). In the signed local calculation products of marginals are ordinary squares. The small operator norm permits the logarithm and inverse over the complex disk. Orthogonality then gives exactly the event in (L).

For \(k=2\), with the doubly stochastic matrix of Section 9, the covariance determinant is \(\det(I-A_0A_0^\top)\) by a block elimination. Summing over the first permutation gives probability \(\pi_n\operatorname{per}(A)\), so the normalization and square root in that test agree.

## 2. Independent check of the completion calculation

In [completion.tex](../paper/completion.tex) the balancing map, after mean subtraction, has derivative \(O(\alpha)\) in the maximum block supremum norm. Indeed the bound on each row probability by \((1+O(\alpha))/m\) controls the sum of positive deviations, hence also the absolute row sum of the error. It maps the stipulated ball to itself since the centered value at zero is bounded by \(4\alpha\). The fixed point gives the same normalizing constant in all slots by summing. Pair injectivity and the upper cap imply \(\|\mathsf K\|_{\rm op}\le3\theta\) and
\[
 \operatorname{tr}(\mathsf K^2)
  =\sum_{i\ne j}\left(m^2\sum_{x,y}w_{ij}(x,y)^2-1\right)
  =12(D_2-1).
\]
The derivative sampling bound for the original Euclidean contour changes only by the squared upper cap on the entries. The loss from two perpendicular insertions is at most \(6\theta\eta^2\). Taking \(\delta\) small, then \(\theta,\alpha\) small, is consistent both with the contour and the sparse proof. Padding \(w\) by zeros gives distance at most \(2((1+\sigma)n^2/m^2-1)\) in \(\ell^1\) from uniform. Thus global stability on the full board gives the single fixed angular cutoff required on the restrictions. The squared-mean gap \(1/3\) works for all odd orders.

The mixed residual proof can be checked by the following counts. For \(g+j>0\), with the notation of the manuscript, one has \(\mathbb E W_*\ge(g+j)/12\) and \(W_*\le3(g+j)\). The identity for \(W_*\) follows from \(\sum_v R_v=\sum_B(|B|-1)\). The terms from large fibers are bounded by \(2g+j\), as they use only the \(g\) ordinary and \(j\) indicated binary vertices. At least \(1/71\) of orders have \(W_*\ge(g+j)/24\). If \(g+j=0\), then \(W_*=0\) and any odd \(s_i\) pays an extra integer power by rounding separately. Moreover \(\sum_v R_v\le r+3(g+j)\) implies \(U_*\ge r/4\) for \(g+j\le r/10\). The powers of \(\theta\) suffice in this range, and the gain \(\lceil(g+j)/24\rceil\) suffices elsewhere.

In the remaining degree-at-most-two graph, imposing one extra label equality can disturb at most four binary kernels. A matching of size at least \((r-4)/3\) survives independently of the equality, since each chosen edge removes at most three. This justifies relaxing the inequalities before using the zero marginals. The remaining cycles agree with (H), including the divisor four at length two. For each of the four triples and the one quadruple the collision factor is \(D_2\), so the signed half sum is \(-3D_2/2\). Finally a cover has probability \(m!(m^2 Z)^{-m}\prod_{e\in M}c_e\). This verifies the displayed weighted count independently of the more general extension.

## 3. Weighted queens according to a fifth direction

Let \((n,6)=1\), \(G=\mathbb Z/n\), \(t=y-2x\), and set
\[
 a=(0,1/2,1/3,1),\qquad R=6a=(0,3,2,6).
\]
Division here uses units in \(G\). The four labels \(x+a_i t\) are \(x,y/2,(x+y)/3,y-x\), so they give exactly the queens condition. All differences \(a_i-a_j\) for \(i\ne j\) are units. For nonnegative weights \(b_t\) with \(B=\sum b_t>0\) put \(p_t=b_t/B\), and let \(x\) be uniform independently of \(t\) of law \(p\). Write
\[
 U_n=n^3\frac{(n!)^3}{n^{2n}},\qquad
 G_\ell(i,j)=\sum_t p_t e_n\big(\ell(R_j-R_i)t\big),
 \quad e_n(s)=\exp(2\pi i s/n).
\]
Suppose \(p_t\le M/n\), and either of the following conditions holds for a fixed \(\epsilon>0\).

1. On an interval of at least \(\epsilon n\) consecutive residues, \(p_t\ge\epsilon/n\).
2. For a fixed divisor \(q\) of \(n\), one has \(p_t\ge\epsilon/n\) on all the lifts of each of four consecutive residues modulo \(q\).

Then the weighted sum over toroidal permutations satisfies
\[
 \boxed{
 \sum_f\prod_{x\in G} b_{f(x)-2x}
  = U_n \left(\frac Bn\right)^n
       \frac{\exp(-\tfrac32 n\sum_t p_t^2)}
            {\sqrt{\prod_{\ell=1}^{n-1}\det G_\ell}}
       \left(1+O(n^{-1})\right) .} \tag{1}
\]
The constants may depend on \(M,\epsilon,q\) as appropriate.

**Phase propagation.** Write \(F(x,t)=\prod_i v_i(x+a_i t)\) for phases \(v_i\). For any step \(h\), let \(U\) shift \(t\) by \(h\) and \(V_i\) shift \(x\) by \(a_i h\). In additive notation for circle-valued functions,
\[
 \prod_{i=1}^4(U-V_i)F=0.
\]
Indeed the commuting factors kill each of the four summands in turn. Equivalently, in multiplicative notation \(F(x,t)\) is a product, with signs \((-1)^{|J|+1}\) on the exponents, of the fifteen quantities
\[
 F\left(x+h\sum_{i\in J}a_i,\ t-|J|h\right)
          \qquad(\varnothing\ne J\subseteq[4]).
\]
The exponents sum to one. Thus an approximation of \(F\) by a constant phase on a set of \(t\)'s extends to any new set on which all four predecessors lie in the old set. The \(L^2\) error on the new set, measured with the full uniform probability and the indicator of that set, is at most fifteen times the old error by the triangle inequality and invariance under translations.

If \(|\mathbb E F|\to1\) in the weighted law, the lower density gives such an approximation on the initial set. In case 1 take \(h=\lfloor s/4\rfloor\) for the initial interval length \(s\), and extend rightwards \(h\) terms at a time, truncating the last extension when all residues have been reached. This takes \(O_\epsilon(1)\) steps. In case 2 use \(h=1\) and extend one residue class at a time in at most \(q\) steps. The error is therefore \(o(1)\) over the entire board. The same argument works at zero error. Hence the usual full-board classification and stability apply. In particular \(|\mathcal H|=n^3\) and the global products are one.

All marginals are uniform, and each pair specifies the whole cell. Consequently \(D_S=n\sum_t p_t^2\) for \(|S|\ge2\). On nonconstant Fourier modes of the blocks the covariance \(I+\mathsf K\) decomposes into the matrices \(G_\ell\), reindexing the frequencies by \(6\ell\). This follows by substituting \(x+a_i t\) in each character and using the uniformity of \(x\). The blockwise constants contribute identity. Finally the probability of all columns being permutations is \(n!(nB)^{-n}\) times the sum in (1). These facts prove (1) by (B).

### An interval on primes or composites

Set \(b_t=1\) on a cyclic interval of length \(s\ge\epsilon n\), and zero elsewhere. Write \(\alpha=s/n\). There is an explicit constant with no dependence on residue classes of \(n\). Use \(\operatorname{sinc}(z)=\sin(\pi z)/(\pi z)\), continued at zero by one. For \(d\in\{1,2,3,4,6\}\) and \(h\ne0\) with \(\gcd(h,d)=1\), put
\[
 H_{d,h}(i,j)=
    \mathbf1_{d\mid R_j-R_i}
    \operatorname{sinc}\left(\frac{\alpha h(R_j-R_i)}d\right),
 \qquad
 \mathcal D(\alpha)=\prod_d
       \prod_{\substack{h\in\mathbb Z\setminus\{0\}\\ (h,d)=1}}
                  \det H_{d,h}.
\]
Then the number of permitted boards is
\[
 U_n\,\alpha^n
    \frac{\exp(-3/(2\alpha))}{\sqrt{\mathcal D(\alpha)}}
       \left(1+O_\epsilon(n^{-1})\right). \tag{2}
\]
Every block on a residue class of \(R_i\bmod d\) in \(H_{d,h}\) is the Gram matrix of distinct frequencies on an interval of length \(\alpha\) centered at zero, so it is positive definite. Linear independence here follows by differentiating at zero and using the Vandermonde matrix. As \(|h|\to\infty\), the off-diagonal entries are \(O_\epsilon(|h|^{-1})\), so the logarithms are \(O_\epsilon(h^{-2})\) by trace cancellation. Compactness for each of the finitely many smaller \(h\) gives a common lower bound on all eigenvalues for \(\alpha\in[\epsilon,1]\).

To verify the limiting product with the specified error, the possible resonances of \(\ell/n\) occur at the reduced fractions \(b/d\) modulo one with \(d\) in the displayed list. These denominators are exactly the divisors of the nonzero differences of the \(R_i\). Take disjoint fixed small neighborhoods of these fractions on the circle, of common radius smaller than \(1/20\). Outside them each off-diagonal geometric sum is \(O_\epsilon(1/n)\), hence the sum of logarithms there is \(O_\epsilon(1/n)\). In a neighborhood write \(\ell/n=b/d+h/(dn)\) with \(h=d\ell-bn\), using a lift across zero if needed. Since \(n\) is coprime to \(d\), as \(b\) ranges over the reduced numerators this indexes each permitted \(h\) in the range of the neighborhoods exactly once. At \(d=1\) the omission of the zero frequency removes \(h=0\).

Translating the interval conjugates \(G_\ell\) by a diagonal unitary. For \(\Delta=R_j-R_i\) divisible by \(d\), a second diagonal rephasing, using the center of the interval and the small frequency \(h/(dn)\), gives the entry
\[
 \frac{\sin(\pi s\Delta h/(dn))}
           {s\sin(\pi \Delta h/(dn))}
 =
 H_{d,h}(i,j)\big(1+O(h^2/n^2)\big).
\]
At \(\Delta=0\) both entries are one. Here the neighborhoods can be shrunk uniformly to keep \(|\Delta h/(dn)|<1/2\). For \(d\nmid\Delta\), the rephased entry is \(O_\epsilon(1/n)\). In the linear term of the log determinant expansion the latter cross-block errors vanish against the block diagonal inverse of \(H_{d,h}\). Within the blocks the diagonal error is zero and the remaining errors \(O_\epsilon(|h|/n^2)\) pair against \(H_{d,h}^{-1}-I=O_\epsilon(1/|h|)\). The quadratic error is \(O_\epsilon(n^{-2})\) as well. Thus the log determinant discrepancy is \(O_\epsilon(n^{-2})\) per frequency. The discarded tail of the limiting product costs \(O_\epsilon(1/n)\) in the logarithm. This proves (2). At \(\alpha=1\) every \(H_{d,h}\) is identity.

### Consecutive residue classes modulo a fixed divisor

Let \(q\mid n\) be fixed, \(q\ge5\). Let \(C\subseteq\mathbb Z/q\) contain \(0,1,2,3\), and prescribe probabilities \(p_c\ge\epsilon>0\) for \(c\in C\) summing to one. Hereafter the subscript \(c\) indexes the coarse law and \(t\) given \(c\) is uniform among its lifts. Put
\[
 F_q(p)=
 \frac{\exp(-\tfrac32q\sum_{c\in C}p_c^2)}
      {\sqrt{\displaystyle\prod_{\ell=1}^{q-1}
       \det\left(\sum_{c\in C}p_c\,e_q(\ell(R_j-R_i)c)\right)_{i,j=1}^4}} .
\]
The denominator is positive, since the four consecutive values of \(c\) give an invertible Vandermonde matrix for each \(\ell\ne0\). With \(s=|C|\), taking uniform \(p\) gives the count
\[
 U_n (s/q)^n F_q(p)(1+O_q(1/n)), \tag{3}
\]
because all other Fourier blocks are identity. In particular for \(C=\{0,1,2,3\}\),
\[
 F_q(p)=e^{-3q/8}\,4^{2(q-1)}q^{-6}.
\]
Indeed each \(4\)-by-\(4\) Gram determinant is \(4^{-4}\) times the squared modulus of the Vandermonde product, and each of the six differences is a unit. Apply \(\prod_{\ell=1}^{q-1}(1-e_q(\ell))=q\). This family includes examples with \(\|\mathsf K\|_{\rm op}>1\), since the block at \(\ell=1\) tends to the matrix of all ones as the fixed modulus is chosen increasingly large. The four-residue case will also follow by a different argument in Section 6 below.

## 4. Prescribing the counts in residue classes

Continue with \(C,q\) as in (3). Prescribe integers \(m_c\) summing to \(n\) with \(p_c=m_c/n\ge\epsilon\) on \(C\) and no offsets outside \(C\). At every order the profile must satisfy
\[
 \sum_{c\in C}m_c c^j\equiv0\pmod q,\qquad j=1,2,3. \tag{4}
\]
When they hold the number of boards with this profile is
\[
 \boxed{
 q^3 U_n\,\frac{n!}{q^n\prod_{c\in C}m_c!}
               F_q(p)\left(1+O_{\epsilon,q}(1/n)\right) .} \tag{5}
\]
Thus (4) is also sufficient for all large admissible multiples of \(q\) in this regime. For necessity, for \(1\le j\le3\) the polynomial in \(r\)
\[
 \sum_x (x+r t_x)^j-\sum_x x^j,\qquad t_x=f(x)-2x,
\]
vanishes at the four \(a_i\), whose pair differences are units. It vanishes coefficientwise modulo \(n\), forcing \(\sum_x t_x^j=0\) modulo \(n\). Reduction gives (4).

Here is a proof of the local estimate for the profile, to address possible loss of relative precision in extracting the extra coefficients. Put \(\theta_0=0\) and take the other \(\theta_c\) modulo \(2\pi\). Write
\[
 W(\theta)=\mathbb E\left[\mathbf1_{I_n}
             \exp\left(i\sum_{b=1}^n\theta_{\overline t_b}\right)\right],
 \qquad \psi(\theta)=\sum_{c\in C}p_c e^{i\theta_c},
\]
for the independent rows of the preceding law, with \(\overline t\) the class modulo \(q\).

**The only possible peaks.** A sequence on which the twisted tensor at phases has mean of modulus \(1-o(1)\) must approach one of the \(q^3\) points
\[
 e^{i\theta_c}=e_q(u_1 c+u_2 c^2+u_3 c^3),\qquad u\in(\mathbb Z/q)^3. \tag{6}
\]
Indeed pass to a subsequence where the twist and its approximating scalar converge. The product \(F(x,t)\) of slot phases from Section 3 then approaches a constant \(z_c\) in \(L^2\) on each of the specified classes, with \(z_c e^{i\theta_c}\) equal to the same scalar in the limit. The propagation identity with \(h=1\) extends the four initial constants successively to every class. If an already prescribed class is reached again, its constant agrees by uniqueness of the limit in \(L^2\). Applying the same identity across the wrap gives \(\Delta_1^4 z=1\) on \(\mathbb Z/q\). The normalized solution is \(z_c/z_0=e_q(v_1c+v_2c^2+v_3c^3)\). To see this, a constant first derivative gives a character up to scalar. For higher degrees integrate the nonconstant polynomial in the first derivative by descending coefficients, using that \(1,2,3\) are units, and the remaining factor has constant derivative. Thus (6) follows. The four consecutive classes distinguish the points by the unit Vandermonde determinant. The exact moment conditions on every board give \(W(\theta+\theta^*)=W(\theta)\) at every \(\theta^*\) in (6).

Outside fixed disjoint small neighborhoods of these points there is a uniform gap in the modulus of the twisted tensor on unit \(L^8\) inputs. Indeed ordinary Hölder forces flat moduli in any near-extremal sequence, yielding the forbidden phase approximation by replacing the inputs by their phases. The contour of the weighted proof with no local models now gives \(W(\theta)/\pi_n^4=O(e^{-cn})\). The derivative net proof is unchanged, since each row is merely multiplied by a scalar of modulus one.

**The local calculation.** For \(\theta\) sufficiently close to zero, use the complex law \(p_c^\theta=p_c e^{i\theta_c}/\psi(\theta)\). It still has uniform fine label marginals, and all the original compatible tuples hold on its support. Uniformly in this neighborhood,
\[
 W(\theta)=\psi(\theta)^n\,\pi_n^4 n^3
       \left(F_q(p^\theta)+O_{\epsilon,q}(1/n)\right). \tag{7}
\]
Here \(F_q\) is continued analytically from the positive law using the squares \( (p_c^\theta)^2\). For clarity, the perturbation argument for (7) allows a large positive eigenvalue in the real base covariance. First fix \(L,\xi,\delta\) as in the weighted proof for the compact real family \(p_c\ge\epsilon\). For the normalized complex law the density relative to the base is \(1+O(|\theta|)\), so the tensor change is \(O(|\theta|)\) at unit inputs. Near a compatible tuple both the constant change and the one-slot change vanish. The pair Hölder estimate on all other terms gives \(O(|\theta|d^2)\), where \(d\) denotes the angular distance of the input from this tuple. Consequently (C) and the fixed gap away from the tuples persist on decreasing the twist radius. The derivative sampling estimates use bounded absolute density relative to the original law. The local complex models therefore have the same contour accuracy. The pair matrices, and their restrictions by \(\mathsf S,\mathsf Z\), change by \(O(|\theta|)\) in Hilbert–Schmidt and operator norms. Their resolvents on the original disk remain uniformly bounded by a Neumann series around the base resolvent. To bound the determinant, integrate the trace derivative along the perturbation segment. The term linear in the matrix change has trace zero and the remaining trace is bounded by two Hilbert–Schmidt norms and a bounded inverse. The row-zero and transpose symmetries of the path calculation survive, and all upper bounds on ordinary rows use total variation dominated by a constant times the real base law. These estimates justify (7) by (D)–(K). The determinant here can also be seen as a product of \(q-1\) matrices of fixed size, by Fourier decomposition. The analytic amplitude and its first two derivatives are uniformly bounded.

**Coefficient extraction.** Integrate \(W(\theta)e^{-i\sum m_c\theta_c}\) with probability measure on the \((s-1)\)-torus. By (4) all the peak integrals are equal. Near zero \(|\psi(\theta)|\le e^{-c|\theta|^2}\), and away from zero its modulus has a fixed gap, by the positive lower bounds and \(\theta_0=0\). Hence the error in (7), after removing its constant prefactor, costs \(O(n^{-(s-1)/2-1})\) in the integral. Expand \(F_q(p^\theta)\) as its value at zero plus a linear combination of \(e^{i\theta_c}-1\) for \(c\ne0\), with quadratic error costing the same amount by the Gaussian bound. For the constant and linear terms one can integrate over the entire torus at exponentially small additional error. The constant term uses the exact mass
\[
 P_m=\frac{n!}{\prod m_c!}\prod p_c^{m_c}
       \asymp_{\epsilon,q} n^{-(s-1)/2}
\]
by Stirling's formula. For \(e^{i\theta_c}-1\) the corresponding mass is \(P_m\) times
\[
 \frac{m_c p_0}{(m_0+1)p_c}-1=-\frac1{m_0+1}.
\]
The accumulated error is therefore relative \(O(1/n)\). Each board of the required profile has probability \(n!(q/n^2)^n\prod p_c^{m_c}\) in the independent row experiment. Dividing by this factor proves (5).

## 5. Arbitrary fixed periodic restrictions, including singular covariance

The same contour with separate powers for different kinds of rows treats masks having continuous phase families at the original scale. The resulting count also permits a prescribed full profile of residues of both coordinates.

Fix \(q\ge1\), \(k\ge3\), and integer linear forms \(L_1,\ldots,L_k\) on two variables. Take \(n=qm\to\infty\) with every prime dividing \(n\) greater than \(k-1\) and all pair determinants units modulo \(n\). Let \(A\subseteq(\mathbb Z/q)^2\) be a fixed mask. We count unordered \(n\)-subsets of \((\mathbb Z/n)^2\) projecting bijectively under every \(L_i\), with all residues in \(A\). Denote this count by \(T_A(n)\). For queens one takes \(k=4\) and \(x,y,x+y,y-x\). No assumption on \(\gcd(m,q)\) is made.

For a cell type \(a=(x_a,y_a)\in A\), use representatives in \([0,q-1]\) and put
\[
 h_i(a)=[L_i(a)]_q,\qquad c_{ia}=(L_i(a)-h_i(a))/q .
\]
There are \(b=kq\) blocks \(j=(i,h)\). The \(b\)-by-\(|A|\) integer matrix \(M\) has \(M_{(i,h),a}=\mathbf1_{h=h_i(a)}\). In a profile \(v\), the number of points of type \(a\) is \(v_a\). Necessarily \(Mv=m\mathbf1\). If \(M\lambda=\mathbf1\) has no nonnegative real solution then \(T_A(n)=0\). Otherwise discard any type with \(\lambda_a=0\) for every such solution. This loses no boards, and by averaging solutions the remaining system has a strictly positive solution. Use the reduced \(A,M\) below.

Let \(D=k-2\), \(r_k=\binom{k-1}{2}\), \(\pi_m=m!/m^m\). Using coefficient vectors \(u\) of length \(bD\), put \(P_{i,h}(z)=\sum_{d=1}^D u_{i,h,d}z^d\). Define integer matrices \(C_*,R_*\) by expanding
\[
 \sum_{i=1}^k P_{i,h_i(a)}\big(L_i(X,Y)+c_{ia}\big)
      =(R_*u)_a+\sum_{1\le j+l\le D}(C_*u)_{a,j,l}X^jY^l .
\]
Define
\[
 H_m=\ker(C_*\bmod m),\qquad
 v\ \text{compatible}\quad\Longleftrightarrow\quad
 v^\top R_* u=0\bmod m\quad\text{for all }u\in H_m.
\]
These are fixed-size matrix calculations even when \(m\) has large prime powers. For instance, if the nonzero Smith factors of \(C_*\) are \(d_1,\ldots,d_e\), then
\[
 |H_m|=m^{bD-e}\prod_{j=1}^e\gcd(d_j,m).
\]
Compatibility is equivalent to \(R_*^\top v\) lying in the image of \(C_*^\top\bmod m\), by the same diagonalization.

### The fixed profile formula

For any fixed \(\epsilon>0\), uniformly over nonnegative integer \(v\) satisfying \(Mv=m\mathbf1\) and \(v_a\ge\epsilon m\) for all \(a\), the number \(T_v(n)\) of boards with this profile vanishes in case of incompatibility. Otherwise it is
\[
 \boxed{
 T_v(n)=
   \frac{m^{2n}}{\prod_a v_a!}\,
   \pi_m^{b}\,|H_m|\,
   \exp\left(-\frac{r_k}2\sum_a(v_a/m)^2\right)
      (1+O(1/m)).} \tag{8}
\]
The necessary tests hold for all profiles, including boundary profiles. Constants in this section may depend on the fixed mask, forms and modulus, and on \(\epsilon\) for the fixed profile estimate.

**Rows and phases.** In \(v_a\) ordered slots of type \(a\) sample independent uniform fine pairs \(X,Y\) in \(\mathbb Z/m\), representing \((x_a+qX,y_a+qY)\). Each row uses the fine labels \(L_i(X,Y)+c_{ia}\) in the \(k\) blocks \(j=(i,h_i(a))\) incident to it. The label pairs within a row are independent and determine that row. Balance gives exactly \(m\) sites per block. Write \(X_a(z)\) for the mean product of the \(k\) block inputs in a row of type \(a\). The squarefree coefficient of \(\prod_a X_a^{v_a}\) is the probability that each block is a permutation. Each board in that event has \(\prod_a v_a!\) orderings, giving the first factor in (8).

Take a normalized phase in each block and require that its product on the \(k\) labels of any given type be constant, allowing a separate constant \(\rho_a\) for each type. The kernel differences in [directions.tex](../paper/directions.tex) for the affine forms give phases of degree at most \(D\) on \(\mathbb Z/m\) in every incident block, using the same independent increments as in the homogeneous case. All phases thus have the form \(e_m(P_{i,h})\) after normalizing at zero. This follows by integrating first differences, since every \(d!\) for \(d\le D\) is a unit. Hence the tuples are precisely \(H_m\), with \(\rho_a=e_m((R_*u)_a)\). Vanishing as a polynomial function is equivalent to coefficientwise vanishing, by successive differences in each variable. The product of a normalized phase over the whole block is one. Indeed \(\sum_{z\in\mathbb Z/m}z^d=0\bmod m\) for \(1\le d\le D\) by multiplying the variable by a unit with \(d\)-th power different from one at each prime, using \(d<p-1\). Multiplying the type identities over any board proves necessity of compatibility even with some \(v_a=0\).

There is uniform stability for this simultaneous list. If all the individual row tensors have modulus \(1-o(1)\) on phases, the same kernel-difference approximation as in [directions.tex](../paper/directions.tex) produces an exact polynomial tuple for each type, up to scalar rotations and \(o(1)\) error in each block. Translation of the labels removes the affine constants in this step. Any two approximants in a shared block agree after normalization, by the degree-\(D\) phase gap applied to their quotient. The rowwise tuples therefore give a single tuple in \(H_m\). There are at most \(m^{bD}\) such tuples and distinct tuples are separated in some block. On unit \(L^{2k}\) inputs, near extremality in all row tensors also forces flat moduli by ordinary Hölder, giving the same conclusion.

**Contour with several types.** Here are the modifications that account for all powers and for the boundary estimate used below. Use the higher-power contour of [directions.tex](../paper/directions.tex) with \(b\) blocks of dimension \(m\), power \(p=2k\), and Gaussian exponent \(-m\langle z,W\rangle\). In each block use the union of the derivative sets of the finitely many incident \(X_a\). Each has the same entropy bound by pair independence, and every compatible block phase belongs up to a scalar to a constituent derivative set. The convex minimum, the trace and volume estimates use only fixed \(b,p\) and these nets. In particular all Jacobian and Gaussian factors are those for dimension \(bm\), and the net cost is \(\exp(o(m))\).

Inside the ball of the contour write \(y_j=\sigma_j u_j\) in the power norm, \(V_a=\prod_{j\in a}(\sigma_j+\gamma)\), where \(j\in a\) means \(M_{ja}=1\). Use
\[
 A_{a,\phi}=\rho_a\prod_{j\in a}\langle z_j,\phi_j\rangle,
 \qquad B_{a,\phi}=X_a-A_{a,\phi}.
\]
For the local model at one tuple take the sum of the Taylor coefficients through degree \(\lfloor\delta m\rfloor\) of
\[
 \prod_a(A_{a,\phi}+wB_{a,\phi})^{v_a}.
\]
The weak estimates for \(X_a,A_{a,\phi},B_{a,\phi}\) after division by \(V_a\) are the corresponding estimates on \(u\) plus \(\gamma,\gamma,2\gamma\). They follow by the same telescoping since each row uses \(k\) blocks. Crucially
\[
 \prod_a V_a^{v_a}=\prod_{j=1}^b(\sigma_j+\gamma)^m .
\]
The monomial factor in the contour pays \(\prod_j(\sigma_j+\gamma)^{(p-1)m}\). Together with the potential, these bounds give \(\exp((-b+O_{b,p}(\gamma))m+O(1))\) before angular savings and the \(\exp(o(m))\) volume, exactly by the radial inequality in the higher-power proof. The exterior estimate uses total degree \(kn=bm\), with the exponential cost of summing the binomial coefficients at most \(3^{qm}\) per model. This is absorbed by the exterior decay for sufficiently small fixed contour parameter.

For the angular comparison put \(d_\phi^2=\sum_j(1-|\langle u_j,\phi_j\rangle|^2)\) and let \(d_{a,\phi}^2\) restrict this sum to \(j\in a\). Set \(\eta=\delta^{2/5}\). In a model monomial with \(l_a\) deviations of type \(a\) and \(\sum l_a\le\delta m\),
\[
 \sum_a(v_a-l_a)d_{a,\phi}^2\ge(1-\delta)m d_\phi^2.
\]
Thus for \(d_\phi\ge\eta\) the model relative to \(\prod_a V_a^{v_a}\) is bounded by
\[
 \exp\left(m\{q\,\mathcal E(\delta/q)+\delta\log 3
                -(1-\delta)\eta^2/2+O_{k,q}(\gamma)\}\right),
\]
where \(\mathcal E\) denotes binary entropy. This uses \(|A_{a,\phi}(u)|\le e^{-d_{a,\phi}^2/2}\) and the binomial sum over \(n=qm\) rows. For \(d_\phi<\eta\), one and two perpendicular replacements vanish in each row separately, giving \(|B_{a,\phi}(u)|\le C_k\eta^3\). The complementary binomial tail costs at most
\[
 2^{-\delta m}\big(1+5\gamma+2 C_k\eta^3\big)^{qm}
\]
in the same normalization. If no tuple is close, at least one type has \(|X_a(u)|\le1-\kappa\) for some fixed \(\kappa>0\) by the simultaneous stability just proved. Its \(v_a\ge\epsilon m\) copies give the required exponential gain. Taking \(\delta\) small, then \(\gamma\) small, proves localization with error \(O(e^{-(b+c)m})\) for a fixed \(c>0\). Substitution \(z_j\mapsto\phi_j z_j\) multiplies each transformed model by \(\prod_a\rho_a^{v_a}\) relative to the identity model and preserves the target coefficient. Compatible profiles therefore give \(|H_m|\) equal contributions.

For boundary profiles one needs only the bound
\[
 \Pr(\text{all blocks are permutations}\mid v)\le e^{-bm+o(m)} \tag{9}
\]
uniformly for \(v\ge0\), \(Mv=m\mathbf1\). Apply the same radial estimate directly to the full product, using \(|X_a(u)|\le1\), with no models. The upper limit of the log probability divided by \(m\) is at most \(-b+O_{k,q}(\gamma)\) for every fixed \(\gamma>0\). This proves (9).

**Local computation.** For the identity model expand the normalized permutation indicator in centered projections separately on the \(m\) sites of each block. A contributing active row uses at least three blocks by within-row pair independence. The model keeps just those terms with active union size \(l\le\delta m\). For fixed active rows and active subsets, remove the fully repeated isolated pairs as in Section 1. A removed pair uses the same active blocks in both rows. Two common blocks determine the coarse type modulo \(q\), so the two types must coincide. The pair then has probability \(m^{-2}\) of all the specified equalities.

For completeness the residual estimate still holds with \(l\) among \(qm\) rows. With \(a'\) removed pairs, \(r=l-2a'\) residual rows and \(s\) singleton block fibers, the projection product is bounded by \(C^l(l/m)^{\lceil s/2\rceil}\) by (G). The random-order estimate for the residual rows gives probability at most
\[
 C^r(r/m)^{2r-B_0},\qquad
 B_0=\min(2r,\lfloor r+s/2-\beta_b r\rfloor),
 \quad \beta_b=1/(6(1+\lfloor b/3\rfloor))
\]
when \(r>0\). Indeed the exceptional neighbors use disjoint subsets of the \(b\) blocks, and each exposure costs probabilities at most \(r/m,(r/m)^2\) for one or two specified earlier labels in distinct incident blocks. There are at most \((qm)^l/(2^{a'}a'!r!)\) choices of rows and pairings. With the removed pair probabilities this gives \(C^l(l/m)^{\lceil\beta_b r\rceil}/a'!\) after allowing the active subsets and singleton counts. The same summation as in the original residual proof gives \(O(1/m)\) in total for \(r>0\).

For \(r=0\) choose the types of an ordered list of \(a'\) pairs. If type \(a\) occurs \(j_a\) times the number of row choices before dividing by \(2^{a'}a'!\) is \(\prod_a(v_a)_{2j_a}\). Replacing this by \(\prod_a v_a^{2j_a}\) costs at most a relative \(O_\epsilon((a')^2/m)\) against the latter product. Extra active collisions between pairs have conditional probability \(O_k((a')^2/m)\), since the common row of each pair is still uniform in its type. The projection signs are one factor \(-1\) per matched block, with additive error \(O(C^{a'}(a')^2/m)\) from replacing all \(m^d/(m)_d\) by one for \(d\le2a'\). Each of these errors is summable against \(C^{a'}/a'!\). The signed sum of active subsets within a row is \(\sum_{j\ge3}(-1)^j\binom kj=-r_k\). Summing the pairs thus gives
\[
 \exp\left(-\frac{r_k}2\sum_a(v_a/m)^2\right)+O(1/m).
\]
The omitted factorial tail is exponentially small. Together with the contour estimate and \(\pi_m\ge e^{-m}\) this proves (8).

### Summing the profiles

Let \(s=|A|\), \(r=\operatorname{rank}_{\mathbb Q} M\). Let \(\lambda\) maximize
\(H(\lambda)=-\sum_a\lambda_a\log\lambda_a\) among \(M\lambda=\mathbf1,\lambda\ge0\). The domain is compact since each entry is at most one. The strictly positive feasible point and infinite right derivative of \(-u\log u\) at zero imply the maximizer is positive, and strict concavity gives uniqueness. Write \(D_\lambda=\operatorname{diag}(\lambda)\). Consider the integral lattices
\[
 L=\ker(M:\mathbb Z^s\longrightarrow\mathbb Z^{b}),\qquad
 L_m=\{z\in L:\ z^\top R_*u=0\bmod m\text{ for all }u\in H_m\}.
\]
If there is no signed integer compatible solution to \(Mv=m\mathbf1\), the count vanishes. Otherwise choose any such solution \(v_0\), and let \(B_m\) have columns an integral basis of \(L_m\). Then
\[
 \boxed{
 T_A(n)=
 \frac{(e m)^n\,\exp(m H(\lambda))\,\pi_m^b\,|H_m|
              \exp(-\tfrac12 r_k\sum_a\lambda_a^2)}
      {(2\pi m)^{r/2}\sqrt{\prod_a\lambda_a}\,
        \sqrt{\det(B_m^\top D_\lambda^{-1}B_m)}}
       \left(1+O(1/m)\right) .} \tag{10}
\]
The empty determinant is one. The test for a signed solution is sufficient for positivity once \(m\) is large enough.

**Bounded lattice indices.** For \(u\in H_m\), evaluate the defining polynomial of \(C_*,R_*\) at \(X=-x_a/q,Y=-y_a/q\) after clearing denominators by \(q^D\). This is an integral identity and gives
\[
 q^D(R_*u)_a\equiv
 \sum_i q^D P_{i,h_i(a)}(-h_i(a)/q)\pmod m .
\]
The right side is in the image of \(M^\top\bmod m\). Thus \(q^D L\subseteq L_m\subseteq L\). Only finitely many lattices can occur and a bounded list of basis matrices suffices. Moreover every balanced integer profile is compatible when \(\gcd(m,q)=1\), since contracting the displayed identity against \(v\) with \(Mv=m\mathbf1\) gives zero. For general \(m\) the compatible signed profiles form \(v_0+L_m\). They include a point within \(O(1)\) of \(m\lambda\), by the bounded fundamental domains in the common real kernel of \(M\).

**Summing the profiles with independent Poisson variables.** Take independent Poisson counts \(N_a\) with means \(m\lambda_a\). The vector \(\log\lambda\) lies in the row space of \(M\), by stationarity in its kernel and the constant column sums of \(M\). Since \(\sum_a\lambda_a=q\), every balanced nonnegative \(v\) satisfies
\[
 \frac{m^{2n}}{\prod_a v_a!}
       =(e m)^n\exp(m H(\lambda))\Pr(N=v).
\]
Choose \(\epsilon<\frac12\min_a\lambda_a\). The total Poisson mass with any \(v_a<\epsilon m\) is exponentially small by the exponential moment formula \(\mathbb E e^{tN_a}=\exp(m\lambda_a(e^t-1))\). By (9) the contribution of these profiles to the board count is exponentially small even after removing the common factor \((e m)^n\exp(m H(\lambda))\pi_m^b\). On the remaining profiles use (8), with \(F(x)=\exp(-r_k\sum_a x_a^2/2)\).

For the resulting lattice estimate put \(z=(v-m\lambda)/\sqrt m\). The region \(|z|>m^{1/12}\) has Poisson mass \(O(\exp(-c m^{1/6}))\) by the same exponential moment bound with parameters of magnitude a small constant times \(m^{-5/12}\). On the central region Stirling's formula and Taylor expansion give
\[
 \Pr(N=v)F(v/m)=
 \frac{F(\lambda)\exp(-z^\top D_\lambda^{-1}z/2)}
      {(2\pi m)^{s/2}\sqrt{\prod_a\lambda_a}}
 \left(1+m^{-1/2}P(z)+O\left(\frac{1+|z|^6}{m}\right)\right),
\]
where \(P(z)=\sum_a(z_a^3/(6\lambda_a^2)-z_a/(2\lambda_a)-r_k\lambda_a z_a)\) is odd. The normalized lattice points take the form \(B_m(l+\omega)/\sqrt m\), \(l\in\mathbb Z^{s-r}\), for a shift \(\omega\) chosen in a unit cube. For any fixed polynomial times the Gaussian the grid sum divided by \(m^{(s-r)/2}\) equals its integral in the basis coordinates up to \(O(1/m)\) uniformly in the shift. Indeed integrate on cubes of side \(1/\sqrt m\) centered at the grid points. The linear errors integrate to zero and the sum of cube volumes times the local suprema of the second derivatives is bounded by Gaussian decay. The finitely many bases give uniform constants. Extending the central Gaussian sums to this whole grid costs exponentially little in \(m^{1/6}\). The odd term integrates to zero and the leading integral is
\((2\pi)^{(s-r)/2}/\sqrt{\det(B_m^\top D_\lambda^{-1}B_m)}\). This proves (10), including the case \(s=r\) with a single grid point.

## 6. Example with two, three or four allowed residue classes

Take \(q\ge5\) fixed, \(n=qm\), \((n,6)=1\). Require \(f(x)-2x\bmod q\in\{0,\ldots,s-1\}\) for \(s=2,3,4\). For \(s<4\) this illustrates a singular covariance, since at a nonzero coarse Fourier mode the four-by-four Gram matrix has rank at most \(s\). The answer is
\[
 \boxed{
 T_s(n)=
 \frac{s^{s(q-1)/2}}{q^{(s-1)/2}}\,
 \frac{m^3 (s e m)^n\,\pi_m^{4q}}{(2\pi m)^{(s q-s+1)/2}}\,
       e^{-3q/(2s)}\left(1+O_q(1/m)\right).} \tag{11}
\]
At \(s=4\) Stirling's formula gives exactly the leading constant of (3). For comparison, \(s=1\) separates into \(q\) independent smaller boards and gives \(T(m)^q\) exactly.

To compute (11), multiply both original coordinates by \(6\), then take \(t=(y-2x)/6\) in the new coordinates. This bijection gives \(t\bmod q\in\{0,\ldots,s-1\}\) and labels \(x+R_i t\) with \(R=(0,3,2,6)\). Apply Section 5 in these two coordinates with all \(sq\) types \((x,t)\) in the indicated residues. The coarse balance equations are
\[
 \sum_{t=0}^{s-1}v_{h-R_i t,t}=m \qquad(i=1,\ldots,4,\ h\bmod q).
\]
At each nonzero Fourier frequency in \(h\) the four-by-\(s\) matrix has rank \(s\) by the distinct values \(e_q(\ell R_i)\) and the Vandermonde determinant. Hence \(v_{x,t}=u_t\) independent of \(x\), with \(\sum_t u_t=m\). In particular \(r=s q-s+1\) and \(\lambda_{x,t}=1/s\). Denote \(g=\gcd(q,m)\). We show that
\[
 \begin{array}{c|c|c}
 s& |H_m| &\text{profile compatibility}\\ \hline
 2& m^3g & g\mid u_1\\
 3,4& m^3 &\text{all balanced profiles}.
 \end{array} \tag{12}
\]

**Quadratic and linear coefficients.** Write the normalized polynomials in a block as \(b_i(h)z^2+\ell_i(h)z\) over \(\mathbb Z/m\). The quadratic constraints along any coarse row require the vector of its four \(b_i\)'s to be a multiple of
\(\gamma=(-2,-8,9,1)\). In fact \(S_j=\sum_i\gamma_i R_i^j\) equals zero for \(j=0,1,2\) and \(S_3=72\) is a unit. Any three columns in the three quadratic equations give a unit minor. All \(\gamma_i\) are units. Using the rows with \(t=0,1\) gives \(b_i(h)=\gamma_i B\) for a single scalar \(B\), since \(R_1=0\) and \(R_2=3\) generates \(\mathbb Z/q\).

Extend each \(\ell_i\) from \(0,\ldots,q-1\) to all integers by
\[
 \ell_i(h+q)=\ell_i(h)+2\gamma_i B .
\]
This incorporates the carries \(c_{i,(x,t)}=\lfloor(x+R_i t)/q\rfloor\) in the linear term of the polynomial. The linear conditions become
\[
 \sum_i R_i^j\ell_i(x+R_i t)=0
      \qquad(j=0,1,\ 0\le t<s,\ x\in\mathbb Z). \tag{13}
\]
They extend from \(x\bmod q\) to all integers because \(S_0=S_1=0\).

Write \(U\) for unit shift of an integer sequence. The four equations for \(t=0,1\) have coefficient matrix with columns \((1,R_i,U^{R_i},R_i U^{R_i})^\top\). Expanding its determinant gives
\[
 -6 U^2(U-1)^4(U+1)(U^2+U+1).
\]
Multiplication by the adjugate therefore annihilates each \(\ell_i\) by this operator. On the \(q\)-periodic sequences \((U-1)^4\ell_i\), the factors \(U+1,U^2+U+1\) are invertible. In the first kernel one has period two and hence period one, forcing zero since 2 is a unit. In the second kernel one has period three and hence period one, forcing zero since 3 is a unit. These spaces are finite. It follows that \((U-1)^4\ell_i=0\), so each \(\ell_i\) is a polynomial of degree at most three, by successive finite differences with \(6\) invertible.

The \(t=0\) equations give
\(\ell_i(x)=\gamma_i(f(x)+R_i h(x))\) for polynomials of degree at most three. The two coefficient vectors \(\gamma,\gamma R\) form a basis of the kernel because the corresponding two-by-two minors are units. Expanding (13) at \(t=1\) yields
\[
 S_3(f'''/6+h''/2)+S_4 h'''/6=0,\qquad
 S_3(f''/2+h')+S_4(f'''/6+h''/2)+S_5 h'''/6=0 .
\]
These are polynomial identities by evaluation on consecutive integers and the unit factorials. Differentiating the first gives \(h'''=0\), then \(f'''/6+h''/2=0\). The second gives \(f''/2+h'=0\), which also forces \(f'''=h''=0\). Therefore
\[
 \ell_i(x)=\gamma_i\big(A_0+R_i H_0+A_1x+A_2(x^2-R_i x)\big).
\]
The extension requirement is precisely \(qA_2=0,\ B=qA_1/2\). For \(s=2\) these conditions suffice by substitution. For \(s\ge3\) the \(j=1,t=2\) equation additionally requires \(2S_3 A_2=0\). Hence \(A_2=0\), and all remaining equations then hold for every \(t\). The free parameters \(A_0,H_0,A_1\) and the \(g\) possibilities for \(A_2\) when \(s=2\) give the claimed sizes.

**Profile phases.** For fixed \(t\) the sum of the constant terms over \(x=0,\ldots,q-1\) is
\[
 \sum_i\sum_{z=0}^{R_i t-1}(\gamma_i B+\ell_i(z)).
\]
Indeed a carry \(c\) at the residue \(h=[x+R_i t]_q\) contributes \(\gamma_i Bc^2+\ell_i(h)c\), which telescopes into the displayed summands at \(h,h+q,\ldots,h+(c-1)q\). As \(x\) varies these cover precisely \(0,\ldots,R_i t-1\) once for that slot. The terms independent of \(A_2\) sum to zero by \(S_1=S_2=0\). When \(s=2\) the only possible remaining contribution is at \(t=1\), where
\[
 A_2\sum_i\gamma_i\sum_{z=0}^{R_i-1}(z^2-R_i z)
       =-A_2(S_3-S_1)/6=-12A_2 .
\]
Thus the global test is \(g\mid u_1\), as claimed. A separate check uses the power sums of the offsets. By the Vandermonde argument for (4) the sum of \(3t^2-2t^3\) over a board is zero modulo \(n\). This polynomial equals 0 modulo \(q^2\) on \(t\equiv0\) and 1 modulo \(q^2\) on \(t\equiv1\). Thus \(qg=\gcd(q^2,n)\) divides \(q u_1\).

Finally a basis of \(L\) increases one \(u_t\) for \(t>0\) by one and decreases \(u_0\) by one. Its Gram determinant for \(D_\lambda^{-1}\) is \(\det(sq(I+\mathbf1\mathbf1^\top))=s(sq)^{s-1}\). For \(s=2\) the basis of \(L_m\) acquires the factor \(g\), canceling the factor \(g\) in \(|H_m|\) in (10). Since \(H(\lambda)=q\log s\) and \(\sum\lambda_a^2=q/s\), substitution proves (11). A signed compatible solution always exists by using only the first class.

The full profile estimate at \(s=4\) provides a further check on (5). In that case (4) and \(\sum m_c=n\) are equivalent to all four \(m_c\) being multiples of \(q\), by the same Vandermonde determinant. The balance equations give \(m_c=q u_c\). For nonuniform \(p_c=u_c/m\) the determinant product in \(F_q\) is \(q^{12}(\prod_c p_c)^{q-1}\), by inserting the weights in the square Vandermonde product. Stirling's formula in both (5) and (8) gives the same expression
\[
 m^3 (m/e^3)^n
        \prod_{c=0}^3 p_c^{-q u_c-q/2}
        \exp\left(-\frac{3q}2\sum_c p_c^2\right)
        (1+O_{\epsilon,q}(1/m))
\]
for \(p_c\ge\epsilon\).

## 7. Reproducible checks

For \(n=25,q=m=5,s=2\), (12) requires \(u_1=0\) or \(5\). In either case all rows use one residue of the offset and give \(T(5)^5=10^5\) boards. Indeed each coarse row then uses its own four blocks, and the fixed affine shifts in those blocks preserve bijectivity. The value \(T(5)=10\) follows by checking the \(120\) permutations. The following independent search uses only the four line families and the allowed cells. Every step chooses one uncovered line and branches over its remaining cells. Consequently each board is counted exactly once. A run with GCC and the options `-std=c++17 -O3` visited \(1\,698\,343\) nodes and counted \(100\,000\) boards each at 0 and 25 offsets in class zero, with zero boards at every intermediate count.

```cpp
#include <array>
#include <cstdint>
#include <cstdio>
using mask = unsigned __int128;
mask L[250]; int t[250], choices[100][10], d[100];
long long N[26], nodes;
void visit(mask used, int u, int depth) {
 ++nodes;
 if (depth==25) { ++N[u]; return; }
 int r[11], k=11;
 for (int j=0;j<100;j++) if (!(used>>j&1)) {
    int p[10], q=0;
    for (int a:choices[j]) if (!(L[a]&used)) {
       p[q++]=a;
       if (q==k) break;
    }
    if (!q) return;
    if (q<k) {
       k=q; for(int i=0;i<q;i++) r[i]=p[i];
       if (k==1) break;
    }
 }
 for(int i=0;i<k;i++) {int a=r[i]; visit(used|L[a],u+int(t[a]%5==0),depth+1);}
}
int main() {
 int a=0, R[4]={0,3,2,6};
 for(int x=0;x<25;x++) for(int c=0;c<25;c++) if(c%5<2) {
    t[a]=c;
    for(int j=0;j<4;j++) {
       int h=25*j+(x+R[j]*c)%25;
       L[a]|=mask(1)<<h;
       choices[h][d[h]++]=a;
    }
    ++a;
 }
 visit(0,0,0);
 for (int j=0;j<=25;j++) printf("%d %lld\n", j,N[j]);
 printf("%lld nodes\n",nodes);
}
```

The following check compares the logarithms of the finite and limiting determinant products in (2), taking \(\alpha=3/5\). The finite products for \(n=25,65,155,305,605,1205\) gave \(-5.237840,-5.163771,-5.152791,-5.151038,-5.150588,-5.150473\) to six decimals. The infinite product cut at \(|h|=10^3,10^4,10^5\) gave \(-5.149146,-5.150306,-5.150422\). These numerical checks concern the determinant normalization. The estimates in Section 3 establish the convergence and uniform error.

```python
import numpy as np
R = np.array([0,3,2,6])
D = R[None,None,:]-R[None,:,None]
def logs(X):
    signs, a = np.linalg.slogdet(X)
    assert min(signs)>0
    return a.sum()
def finite(n):
    s = 3*n//5
    x = np.arange(1,n)[:,None,None]*D/n
    return logs(np.sinc(s*x)/np.sinc(x))
def limit(K):
    z = 0.
    for d in (1,2,3,4,6):
        h = np.arange(1,K+1)
        h = h[np.gcd(h,d)==1]
        z += 2*logs((D%d==0)*np.sinc((3/5)*h[:,None,None]*D/d))
    return z
print("limit estimates")
for K in (1000,10000,100000):
    print(K, limit(K))
print("finite determinants")
for n in (25,65,155,305,605,1205):
    print(n, finite(n))
```

I also tested (12) by building the original five homogeneous coefficient equations per coarse cell, including the carries. The last \(s\) rows in the augmented test require that the constant terms sum to zero separately over each offset class. Thus the first kernel size checks the multiplicity, and the ratio to the second checks the obstruction index. In the elimination, a pivot coprime to \(p\) uniquely solves for one variable. When all entries are divisible by \(p\), lowering the modulus by that factor gives \(p\) possible lifts of every remaining coordinate. The following NumPy code passed all 60 cases, including \(q=25\) and \(m=125\).

```python
from math import gcd
import numpy as np
def rows(q,s):
    R=(0,3,2,6)
    constraints=[]
    phases=[[0]*(8*q) for _ in range(s)]
    for x in range(q):
        for t in range(s):
            B=[[0]*(8*q) for _ in range(5)]
            for i,r in enumerate(R):
                c,h=divmod(x+r*t,q)
                j=i*q+h
                for b,y in zip(B,(1,r,r*r,2*c,2*c*r)):
                    b[j]=y
                B[3][j+4*q]=1
                B[4][j+4*q]=r
                phases[t][j]+=c*c
                phases[t][j+4*q]+=c
            constraints+=B
    return constraints,phases
def size(C,p,a):
    N=len(C[0])
    score=0
    V=np.array(C,dtype=np.int64)
    while len(V) and a and N:
        I,J=np.nonzero(V%p)
        if len(I)==0:
            score+=N
            a-=1
            V//=p
        else:
            i,j=I[0],J[0]
            M=p**a
            row=V[i]*pow(int(V[i,j]),-1,M)%M
            V=(V-V[:,j,None]*row[None,:])%M
            V=np.delete(np.delete(V,i,axis=0),j,axis=1)
            N-=1
    return p**(score+N*a)
n=0
for q in [5,7,11,25]:
    for s in [2,3,4]:
        C,P=rows(q,s)
        for p,a in [(5,1),(5,2),(5,3),(7,2),(11,1)]:
            m=p**a
            h=size(C.copy(),p,a)
            assert h==m**3*(gcd(m,q) if s==2 else 1), (q,s,p,a,h)
            assert size(C+P,p,a)==m**3
            n+=1
print(n,'passed')
```
