# Referee report on the factorial remainder

I checked [factorial.tex](../paper/factorial.tex) against [expansion.tex](../paper/expansion.tex), including the normalization and cutoff in [rigidity.tex](../paper/rigidity.tex), [localization.tex](../paper/localization.tex) and [sparse.tex](../paper/sparse.tex). I found no counterexample or missing estimate in the factorial theorem. The constants can be taken independently of the order, even for \(q>n\). The last part of the proof can be shortened with the same absolute coefficient norm that is already used earlier. There is also a substantially smaller bound on the gcd arguments, proved below.

## Checks of the argument

1. **Cancellation for the attack arrangement.** For \(S\) of rational rank \(r\) let \(L\) be its saturation. The nonzero Smith factors describe \(L/\mathbb Z S\), so the gcd product counts precisely the maps \(L\to\mathbb Z/n\) vanishing on \(S\). For fixed \(L,\alpha\), any spanning sublist of the allowed rows has saturation \(L\). After assigning a greedy basis \(B\), the optional positions are exactly the rows lying in the span of their strictly earlier basis elements. This follows by induction through the ordered list. The signed sum in each such class is zero or \((-1)^r\). Each basis determines its unique saturation and supports at most \([L:\mathbb Z B]\le 2^r\) choices of \(\alpha\). This proves the bound, including rank zero. It also proves the sign \((-1)^r\) whenever the coefficient is nonzero. For the alternative partition formula, edges on a connected block and any of its spanning trees generate the same **integral** row lattice, by summing signed rows along paths. Thus rank and Smith factors both agree before evaluation.

2. **Frozen arithmetic and negative powers.** For any fixed \(m,n\), take \(D\) divisible by six and all nonzero Smith factors used through \(m\). Along \(N=n+kD\) the frozen \(H_a(1/N;n)\) agree with the actual probabilities for \(N\), simultaneously for \(a\le m\). Eventually \(N\ge m\). Starting with the Laurent polynomials from the formula for \(W\), the actual connected estimate along this sequence forces every coefficient below \(\lceil m/2-1\rceil\) in \(C_m\) to vanish. A nonzero lowest Laurent term would violate the bound as \(k\to\infty\). The same argument gives \(C_1=0\), and formal exponentiation gives polynomial \(W_m\). This route needs only the connected lemma. The stronger filtration in the paper works as well. The progression need only exist separately for each \(m,n\), so its possibly enormous modulus causes no loss in the uniform bound.

3. **Scaling the norms.** With the paper's \(1/m\) weights, \(B_0=32e^5\) works. The contributions are at most \(e^{4m}\) for \(H\), \(16^m\) for the fourth powers, \(2^m\) for the binomial sum, and \(e^m\) for \(m^m/m!\). Dividing by \(z^m\) is applied to the sum after cancellation. The norm comparison across sizes in the logarithm uses nonnegative powers, established in the preceding step. There are \(2^{m-1}\) ordered compositions, and the factors \(1/\ell\) in the logarithm can be dropped for this bound.

4. **Formal and analytic series.** In the identity with \(V_a(D)\), the logarithm and exponential are formal in \(t\). Only \(C_1,\ldots,C_m\) enter the coefficient of \(t^m\). For a fixed power \(z^j\), only \(C_a\) with \(a\le 2j+2\) enter. The sole degree-zero term in the exponent is \(-3t^2/2\), so the coefficient is a Gaussian times a polynomial, entire in \(t\). The \(\beta_{m,j}\) estimate gives absolute convergence at \(t=1\) on the left. This justifies summation at each degree without assuming any common positive radius in \(z\) across all \(m\). In particular \(a_j(n)\) is identified by the formal coefficient prescription in the expansion, without applying a fixed-\(q\) error bound at a growing \(q\).

5. **Real evaluation and localization.** One evaluates \(b_m(1/n;n)\) only for \(m\le\delta n\). For \(m>n\) the denominator can vanish there and only Taylor coefficients about zero are used. The localization theorem permits any sufficiently small *fixed* \(\delta\). Choose it after \(\rho\), then take its corresponding \(b>0\). Dividing the four-block localization error by \(p^4\) is harmless since \(p\ge e^{-n}\). The \(n^3\) equivalent phases in the cyclic case and the identity for \(R(G)\) give
   \[
   \frac{T(n)}{e^{-3/2}n^3(n!)^3/n^{2n}}
      = e^{3/2}\sum_{m\le\delta n} b_m+O(e^{-bn}).
   \]
   Thus both the normalization and the sign of the exponential prefactor agree with the Taylor coefficient sum. Taking \(q=0\) first shows that this normalization is asymptotic to the count, so the exponential additive bound in the displayed ratio also yields exponential relative accuracy. No sparse tail estimate beyond localization is needed for this argument on cyclic boards.

## Suggested simplification of the remainder

Write \(N_R(f)=\sum_j |[z^j]f|R^j\), extending the existing polynomial norm to power series. Choose \(0<\rho<\min(1/10,(16B_0)^{-2})\). For \(2\le a\le m\), putting \(d_a=\lceil a/2-1\rceil\) gives
\[
 N_{\rho/m}(C_a/a!)\le (2B_0)^a(\rho a/m)^{d_a}.
\]
The constant \(K=\exp(\sum_{a\ge2}(16B_0)^a\rho^{d_a})\) is finite. Apply the exponential series with the norm having weights \(8^\ell(\rho/m)^j\) on \(t^\ell z^j\), truncating the exponent at \(a=m\). Extracting \(t^m\) gives \(N_{\rho/m}(W_m/m!)\le K8^{-m}\). The denominator product costs at most \((1-\rho)^{-3m}\). We have proved the stronger joint estimate
\[
 \sum_{j\ge0}|\beta_{m,j}(n)|(\rho/m)^j\le K4^{-m}.
\]
Let \(s_m=b_m(1/n;n)\) for \(m\le\delta n\), and put \(s_m=0\) otherwise, with \(0<\delta<\rho\). Then for every \(m\ge1\)
\[
 \left|s_m-\sum_{j=0}^q\beta_{m,j}(n)n^{-j}\right|
 \le K4^{-m}\left(\frac m{\delta n}\right)^{q+1}.
\]
Indeed the omitted terms at small \(m\) have \((m/(\rho n))^j\le(m/(\delta n))^{q+1}\) for \(j\ge q+1\). At large \(m\) the same inequality holds for \(0\le j\le q\) since \(m/(\delta n)>1\). This removes the separate geometric tail and the \(q+1\) prefactor. The moment inequality in the paper and \(e^{-bn}\le(q+1)!/(bn)^{q+1}\) now allow \(B=\max(\delta^{-1},b^{-1})\) after adjusting \(C\). Any fixed \(0<c<1/B\) works for the last assertion.

## Optional sharpening of the arithmetic bound

For \(s\ge0\) put \(F(s)=\binom{s}{\lfloor s/2\rfloor}\). At order \(j\ge1\) it suffices to use gcd arguments at most
\[
 M_j=F(\lfloor3j/2\rfloor)
     =\binom{\lfloor3j/2\rfloor}{\lfloor3j/4\rfloor}.
\]
In particular \(M_1=1,\ M_2=3,\ M_3=6\), which already limits the third-order dependence on admissible \(n\) to divisibility by five.

**Minor estimate.** Choose a rational basis \(B\) of \(r\) attack rows from a system. Its lattice index in the saturation is a multiple of the system's index. Let \(a\) rows of \(B\) be axis differences and \(d=r-a\) be diagonal differences. In any \(r\)-column minor, expand each diagonal row into its \(x\)-part and its signed \(y\)-part. The number of diagonal rows assigned to \(x\) is forced by the number of \(x\) columns and the axis rows. There are at most \(F(d)\) contributing assignments. Each produces two square incidence minors after row and column permutations, with determinants in \(\{0,\pm1\}\). This last property follows by expanding a row with at most one nonzero entry, or using the all-ones kernel if every row has two entries. Thus the lattice index is at most \(F(d)\).

The coordinate change \((x,y)\mapsto(x+y,x-y)\) at every point exchanges the two classes of rows after dividing the transformed diagonal rows by two. The change and the row scalings are invertible over \(\mathbb Z[1/2]\), so the odd part of the index is preserved. Applying the first bound again gives an odd part at most
\[
 \min(F(a),F(d))\le F(\lfloor r/2\rfloor).
\]
This also improves \(2^r\) in the attack coefficient estimate to \(F(\lfloor r/2\rfloor)\) for odd \(n\).

**Passing to order \(j\).** For a nonzero term \(z^i h_A\) in \(C_m\) with \(A\) nontrivial, the filtration in the paper gives \(m\le2i\). In each contributing monomial from the logarithm the factors \(W_{m_\nu}\) have \(\sum m_\nu=m\), hence a combined denominator \(z^m\). The ranks of all attack systems used in the numerator sum to at most \(m+i\le3i\), since the fourth powers add only nonnegative degrees. The order of \(A\) is bounded by the product of the odd index bounds for these systems. Since \(F(s)F(t)\le F(s+t)\) by the binomial convolution, \(|A|\le M_i\). This reasoning survives products in the exponential by the same inequality and additivity of the orders in \(z\). The operators \(V_a(D)\) introduce no new arithmetic. Hence every group \(A\) used at order \(j\) has \(|A|\le M_j\), proving the claim.

One can also write \(a_j(n)=\sum_{d\le M_j,\ (d,6)=1}\lambda_{j,d}\mathbf1_{d\mid n}\) since \(h_A(\mathbb Z/n)\) counts characters of \(A\) whose orders divide \(n\). Even \(\sum_d|\lambda_{j,d}|\ll B^j j!\) follows by running the same norm proof in the divisor basis. Indeed \(\mathbf1_{d\mid n}\mathbf1_{e\mid n}=\mathbf1_{\operatorname{lcm}(d,e)\mid n}\) makes its coefficient \(\ell^1\) norm submultiplicative. In the initial greedy sum use \(\alpha:L\to\mathbb Q/\mathbb Z\) of finite image order \(d\) coprime to six, attaching the weight \(\mathbf1_{d\mid n}\). For any basis \(B\) these maps factor through \(L/\mathbb Z B\), so their total number is at most \(2^r\). This supplies the same initial norm bound. The divisibility of \(C_m\) holds in this basis since the indicators are linearly independent on admissible \(n\), by evaluation in increasing order of \(d\).

## Scope beyond cyclic groups

Use the normalization with \(n^2|\mathcal B(G)|\) throughout this paragraph. The same factorial estimate holds uniformly for groups generated by at most a fixed \(h\), with constants depending on \(h\). A basis now supports at most \([L:\mathbb Z B]^h\le 2^{hr}\) homomorphisms. The filtration already proved in the paper supplies the required divisibility. The coefficient prescription uses frozen \(|G[d]|\). This particular estimate on homomorphisms does depend on the generator bound.

There is a separate uniform version for elementary abelian groups \(G=(\mathbb F_p)^k,\ p>3\), including unbounded \(k\). Use rank over \(\mathbb F_p\) directly in the attack polynomial. The greedy argument gives \(\binom{4\binom m2}{r}\) as a bound at rank \(r\), and increasing \(k\) at fixed \(p\) proves divisibility by the connected estimate. All remaining arguments go through uniformly in \(k,p\). The coefficients in this version are the rank-over-\(\mathbb F_p\) ones, since the torsion factors have already been incorporated into degrees.

In fact this second construction also works on \(G=K\oplus(\mathbb F_p)^k\) with \(K\) generated by at most \(h\) elements. Give a system \(S\) of rank \(r\) over \(\mathbb F_p\) the weight \(z^r|K|^r\Pr_K(S)\), where the probability tests its equations on uniform \(K\)-points. This agrees with the actual probability at \(z=1/|G|\). Condition first on the \(K\)-points and restrict the attack list to rows they satisfy. Greedy cancellation over \(\mathbb F_p\), then averaging, bounds the absolute coefficient at degree \(r\) by \(\sum_B |K|^r\Pr_K(B)\) over independent \(r\)-subsets modulo \(p\). Each such \(B\) is rationally independent too, so each summand is at most \(2^{hr}\) by Smith reduction. Varying \(k\) at fixed \(K,p\) proves divisibility as above. This gives constants depending only on \(h\), with the coefficients defined for the chosen decomposition.
