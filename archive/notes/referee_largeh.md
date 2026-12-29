# Referee report on strong complete mappings as the doubling image grows

I checked the common phases, localization, coset weights and random-order estimate in the version of `paper/strong.tex` with the growing-\(h\) proof through the limit \(e^{-3/2}\). I found no fatal flaw. There is one literal displayed bound in the cross-reference to the old near-region estimate that needs a harmless change, described below. The Jensen step works even when \(h\) is tiny compared to \(\log n\).

Here are quantitative results. Put \(u=1/n,\ v=1/h,\ f=|H[2]|,\ t_3=|G[3]|\), and normalize by
\[
 S(G)=\frac{T(G)}{n h |\mathcal B(H)| (h!)^d d^n p_n^2}.
\]
The strongest conclusion, proved in (14) below, gives the following uniform first correction for eligible groups with \(h\to\infty\).
\[
 \frac{S(G)}{e^{-1/2}\theta_h}
 =1+\frac1n\left(\frac32+\frac{3}{2|4G|}+\frac{2}{|3G|}\right)
       +O\!\left(\frac1{nh}\right).
\]
In particular an expansion in \(n,d,h\) alone cannot in general give this precision. Both the size of \(4G\) and the size of \(3G\) can affect the coefficient. A shorter argument gives
\[
 S(G)=e^{-3/2}\left(1+\frac{1}{2h}+\frac{3}{2n}
                         +\frac{2t_3}{n^2}+O(h^{-2})\right).
 \tag{1}
\]
There is also a bound that stays useful when \(d\gg h\),
\[
 S(G)=e^{-1/2}\theta_h\big(1+O(1/n)\big).
 \tag{2}
\]
The proof below of (2) uses the fixed-\(h\) leading asymptotic in the paper. Combining it with the fixed-\(h\) rate in `notes/referee_smallh.md` gives (2) uniformly over *all* eligible groups. The proof of (1) only needs the growing-\(h\) part. A simpler direct argument for \(O(1/h)\) is included for use if one wants to keep the paper short.

## Audit of the existing argument

**Phase classification.** The three killing shifts for the first axis are \((a,0),(b,-b),(c,c)\), and those for the second can be chosen as \((0,a),(-b,b),(c,c)\). Their images in the target axis are arbitrary even in exponent two. Coincident kernels in this extreme case cause no problem. After applying the quadratic lemma, the double shift \((s,-s),(t,t)\) gives \(B_1(s,t)B_2(-s,t)=1\). The shift \((k,k)\) with \(k\in K\) gives a scalar times \(B_1(x,k)B_2(y,k)=\) a constant. Varying the two arguments independently forces both characters to be trivial. This proves descent along \(G/K\simeq 2G\). After removing a fixed refinement on \(H\), the residual characters obey \(\chi(k)\psi(k)=1\), equivalent to equality there. The mixed shifts cover arbitrary separate increments in \(H\) on the two diagonals. Thus the rectangle argument really does cover the full square of each coset. Different normalized pairs are distinct because their common polarization determines the chosen refinement downstairs. There are \(n\) choices of \(\chi\) and \(h\) choices of \(\psi/\chi\). The number of bicharacters is at most \(\exp(O(\log^3 n))\) by cyclic generators. The coset-scalar ambiguity cancels in each model and in the target monomial.

In the global product, setting \(y=0\) leaves precisely \(\prod_y F_2(y)\) after multiplying the other three columns. The identity \(q(z)q(-z)=B(z,z)\) gives the squared product used in the paper. For a primary cyclic decomposition the mixed exponent at \(B(e_i,e_j)\) is \(2\binom{d_i}{2}\binom{d_j}{2}h/(d_i d_j)\), divisible by \(\gcd(d_i,d_j)\). The diagonal exponent at \(B(e_i,e_i)\) is \(h(d_i-1)(2d_i-1)/6\), so for an admissible Sylow three-subgroup its contribution has order at most two. In even eligible groups \(4\mid d\) kills the possible order-four refinement factor. In odd order every refinement has odd order by the halving formula. A cyclic Sylow three-subgroup yields the stated nontrivial cube-root obstruction by taking a primitive value on its generator, since \(3\nmid d\). No existence theorem is needed.

**Entropy and stability.** For output \(P\) distinct summands can share only the \(Q\) coordinate, and conversely for output \(Q\). For the two axis outputs there is no overlap. The extra covariance is bounded by the displayed \(d/m\), using variance at most \(1/m\) in the shared sampled coordinate and the first moments of the other sampled coordinates. The diagonal terms cost at most \(3d/m+3n/m^2+n^2/m^3\). The norm bound for telescoping the mesh comes from the pairing \((x,P),(y,Q)\), so pairwise invertibility of \(P,Q\) is unnecessary. With sample count \(m\asymp_\alpha n^{2/3}+d\) the logarithmic cost is \(O_\alpha(m\log(en/m))\). Replacing this last logarithm by \(\log n\) would spoil uniformity. The additional model subspaces have dimension at most \(d\) each. Conjugation in the representing vector is consistent with the convention \(\langle z,w\rangle=\sum z\bar w\).

Near equality plus small modulus defect gives an \(L^2\) phase product error \(O(\sqrt\kappa)\) by the same independent pairing. After the three shifts and quadratic fitting on the first two axes, the phase product error is still \(O(\sqrt\kappa)\). Every fixed translation preserves this error, so the double shifts and \(K\)-shifts apply uniformly. A character on \(G^2\) within \(o(1)\) of a scalar must be trivial. A bicharacter uniformly close to one is trivial by fixing one argument. The character ratio restricted to \(K\) is then exactly trivial. Removing the resulting phases and replacing the two axes by constants costs \(O(\sqrt\kappa)\) in either tensor. This yields the required uniform implication, independent of \(d\). The nontrivial normalized quadratic gap in squared correlation is at most \(1/2\), enough to separate the model neighborhoods in the first two slots.

**Remainder and contour.** With no axis deviation the two diagonal laws agree. With one axis deviation and at most one diagonal deviation, the other diagonal coset function is also a function of the selected diagonal, independent of the axis. Two axis deviations with no diagonal deviation are special. Here \(\|ab-\zeta\|_1=O(\eta+\sqrt M)\) for a unit scalar \(\zeta\), by Cauchy–Schwarz and the norm bounds on \(a,b\). Given the sum coset the two axis marginals remain uniform, so the conditional absolute product costs \(O(\eta^2)\). All remaining terms have at least three deviations. This proves the stated bound without a peak bound on coset means.

One wording adjustment is advisable. In the old near-region estimate the intermediate base \(1+5\gamma+2^{k+1}\eta^3\) need not follow from the new remainder. Replace it by \(1+5\gamma+C\eta^{11/4}\) when invoking that estimate. Its final exponential bound is unchanged because \(\eta^{11/4}=\delta^{11/10}\). At larger \(M\) the total absolute binomial cost \(\exp(O((\gamma+\eta^2)n))\) is covered by the geometric-mean loss with exponent \(\eta^{3/2}n/4\), or by the radial loss when some radius is small. The original polytope, Jacobian and volume estimates use only the entropy and approximation bounds. They therefore carry over with the added normals.

**Reference law.** With \(m\) marked rows the relative completion factors from \(x,y,P\) are \(U_m(n)^3\). After completing \(P\), each coset of \(Q\) contributes \(U_{m_C}(h)\) under the remaining injectivity indicators. The normalization is \(p_n^3p_h^d\), and \(n^{2n}p_n^3p_h^d/n!=(h!)^d d^n p_n^2\). In particular the polynomial multiplier on the signed moment after multiplying by \(\binom nm\) is \(U_m(n)^2\). This power matters for the correction.

**Sparse order score.** The finite-difference expansion is pointwise even for \(m_C>h\) with the zero extension. It only depends on the cosets of the marked subset \(E\). Hence rows outside \(E\) still integrate unconditionally. On rows of \(E\), both diagonal tests have the same law under \(\nu,\nu_0\), and any axis and a diagonal have matching conditional laws given the coset. Two axes need not. Every surviving row has a centered axis factor, which kills \(\nu_0\), including under conditioning. It is essential to do this before taking absolute values.

For the exceptional cases, two distinct diagonal witnesses have probability \(2/3\) of at least one being earlier. Three different witnesses for the one-axis triple give \(5/4-1/12=7/6\) after the cap on \(P,Q\), since only one ordering event loses a unit. A repeated witness for an axis and a diagonal gives two independent labels and again at least \(7/6\) in expectation. A common sole witness for the diagonals and a distinct sole axis witness gives expectation one. If the axis is a singleton the half-unit singleton credit makes the expectation one as well. A sole neighbor for all three or four active labels has at least three active labels, and two such exceptional rows cannot have the same neighbor by overlap. This verifies all zero-gain types and the injection. In case (b) the successful order event has probability at least \(1/6\) and the bound \(md\) replaces \(mn\), because one earlier row fixes both diagonal values. In case (c) the free event has probability at least \(1/3\), and those rows must be in \(E\).

The set of recorded heavy cosets is determined by the assignment, independent of order. Its specification costs at most \(e^m(n/m)^L\), and \(L/d\le(m/n)^{1/2}\). Recording which steps count as free in that set suffices. Their individual cosets need not be specified. The number of uncharged low-degree rows in the remaining heavy cosets is at most \(24m\sqrt D/h\), which costs \(O(m\log D/\sqrt D)=O(m)\) in the score. One can take \(\beta=1/12\) in the stated score estimate. The given order-sum bound counts each row with at most \(n^{2-R_v}m^{R_v}\) choices before the two improvements. Charge \(n^{2a}\) to the removed pairs even if they interact through the coset weights. The light-row factors can be allocated individually because the common bound for \(c_{e_C}\) applies to all \(e_C\) rows at once. Multiplying out leaves \(m^r/r!\le e^m\). The Jensen application is legitimate with either sign of the score. For each assignment the unweighted absolute contribution is independent of order, so the fixed-order bound averages to a bound on the sum of these contributions times \(\mathbb E e^W\). The bound \(\mathbb E e^W\ge e^{\mathbb E W}\) is in the needed direction. There is no loss from the number of orders.

## A short direct \(O(1/h)\) proof

For \(r\ge12\) extract \(D^{-1}\le m/h\) in the sparse estimate with \(\beta=1/12\). The resulting sum is \(O(1/h)\) by shrinking \(\delta\) and imposing a sufficiently large absolute lower bound on \(h\), since the remaining powers give a geometric series in \(r\) and the removed pairs give an exponential series in \(a\).

For \(0\le r<12\), the number of orders is bounded absolutely. Use the rounded singleton exponent \(\lceil s/2\rceil\), and let
\[
 A=\sum R_v+\lceil s/2\rceil-r.
\]
Every assignment has \(\mathbb E A\ge0\) by the baseline row estimates. If \(E\ne\varnothing\), then any nonzero coset product gains at least \(m/h\) up to \(C^m\), since \(c_1=0\) and some \(e_C\ge2\) (for \(m\ge h\) the claimed bound is trivial). Choose an order with \(A\ge0\). If \(E=\varnothing\) and \(r>0\), choose an order with \(A\ge1\) if one exists. Otherwise the integer \(A\) is identically zero. There are then no ordinary rows and no type (c) rows. The injection forces at least one type (b) row, and an order can be chosen with a successful type (b) event. Either way one gains \(D^{-1}\le m/h\). Sum the fixed-order bounds over at most \(11!\) orders. This avoids any rounding of a score that contains two different logarithms.

Only \(r=0,\ E=\varnothing\) remains. Here the probability of any unwanted collision between pairs is \(O(m^2/n)\). For a column with \(k\) pair fibers the projection is \((-1)^k\mathcal U_n((2z-1)^k)\), differing from \((-1)^k\) by at most \(C^m m^2/n\) since the absolute coefficients sum to \(3^k\) and \(U_j(n)-1\le e^{m^2/n}m^2/n\) for \(j\le m\le n/2\). The prefactor \(U_m(n)^{-2}\) differs from one by \(O(m^2/n)\). These errors sum absolutely after division by \(a!\). Thus the result is \(e^{-3/2}+O(1/h)\), equivalently relative \(O(1/h)\) at the normalization in the theorem.

## Connected moments with a fifth partition

Here is the stronger argument. Keep the four permutation labels and append the fifth label \(c=P+H=Q+H\in G/H\) to both \(\nu\) and \(\nu_0\). Define
\[
 A_m=\int I_m\prod_C U_{m_C}(h)\,d\nu^m,\qquad
 W_m=n^m\int I_m\prod_C U_{m_C}(h)\,d\mu^m,\qquad
 \log\sum_{m\ge0}W_m z^m/m!=\sum_{m\ge1}C_m z^m/m!.
\]
Here \(A_0=W_0=1\). For clarity these are the weighted moments and connected coefficients throughout the rest of this note. The exact relations are
\[
 b_m=U_m(n)^2 W_m/m!,\qquad
 W_m=u^{-m}\sum_{j=0}^m(-1)^{m-j}\binom mj A_j
                     \prod_{i=j}^{m-1}(1-iu)^3.
 \tag{3}
\]
For the second identity average the \(m-j\) reference rows. The axis and \(P\) completions give three factors \(U_j(n)/U_m(n)\). Given those, each \(Q\) completion cancels the new part of the corresponding weight, leaving exactly the weights on the original \(j\) rows.

For the fifth label use cumulant weights \(k_l\) specified by
\[
 \log F(w)=\sum_{l\ge1}k_l w^l/l!,\qquad
 F(w)=\sum_{l=0}^h U_l(h)w^l/l!.
\]
Then \(\prod_C U_{m_C}(h)\) is the sum over all partitions of the rows into blocks each constrained to a common coset, with weight \(\prod_B k_{|B|}\). This follows by applying the ordinary moment-cumulant identity separately in each coset. Since \(F'=F+(w/h)F''\) through degree \(h-1\), the numbers \(l_j=k_{j+1}/j!\) satisfy
\[
 l_0=1,\qquad (h-j)l_j=\sum_{a+b=j-1}l_a l_b\quad(1\le j<h).
\]
Comparing to Catalan numbers gives \(0\le k_l\le(l-1)!(8/h)^{l-1}\) for \(l\le h/2\). The first four weights are
\[
 k_1=1,\quad k_2=\frac1{h-1},\quad k_3=\frac4{(h-1)(h-2)},\quad
 k_4=\frac{6(5h-6)}{(h-1)^2(h-2)(h-3)}.
\]
Use ordinary equality-partition weights \((-1)^{l-1}(l-1)!\) for the other four labels. The connected formula of the paper now uses five partitions and these weights, since integrals and weights multiply over connected components.

### Uniform bound

For \(2\le m\le h/2\), the following bound holds for all finite abelian groups,
\[
 |C_m|\le 8^m(m!)^5 h^{-\lceil m/2-1\rceil}.
 \tag{4}
\]
It also bounds the sum of absolute pattern contributions. Here \(C_1=0\).

Use additive frequency notation \((a,b,p,q,c)\), with \(c\) lifted from \(\widehat{G/H}\) to \(\widehat G[2]\). The transform of \(\mu\) is the indicator of
\[
 a+p+q+c=b+p-q+c=0,\qquad (a,b)\ne(0,0).
 \tag{5}
\]
Indeed \(\nu_0\) imposes the same two equations with both axes zero. All Fourier contributions to a pattern of equalities are nonnegative apart from the external partition weights. Thus one can bound its \(\mu\)-integral by the \(\nu\)-probability of its equalities. For a nonzero integral choose one Fourier assignment supporting it. Make a graph from the nonzero entries of that assignment, joining all rows with nonzero frequencies in each equality block. Each nonempty such clique has size at least two by the block sum relation.

Call a row relation *high* if it contains a nonzero axis. It then has at least three nonzero entries and two independent labels among the first four. In fact an axis cannot be canceled by a single other direction, and two axes or an axis and a diagonal give an independent pair. Every original vertex is high by (5). A nonempty relation without an axis, called *low* here, needs at least two entries among \(P,Q,c\).

A cut vertex of a component splits its own relation into nonempty relations, one for each piece left by its removal. This follows by summing the two row equations on the piece and using the zero frequency sum on each clique. A nonzero column at the cut vertex belongs to exactly one piece because all its other nonzero entries in that block form a clique. Since there are only five columns, a high vertex can split only into one high and one low relation, of sizes three and two. A low one cannot split at all. Split a component recursively at cut vertices, duplicating each separating vertex and assigning the two relations to the respective copies. The cut argument remains valid after each split. No clique is broken. A component on \(s\) original vertices becomes \(j\) pieces without cut vertices, with \(s\) high vertices and \(j-1\) low vertices counted over the pieces. In particular there is a piece containing only high vertices. An edge alone is an allowed piece.

For a fifth-column block with \(l\) members and \(k\ge2\) nonzero entries, assign \(k-1\) of the factors \(1/h\) in the bound on \(k_l\) to its nonzero clique. Save the rest for later. If there are no nonzero entries save all \(l-1\). Consider the probability cost of enforcing the nonzero clique equalities together with these assigned factors. Costs of different pieces multiply. At each split, conditional on the fixed cell at the cut vertex the two sides are independent and the probability of either side is constant in that cell, by translating all cells together. This also works for coset equalities.

In a piece with \(s_i\) vertices use the order and reverse order from the connected-graph proof in the paper, with every internal vertex having an earlier and a later neighbor. When exposing a vertex with one earlier label the weighted probability is at most \(1/n\). For the fifth label alone the probability is \(1/d\), accompanied by its assigned \(1/h\). Two earlier labels cost at most \(1/(nh)\), including \(P,Q\) and all pairs involving the fifth label. A pair among the first four other than \(P,Q\) costs \(1/n^2\). At an internal high vertex at least one orientation sees two or more earlier labels since its at least three incidences all have witnesses. At the last vertex we always gain \(1/h\) beyond the baseline \(1/n\), and gain \(1/n\) beyond it in a piece with no low vertices. Thus the better order in each piece costs at most
\[
 n^{-(s_i-1)} h^{-1-\lceil b_i/2\rceil}
\]
where \(b_i\) counts high internal vertices. In one all-high piece replace the first \(1/h\) by \(1/n\). Since \(\sum_i(s_i-1)=s-1\) and \(\sum b_i\ge s-2j\), the component costs at most \(n^{-s}h^{-\lceil s/2-1\rceil}\).

If there are \(z\) nonzero components, the original connected pattern includes a tree of extra comparisons joining them. One may choose, for each original equality block, a tree on the distinct components it meets, then take a spanning tree of the union. For a fifth-column block with \(k\ge2\) nonzero entries at most \(l-k\) tree edges are needed because the nonzero clique lies in one component. This fits the saved factors above, as does the case \(k=0\). Conditioning only on nonzero equalities, the components are independent and the label at a chosen vertex is uniform by translation. Peel leaves. Each tree edge costs \(1/n\), including a fifth-column comparison with its saved factor. Therefore the total cost is at most \(n^{-m}h^{-\lceil m/2-1\rceil}\). Multiply by \(n^m\), by at most \(8^m\) from cumulant bounds, and sum the products of factorial weights over five partitions, giving (4).

### From connected bounds to local sums

Let \(L=\lceil A\log h\rceil\) with \(A\) a sufficiently large fixed constant. The sparse estimate makes the contribution of \(m>L\) smaller than any specified fixed power of \(1/h\) by choosing \(A\) appropriately. In the norm \(\|\sum a_m z^m\|_*=\sum |a_m|2^m\), the majorants for \(C_m z^m/m!\) two steps apart have ratio \(O(L^8/h)\) by (4). Hence the argument of the paper for its full expansion applies with \(h\) replacing \(n\) in all tail bounds and with \(U_m(n)^2\) in (3). In particular for each fixed \(q\ge0\),
\[
 \sum_{m\le\delta n}b_m z^m=
 \sum_{j=0}^q u^j V_j(D)
 \exp\left(\sum_{a=2}^{2q+2}C_a z^a/a!\right)+O_q(h^{-q-1}),\qquad
 D=z\frac{d}{dz},\quad
 V_j(m)=[x^j]\prod_{i=0}^{m-1}(1-ix)^{-2}
 \tag{6}
\]
uniformly on \(|z|\le1\). The Taylor remainder for the multiplier through \(q\) is \(O_q((1+m)^{2q+2}u^{q+1})\) for \(m\le L\), by the same circle of radius \(1/(4(1+m)^2)\). At first order the differential operator is \(V_1(D)=D(D-1)\).

## Small connected coefficients and the explicit correction

The finite calculation uses only \(m\le4\). Here is a reproduction recipe with the full outputs. Write
\[
 D_0(v)=(1-v)^2(1-2v)(1-3v).
\]
For each of the four partitions used for ordinary attacks insert comparisons to the first row of every block. Fix the last point at zero by simultaneous translation. Take a fifth partition with \(\ell\) comparisons, this time representing each coset equality by
\[
 P_i-P_j+2z=0
\]
with its own new uniform \(z\in G\). The probability of the original constraints is \(h^\ell\) times the probability of these augmented equations, because a solvable equation in \(z\) has probability \(1/h\). Diagonalize the integer matrix by unimodular operations, and let \(r+\ell\) be its rank. In this calculation the diagonal entries can be taken in \(\{1,2,3,4,6,12\}\) up to sign. Let \(a+\ell,k,l\) count entries divisible by \(2,4,3\), respectively. The probability is
\[
 u^r d^a f^k t_3^l
\]
by \(|G[4]|=d f\) and coprimality of two and three. Multiply by the product of ordinary equality weights and by \(D_0(v)\) times the fifth-column cumulant weights. For non-singleton block sizes \(\varnothing,2,22,3,4\) the latter polynomial is respectively
\[
 D_0(v),\quad v(1-v)(1-2v)(1-3v),\quad
 v^2(1-2v)(1-3v),\quad 4v^2(1-v)(1-3v),\quad
 6v^3(5-6v).
\]
Sum, replace \(d=v/u\) and use (3). The result for \(C_2=W_2\) is exactly \(-3+u\). The other two are \(C_3=W_3\) and \(C_4=W_4-3(-3+u)^2\). Below each row lists coefficients of \(v^0,\ldots,v^4\) in \(D_0(v)C_m\) at the indicated monomial.

| \(m\) | monomial | \(1\) | \(v\) | \(v^2\) | \(v^3\) | \(v^4\) |
|---:|:---|---:|---:|---:|---:|---:|
|3| \(u\) |48|−372|984|−1020|360|
|3| \(uf\) |0|12|−48|36|0|
|3| \(u^2\) |−72|504|−1224|1224|−432|
|3| \(u^3\) |16|−112|272|−272|96|
|4| \(1\) |0|12|−72|132|−72|
|4| \(u\) |−312|2292|−5940|6192|−2160|
|4| \(uf\) |0|−12|156|−216|0|
|4| \(u^2\) |36|2496|−14400|18360|−6480|
|4| \(u^2t_3\) |48|−48|0|0|0|
|4| \(u^2f\) |0|−1128|5004|−3888|0|
|4| \(u^3\) |3294|−26946|74142|−78030|27540|
|4| \(u^3f\) |0|1296|−5184|3888|0|
|4| \(u^4\) |−3564|24948|−60588|60588|−21384|
|4| \(u^5\) |648|−4536|11016|−11016|3888|

In particular \(f\le\min(d,h)\), \(t_3\le h\), and
\[
 \begin{aligned}
 C_3 &=48u+12uvf+O(uv),\\
 C_4 &=\frac{12v}{1-v}-312u-12uvf+48u^2t_3+O(uv).
 \end{aligned}
 \tag{7}
\]
Both \(uvf\le v^2\) and \(uvf\le u\) are useful. The \(u^2 t_3\) term can be of size \(u\). For instance, \(t_3=n\) on elementary abelian three-groups. The table is generated by `python3 -B experiments/hgrow_first.py` using only the standard library. To reduce the number of small matrices it takes row permutations, axis swaps and diagonal swaps. Each preserves coset equality and its multiplicity polynomial, and the fifth partition still ranges over all choices.

Now take \(q=1\) in (6). Write \(g(z)=e^{-3z^2/2}\), so \(g''(1)/g(1)=6\). The first correction at one is
\[
 \frac{u}{2}+8u+\left(\frac v2-13u+2u^2t_3\right)+6u
 =\frac v2+\frac{3u}{2}+2u^2t_3.
\]
All discarded terms are \(O(v^2)\), proving (1). Since \(\theta_h=e^{-1}(1+v/2+O(v^2))\), this is equivalently
\[
 \frac{S(G)}{e^{-1/2}\theta_h}
  =1+\frac{3}{2n}+\frac{2|G[3]|}{n^2}+O(h^{-2}).
 \tag{8}
\]
For \(d=1\) it gives \(2/n+2|G[3]|/n^2\) at the \(e^{-3/2}\) normalization, consistent with the odd-order slope calculation to the stated precision.

As an independent check I also ran the script's direct weighted enumeration through size four for cyclic factors \((5),(8),(3,3),(4,3),(8,2),(4,4),(5,2,2)\). All seven checks passed. This calculation scans nonattacking subsets after fixing the first cell at zero, separates them by the actual diagonal coset sizes, and compares the result with the equality-partition calculation before applying (3). The identities for these moments do not need eligibility.

## A relative \(O(1/n)\) bound even when \(d\gg h\)

The following interpolation argument keeps the fixed-\(h\) limiting factor *exact* and compares the sparse series to its limit with a quantitative bound. It also yields higher accuracy via a finite number of weighted moments.

Write \(G=G_0\oplus V\) as in the fixed-\(h\) proof, where \(V\) has exponent two and order \(b\), and keep \(G_0\) fixed as \(b\) varies over powers of two. Write \(g=|G_0|\). In fact \(g=hf\le h^2\), since each cyclic two-primary summand of order at least four contributes a factor two both to \(|G_0[2]|\) and to \(f=|H[2]|\). Thus \(d=bf\) and \(n=bg\). For each \(m\) write \(b_m(b)\) for the right side of the paper's local coefficient formula on this group, extending it by zero for \(m>\delta n\). Subscript \(m\) distinguishes these coefficients from the group size \(b\).

### A summable comparison with the limit

Take \(\delta\) small and \(h\) larger than an absolute constant. The sparse bound for the absolute sum, including the splitting into supports and \(E\), gives \(\ll e^{-2m}\) uniformly for every \(b\) by taking the cutoff small enough. I claim that \(b_m(\infty)=\lim_{b\to\infty}b_m(b)\) exists and
\[
 |b_m(b)-b_m(\infty)|\ll (1+m)^2 e^{-2m}/b.
 \tag{9}
\]
This comparison uses the absolute sum *after* the cancellations of inactive tests in the paper.

Fix the supports, \(E\), the \(G_0\)-cells on the \(m\) positions, the fiber partitions within the four active strings, and the partition by coset on \(E\). The finite-difference factor is now independent of \(b\). In \(V\), equalities are linear equations in the \(2m\) variables over \(\mathbb F_2\), imposed coordinatewise. The required non-equalities either hold automatically by distinct \(G_0\) parts or exclude a specified homogeneous equation. An inconsistent \(G_0\) equality or a forced \(V\) equality forbidden by the pattern kills the class identically. Otherwise, with \(r\) the rank of the equality system, the probability of the exact class in \(V\) is
\[
 b^{-r}(1+O(m^2/b)).
\]
Indeed each of at most \(5\binom m2\) unwanted equalities costs \(1/b\) under conditioning. This comparison holds uniformly even when the system has many redundant equations.

The fiber formula expands with a fixed sign into nonnegative terms by writing each factor as \((|B|-1)+|B|(z-1)\). For the \(h_j(n)=\mathcal U_n((z-1)^j)\) in this expansion, further expand the recurrence
\[
 h_{j+1}(n)=\frac{j}{n-j}(h_{j-1}(n)+2h_j(n)).
\]
It uses positive coefficients, and each nonzero path to \(h_0=1\) gives a constant times \(n^{-p}\prod_i(1-i/n)^{-1}\) with \(p\) steps, at most \(m\) steps per column. These refinements preserve the original absolute sum term by term. Finally \(\binom nm/U_m(n)=n^m/(m!U_m(n)^2)\). For \(b\ge C(1+m)^2\), each resulting nonzero term is therefore
\[
 a\,b^j(1+O(m^2/b)),\qquad j\in\mathbb Z,
\]
where \(a\ne0\) is independent of \(b\), the implicit constant is absolute, and there are finitely many terms at fixed \(m,G_0\). For example, the product corrections from all denominators are \(1+O(m^2/n)\) in this range. The sparse absolute bound as \(b\to\infty\) forces \(j\le0\) for each term. At the least power of two \(b_0\ge C(1+m)^2\) choose \(C\) so the relative errors are at most \(1/2\) and \(m\le\delta g b_0\). Then \(\sum |a| b_0^j\ll e^{-2m}\). For \(b\ge b_0\) the negative powers are bounded by this sum times \(b_0/b\), and the zero powers differ from their limits by \(O(m^2/b)\) times the sum. For smaller \(b\) use the triangle inequality and \(b_0\ll (1+m)^2\). This proves (9) including the zero extension.

For all sufficiently large \(h\) we have
\[
 \sum_m b_m(\infty)=e^{-1/2}\theta_h.
 \tag{10}
\]
One way to see the required uniformity is to keep the fixed positive margin in the localization proof. For fixed \(\delta,\gamma,\epsilon,\tau\) and the fixed net accuracies the logarithmic cost per coordinate is \(O(h^{-1}\log(eh)+n^{-1/3}\log(en))+o(1)\). In the volume proof choose the approximating mesh radius first to leave a strict exponential margin, then choose a lower bound for \(h\) to absorb its fixed net constants. Thus the growing-\(h\) localization error is still exponentially small for every fixed \(h\) above this absolute threshold as \(b\to\infty\). The group is eligible for all sufficiently large \(b\) if its Sylow three-subgroup is admissible. Now the fixed-\(h\) theorem and (9) give (10).

Equivalently, one can avoid any quantitative reading of the entropy argument. If (10) failed for arbitrarily large \(h\), choose a sequence of such \(G_0\) with \(h\to\infty\). For each one take \(b\) so large that the fixed-\(h\) limiting error, the error in the sum from (9) and the uniform exponential error bound in growing-\(h\) localization are each less than one quarter of that group's nonzero discrepancy in (10). Localization applies along this sequence, a contradiction.

### Comparison for the short connected series

Let \(C_j(b)\) denote the weighted connected coefficient and \(C_j(\infty)\) its limit. For \(2\le j\le h/2\) we have
\[
 |C_j(b)-C_j(\infty)|
 \le \frac{16^j(j!)^5}{b}\,h^{-\lceil j/2-1\rceil}.
 \tag{11}
\]
To prove this, discard patterns whose signed integral is zero for every \(b\). For each remaining pattern use one nonzero Fourier assignment at any \(b\) for which it exists. The graph proof of (4) bounds the underlying \(\nu\) equality probability times the fifth-column costs on *every* group in this family, including \(b=1\). Only the graph and the support of the assignment were used after (5). Expand each surviving \(\mu^j\) as a sum of at most \(2^j\) signed terms by choosing \(\nu\) or \(\nu_0\) separately in each row. Each unsigned equality probability is at most the \(\nu^j\) probability, because the Fourier indicators of \(\nu_0\) are bounded by those of \(\nu\). It factors exactly into the probability on \(G_0\) times \(b^{-r}\) for some rank \(r\) over \(\mathbb F_2\). On a reference row the \(V\) parts of the two axes are independent uniforms, independent of the common uniform \(V\) part of the diagonals and fifth label. Thus all equality tests stay homogeneous and linear. The factor \(n^j\) makes the resulting term a constant times \(b^{j-r}\), with no positive power possible by the uniform bound on that *individual* term. At \(b=1\) the same proof of (4) bounds the sum of absolute coefficients with only the extra \(2^j\) factor. This proves (11). In particular all limits here are limits of finite polynomials in \(b^{-1}\).

Put \(L=\lceil A\log h\rceil\) for a sufficiently large absolute \(A\), and define
\[
 P_b(z)=\sum_{j=2}^L C_j(b)z^j/j!,\qquad
 P_\infty(z)=\sum_{j=2}^L C_j(\infty)z^j/j!.
\]
Their \(\|\cdot\|_*\) norms are \(O(1)\) by (4). Through degree \(L\) the coefficients of \(e^{P_b}\) and \(e^{P_\infty}\) are \(W_m(b)/m!\) and \(b_m(\infty)\) respectively. The second identity follows by taking \(b\to\infty\) in the first one and using \(U_m(n)\to1\). For \(j\ge5\), (11) and the ratio estimate used for (6) give total difference norm \(O(1/(bh^2))=O(1/n)\) because \(g\le h^2\). For \(j=2,3,4\), (7) and \(C_2=-3+u\) give \(O(1/n)\) as well. Hence
\[
 \|e^{P_b}-e^{P_\infty}\|_*\ll1/n.
\]
The multiplier \(U_m(n)^2=1+O(m^2/n)\) through degree \(L\) costs \(O(1/n)\) in the evaluation norm, by \(\|e^{P_b}\|_*=O(1)\). For \(m>L\) sum (9), at cost \(O(1/(b h^2))\) or smaller. This proves (2) by (10) and localization. The implied constant here is absolute, and \(e^{-1/2}\theta_h\) stays bounded away from zero.

### A finite first correction on the \(1/n\) scale

There is a version with a uniform \(O(1/(nh))\) remainder, retaining only two more connected moments. Write \(\Delta C_j=C_j(b)-C_j(\infty)\). Then
\[
 \frac{S(G)}{e^{-1/2}\theta_h}
 =1+\frac{3}{2n}+\frac{2t_3}{n^2}+\frac{3f}{2nh}
       +\frac{\Delta C_5}{120}+\frac{\Delta C_6}{720}
       +O\!\left(\frac1{nh}\right).
 \tag{12}
\]
Here \(\Delta C_5,\Delta C_6=O(1/(b h^2))=O(f/(nh))\) by (11). All terms in (12) are finite calculations. In particular \(C_j(\infty)\) may be obtained by retaining the \(b^0\) terms in the row expansion above. To verify (12), use \(j\ge7\) in (11) to obtain norm \(O(1/(b h^3))\), which is \(O(1/(nh))\). Also \(P_\infty(z)=-3z^2/2+O_*(1/h)\). The difference of the exponentials can therefore be replaced by \(e^{-3z^2/2}\sum_{j=2}^6\Delta C_j z^j/j!\) with norm error \(O(1/(nh))\). The first multiplier correction is \(u D(D-1)e^{-3z^2/2}\) to the same accuracy after evaluation. Extending the difference past \(L\) is safe since its norm is already \(O(1/n)\), and (9) makes the true tail difference negligible. Evaluating at one and dividing by \(e^{-1/2}\theta_h=e^{-3/2}(1+O(v))\) proves (12) using (7). This also gives the simpler uniform assertion
\[
 \frac{S(G)}{e^{-1/2}\theta_h}
  =1+\frac{3}{2n}+\frac{2t_3}{n^2}
       +O\left(\frac{|H[2]|}{nh}\right).
 \tag{13}
\]
Unlike (8), this remains an effective expansion when \(d\gg h\) and \(f=o(h)\). The only family where its remainder can have size \(1/n\) is when \(|2H|\) stays bounded.

## Eliminating the size-five and size-six terms

The \(O(f/(nh))\) loss in (13) can be avoided, giving the explicit formula
\[
 \boxed{\displaystyle
 \frac{S(G)}{e^{-1/2}\theta_h}
 =1+\frac{1}{n}\left(\frac32+\frac{3}{2|4G|}+\frac{2}{|3G|}\right)
       +O\!\left(\frac1{nh}\right).}
 \tag{14}
\]
Indeed \(f/h=1/|4G|\) and \(t_3/n=1/|3G|\). It suffices by (12) to prove \(\Delta C_m=O(1/(nh))\) for \(m=5,6\).

### A rank test over order four

Take one of the unsigned row choices in the proof of (11), and use one new variable \(z\) per fifth-column comparison as above. On a reference row use two independent uniforms for the axes and read its two diagonals from another independent uniform board cell. This gives an integer matrix of homogeneous equations. If \(\ell\) denotes the number of fifth-column comparisons, its probability on any finite abelian group is the original equality probability times \(h^{-\ell}\). Thus the fifth-column cumulant bound has already been paid up to constants depending only on \(m\).

Denote by \(E(a)\) the negative base-two logarithm of this augmented probability on \(\mathbb Z/2^a\), and put \(E(0)=0\). For nonzero Smith entries \(s_i\),
\[
 E(a)=\sum_i(a-\operatorname{ord}_2(s_i))_+.
\]
This is an integer convex sequence. The power of \(b\) in (11) is \(m-E(1)\), since the fifth comparison on a pure elementary two-group is just an ordinary comparison of the now coincident diagonals. Only the choices with \(E(1)>m\) contribute to \(\Delta C_m\). We claim
\[
 E(1)>m\quad\Longrightarrow\quad E(2)\ge 2m+3
 \qquad(m=5,6).
 \tag{15}
\]
For \(E(1)\ge m+2\) this follows by convexity. For \(E(1)=m+1\), (15) gives \(E(a)\ge am+2(a-1)+1\) for every \(a\ge1\), by monotonicity of successive differences. The same bound holds for \(E(1)\ge m+2\). Consequently each cyclic two-primary summand contributes a further factor \(1/2\) beyond \(n^{-m}h^{-2}\). On the odd part the augmented probability bound from (4) holds without further savings. This argument applies to the augmented probability on every factor individually, whatever the size of that factor's doubling image. It uses the graph bound with one \(1/h\) per fifth comparison and does not require defining the cumulants on each factor. Multiplying the probabilities gives \(n^{-m}h^{-2}/d\), which after the prefactor \(n^m\) is \(1/(nh)\). There are only boundedly many terms for \(m=5,6\).

### Proof of (15)

Work first with the full \(\nu\) law in each row on \(\mathbb Z/4\), which can only increase the probability by the Fourier domination argument. Use the graph supplied by (5) on any group where the signed pattern was nonzero, exactly as in (11). For this order-four board \(n=4,h=2\). Count costs in bits, the negative base-two logarithm of each probability bound, including one bit per fifth-column comparison from the augmented variables.

Let \(J\) be the total number of pieces after splitting cut vertices in all nonzero components. In a piece of size \(s\) with \(a\) high vertices, the baseline cost in each order is \(2(s-1)\) bits. Across its forward and reverse orders each internal high vertex gains at least one extra bit. Each high endpoint gains two extra bits when last, and each low endpoint gains at least one when last. The total extra across both orders is thus at least \(a+2\). Taking the better order per piece, then adding two bits per edge of the tree joining components, gives the lower bound
\[
 E(2)\ \ge\ \frac{5m+2J-4}{2}.
\]
Here \(\sum a=m\) and the baseline over pieces plus the tree is \(2(m-1)\). If \(J\ge2\) this proves (15) by integrality.

We may therefore suppose the nonzero graph is connected with no cut vertex, and that the cost is exactly \(2m+2\). First restrict to the ordinary equalities on nonzero incidences and to the fifth comparisons within their nonzero cliques, discarding all other comparisons. The same argument gives cost at least \(2m+2\) on this reduced event. Thus all reductions and the replacement of any reference rows by full rows must have preserved the order-four probability.

For a graph without cut vertices one can prescribe any two distinct endpoints of a forward order with both an earlier and a later neighbor at every internal vertex. Start with a simple path between the endpoints and insert paths as in the paper. Every remaining connected part has at least two attachments because there is no cut vertex. This argument does not need an edge between the chosen endpoints.

Across the forward and reverse orders the minimum cost is \(4(m-1)+4+(m-2)=5m-2\) bits. There is no slack at \(m=6\) and just one bit of slack at \(m=5\), since twice the assumed cost is \(4m+4\). At an internal vertex with both axes nonzero, one of the orientations sees a pair involving an axis and another label, gaining at least two bits instead of the minimum one. This remains true for a pair involving the coset, since an axis and a coset are independent and the latter has its extra bit. With just one nonzero axis, (5) forces both diagonal frequencies to be nonzero. For example if \(a\ne0,b=0\), then \(p=q-c\), \(a=-2q\), hence \(p,q\ne0\). If the fifth entry is also nonzero, either an orientation sees the axis with another label, or one orientation sees \(P,Q,c\) together, gaining at least two bits again. Since endpoints may be prescribed, there are no such exceptional vertices at \(m=6\) and at most one at \(m=5\). The fifth entry cannot then be nonzero anywhere since every such incidence must have a witness. No discarded fifth comparison is possible either, since it would cost at least one additional bit.

It remains to consider a reduced graph of ordinary comparisons. We may test its rank over \(\mathbb F_2\) on full rows. In fact any dropped ordinary equality that holds identically on the reduced order-four solution set also holds on the order-two solution set, by embedding \(\mathbb Z/2\) into \(\mathbb Z/4\) by doubling. The row replacements preserve the order-two probability as well. Otherwise a frequency assignment allowed for full rows and lost on a reference row over order two would give such a lost assignment over order four, by the embedding of characters as order-two characters and the same block sums. Fourier coefficients in this comparison are nonnegative, so this would strictly decrease the order-four probability. Thus the reduced full-row rank equals \(E(1)\).

**Six rows.** Every vertex has one active axis and both diagonals. If \(P,Q\) at a vertex admit distinct witnesses, take those witnesses as the two endpoints. In one orientation the axis is then seen with a diagonal at this internal vertex, costing an extra bit beyond the minimum. Likewise if the axis has two distinct witnesses choose them as endpoints. Both are impossible. Hence \(P,Q\) tie identical pairs, and the axis incidences also form pairs. On the order-two board the two diagonal columns coincide, so there are at most three independent diagonal comparisons and three axis comparisons. This gives \(E(1)\le6\), a contradiction.

**Five rows.** There are \(e\in\{0,1\}\) vertices with both axes active. Every other vertex has a single active axis and both diagonals, and every vertex has some active diagonal. Let \(A\) be the number of active axis blocks across the two axes, and \(B\) the number of blocks of the joined diagonal partition. Thus \(A\le\lfloor(5+e)/2\rfloor\), \(B\le2\). Over order two the rank is
\[
 E(1)=5+e-A+5-B.
\]
Indeed the axis equalities have rank \(5+e-A\), leaving an independent variable for each active axis block. At each single-axis vertex the diagonal value \(z_i=x_i+y_i\) can be chosen independently of these variables. At most one \(z_i\) is already determined, so joining the diagonals imposes exactly \(5-B\) further conditions. The rank is at least six and by convexity at most six when \(E(2)=12\). Thus \(B=2\), with sizes \(2,3\), and \(A\) is maximal.

Since \(E(2)=2E(1)\), every order-two solution lifts to order four. Indeed each liftable order-two solution has the same number of lifts, equal to the size of the order-two kernel, and the kernel sizes here attain the product. In any joined diagonal block avoiding the possible two-axis vertex, both \(P\) and \(Q\) must be constant individually, since there are at most three members and no active singleton. Thus lifting forces the parities of all \(x_i\) in that block to be identical, by \(2x_i=P_i+Q_i\). This identity of parities must hold for every order-two solution. The common diagonal value in the block is free, independently of all axis-block variables. The \(x_i\) in the block are either an axis-block variable or that variable plus the free common diagonal value, according as the active axis is \(x\) or \(y\). Consequently all members must use the same axis and the same axis block.

If \(e=0\), both joined diagonal blocks have this property. Since \(A=B=2\), the two blocks are disconnected in the reduced graph. If \(e=1\), all three active axis blocks are pairs. The joined diagonal block avoiding the two-axis vertex cannot have size three, and if its size is two it is itself an isolated pair. Both cases contradict connectivity. This proves (15), and hence (14).

### Checks on the resulting expression

For odd order, \(|4G|=n\) and \(h=n\). Replacing the normalization in (14) by \(e^{-3/2}\) adds \(1/(2n)\) to the first correction. One obtains \(2/n+2|G[3]|/n^2+O(n^{-2})\), including the characteristic-three shift. For \(G=(\mathbb Z/4)^{2k}\), \(f=h=d\), and (14) gives \(3/n+O(1/(nh))\) relative to \(e^{-1/2}\theta_h\). The groups \((\mathbb Z/8)^k\oplus(\mathbb Z/2)^k\) have identical \(n,d,h\) but \(|4G|=2^k\), giving coefficient \(3/2+o(1)\) at the \(1/n\) scale. For odd order compare \((\mathbb Z/3)^{2k}\) and \((\mathbb Z/9)^k\) to see the independent effect of \(|3G|\). Formula (14) is a genuine first-order expansion when \(h\to\infty\). With bounded \(h\), the fixed-\(h\) estimate \(O_h(1/n)\) only supplies an error of the same order as the displayed correction.

I ran `python3 -B experiments/hgrow_rank.py` to check (15) independently after the endpoint and connectivity reductions. The script uses binary linear algebra and counts lifts to order four directly. With five rows the 492 connected cases with maximal \(A,B\), up to fixing the joined partition when \(e=0\), split into 264 with \((E(1),E(2))=(6,13)\) and 228 with \((6,14)\). With six rows, after fixing the common diagonal matching, the 64 connected cases split into 16 with \((6,14)\) and 48 with \((6,15)\). This checks the two ranks without using the small-moment diagonalization code.

