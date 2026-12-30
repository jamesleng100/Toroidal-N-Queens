# Higher-order expansion of the sparse arcs

This note continues [the sparse support estimate](fourier_sparse.md). Keep its notation, with all arrays equal to
\[
L=\{(x,y,x+y,x-y):x,y\in\mathbb Z/n\mathbb Z\},\qquad (n,6)=1.
\]
Put \(b_m=\sum_{|\cup A_j|=m} b(\mathbf A)\). In particular,
\[
b_m=\sum_{|\operatorname{supp}(a,b)|=m} A(a)A(b)A(a+b)A(a-b).
\]

**Theorem.** For sufficiently small fixed \(\delta>0\) and each fixed nonnegative integer \(q\),
\[
\tag{8}
\sum_{m\le\delta n} b_m t^m
=e^{-3t^2/2}\left(1+\sum_{d=1}^q \frac{P_{d,n}(t)}{n^d}\right)+O_q(n^{-q-1}),\qquad |t|\le1.
\]
Each \(P_{d,n}\) is a polynomial of degree at most \(4d\), with rational coefficients periodic in \(n\). For all admissible \(n\),
\[
\tag{9}
 P_{1,n}(t)=-\tfrac52 t^2+8t^3-\tfrac72 t^4.
\]
In particular the sparse arc contributes \(e^{-3/2}(1+2/n+O(n^{-2}))\) at \(t=1\). The assertions here concern only this arc. If the full normalized count is \(n^3\) copies of the arc plus an exponentially small remainder, the expansion carries over to the count.

## 1. A bound using distinct points

Use the decomposition into \(a\) isolated full pairs and \(r\) remaining positions, \(m=2a+r\), from the sparse support estimate. By (1) there, all terms with \(r>12q\) have total absolute contribution \(O_q(n^{-q-1})\). Indeed for \(r>12q\) one may bound the power \((m/n)^{\lceil r/12\rceil}\) by
\[
 (m/n)^{q+1}\delta^{r/12-q-1}.
\]
The sum converges after multiplication by \(n^{q+1}\) if \(C\delta^{1/12}<1\).

For \(r\le12q\), fix the residual active sets and an exact pattern of equalities among active symbols in each column. All positions in this pattern have at least three active labels. The pattern tells us which residual points \((x,y)\) are identical, since any two active sets overlap in at least two columns, each pair of columns determining the point. Group the residual positions by identical points. A group of multiplicity \(g_i\) has \(s_i\) singleton active symbols in total, and \(t_i\) columns in which an active symbol of this group is shared with a distinct group. Such columns have distinct witness groups, by the two-column property. In particular \(\sum s_i=s\), the number of singleton active symbols.

Let \(D\) be the smallest possible sum, over exposure orders of the distinct groups, of the quantities \((2-R_i)_+\), with \(R_i\) the number of active columns shared with earlier groups. (Take \(D=0\) for \(r=0\).) Given the fixed pattern, at most \(n^D\) assignments are possible, by the same sequential choice argument as before. In a random order the expected cost at group \(i\) is at most \(f(t_i)\), where
\[
(f(0),f(1),f(2),f(3),f(4))=(2,3/2,1,3/4,3/5).
\]
Indeed the number of its distinct chosen witnesses preceding it is uniform from 0 to \(t_i\). We claim
\[
\tag{10}
r-D+s/2\ge r/4.
\]
For \(g_i=1\), use \(s_i\ge3-t_i\) and \(s_i\ge0\) to obtain \(g_i-f(t_i)+s_i/2\ge1/4\). For \(g_i=2\), if \(t_i=0\) then \(s_i\ge1\), since we removed isolated full pairs. Hence \(g_i-f(t_i)+s_i/2\ge1/2\) in every case. For \(g_i\ge3\), use \(g_i-2\ge g_i/4\). Summation proves (10).

Up to a factor \(C_q^m/a!\), the contribution of this pattern is bounded by
\[
 n^{D-r}(m/n)^{\lceil s/2\rceil}.
\]
This follows by the same counting as in the proof of (1), retaining \(n^D\) for the residual choices. Thus all \(r>4q\) can also be discarded. We now have a bounded set of residual patterns, depending only on \(q\).

## 2. Exact decomposition and the degree bound

Index the five admissible active sets by \(J\) and put \(\sigma_J=(-1)^{|J|}\). Write \(a_J\) for the number of isolated full pairs with this active set, \(a=\sum a_J\), and \(p_j=\sum_{J\ni j}a_J\). Fix an **ordered** pattern on the \(r\) residual positions with projected fiber partitions \(\pi_j\). Each isolated pair contributes one independent point of \(L\) whose active labels must avoid those of other pairs and residual positions. Let \(N(\mathbf a,n)\) be the sum over residual assignments realizing the pattern of the probability, for the \(a\) independently sampled pair points, of these avoidances.

The contribution for the pattern and these counts is exactly
\[
\tag{11}
\frac{t^r}{r!}\prod_J\frac{(\sigma_J t^2/2)^{a_J}}{a_J!}
\ \frac{(n)_m}{n^m}\ n^{-r} N(\mathbf a,n)
\ (-1)^{\sum_j\sum_{B\in\pi_j}(|B|-1)}
\prod_{j=1}^4 U\left((2z-1)^{p_j}\prod_{B\in\pi_j}(|B|z-1)\right).
\]
Indeed assigning positions to the residual pattern and the unordered pairs uses \((n)_m/(r!\prod_J2^{a_J}a_J!)\) after summation over all ordered residual patterns. Drawing the \(m\) points gives the factor \(n^{-2m}n^{2a}N\). Formula (3) accounts for the rest.

We expand the factors other than the first product and the signs. The following statements are uniform for \(m\le\delta n\). Polynomial degrees below are total degrees in \(\mathbf a=(a_J)\).

* The coefficient of \(n^{-b}\) in \((n)_m/n^m\) is a polynomial of degree at most \(2b\). It is the signed elementary symmetric function of order \(b\) on \(0,\ldots,m-1\). Its degree follows by induction via summing the difference as \(m\) increases. After order \(B\) the error is \(O_B((1+m)^{2B+2}/n^{B+1})\) by the inclusion-exclusion inequalities for independent events of probabilities \(i/n\), \(0\le i<m\).

* The coefficient of \(n^{-b}\) in the product of the four \(U\) factors has degree at most \(2b-s\), with a negative upper bound meaning that the coefficient vanishes. In fact select \(\ell_j\) copies of \(2(z-1)\) from \((2z-1)^{p_j}\), yielding a polynomial of degree \(\ell_j\). The residual factors select at least as many copies of \(z-1\) as there are singleton fibers. The recurrence for \(h_d\) in (3)–(4) of the sparse estimate shows that the order in \(1/n\) is at least \((\sum\ell_j+s)/2\). Through order \(B\) one need only keep the terms where the total moment order is at most \(2B\). The rest are bounded by \(O_{B,q}(C^m(1+m)^{B+1}/n^{B+1})\) using (4)'s moment estimate before summation of the coefficients. Each retained moment is rational in \(n\) and its Taylor expansion to order \(B\) has error \(O_B(n^{-B-1})\). Together these errors are bounded by \(O_{B,q}(C_{B,q}^m n^{-B-1})\).

* The coefficient of \(n^{-b}\) in \(n^{-D}N\) has degree at most \(2b\), with rational coefficients periodic in \(n\). To see this, use inclusion-exclusion over pair-pair and pair-residual forbidden active label equalities. Each event uses at most two pair points. With \(v\) incident pair points, a given event set has conditional probability \(O(n^{-v/2})\) for any fixed residual assignment. In a connected component of pair points of size \(k\ge2\), expose along a spanning tree, costing \(k-1\) factors \(1/n\). A component of size 1 must have a residual anchor and costs \(1/n\). The other constraints can only decrease the probability. Since there are at most \(n^D\) residual assignments, the same bound holds after summing them and dividing by \(n^D\).

  For terms through order \(B\), it suffices to retain event sets with \(v\le2B\). Indeed each such set has at most \(K=4\binom{2B}2+8Br\) events. Inclusion-exclusion through that many events costs an error bounded by the sum of the \((K+1)\)-fold intersections. All sets discarded among the first \(K+1\) levels have \(v>2B\) and probability at most \(n^{-B-1}\), by integrality of the spanning forest exponent. There are only \(O_{B,q}((1+m)^{2K+2})\) such sets.

  Fixing the types and names of the incident pair points, the resulting term is \(n^{-D-2v}\) times the number of solutions to a bounded system of integer linear equalities and inequalities modulo \(n\). Indeed the only inequalities are from the exact residual pattern. Expanding those by inclusion-exclusion, each system matrix has a Smith normal form with nonzero invariant factors \(d_i\). For \(l\) variables and rank \(k\) the number of solutions is \(n^{l-k}\prod_{i=1}^k\gcd(n,d_i)\), since the row and column operations are invertible modulo every \(n\). Thus each term is a Laurent polynomial in \(1/n\) with bounded periodic coefficients. By the probability bound, on each admissible residue class the order is at least \(v/2\). Choosing the names of the \(v\) incident pair points gives a polynomial of degree at most \(v\) in \(\mathbf a\), by selecting the required number of points within each type \(J\). This proves the assertion, with total remainder \(O_{B,q}(C_{B,q}^m n^{-B-1})\).

Multiply these expansions to a sufficiently high fixed order \(B\), for example \(B=q+2r+2\), absorbing the prefactor \(n^{D-r}\) in (11). As \(D\le2r\), the errors after this multiplication are still \(O_q(C_q^m n^{-q-1})\), before the first product in (11). A term at order \(d=r-D+b_1+b_2+b_3\) has degree at most
\[
2(b_1+b_2+b_3)-s=2(d-r+D)-s
\]
in \(\mathbf a\). Also \(d\ge r-D+s/2\ge r/4\) by (10). Hence \(d=0\) comes only from the empty residual pattern and all three constant coefficients, which are 1 in this case.

The errors sum to \(O_q(n^{-q-1})\) by the factorials in (11). For the retained coefficients we can extend the sums in \(\mathbf a\) to infinity at a cost smaller than any fixed power of \(1/n\), again by those factorials. Summing a degree-\(k\) polynomial in \(\mathbf a\) against
\(\prod_J(\sigma_Jt^2/2)^{a_J}/a_J!\)
gives \(e^{-3t^2/2}\) times a polynomial in \(t\) of degree at most \(2k\), by expanding in falling factorials. Including \(t^r\), the degree at order \(d\) is thus at most
\[
 r+4(d-r+D)-2s\le4d
\]
by (10). The construction uses finitely many Smith matrices at each fixed order and proves the periodicity assertion in (8).

For clarity, the arithmetic dependencies at order \(d\) are restricted to the \(\gcd\)'s of \(n\) with integers at most \(2^{8d}\). Indeed a contributing event set requires \(v\le2b_3\), and \(r+2v\le4d\) by (10) and the degree calculation. Its matrices have at most \(2(r+v)\le8d\) columns, each row a difference of projected labels of Euclidean norm at most 2. Every nonzero minor has absolute value at most \(2^{8d}\) by Hadamard's inequality, and every nonzero Smith factor divides a nonzero minor of full rank. This bound does not assert that each such dependency occurs.

## 3. Computing the first polynomial

Since \(\deg P_{1,n}\le4\), only the first five coefficients in \(t\) are needed. Let \(H_k\) be the probability that \(k\) independently uniform board points have all four column projections injective. By projecting \(F\) onto a fixed set of \(k\) positions before taking the expectation, and then inverting on subsets,
\[
\tag{12}
 b_m=\binom nm\sum_{k=0}^m(-1)^{m-k}\binom mk
 \left(\frac{n^k}{(n)_k}\right)^4 H_k.
\]
The finite computation in [fourier_coefficients.py](../experiments/fourier_coefficients.py) gives, with \(z=1/n\),
\[
\begin{aligned}
H_0=H_1&=1,\\
H_2&=1-4z+3z^2,\\
H_3&=1-12z+53z^2-96z^3+54z^4,\\
H_4&=1-24z+242z^2-1296z^3+3807z^4-5568z^5+2838z^6.
\end{aligned}
\]
For reproducibility, for each of the four projections independently choose a partition of \([k]\), weighting each block of size \(b\) by \((-1)^{b-1}(b-1)!\), and impose equal projected labels in each block. Summing these weighted indicators gives injectivity, since summing the signs of permutations with cycles inside any actual fiber vanishes unless the fiber has size 1. For each quadruple of partitions (at most \(15^4\) cases), the program performs integer elimination on the resulting matrix, choosing only pivots whose prime divisors are 2 or 3. It verifies this always suffices. Hence for every admissible \(n\) the probability of these equalities is exactly \(z^k\) with \(k\) here replaced by the computed rank. The program multiplies this probability by the partition weights and sums.

Using (12), the coefficients of \(1/n\) in \(b_0,\ldots,b_4\) are respectively \(0,0,-5/2,8,1/4\). Multiplying their polynomial by \(e^{3t^2/2}\) and retaining degrees through 4 gives (9). Coefficient extraction in (8) is valid by uniformity on the unit circle. Since \(P_{1,n}\) is periodic, this calculation of the asymptotic coefficient determines it exactly on every admissible residue class.
