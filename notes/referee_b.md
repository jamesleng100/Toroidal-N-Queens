# Independent check of the sparse expansion and its normalization

## Verdict

I found no mathematical obstruction in [the sparse estimate](../proofs/fourier_sparse.md), [the expansion](../proofs/fourier_expansion.md), or their use in [localization](../proofs/contour.md) with [the two structure lemmas](../proofs/structure-gradient-stability.md). For cyclic boards, with \((n,6)=1\) and every fixed \(q\), the arguments give
\[
 \frac{n^{2n}T(n)}{n^3(n!)^3}
 =e^{-3/2}\left(1+\sum_{d=1}^q \frac{P_{d,n}(1)}{n^d}\right)
 +O_q(n^{-q-1}),\qquad P_{1,n}(1)=2.
\]
Here \(T(n)\) counts labeled boards. The period of a coefficient may depend on its order. All asymptotics use a sufficiently small **fixed** cutoff \(\delta>0\). The error constants may depend on this fixed choice. I do not infer quantitative accuracy for small boards or convergence of the series as \(q\) grows.

Two useful simplifications are given below. The first gets the arithmetic dependence entirely from small supports. The second proves the first correction by elementary incidence counting, without relying on the finite elimination program.

## 1. Sparse bound

Write \(F=1_{\rm perm}/p\), \(p=n!/n^n\). Conditional expectation of \(F\) on \(k\) coordinates is \(n^k/(n)_k\) times their injectivity indicator. Alternating over subsets of a support \(A\) allows either zero or one chosen position from each fiber of the observed values. This gives
\[
 P_A F=(-1)^{|A|-|\pi|}U\prod_{B\in\pi}(|B|z-1),
 \qquad U(z^k)=n^k/(n)_k.
\]
The expansion matches both the empty set and a singleton, giving 1 and 0 respectively. Pairwise independence at each cell annihilates a signed support pattern having a position with only one or two active columns. This cancellation must precede absolute values.

For \(h_s=U((z-1)^s)\), the monomial identity
\(nU((z-1)f)=U(z^2f')\) for \(\deg f<n\) gives \(h_0=1,h_1=0\) and
\((n-s)h_{s+1}=s(h_{s-1}+2h_s)\). For \(s+1\le m\le n/2\), the factor \(s/(n-s)\le2m/n\) and the two preceding bounds yield \(0\le h_{s+1}\le 6^{s+1}(m/n)^{\lceil(s+1)/2\rceil}\). Every singleton fiber forces a power of \(z-1\). Since the coefficient sum is at most \(3^{|A|}\), the four projection factors are bounded by \(C^m(m/n)^{\lceil s/2\rceil}\) with \(s\) now the total singleton count. For all paired fibers the absolute product differs from 1 by at most \(C^m m/n\), with sign \((-1)^{\#\text{ fibers}}\).

The random exposure estimate survives the following worst cases.

* For a vertex with \(k\) active columns and \(t\le2\) repeated labels, the number \(R\) previously seen has expectation at least \(t/2\). Thus \(1-\mathbb E(2-R)_++(k-t)/2\ge k/2-1\).
* With at least three repeated labels and several neighbors, one can choose two distinct labels with different witnesses, then any third repeated label. Otherwise every label would have the same single witness. Three distinct witnesses give expected cost \((2+1)/4\). Two witnesses with multiplicities 2 and 1 give \(2/3+1/6\). Additional occurrences can only lower the cost.
* For \(t\ge3\) and just one neighbor the expected cost is 1, so there is a saving of at least \(1/2\) whenever \(k>t\). A vertex with one neighbor repeating all its active labels has zero saving. Two such vertices cannot be adjacent after removal of isolated full pairs. Two cannot share a neighbor either, since their active sets overlap and this would create an edge between them. Hence at least half the residual vertices save at least \(1/6\) individually.

For \(r>0\) the total cost \(Z\) thus has expectation at most \(L=r+s/2-r/12\). If \(B=\min(2r,\lfloor L\rfloor)<2r\), Markov gives \(\Pr(Z\le B)\ge 1/(12(B+1))\) since \(12L\) is integral. The case \(B=2r\) is automatic. For each order and list of previously seen column subsets there are at most \(n^Zr^{2r-Z}\) choices, by the two-column bijections. Averaging counts over orders avoids a factor \(r!\). The fraction of good orders and the \(16^r\) subset lists cost at most an exponential in \(r\).

With \(a\) isolated pairs and \(m=2a+r\), there are at most \(n^m/(2^a a!r!)\) choices of positions and pairings, up to the \(5^m\) active sets. Each full pair has at most \(n^2\) choices. After probability normalization by \(n^{2m}\), for fixed \(s\) this yields
\[
 \frac{C^m}{a!}\frac{n^r}{r!}(r/n)^{2r-B}(m/n)^{\lceil s/2\rceil}
 \le \frac{C_1^m}{a!}(m/n)^{\lceil r/12\rceil}.
\]
Indeed \(r!\ge(r/e)^r\), and for \(B>r\) the possible extra factor is at most \((m/r)^r\le e^{m/e}\). The exponent is integral and at least \(r/12\). The at most \(4r+1\) choices of \(s\) are absorbed into the constant. The empty remainder \(r=0\) is handled separately, avoiding \(0^0\).

For \(r>12q\), multiply by \(n^{q+1}\) and bound the remaining power by \(m^{q+1}\delta^{r/12-q-1}\). The factorial in \(a\) and a geometric sum in \(r\) give convergence when \(C_1\delta^{1/12}<1\), independently of \(q\). For \(q=0\), the full pairs produce the matching sum in the sparse estimate. A stipulated collision across two pairs costs at least one factor \(1/n\) relative to \(n^{2a}\), even for different arrays, since prescribing one column leaves at most \(n\) points. This is an absolute counting bound, so no lower bound for the pair density \(\theta\) is needed. Overlapping choices in the power-sum replacement cost \(O(a^2n^{2a-1})\) ordered edge lists. Both losses sum to \(O(1/n)\) by factorial convergence. Identical arrays have the signed sum \(1-4=-3\) per pair.

## 2. Fixed residual patterns and uniform truncation

For the rest take identical arrays. Work with ordered residual patterns feasible for at least one board in the family. The two common active columns between any two positions suffice to recognize identical points. An impossible pattern for a particular board contributes zero. In an identical-point group of multiplicity \(g\), distinct repeated columns shared externally require distinct witness groups. For \(t=0,1,2,3,4\) such columns, a random order costs at most
\[
 f(t)=2,\ 3/2,\ 1,\ 3/4,\ 3/5
\]
respectively, since the number of chosen witnesses already exposed is uniform on \(0,\ldots,t\). With \(s_i\) singleton labels in the group, \(g-f(t)+s_i/2\ge g/4\). For \(g=1\), use \(s_i\ge\max(0,3-t)\), with the tight case \(t=3\). For \(g=2,t=0\), zero singletons would make an isolated full pair. For \(g=2,t\ge1\), use \(f\le3/2\). For \(g\ge3\), \(g-2\ge g/4\). The minimum exposure cost \(D\) is no larger than the average. This proves
\[
 \#\{\text{residual assignments}\}\le n^D,\qquad r-D+s/2\ge r/4.
\]
At bounded \(r\), the finite pattern count and the bound on projections give a contribution at most \(C_q^m m^{\lceil s/2\rceil} n^{D-r-\lceil s/2\rceil}/a!\) for \(m>0\). Thus \(4q<r\le12q\) costs \(O_q(n^{-q-1})\), including all choices of \(a\).

For each retained pattern on \(r\) positions, choose their positions in increasing order and partition the remaining active positions into unordered pairs of five types. This costs \((n)_m/(r!\prod_J2^{a_J}a_J!)\). The probability weight is \(n^{-2m+2a}N\), where \(N\) sums the conditional probabilities of avoiding forbidden active collisions over residual realizations. These two factors yield exactly the prefactor \((n)_m n^{-m}n^{-r}N\) of (11) after the factorials and powers of 2 are separated. Each pair has sign \((-1)^{|J|}\). No extra automorphism factor occurs.

Here is an alternative derivation separating the degree issue from the arithmetic issue. It also works for any identical strength-two arrays as in the sparse estimate. In the three expansions of (11), take order \(B=q+2r+2\).

1. At inverse power \(b_1\), the position factor \(\prod_{j<m}(1-j/n)\) has degree at most \(2b_1\) in \(m\), hence also in the five pair counts. This follows by induction on the elementary symmetric sums, taking the difference at consecutive \(m\). Bonferroni gives an error bounded by \((\sum_{j<m}j/n)^{B+1}/(B+1)!\).
2. At inverse power \(b_2\), the product of the \(U\) factors has degree at most \(2b_2-s\) in the pair counts. Choosing \(\ell\) copies of \(2(z-1)\) from pair factors gives degree \(\ell\) and forces total moment order at least \(\ell+s\). Moment orders over \(2B\) in total cost \(O_B(C^m(m/n)^{B+1})\) by the recurrence bound. The remaining finitely many rational moments have Taylor errors \(O_B(n^{-B-1})\) for sufficiently large \(n\), with all combinatorial coefficients bounded by \(C_B^m\).
3. In \(n^{-D}N\), index forbidden events by the incident pair points and columns, including anchors to named residual positions. If a set uses \(v\) pair points, a spanning tree on a connected component of \(k\ge2\) pair points costs \(n^{-(k-1)}\), since every new point has one uniform prescribed label. An isolated incident pair point costs \(1/n\) through its anchor. This bounds each intersection by \(n^{-\lceil v/2\rceil}\) even after averaging over residual assignments with factor \(n^{-D}\). Put \(K=4\binom{2B}{2}+8Br\). Any event set with \(v\le2B\) has at most \(K\) events. Truncate Bonferroni at \(K\), dropping all intersections with \(v>2B\). The error including the next level is \(O_{B,q}((1+m)^{2K+2}n^{-B-1})\). Repeated anchors may name the same event, which leaves Bonferroni valid for the indexed family.

   For each retained event set on canonically named pair points write its normalized intersection **exactly** as \(n^{-b_3}c\), \(b_3=\lceil v/2\rceil\), with \(0\le c\le1\) possibly depending on the board and \(n\). The choices of incident names within each type give a product of binomial coefficients of total degree \(v\le2b_3\). This argument requires no preliminary expansion of the bounded number \(c\).

All remainders are bounded by \(O_q(C_q^m n^{-B-1})\) before the factor \(n^{D-r}\), and \(D\le2r\). Products of truncated coefficients incur at most another exponential in \(m\). The resulting errors sum by the factorials. At order \(d=r-D+b_1+b_2+b_3\) the degree in the pair counts is at most \(2(d-r+D)-s\), and \(d\ge r/4\). The only contribution at order zero has \(r=v=0\) and constant coefficients 1. Extending the retained sums over pair counts to infinity costs less than any fixed power of \(1/n\) by the factorial tail at \(a>(\delta n-r)/2\). Summing falling factorials with weights \(((-1)^{|J|}t^2/2)^{a_J}/a_J!\) produces \(e^{-3t^2/2}\). The resulting polynomial has degree at most
\[
 r+4(d-r+D)-2s\le4d.
\]
All these bounds are uniform for complex \(|t|\le1\).

Consequently \(S_n(t)=e^{3t^2/2}\sum_{m\le\delta n} b_m t^m\) is within \(O_q(n^{-q-1})\) of a polynomial of degree at most \(4q\) on the unit disk. Its constant term is 1. Cauchy's coefficient bound on the error shows that **its own Taylor polynomial through degree \(4q\)** has the same accuracy, up to a factor \(4q+2\). In particular a finite formula for the answer is
\[
 S_n(t)=\left[e^{3t^2/2}\sum_{m=0}^{4q}b_m t^m\right]_{\le4q}
       +O_q(n^{-q-1}).
\]
Here the brackets mean Taylor truncation, and \(n\) is sufficiently large for \(4q\le\delta n\).

## 3. Periodicity for cyclic groups

For fixed \(k\), let \(H_k\) be the probability that all four projected strings of \(k\) independent points are injective. Conditional projection to any fixed set of \(k\) positions then gives
\[
 C_k=H_k\prod_{i<k}(1-i/n)^{-4},\qquad
 b_m=\binom nm\Delta^m C_0
\]
by subset inversion, where the products start at zero. For cyclic boards expand the injectivity events by inclusion-exclusion. Every system of simultaneous coincidences is homogeneous integral in \(2k\) variables. For rank \(h\) and nonzero Smith factors \(d_1,\ldots,d_h\), its probability is \(n^{-h}\prod_i\gcd(n,d_i)\). This follows by reducing the unimodular operations modulo \(n\), including composite \(n\). All rows have norm at most 2. For \(k\le4d\) each nonzero full-rank minor has absolute value at most \(2^{8d}\), and the product of the Smith factors divides it.

Thus on each admissible progression modulo \(\operatorname{lcm}(6,1,\ldots,2^{8d})\) the finite formula at \(q=d\) is rational in \(1/n\). Any apparent pole at zero is removable coefficientwise by the uniform bound \(S_n(t)=1+O(1/n)\) and Cauchy's estimate on its fixed Taylor coefficients. Each admissible progression is infinite. Uniqueness of inverse-power expansions along common refinements of these progressions makes the coefficient of each order independent of the truncation used, and the degree at order \(d\) is at most \(4d\) by using \(q=d\). This proves the claimed periodicity and arithmetic cutoff. It does not imply that all eligible prime factors occur, or that the coefficients are independent of \(n\).

I also checked the original Smith argument on event intersections. The probability bound applies after enforcing the exact residual inequalities. It also holds after expanding those inequalities by inclusion-exclusion. The original equalities alone already give at most \(n^D\) residual choices by the same exposure order, even if additional coincidences are allowed. Extra equalities only reduce this count. The bound for the whole intersection suffices for the stated proof.

## 4. Elementary derivation of the first correction

Put \(z=1/n\). For a board point let its cross consist of all points sharing at least one of the four labels. A cross has size \(4n-3\). For two nonattacking centers the crosses meet in 12 points. Distinct directions at the two centers give unique intersections, and a duplicate intersection would have to be one of the centers, impossible for nonattacking centers. Therefore
\[
 H_2=(1-z)(1-3z),\qquad H_3=H_2(1-8z+18z^2).
\]

For three nonattacking centers, the fourth point has \(n^2-12n+45-I\) choices, with \(I\) the triple intersection size of their crosses. Sum \(I\) by choosing a common point in \(n^2\) ways and distinct directions to the three ordered centers in \(4\cdot3\cdot2=24\) ways. These directions are unique for every incidence. Translate the common point to zero. The automorphism \((x,y)\mapsto(x-y,x+y)\) cycles the four directions. After using it and permuting the three centers within this fixed assignment of directions, we may count configurations of the form
\[
 (a,0),\quad (0,b),\quad (c,c).
\]
The conditions are \(a\ne0\), \(b\notin\{0,a,-a\}\), \(c\notin\{0,a,a/2,b,b/2\}\). For fixed nonzero \(a\), the forbidden set for \(c\) has size five, except for \(b=2a\) or \(b=a/2\) where it has size four. Both choices of \(b\) are allowed and distinct since 2 and 3 are invertible. Thus each fixed common point and direction assignment gives \((n-1)((n-3)(n-5)+2)\) triples. Dividing by \(n^8\) gives
\[
 H_4=H_3(1-12z+45z^2)-24z^3(1-z)(1-8z+17z^2).
\]
This also works on every finite abelian group of order coprime to six.

Substitution in the preceding subset inversion gives
\[
 \Delta^2 C_0=-3z^2-8z^3+O(z^4),\quad
 \Delta^3 C_0=48z^4+O(z^5),\quad
 \Delta^4 C_0=27z^4+168z^5+O(z^6).
\]
In particular \(b_0=1,b_1=0\), and
\[
 b_2=-3/2-5z/2+O(z^2),\quad b_3=8z+O(z^2),\quad
 b_4=9/8+z/4+O(z^2).
\]
After multiplication by \(e^{3t^2/2}\) and truncation at degree 4 the coefficient of \(z\) is
\[
 -\tfrac52t^2+8t^3+\left(\tfrac14-\tfrac{15}4\right)t^4.
\]
At \(t=1\) this equals \(2\). The degree argument is essential here, since raw \(b_m\) with \(m>4\) need not be \(O(n^{-2})\). The uniform Taylor truncation in Section 2 also proves the same first correction for the admissible finite abelian groups of S4. Their higher-order arithmetic may depend on the group structure.

## 5. Independent arithmetic checks and code review

I reran [fourier_coefficients.py](../experiments/fourier_coefficients.py) with Python assertions enabled. Its output matched [the saved output](../experiments/fourier_coefficients.out) exactly. The partition generator adds the last element either as a singleton or into one existing block, uniquely. The weights sum the signs of cycles within fibers. During elimination, the basis in insertion order has a triangular pivot submatrix. Every operation \(R\gets bR-aR_0\) scales by a signed product of powers of 2 and 3, invertible for all admissible moduli. New basis rows have zeros in all earlier pivot columns. Thus the stored pivot count gives the correct exponent over composite moduli as well. Running with Python optimization would disable the assertion that a pivotless residual row vanishes. The independent argument above removes that reliance for the first correction.

Separately, I enumerated ordered nonattacking tuples fixing the first point to zero. For each board point \(p\), I formed a bit set \(S_p\) of cells outside its cross by indexing the four labels. The three columns of counts below are \(|S_0|\), \(\sum_{p\in S_0}|S_0\cap S_p|\), and \(\sum_{p\in S_0}\sum_{u\in S_0\cap S_p}|S_0\cap S_p\cap S_u|\). Each agrees exactly with \(n^{2k-2}H_k\).

| \(n\) | \(k=2\) | \(k=3\) | \(k=4\) |
|---:|---:|---:|---:|
| 5 | 8 | 24 | 48 |
| 7 | 24 | 264 | 1,200 |
| 11 | 80 | 4,080 | 126,720 |
| 13 | 120 | 9,960 | 554,064 |
| 25 | 528 | 233,904 | 86,289,888 |
| 35 | 1,088 | 1,047,744 | 889,797,408 |

The same enumeration on \((\mathbb Z/5\mathbb Z)^2\) gave the three counts in the row for 25. As a negative control, the cyclic board of order 9 gave 18,432 ordered quadruples with the first cell fixed. The displayed admissible formula would give 18,336. The difference 96 is explained by the two nonzero elements of order 3. For each of them \(2a=a/2=-a\) is excluded as a choice for \(b\), removing both exceptional contributions from the triple intersection count for each of the 24 direction assignments.

I also summed the full Fourier expression for \(n=5\) independently. Translation of permutation values makes \(A(f)\) vanish unless \(\sum f_i=0\). Adding a constant to all frequencies leaves \(A\) unchanged, so take representatives with final coordinate zero, evaluating each over the 120 permutations. If \(c_j\) counts dot products equal to \(j\), then \(c_1=\cdots=c_4\) by multiplication by units, giving \(A=(c_0-c_1)/120\). For each pair of representatives, a constant shift negating a value pair of multiplicity \(u\) contributes at support \(5-u\), with the remaining shifts at support 5. The result was
\[
 (b_0,\ldots,b_5)=(1,0,-35/16,205/54,36445/6912,84037/1728).
\]
Subset inversion agrees at every support, and the full sum reconstructs \(T(5)=10\). This checks the conventions for signs and multiplicities separately from the asymptotic estimates.

## 6. Transfer through the contour argument

Here are the points I checked in using the localization theorem.

* The trilinear image net in S1 applies to the complex conjugates representing linear functionals. For fixed output label two distinct summands in the Bernoulli thinning use disjoint random variables by the two-column bijection. The variance bound uses the bounded input and the other two as a coordinate system. The choice of parameters gives \(K^2/(n\rho^3)=\varepsilon^2/B^3\). Supports cost a union-bound probability at most \(3/12\), and the probability of error over \(\varepsilon/16\) is at most \(256/B^3\). The remaining eight discretizations incur at most \(8\varepsilon/16\) in addition to the seven thinning errors. Recentring a half-mesh net in the image preserves \(\log|\mathcal E|=o(n)\) at each fixed mesh.
* In S2 the pairwise Cauchy–Schwarz comparison costs \(\sqrt{2\kappa}\), and replacing moduli by 1 costs at most \(2\sqrt{2\kappa}\). Each of three translations in kernels can produce any desired shift on the remaining form. The bounds are for every shift, which is enough for exact additivity of the selected derivative frequencies by character orthogonality. Writing \(\lambda=3\sqrt{2\kappa}\), the two numerical tests \(24\lambda<\sqrt 2\) and \(1-(33\lambda)^2/2>1/\sqrt5\) hold at \(\kappa=10^{-6}\). A nonzero Hessian has image of size at least five even over composite admissible \(n\). Taking \(\kappa=\min(10^{-6},\eta^2/20000)\) supplies the strict angular bound needed in localization.
* On each projection cell the real derivative \(H\) of \(y\) is an orthogonal projector. The Wirtinger derivative is the compression of its complexification by \(u\mapsto(u,-iu)/\sqrt2\), so its eigenvalues are in \([0,1]\), and its rank is at most \(\operatorname{rank}_{\mathbb R}H\). This yields the stated comparison between \(J\) and the real Jacobian of \(v\). The inverse using the same metric projection follows by scaling a normal. In the deformation, tangential restrictions agree along shared faces by continuity, so internal Stokes terms cancel. The outer terms vanish at fixed dimension by Gaussian decay.
* The active normals express \(y\) as a positive combination of total weight \(2(r,y)_{\mathbb R}/\tau\le2R^2/\tau\). Sampling a bounded number at fixed accuracy gives the required subexponential covering. After changing to \(v\), each shifted Gaussian contributes 1 with the normalization \((n\epsilon/\pi)^{4n}\). The exponential overhead is at most \(2R\beta+\beta^2/\epsilon+o(1)\) per \(n\) for fixed \(\beta\). Letting \(\beta\) decrease only after the upper limit justifies the volume bound without a dimension-dependent loss.
* With \(\eta=\delta^{2/5}\), one has \(\delta\log(1/\delta)=o(\eta^2)\) and \(\eta^3=o(\delta)\). The first relation controls far partial sums. The second controls the near binomial remainder because the corrections start at three orthogonal inputs. When there is no near tuple, either \(X\) saves a fixed amount, some block radius is below \(1/2\), or stability supplies a modulus deficit for \(Q\). The latter persists under the perturbation of size \(\gamma\) on radii above \(1/2\). The maximum of \((r+\gamma)^2e^{-r^2}\) is \(e^{-1}+O(\gamma)\). Hence these fixed savings survive choosing \(\gamma\) small. Taking \(R=\epsilon^{-3/4}\) then makes \(\epsilon R\) small and the exterior bound exponentially small, before choosing the net tolerance \(\tau\).
* Each of the \(n^3\) phase rotations fixes \(X\) by pointwise cancellation of its four phases. It fixes the squarefree monomial since \(\sum x\) and \(\sum x^2\) vanish modulo \(n\). This is an algebraic identity for coefficients and requires no symmetry of the auxiliary polytope. The ordinary Fourier balls alone account for only \(n^2\) shifts. The additional multiplicity comes from the quadratic phases in localization.

Finally \(n^{-2}A_{h_0}\) is the law of independent labels, and \(n^{-2}X\) is the cell law. In the multilinear expansion of the permutation indicators at a supported position the independent law contributes zero by centering. At an unsupported position the difference of laws contributes zero. Therefore
\[
 \mathcal C(P_{h_0})=p^4\sum_{m\le\delta n} b_m,\qquad
 \mathcal C(X^n)=n!T(n)n^{-2n}.
\]
Dividing the localization error by \(n^3p^4\) costs at most \(e^{4n}/n^3\) because \(p\ge e^{-n}\). This transfers every fixed order, including the relative \(+2/n\), to the claimed labeled count.
