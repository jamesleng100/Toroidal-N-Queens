# Referee report on the shifted count

I checked [the shifted proof](../proofs/shifted.md) against the localization, rigidity and expansion sections of the paper and the [sparse proof](../proofs/fourier_sparse.md). I found no substantive gap in (1)–(13) for fixed **integer** precision \(q\ge0\). In particular the sign of the correction, the factor \(g\), the divisibility test on a composite modulus, and the extra power needed per noncoherent parameter all check out.

Two clarifications would help. State \(q\in\mathbb Z_{\ge0}\) explicitly. Also interpret the positive lower bound along a sequence in the theorem as a positive liminf as \(n\to\infty\). The final sections below give a sharper description of the possible errors on the \(n^{-1/2}\) scale, a second term for the prime-square example, and a check showing why the remainder in (10) matters.

## 1. Coefficient, phases and localization

There are \(n^{2n}\) ordered inputs, and their success probability is \(p^4R\), giving the stated \((n!)^4R/n^{2n}\) successful pairs. The squarefree coefficient is taken on labelled positions, so there is no additional \(n!\). Balanced shifts are necessary since each column of a permutation sums to zero. Any two of the four linear forms \(u,v,u+v,u-v\) determine both coordinates over the given ring. Hence a pair has weight \(-3\) when the shifts agree, \(-1\) when exactly one form agrees, and zero otherwise. In particular \(e^W\ge e^{-3/2}\) uniformly.

For row \(i\), translate the inputs in slots 3 and 4 by \(u_i,v_i\). The unshifted linear parameters in these slots become \(r+2tu_i,s+2tv_i\). This gives exactly the two displayed linear parameters in slots 1 and 2 with \(c=tw_i\). Direct multiplication gives \(\gamma_i e_n(\lambda_i\cdot(x,y))\). The matrix taking \(tw_i-c\) to \(\lambda_i\) has determinant \(-8\), a unit. Thus a row off the aligned set has mean phase zero, even if \(t\) is a zero divisor.

There are at most \(n^4\) distinct tuples. Count each value of \(c\) just once for each \(t,r,s\). Slots 3 and 4 determine \(t,r,s\), by evaluating the phases at \(0,1,-1\). Slots 1 and 2 then determine \(c\). These checks also prove uniqueness up to scalar phases. For a nonzero quadratic coefficient \(a\) the squared normalized quadratic sum is bounded by \(\gcd(n,2a)/n\le1/5\) by differencing. A nontrivial linear phase has mean zero. This justifies separation uniformly over composites.

In [localization.tex](../paper/localization.tex) the theorem for one tensor needs the modification in §1 of the shifted proof. The union of \(n\) derivative nets remains subexponential by [rigidity.tex](../paper/rigidity.tex). An aligned row has \(|X_i(h)|=1\), so each \(h_j\) belongs to the corresponding derivative set up to rotation. The same polytope controls every tensor and every rank-one term. The change of variables, Jacobian and volume estimate do not involve the choice of polynomial. On the large-radius tail the prefactor \(1+n^4\) is harmless.

Inside the chosen neighborhood the aligned remainder has norm at most \(4\eta^3+\eta^4\), by pairwise independence. On an unaligned row the constant term vanishes and the remainder has norm at most \((1+\eta)^4-1\le15\eta\). For the latter use \(B_{ih}=X_i\) in the first comparison bound, which explains \(30\eta+2\gamma\). Take \(\eta=\delta^{2/5}\). Then \(\delta\log(1/\delta)=o(\eta^2)\) and \(\eta^3=o(\delta)\), so the distant and near estimates hold with a common cutoff. Outside all neighborhoods, flat moduli imply every row has the stability gap, by applying the translated inverse statement to each. Nonflat moduli give the same saving from the squarefree monomial as in the paper. All choices of constants can be made independently of the shifts.

Under \(z_j(x)\mapsto\sqrt n h_j(x)z_j(x)\), the squarefree monomial is unchanged because both power sums vanish modulo \(n\). The transformed \(n^{-2}A_h\) generates the product law, as each inner product becomes \(n^{-1/2}\sum_x z_j(x)\). Factoring out \(\gamma_i\) gives the claimed row measures and \(\prod_i\gamma_i=e_n(tQ)\). A prescribed injection in one column has normalized completion weight
\[
 \frac{(n-m)!}{n^{n-m}p}=\frac{n^m}{(n)_m}=U_m.
\]
Thus the four columns contribute **\(U_m^4\)** for a specified set. The \(n^2\) choices of \(r,s\) have identical contributions. Dividing the contour error by \(p^4\) preserves exponential decay.

One simplification of (4), (7) and (12) is to sum over \(G/K\). For \(k\in K=(n/g)G\), replacing \(t\) by \(t+k\) translates every \(tw_i\) and the majority \(c\) by the same vector. Thus \(D_t,\lambda_i,S_t\) and every local moment stay fixed, and \(kQ=(kw_1)\cdot\sum_i w_i=0\). Every coset has \(g\) representatives. The coherent coset gives one \(S_0\) after normalization by \(n^2g\). A single exceptional row is impossible since \(\sum_i(tw_i-c)=0\). Comparing shifts for \(t\) in the quotient amounts to comparing \(w'_i\) modulo \(N_0/\gcd(t,N_0)\). Reducing this modulus to a prime can only increase the largest fiber, and every prime divisor occurs as a modulus. This proves the claimed minimum formula for \(\Delta\), with the empty minimum interpreted as \(+\infty\).

## 2. Uniform sparse estimate and the two-row calculation

At every position in \(A\), both types of measure have mass zero. At an ordinary position pairwise independence also kills supports of size one and two. For the remaining support patterns all product-law subtractions integrate to zero by coordinate centering. Taking absolute values after this cancellation costs at most the projection bound for independent board points.

For the residual graph in (6), the prescribed-row deficit is at least \(k_i/2\) if \(t_i\le2\). If \(t_i\ge3\), the expected residual \(z_i\) is at most one, including the case of a single witness for all repeated labels. Hence the deficit is at least one in this case. Each zero-deficit ordinary row has all its labels repeated at its unique neighbor. Two such rows cannot be neighbors after the isolated ordinary pairs have been removed, and distinct such rows cannot have the same neighbor since their active sets intersect. An ordinary recipient has deficit at least \(1/6\), enough for two shares of \(1/12\). A prescribed recipient has at least three active labels and can pay \(1/12\) while retaining \(1/2\). This proves the required sum \(r/12+d/2\). A prescribed row with \(k_i\ge2\) has at least \(1/2-1/12\) extra, enough for the claimed \(1/3\) improvement.

The expected upper bound on \(\sum z_i\) is a multiple of \(1/12\). Rounding down and capping at \(2N\) leaves at least \(1/(12(2N+1))\) of the orders with \(\sum z_i\le B\) when \(N>0\), by Markov's inequality. This polynomial loss fits inside \(C^N\). The \(a\) isolated pairs cost \(n^{-2a}\), canceled by the \(n^{2a}\) position choices. With \(d\) positions already fixed the residual exponent after extracting \(m^r/r!\) is
\[
 r+2d-B+\lceil s/2\rceil\ \ge\ \lceil d/2+r/12\rceil.
\]
The bound \(m^r/r!\le e^m\) is sufficient. Multiplication by \(e^{2m}\) still permits factorial summation in \(a\) and geometric summation in \(r,d\) for the stated small cutoff. For \(d\ge1\), the factor \((m/d)^{\lceil d/2\rceil}\) is at most \(e^{m-d}\), and the exponent remaining after extraction of \((d/n)^{\lceil d/2\rceil}\) is nonnegative and at least \(r/12-1\). This verifies (5), including uniformity under further decreases of the cutoff. The fixed-\(D\) estimate follows by extracting \((m/n)^{\lceil D/2\rceil}\) instead. These bounds suffice for both the inverse criterion and the logarithmic cutoff.

For \(D_t=E=\{a,b\}\), terms with any residual ordinary row or a prescribed row carrying two or more active labels are \(O(n^{-2})\) in total by the improved exponent. For single active columns the conditional character integral vanishes unless \(\lambda_a=kL_j\). The opposite frequency at \(b\) forces the same \(j\), since distinct directions give a basis even over \(\mathbb Z/n\). In the remaining column, the character sum for distinct labels outside the forbidden set \(B\) is exactly
\[
 n^{-2}\left(\left|\sum_{y\notin B}e_n(ky)\right|^2-(n-|B|)\right).
\]
Its absolute value is at most \((|B|^2+n)/n^2\) by orthogonality for every nonzero \(k\). The two singleton labels in that column force the product of projections to be \(O(C^m m/n)\). Equal allowed labels cost \(1/n-|B|/n^2\) and have the extra negative pair sign. The factorial bound on the remaining ordinary pairs sums all these errors. This verifies the direct argument for (9).

A shorter route, if the all-orders calculation is included, is to use its individual \(q=0\) estimate first. For any distinct positions there is an exact identity
\[
 M_0(\{a,b\})=\frac{w_{ab}}{n^2}+\frac4{n^3}-\frac1{n^4},
\]
where \(w_{ab}\) denotes the summand in parentheses in \(W\). The board-point injection probability is \(1-4/n+(6+w_{ab})/n^2\) by inclusion-exclusion. Each term using at least one product-law row gives \((1-1/n)^4\). Subtraction gives the identity. In particular \(L_{[n]\setminus E,0}(1)=W+O(1/n)\). The only contributing family for a mixed parameter at \(q=0\) is the single block \(E\), with coefficient \(M_t(E)\). This gives (8). For a single collision in column \(j\), integrate the character of the uniform board-point difference subject to \(L_j(x,y)=-(s_{aj}-s_{bj})\). The result is \(n^{-1}e_n(-k(s_{aj}-s_{bj}))\) for \(\lambda_a=kL_j\), and zero otherwise. Intersections of at least two collision conditions cost at most \(n^{-2}\). Inclusion-exclusion gives (9) with the required minus sign.

## 3. The exceptional subgroups

For an explicit formula take a reference index \(o\notin E\). Then \(h_{E,j}\) is the gcd of \(n\), all scalar coordinates of \(w_i-w_o\) for \(i\notin E\), and \(\det(b_j,w_a-w_o)\). Each \(b_j\) has a unit coordinate, so the determinant test is equivalent to membership in its span over every divisor ring. Balance forces the opposite displacement at \(b\). This formula proves closure under lcm and shows directly that \(H_{E,j}\) is the subgroup of order \(h_{E,j}\).

Write \(h=h_{E,j}\), \(t=(n/h)\ell\), and \(w_a-w_o=A b_j\bmod h\). The kernel of \(\ell\mapsto\ell A\) on \(\mathbb Z/h\) has order \(g\). Thus \(\gcd(h,A)=g\). Balance gives \(tQ=(tw_a-c)\cdot(w_a-w_b)\). The following table lists the coefficients in the exponent modulo \(h\). The listed values are multipliers of \(\ell A\) or \(\ell A^2\), so no division by a possibly nonunit residue is needed.

| \(j\) | multiplier for \(k\) in units of \((n/h)\ell A\) | multiplier for \(tQ\) in units of \((n/h)\ell A^2\) | multiplier after subtracting \(k(s_{aj}-s_{bj})\) |
|---|---:|---:|---:|
| 1 | 4 | 4 | 4 |
| 2 | 4 | 4 | 4 |
| 3 | 2 | 2 | \(-2\) |
| 4 | 2 | 2 | \(-2\) |

Consequently the sum over \(H\setminus K\) is \(h1_{h\mid A^2}-g\). Every prime valuation satisfies \(v_p(g)=\min(v_p(h),v_p(A))\), so \(h\mid A^2\) is equivalent to \(h\mid g^2\) and hence to \(d=h/g\mid g\). The normalized sum is exactly \(d1_{d\mid g}-1\). Reversing the orientation of \(E\) changes both \(k\) and the shift difference in sign, leaving their product unchanged. There is no factor of two.

The divisibility test applies to the entire ratio for a given \(E,j\). For instance, take \(n=5^2\cdot7\), \(u=(5,-5,0,\ldots,0)\), \(v=0\). Here \(g=5,h=n,d=35\) for \(E=\{1,2\},j=3\). The full character is nontrivial, so its sum on \(H\) is zero and the normalized sum on \(H\setminus K\) is \(-1\). Counting the factors 5 and 7 separately as two exceptional pairs would give the wrong answer. More generally for \(n=p^k\) and shifts \(\pm p^s\) in this example with \(0\le s<k\), the test is \(2s\ge k\). For \(n=P^2,s=1\) it gives the relative term \(-(P-1)/P^2\).

For \(t\in H\setminus K\), the two exceptional positions are uniquely determined because \(n-2>n/2\), and the active direction is unique by pairwise invertibility. Hence any two distinct listed subgroups of order greater than \(g\) intersect in \(K\). Their ratios are pairwise coprime divisors of \(n/g\). The product of those dividing \(g\) divides \(\gcd(g,n/g)\), and their sum is at most this product. The other ratios contribute one each in absolute value. This proves the stated global bound. In the squarefree example each prime has a distinct exceptional pair and gives a normalized sum \(-1\). Composite products involving two of these primes cannot have just two exceptional positions. The sign \(+\omega(n)/n\) follows.

The individual errors \(O(n^{-2})\) from (9) and from all \(d_t\ge3\) contribute at most \(O(1/(ng))\) after summing and normalizing. Parameters with \(d_t=2\) and no active direction also have this individual bound by the two-row test. This proves (10) before the \(O(1/n)\) approximation of \(S_0\).

## 4. Connected bound (11)

The moment recursion uses actual labelled sets. Decomposing the four equality partitions into their common components gives the connected terms without an additional labelling factor. The sum of absolute weights is at most \((m!)^4\) by the cycle expansion. For a fixed pattern the block Fourier factors are \(n^{1-|B|}\), with one zero-sum condition per block. The ordinary transform imposes \(\sum_j\xi_{ij}L_j=0\) and excludes the zero row. The prescribed transform imposes \(\sum_j\xi_{ij}L_j=-\lambda_i\). All remaining factors have modulus one. After taking absolute values and allowing ordinary zero rows, the assignment count is zero or the size of the homogeneous kernel. This uses a coset of an additive group and remains valid over composite moduli. The corresponding homogeneous probability is that of the unshifted full equality pattern.

Choose a witness **before** relaxing the zero-row restrictions. Each nonzero block has at least two incidences, all joined in a clique. Summing the row equations on a component gives \(\sum\lambda_i=0\), ruling out a component with one prescribed row. For an ordinary component, a cut vertex would support two disjoint nonempty relations on the four columns, each needing at least three directions. Thus the two-order argument in [expansion.tex](../paper/expansion.tex) works and costs at least \(3m/2-1\) powers for a component of size \(m\), including size two.

For a component containing prescribed rows, the subtle step is discarding any ordinary connected component \(A\) of the graph after deletion of a vertex \(v\). Every nonzero block across this cut meets only \(A\) and \(v\) on its nonzero incidences, by the clique property. Summing the ordinary equations on \(A\) shows the removed incidences at \(v\) make a nonempty zero relation. They use at least three directions. The component originally had at least two prescribed vertices, so \(v\) has another incidence toward the remaining vertices. This forces \(v\) to be prescribed, since a single remaining direction cannot support a nonempty zero relation. The removed incidences on \(A\cup\{v\}\) now give an ordinary witness even at \(v\), and the ordinary cost is \(3|A|/2+1/2\) or better. In the homogeneous model it is the same conditional on any fixed point at \(v\), by common translation of all points in the removed piece. Deleting those incidences leaves the row equation at \(v\) unchanged and preserves connectivity of the remainder.

After all such deletions the extra vertex attached to every prescribed row gives a graph on at least three vertices with no cut vertex. Its designated edge to a prescribed neighbor lies on a cycle since a bridge in this graph would force a cut vertex. Start with the complementary path and insert ears between distinct attachments. This retains the endpoints and gives both an earlier and a later neighbor to each internal vertex. Discard the extra vertex. Every ordinary row still has both neighbors because it was never adjacent to the extra vertex. Counting the two orders together gives at least three powers per ordinary row and one per prescribed row. Taking the better order and restoring the removed pieces costs at least \((3r+d)/2\) powers.

Finally keep just a spanning tree of additional full equalities between the nonzero-incidence components. Given only their internal equalities these components are independent and their individual labels are uniform by common translation. Integrating one leaf at a time costs \(1/n\) per tree edge. If \(k_0\) components are ordinary and \(k_1\) contain prescribed rows, the total lower bound on the exponent is
\[
 (3r+d)/2-k_0+(k_0+k_1-1)=(3r+d)/2+k_1-1.
\]
This gives both cases in (11) since \(k_1\ge1\) when \(d>0\). The chosen exposures and tree use integer exponents, so rounding up is justified.

## 5. Finite precision and the loss from summing parameters

The ordinary polynomial \(G_J\) is a sum over disjoint families with weights \(C_0(B)z^{|B|}\). For lists of length \(k\), the \(1/k!\) in the logarithm is necessary, including repeated blocks. Expanding in \(k\) independent marking variables gives the displayed partition multiplier in the proof. It vanishes for a disconnected intersection graph by factorization over its components. Connected lists of total size \(m\) have at most \(m-k+1\) distinct row indices, with at most \(m^{O(m)}\) possible coincidence patterns. Their products cost \(n^{-\lceil3m/2\rceil+k}\) up to \(m^{O(m)}\). This gives (13) with the correct integer rounding.

For a family meeting the prescribed rows in blocks of total size \(s\), (11) gives \(n^{-(s-d_t)-\lceil s/2\rceil}\) times \(s^{O(s)}\). The factor \(n^{s-d_t}\) for choosing the other rows cancels exactly. Through \(L=\lceil A_q\log n\rceil\), the weighted majorants in both estimates have successive ratios two degrees apart bounded by \(O_C(L^{2C}/n)\). In particular the first omitted ordinary log degrees \(2q+3,2q+4\) cost \(O_q(n^{-q-1})\). The same first omitted mixed sizes cost \(O_q(n^{-q-2})\). Every nonempty mixed family has \(d_t\ge2\) and mass \(O_q(n^{-1})\) or smaller. Thus replacing the ordinary factor by the exponential of its truncated logarithm costs \(O_q(n^{-q-2})\) per mixed parameter. The same error holds when discarding \(d_t>2q+2\) directly by (5).

The fourth power of \(U_m\) gives \(V_1(m)=2m(m-1)\). In the identical case one can combine \(U_m^4\) with \(\binom nm\) to obtain the third power in the paper, which is consistent. On \(|x|=1/(4(1+m)^2)\) the logarithm of the defining product is bounded using \(\sum_{i<m}i=O(m^2)\). For \(m\le L\), the Cauchy remainder after degree \(q\) is \(O_q((1+m)^{2q+2}n^{-q-1})\). The weighted series norm absorbs the polynomial cost and preserves the mixed extra power. The infinite approximating series has bounded norm by the same fixed-degree estimates, so the differentiated tail costs \(O_q(2^{-L/2})\). Choosing \(A_q\) large also handles the original sparse tail. There is one ordinary coset and at most \(n/g-1\) other cosets. The total normalized error is \(O_q(n^{-q-1})\), as claimed.

The integer convention on \(q\) matters if one tries to interpret the cutoffs for real orders by flooring. For \(q=1/4\) and zero shifts this would give just the exponential of the degree-two ordinary log coefficient. By the exact pair formula that coefficient at \(z=1\) is \(-3/2+7/(2n)+O(n^{-2})\). The actual first correction after extracting \(e^{-3/2}\) is \(2/n\) by [corrections.tex](../paper/corrections.tex). The difference is of order \(1/n\), larger than \(n^{-5/4}\).

## 6. Further consequences and checks on sharpness

**All possible leading errors on the square-root scale.** Write \(\mathcal E=R/(n^2g e^W)-1\) and let \(D\) be the largest listed ratio \(d>1\) dividing \(g\), or zero if none exists. Then
\[
 \mathcal E=-D/n+O(n^{-3/4}).
\]
Indeed the product of all such ratios is at most \(\sqrt n\). In decreasing order the second ratio is at most \(n^{1/4}\), and each subsequent ratio is at most \(n^{1/6}\). There are \(O(\log n)\) terms, so all but the largest sum to \(O(n^{1/4})\). The unit contributions in (2) are \(O(\log n)\) before division by \(n\).

Since \(D\mid g\) and \(D\mid n/g\) when \(D>0\), the nonzero subsequential limits of \(\sqrt n\,\mathcal E\) must be
\[
 -1/\sqrt M,\qquad M\in\mathbb Z_{>0},\quad (M,6)=1.
\]
In fact \(M=n/D^2\) is integral, and a nonzero limiting value forces it to be eventually constant on that subsequence. Every such value occurs. Take \(n=MP^2\) with \(P\) a growing prime greater than three, \(u=(MP,-MP,0,\ldots,0)\), \(v=0\). Here \(g=MP\), \(h=n\) and \(D=P\). Zero occurs for constant shifts. In particular the extremal coefficient is \(-1\), and attaining it in the limit forces \(n\) eventually square, \(g=D=\sqrt n\), and \(h=n\). The congruence defining that \(h\) then describes the actual shifts up to a constant and the choice of pair and direction.

**One more term in the prime-square example.** If the shifts are constant outside \(O(1)\) rows, then
\[
 S_0/e^W=1+\frac{1}{2n}+O(n^{-2}).
\]
To see this, let \(P_w=L_{[n],1}\), and denote the corresponding objects at zero shifts by a superscript or subscript \(0\). The exact pair formula gives \([z^2](P_w-P_0)=W-W^0=O(1/n)\). For degrees 3 and 4 only connected lists using at least one exceptional row can differ, since a common column translation preserves injection. Their number loses a factor of \(n\) in the proof of (13). Thus both differences are \(O(n^{-2})\). The ordinary \(q=1\) formula is
\[
 S_0(w)=e^{P_w(1)}
 \left(1+\frac{2}{n}\big(P_w''(1)+P_w'(1)^2\big)\right)+O(n^{-2}).
\]
Consequently \(S_0(w)=e^{W-W^0}S_0(0)+O(n^{-2})\). Use \(W^0=-3/2+3/(2n)\) and \(S_0(0)=e^{-3/2}(1+2/n+O(n^{-2}))\) from the paper. For \(n=P^2\), \(u=(P,-P,0,\ldots,0)\), \(v=0\), (10) now gives
\[
 \frac{R}{n^2g e^W}=1-\frac1P+\frac{3}{2P^2}+O(P^{-3}).
\]

**The remainder of (10) is needed.** For \(u=(a,-a,0,\ldots,0)\), \(v=0\), and \(a\) a unit, the exact interchange argument in the proof gives \(R=R(0,0)/(n-1)\). It uses the quadratic identity to force \(z_2-z_1=a\), and simultaneous reordering makes that difference uniform on all \(n-1\) nonzero elements, including nonunits. Here \(g=1\), \(W=-3/2+11/(2n)-6/n^2\), and the exact ratio gives \(R/(n^2e^W)=1-5/(2n)+O(n^{-2})\). The explicit terms of (10) divided by \(e^W\) give \(S_0/e^W+1/n=1+3/(2n)+O(n^{-2})\). The residual is \(-4/n+O(n^{-2})\). Thus the displayed arithmetic term in (2) alone does not determine the full coefficient of \(1/n\), and the \(O(1/(ng))\) bound in (10) is sharp at \(g=1\).

As a small finite check, fixing the first entry of each of the four permutation columns to zero modulo 5 leaves \(24^4\) ordered quadruples. Tallying the two shift vectors on the next three positions suffices because balance determines their final entries. All \(5^6\) pairs of triples occurred, with multiplicities between 6 and 48. This check uses normalization by column translations and provides no large-\(n\) estimate.
