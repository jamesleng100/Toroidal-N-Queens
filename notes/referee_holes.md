# Independent check of the partial and prescribed counts

I checked all four theorem statements in [the proof](../proofs/holes.md), including the new \(n^{2/3}\) range in Section 10. I found no error in their formulas or estimates. The argument depends on the coefficient localization theorem in [the main paper](../paper/localization.tex). My check covers its hypotheses, its application to the new multipliers, and the estimates needed after localization.

One sentence after (23) needs a qualification. For fixed \(\ell\ge1\) both unscaled compatibility probabilities tend to zero, uniformly. In columns 3 and 4 expose all but the last labels after exposing columns 1 and 2. The two sums force those last labels, giving upper bounds \(n^{-2}\) with replacement and \((n-\ell+1)^{-2}\) without replacement. It is the **normalized** quantity \(S_\ell=N\mathbb P(\mathcal K\mid\mathcal V)\) that can lack a universal limit. For example, for fixed \(\ell\ge2\) the cyclic limit on growing primes is one. On \(5^a\) as \(a\to\infty\) the limit is
\[
  1+\frac{4}{5}\frac{5^{3-2\ell}}{1-5^{3-2\ell}}.
\]
These limits follow from (23)–(26) and the elementary geometric sum. The sentence has no bearing on a subsequent estimate.

## Coefficients and scale

I used the definitions in [the introduction](../paper/introduction.tex), [the sparse calculation](../paper/sparse.tex), and [the connected expansion](../paper/expansion.tex). An unordered placement has exactly \(m!\) orderings. Thus \(H_m=m!M_m/n^{2m}\) and the displayed \(R_m\) gives \(R_n=n^{2n}T(G)/(n!)^3\) when \(m=n\). Replacing \(x-y\) by its negative in the bijection problem has no effect. Specified fourth-column sets here use \(x-y\).

The functional extracts the squarefree coefficient with prefactor \(n^{-2n}\). Prescribed monomials supply \(n^{2\ell}\) and eliminate exactly the designated labels. Independent extra positions instead supply the chance \((\ell!/n^\ell)^4\) of finishing a successful partial placement. This gives both coefficient identities and (4), since \(\binom n\ell m!=(n)_m\). For fixed \(D\), dividing the count of completions by \(m!\) gives \((m!)^3R(D)/n^{2m}\) unordered completions. At \(\ell=1\) every partial placement uniquely determines the last cell by sums. The ordered counts for \(n-1\) and \(n\) cells are equal, so \(R_{n-1}=R_n/n^2\), including the vanishing case.

All two-direction determinants are units for an odd group. The derivative covering and directional differences of [the phase classification](../paper/rigidity.tex) survive the change to arbitrary odd orders. The only gap needed is the bound \(1/\sqrt3\) for a nonconstant quadratic mean. A homomorphism to the dual is determined by at most \(\log_3 n\) images. This gives the stated \(\exp(O(\log^2 n))\) bound. With \(P_B=\prod_x q_B(x)\), the scalar on the squarefree monomial under \(z_i\mapsto\phi_i z_i\) is \(P_B^{-2}\). Rotating back costs \(P_B^2\), so the signs in (2), (6)–(8) agree. All off-diagonal products vanish in the additive exponent by negation. Doubling forces \(P_B^3=1\), hence a second cyclic factor at three kills the possible obstruction. For a lone factor \(3^a\), \(2\sum_{x<3^a}x^2\equiv3^{a-1}\pmod {3^a}\). Repetition by \(b=n/3^a\) gives precisely \(\Omega_B=e_3(bv)\). A nontrivial cyclic Sylow three-subgroup therefore obstructs a full board.

The multiplier corollary applies after dividing \(Y_D\) by \((n/\ell)^{2\ell}\) for positive \(\ell\). This rescaling costs \(\exp(o(n))\) even at \(\ell=A n^{2/3}\). Since \(m!/n^m\ge n!/n^n\), the relative normalization leaves an exponentially small additive error. At positive vacancy density only \(A_0\) is needed. Its far contribution has the gain \(\ell\eta^2/3\) in the exponent, and the binomial tail near it has the gain \(\delta n\log 2\) before subtracting \(O((\gamma+\eta^3)n)\). After choosing \(\delta,\lambda\), choosing \(\gamma\) small enough for both gains is possible. The radial and volume estimates are those in the paper and also cover \(m=0\).

For a prescribed complement, integrating out \(m-j\) independent slots per column leaves \(n^j/(m)_j\) times its \(j\)-slot test. Taking four copies, multiplying by \(\binom mj\), and removing \(n^j\) from \(W_j^D\) gives the third inverse power in (7). For the ordinary aggregate the choice ratio is \((m)_j/(n)_j\), yielding the **fourth** inverse power in the multiplier in Section 5. This distinction accounts for the change in the polynomial from [the full-board expansion](../paper/corrections.tex).

## Sparse and connected estimates

For (10)–(13), an old extra occurrence costs at most \((j+h')/n\), and can remove at most two of the anticipated singleton fibers. Once the isolated ordinary pairs are removed, the residual exponent after choosing positions is at least
\[
 r-B+\Big\lceil\frac{s_0+h'}2\Big\rceil
 \ \ge\ \Big\lceil\frac r{12}+\frac{h'}2\Big\rceil .
\]
Thus every \(h'\ge H\) yields \(\lceil H/2\rceil\) powers, and two extras with positive residual size yield two. The remaining geometric and factorial sums allow any fixed exponential weight by decreasing \(\delta\). For the deterministic extras in (14)–(15), distinctness within each prescribed column gives \(h'\le4r+f\). One pin gives expected deficit at least \(1/2\), and two pins determine a cell. The only zero-deficit vertices are still unpinned leaves with all active labels repeated. The witness argument and the exclusion of two such leaves at the same neighbor remain valid. At \(j\le n^{1/4}\) the powers of \(n\) after paying for supports are bounded by
\[
 n^{(4r+f)/200-(3/4)(r/12+f/2)}
 \ \le\ n^{-(r+f)/40}.
\]
At larger \(j\) the extra support costs are \(\exp(o(j))\).

The marked-block proof of (16) allows a mark even when all frequencies in that block vanish. Absolute values in the Fourier expansion can be dominated by setting the marked values to zero and allowing zero rows. In the graph of nonzero incidences, a piece split off by deleting a row and missing the root has no nonzero marked incidence. The sum of its row equations forces a relation at the deleted row, with the remaining directions also forming a nonempty relation. Two disjoint such relations would use at least six directions. In a marked component the order from the root to one of its neighbors and the reversed ordinary order both see a prescribed direction at every row. Each nonzero direction appears in at least one order, so the two costs total at least three per row. The one-row case has cost two by itself. Each unmarked component still costs at least \(3b/2-1\) for \(b\) rows. Joining every marked block to the root, even those with zero incidences, supplies the missing unit per unmarked component by peeling a tree. The conditional marginals used in peeling are uniform by simultaneous translation within each unmarked component. This justifies the extra power in (16).

For (17), \(C_1^D=J_D/n+4\ell^3/n^2-\ell^4/n^3\). For (18), a single tie costs the square of the conditional discrepancy, summed over the allowed labels. Its \(L^1\) sum is \(O(\ell^2/n)\) and its maximum is \(O(\ell/n)\). The contributions of two, three and four ties, with signs and multiplicities included, sum to
\[
 6(2\ell/n)-4(1-(4\ell+1)/n)+(1-4\ell/n)
 =-3+(24\ell+4)/n.
\]
For (19) the two coincidences in counting a third cross fail together precisely at nonzero \(a\) killed by three. The loss of \(2(|G[3]|-1)\) per intersection and choice of directions **increases** \(H_4\) by \(48(|G[3]|-1)n^{-6}\). Independently expanding the inclusion-exclusion polynomials with \(u=1/n\) gives
\[
 C_3=48u-240u^2+352u^3-192u^4+32u^5,\qquad
 C_4=-408u+(2334+48(|G[3]|-1))u^2+O(u^3).
\]
This yields \(2s\) in (3). All omitted powers in this \(C_4\) formula have constant coefficients.

The parity ratios of the connected majorants are at most \(4L^6/n\) and \(4(1+\ell)^8L^6/n\) through \(L=O_q(\log n)\). The inverse-factorial multiplier in (7) adds \(3\ell g'(1)/g(1)+3g''(1)/(2g(1))=-9\ell+9\) to the coefficient in (20). For (21) the multiplier adds \((4t^2-t)(-3+9t^2)/2\). This reproduces (3) and \(P(t)+2s t^4\). The same two-step bounds at the first omitted indices \(2q+3,2q+4\) give the error in (36). Polynomial weights from the multiplier cost at most a constant depending on \(q\) after including \(n^{-a}(1+\ell)^{2a}\) and evaluating in the indicated norm. In (37) the numerator's elementary symmetric sums vanish at \(j<k\), so the conversion to derivatives introduces no poles at \(t=0\).

## Averaging and arithmetic

The annihilator of the radical of \(B\) equals its image in the dual by symmetry and cardinality. Taking a difference of \(q_B\chi\) thus gives modulus \(d^{-1/2}\) for image characters and zero elsewhere. The change \((x,y)\mapsto(x+y,x-y)\) gives \(u_1u_2=\overline{u_3u_4}\). Exactly \(d^2\) character pairs yield \(U_h=d^{-2}\). This gives (22)–(23). On the cyclic three-primary part the negative term has size at most \(1/9\) and the positive absolute sum is at most \(4/3\), proving (24). A single tied pair changes a mean product by \(\gamma\) of modulus \(\sqrt d\), since translation removes the linear part in both averages. This gives (25)–(26) using \(d\le n\). Above \((1+\log n)^3\), the exponential decrease per nonconstant center absorbs \(\exp(O(\log^2 n))\), which suffices for (5) and all fixed orders.

For a cyclic conductor \(d\), a square contributes \(w_d\sqrt d\) to the weighted mean of \(\gamma\). Any odd exponent at \(p>3\) cancels by averaging units there. At \(d=3a^2\), the normalized Gauss sum at one is \(\mathrm i/\sqrt d\), including when \(3\mid a\). The two slot types both give \(\mathrm i\sqrt d\,\chi_3(b)\) at unit \(b\). Averaging with \(e_3((n/d)b)\) gives the negative sign in \(z_d\). I checked the two simplified sums for \((n,6)=1\) using \(\varphi(a^2)=a\varphi(a)\). For \(\ell=2\), the terms \(d=3a^2\) in the absolute \(\Lambda_2\) sum are bounded by \(\varphi(a)/(2a^2)\), so (24) gives the claimed comparison. For \(\ell\ge3\) the majorant at \(\ell=3\) is summable and \(d>1\) gives exponential decay. Two collisions at \(\ell=3,4\) leave at least two untouched columns. A triple mean has modulus at most \(\sqrt{3/d}\), covering \(3\mid n\). This proves the error claimed in (30). The conditional missing phase at a specified triple is conjugated, giving the factor \(|u_k|^2\) in (31).

As an extra check, the exact two-hole numerator has the closed form
\[
 (1-1/n)^4 S_2
 =\Theta_2-\frac{4\Lambda_2}{n}+\frac{B_*}{n^2}
 -\frac{4}{n^3}\sum_{d\mid n}\frac{\varphi(d)}d\chi_d(-1)z_d
 +\frac{\mathbf1_{3\nmid n}}{n^3}.
\]
Indeed the four \(\gamma\)'s are \(a,a,b,b\) with \(a^2=b^2=d\chi_d(-1)\) and \(ab=d\chi_d(2)\). Their third elementary symmetric sum is \(2d\chi_d(-1)(a+b)\) and the fourth is \(d^2\). The last two displayed terms fit the remainder in (33). There are 32 ordered triple choices, each giving \(D_*/n\) before excluding repeated labels. The total loss from exclusions is \(O(\Theta_2/n)\) by a union bound. Each four-column incidence costs at most \(1/n\) after multiplication by \(N\). This checks the sign and coefficient of \(-32D_*\) in \(E(n)\). Its bound \(38\tau(n)\) follows termwise, and its size along powers of a fixed prime \(p>3\) grows at least linearly in the exponent.

For Section 8 the one-extra and distinct-column two-extra contributions vanish by translation and centering. With two in one column, only ordinary isolated pairs can contribute at order \(1/n\). For their projection \(Q\), fresh distinct extras contribute \(Q u_i^2/n\) and equal fresh extras contribute \(-Qv_i/n\) up to errors of order \(C^{j+2}(j+2)^2/n^2\). One old label leaves a singleton and two old labels cost the required two powers directly. The pairing factorial sums these errors. For \(h'\le8\) and \(\ell\ge5\), vanishing means would require at least \(3\ell\) selected labels, and the worst conductor summand after counting centers is \(O(d^{-3})\). At \(h'\ge9\) the bound \(n^{-5}\) per center suffices for \(n^3\) centers. This verifies the uniform remainder in (1).

## Prescribed complements of order \(n^{2/3}\)

For (39) each pinned position has to be omitted in the alternating sum, and each allowed fiber can supply at most one index. A fully pinned row contributes its sign independently of every other fiber, yielding (40). Writing \(\theta=b/(1-b)\), the factors of (41) are \(-1\) on pins and \(\theta\) on allowed labels. In particular
\[
 Q=K(a_0^{-4}-1)+(4b^3-b^4)a_0^{-4}=O(b^3).
\]
The bound for \(\Gamma\) follows by bounding each repeated subtraction by the number of pairs of forbidden labels among the other three directions.

The recurrence before (43) follows by evaluating both sides on monomials. In particular
\[
 h_{k+1}-\theta h_k=\frac{k}{m-k}\big((2+\theta)h_k+h_{k-1}\big).
\]
This gives (44) by telescoping. At zero singletons one uses \(h_1=\theta\), and for positive singleton count one applies \(T^2\le 2bT+x\) to the first omitted pair term. The expansion in (43) retains an even number of \(\sqrt x\) factors before any are dropped.

The residual ordering estimates survive cases of coincident witnesses. For no pins the smallest positive deficit is at least \(1/6\). With one pin the two-witness costs are \(7/6\) or \(11/9\). With at least two pins and a single unpinned repeated label shared with at least two neighbors the cost is at least \(2/3+(2/3)(2/3)=10/9\). The two kinds of zero-deficit leaves cannot be adjacent across types, and at most five leaves attach to one nonexceptional vertex. This proves the \(r/54\) gain. The one-third lattice for \(Z\) guarantees a fraction at least \(1/(216r)\) of good orders for positive \(r\). Applying the exposure costs with \(j^r/r!\le e^j\) gives (45). The estimate \(nT^3\ll_A1+j\sqrt\delta\) lets the geometric part of this bound absorb any fixed exponential weight by shrinking \(\delta\).

To check the improved residual error, a paid pin or singleton with factor \(b+x\) consumes only \(1/3\) of the exponent \(Z-r\ge1/3\). Otherwise all charged singleton factors are \(\sqrt x\). The remaining exponent is an integer plus \(s_R/2\), and the only possibility below one is \(s_R=1\) with exponent \(1/2\). Another \(\sqrt x\) is present by parity. It is unused or belongs to an isolated row, since neither removed pair type has a singleton. In the second case the combined cost is \(jT^2\ll j(b+x)\). The losses in the exponent and isolated-row factorial are bounded by constants and leave exponential summability. For (44) applied after residual removal, two singletons in one column are on different isolated rows. The worst cost is \(jnT^4\ll_A j(b+jx)\), using \(nb^3\le A^3\).

After the replacement, the ordinary pair contributes \(-3/n^2+O(b/n^2)\). For a pinned pair the signed row sum is \(\binom p2-\binom p3=(p-1)_+\) for \(p\le3\) possible other pins. The shared allowed fiber contributes a minus sign, giving \(-\Gamma/n^2\). Forbidding a previous allowed value in an ordinary pair costs at most \(1/n\) after paying for positions. For a pinned pair it costs \(O(b^2)\) by the bound on \(\rho_i\), also with signs replaced by absolute values. In an isolated row with an old allowed label, one additional pin can still be charged. This gives the stated \(O(jb^2)\) loss after including the singleton weights. Counting components now gives exactly \((m)_j/(2^u u!v!)\) and proves (42).

Finally the binomial extension in (40) costs \(\exp(-\Omega(n))\) since \(m|K|=O_A(n^{1/3})\). The falling-factorial replacement costs \(O_A(1/n)\) by the summable second moments of the two factorial series. The isolated exponent differs from \(m\log(1+Q/(1+K))\) by \(O_A(nQ^2)=O_A(1/n)\), and the pair exponent differs from \(-(3+\Gamma)/2\) by \(O_A(b)\). This gives (38), including relative error after restoring the potentially small \((1+K)^m\). For \(\ell\le A\sqrt n\) both \(\Gamma\) and \(nb^3\) are \(O_A(b)\), giving the stated specialization.

## Independent finite tests

[The original tests](../experiments/holes.py) passed. I checked their normalizations directly. In the two-hole parametrization the two free centers give \(n^2\) choices and the \(N=n^3\) factor leaves the raw offset count divided by \(n^3\). A single collision and a specified triple therefore use denominator \(n^2\), and the sum of double collisions uses \(n\). The four-cell routine fixes the first cell by translation and multiplies unordered triples by six.

[The independent script](../experiments/audit_holes.py) also passed. It tabulates ordered lists by their first and second moments and matches pairs of histograms under (2). It checks lengths 1 through 5 on cyclic groups of orders \(3,5,7,9,15,21,25,27\) and on \(C_3^2\), where all three independent symmetric second moments are imposed. In the latter case the 27 symmetric matrices have ranks 0, 1, 2 with multiplicities 1, 8, 18, giving \(1+8\cdot3^{2-2\ell}+18\cdot9^{2-2\ell}\). It also checks the cyclic single-collision identity and every collision degree in the exact two-hole numerator above. A separate test enumerates active row supports and projections, then compares the full pure-pin convolution with direct counts of legal tuples at every degree on three small boards, including an incompatible input. These finite checks exercise identities used in the proof. They do not establish the asymptotic error estimates.
