# Partial toroidal queens and prescribed missing lines

This extends the squarefree coefficient argument in [the paper](../paper/toroidal-queens.tex). The proofs below use its coefficient localization theorem, phase rigidity argument, projection formula and connected expansion. They apply to **every odd order**, including orders divisible by three.

## 1. Results

Let \(G\) be a finite abelian group of odd order \(n\), and let
\(L(x,y)=(x,y,x+y,x-y)\). Write \(H_m\) for the probability that \(m\) independent uniform cells have distinct labels in every column. Set
\[
 \ell=n-m,\qquad t=m/n,\qquad
 R_m=\left(\frac{n^m}{(n)_m}\right)^4 H_m,\qquad
 g(t)=e^{-3t^2/2}.
\]
The number of unordered placements is
\[
 M_m=\frac{(n)_m^4}{m!\,n^{2m}} R_m.
\]
This normalization exhibits a transition in the last few rows. For example, at prime order greater than three the leading multipliers of \(g(t)\) at \(\ell=0,1,2\) are \(n^3,n,1+(n-1)/n^2\). For fixed \(\ell\ge2\) the multiplier can stay bounded away from one along powers of a fixed prime.

### Theorem 1. An explicit profile on cyclic boards

Suppose \(G=\mathbb Z/n\mathbb Z\). Write \(\varphi\) for Euler's totient function and \(\chi_d(a)=(a/d)\) for the Jacobi symbol, with \(\chi_1(a)=1\). For each divisor \(d\) of the odd integer \(n\), put
\[
 w_d=\begin{cases}-1/2&3\mid n,\ 3\nmid n/d,\\1&\text{otherwise},\end{cases}
 \qquad
 z_d=\begin{cases}
 w_d\sqrt d&d\text{ is a square},\\
 -\tfrac12\chi_3(n/d)\sqrt{3d}&d=3a^2,\ 3\nmid n/d,\\
 0&\text{otherwise}.
 \end{cases}
\]
Define
\[
 \Theta_\ell=\sum_{d\mid n}\varphi(d)d^{2-2\ell}w_d,\qquad
 \Lambda_\ell=\sum_{d\mid n}\varphi(d)d^{2-2\ell}z_d,
\]
\[
 P(t)=\tfrac32t-4t^2+\tfrac72t^3+t^4,\qquad
 E(n)=\sum_{d\mid n}w_d\frac{\varphi(d)}d
        \big(2\chi_d(-1)+4\chi_d(2)-32\big).
\]
Uniformly for \(2\le\ell\le n\),
\[
 \boxed{\displaystyle
 R_m=g(t)\left[
 \Theta_\ell\left(1+\frac{P(t)}n\right)
 +\frac{4\binom\ell2}{n}(\Theta_\ell-\Lambda_\ell)
 +\mathbf1_{\ell=2}\frac{E(n)}{n^2}
 +O\left(\frac{\Theta_\ell}{n^2}\right)\right].} \tag{1}
\]
In particular \(R_m=g(t)\Theta_\ell(1+O(1/n))\) throughout this range. When \((n,6)=1\) the arithmetic factors simplify to
\[
 \Theta_\ell=\sum_{d\mid n}\frac{\varphi(d)}{d^{2\ell-2}},\qquad
 \Lambda_\ell=\sum_{a^2\mid n}\frac{\varphi(a)}{a^{4\ell-6}} .
\]
The term involving \(E(n)\) can be absorbed in \(O_\epsilon(n^{-2+\epsilon})\) for every fixed \(\epsilon>0\). It can exceed a constant multiple of \(\Theta_2/n^2\) along fixed prime powers, where the summands in \(E(n)\) at orders prime to six all have the same sign.

For \(\ell=0,1\) one has \(R_{n-1}=R_n/n^2\) exactly. Both vanish when \(3\mid n\). Otherwise
\[
 R_n=n^3 g(1)(1+2/n+O(n^{-2})).
\]
In particular for all sufficiently large odd multiples of three the maximum possible number of queens is exactly \(n-2\).

### Theorem 2. Prescribing the missing lines

Write \(\mathcal B(G)\) for the symmetric bicharacters, \(q_B(x)=B(x,x/2)\) and
\[
 N=n^2|\mathcal B(G)|,\qquad s=\frac{|G[3]|-1}{n}.
\]
Use four sets \(D_i\subset G\) of size \(\ell\), and let \(H(D)\) be the probability that the columns of \(m\) independent cells use exactly the respective sets \(G\setminus D_i\), with no repetitions. Set
\[
 R(D)=\frac{H(D)}{(m!/n^m)^4},\qquad
 A_J(D)=\#\{(x,y)\in G^2:L_i(x,y)\in D_i\text{ for }i\in J\},
 \qquad J_D=A_{[4]}(D)-\sum_{|J|=3}A_J(D).
\]
Call \(D\) compatible if, writing \(S_i=\sum_{x\in D_i}x\),
\[
 S_3=S_1+S_2,\qquad S_4=S_1-S_2,\qquad
 \prod_{i=1}^4\prod_{x\in D_i}q_B(x)^{c_i}
      =\left(\prod_{x\in G}q_B(x)\right)^{-2}
      \quad(B\in\mathcal B(G)),\qquad
 c=(-2,-2,1,1). \tag{2}
\]
For cyclic groups the last condition is the single congruence
\(\sum_i c_i\sum_{x\in D_i}x^2=-2\sum_{x\in G}x^2\pmod n\).

Incompatibility gives \(H(D)=0\) exactly. For compatible \(D\) with \(0\le\ell\le n^{1/200}\),
\[
 \boxed{\displaystyle
 R(D)=N g(1)\left(1+\frac{2+2s+3\ell+J_D}{n}
             +O\left(\frac{(1+\ell)^{16}}{n^2}\right)\right).} \tag{3}
\]
Thus (2) suffices for existence in this range for all sufficiently large odd orders. Theorem 4 in Section 10 extends sufficiency to \(\ell\le A n^{2/3}\) for any fixed \(A>0\), with a density and line variance adjustment. On an admissible board every nonattacking set of that size extends to a full solution. Indeed take the occupied lines as the \(D_i\). The number of extensions is \((m!)^3 R(D)/n^{2m}\). When \(m=n-\ell\) the exact averaging identity is
\[
 R_m=\mathbb E_D R(D) \tag{4}
\]
for four independent uniform \(\ell\)-subsets.

### Theorem 3. The leading profile on odd abelian groups

For a symmetric bicharacter \(B\) let
\[
 d_B=|\{B(x,\cdot):x\in G\}|,\qquad
 \Omega_B=\left(\prod_{x\in G}q_B(x)\right)^2,\qquad
 \Theta_\ell(G)=\sum_{B\in\mathcal B(G)}\Omega_B d_B^{2-2\ell}.
\]
For \(2\le\ell\le n\), uniformly over odd abelian groups,
\[
 R_m=g(t)\Theta_\ell(G)
      \big(1+O(n^{-1/2}(1+\log n)^6)\big). \tag{5}
\]
For \(\ell=0,1\) one has \(R_{n-1}=R_n/n^2\). If the Sylow three-subgroup is nontrivial cyclic then both counts vanish. In all other cases
\(R_n=N g(1)(1+(2+2s)/n+O(n^{-2}))\).
Section 9 gives a finite approximation to any prescribed relative power of \(1/n\) for all \(m\).

## 2. The phases and localization

Use the notation of [localization](../paper/localization.tex) and [rigidity](../paper/rigidity.tex). For odd groups the proofs of the derivative net, the directional equations and the phase classification apply unchanged after replacing the bound \(1/\sqrt5\) by \(1/\sqrt3\). Indeed all pairs of labels determine a uniform cell and the index of a proper subgroup is at least three. The \(N\) centers are \(h_i=\phi_i/\sqrt n\), where
\[
 \phi_i=q_B^{c_i}\chi_i,\qquad
 (\chi_1,\chi_2,\chi_3,\chi_4)
 =((\chi\psi)^{-1},\chi^{-1}\psi,\chi,\psi)
\]
for arbitrary \(\chi,\psi\in\widehat G\). They satisfy \(\prod_i\phi_i(L_i)=1\). Hence a configuration with missing sets \(D_i\) satisfies
\[
 \prod_{i,x\in D_i}\phi_i(x)=\prod_{i,x\in G}\phi_i(x)=\Omega_B^{-1}.
\]
Here and below the product on the left means the product over \(i\) and then over \(x\in D_i\). Character products over \(G\) are one by negation. Varying the parameters gives precisely (2). The phases form a group, so the indicator of compatibility multiplied by \(N\) is
\[
 \sum_h \Omega_B\prod_{i=1}^4\prod_{x\in D_i}\phi_i(x). \tag{6}
\]
This orthogonality identity works for ordered lists with repetitions as well.

There are at most \(\log_3 n\) generators of \(G\). The images of those generators determine the homomorphism \(x\mapsto B(x,\cdot)\), so \(N\le\exp(O((\log n)^2))\). Write \(P_B=\prod_x q_B(x)\). Doubling permutes the group and gives \(P_B=P_B^4\). On a primary decomposition all cross factors between distinct primes are trivial. Within any direct sum, the off-diagonal factors in the product defining \(P_B\) are one since the sum of each coordinate is zero. A cyclic factor of order prime to three has \(P_B=1\) because its order divides both three and the order of that factor. If the Sylow three-subgroup has at least two cyclic factors, every diagonal product at three is repeated a multiple of three times. Thus the only possible obstruction is a nontrivial cyclic Sylow three-subgroup. In that case, writing \(n=3^a b\) with \(3\nmid b\), the restriction \(q_B(x)=e_{3^a}(v x^2)\) on this subgroup gives \(\Omega_B=e_3(bv)\), using the sum of squares formula. Here \(e_d(y)=\exp(2\pi\mathrm i y/d)\).

Let \(X\) be the four-form tensor in the paper, \(A_0\) the product of the constant mean functionals, \(p=n!/n^n\), and \(\mathcal C\) its normalized squarefree coefficient functional. Let \(\nu\) be the law of a cell in the four columns, \(\nu_0\) the product law and \(\mu=\nu-\nu_0\). For the prescribed sets put
\[
 Y_D(z)=\prod_{i=1}^4\prod_{x\in D_i}\sqrt n\,z_i(x).
\]
Direct coefficient extraction gives
\[
 \mathcal C(X^mY_D)=H(D),\qquad
 \mathcal C(X^m A_0^\ell)=p^4 R_m .
\]
In the second identity the independent extra positions must fill the unused labels in each column. Likewise (4) follows by summing over the \(\binom n\ell^4\) possible tuples.

Fix a sufficiently small constant \(\delta>0\). For all \(\ell\le\lambda n\) with a sufficiently small constant \(\lambda<\delta/2\), the multiplier corollary of the paper gives the localization for \(A_0^\ell\) with ordinary degree cutoff \(J_*=\lfloor\delta n\rfloor-\ell\). For \(Y_D\) and \(\ell\le n^{1/200}\) the same proof applies. In fact
\[
 |Y_D(z)|\le(n/\ell)^{2\ell}\prod_i\|z_i\|^\ell
\]
for \(\ell>0\) by the geometric mean inequality. The additional factor is \(\exp(o(n))\), absorbed by the exponential error after applying the corollary to the rescaled polynomial.

At the center \(h\), rotate each variable by \(\phi_i(x)\). The tensor is fixed and \(A_h\) goes to \(A_0\). Undoing the effect of this substitution on the squarefree coefficient introduces the factor \(\Omega_B\). In \(Y_D\) the new scalars cancel that factor for compatible \(D\). Write \(I_j^D\) for the event that the first \(j\) cells have distinct labels avoiding the specified sets, and put
\[
 W_j^D=n^j\int I_j^D\,d\mu^{\otimes j},\qquad
 b_j^D=\frac{W_j^D}{j!}\prod_{a=0}^{j-1}(1-(\ell+a)/n)^{-3}.
\]
Averaging the \(m-j\) independent positions yields, per column, \(n^j/(m)_j\) times the injectivity and avoidance test after dividing by \(m!/n^m\). The factor \(\binom mj\) then gives exactly \(b_j^D\). Consequently
\[
 R(D)=N\sum_{j=0}^{J_*}b_j^D+O(e^{-cn}) \tag{7}
\]
for compatible sets in the stated range. In estimating the error, \(m!/n^m\ge p\ge e^{-n}\).

For the aggregate problem put \(F=p^{-1}\mathbf1_{\rm permutation}\) on \(G^n\). For \(\ell\le\lambda n\) localization gives
\[
 R_m=\sum_h\Omega_B L_h+O(e^{-cn}), \qquad
 L_h=\sum_{j=0}^{J_*}\binom mj
 \int\prod_i F(X^{(i)})\prod_{i=1}^4\prod_{a=m+1}^n\phi_i(X_a^{(i)})
 \,d\big(\mu^{\otimes j}\otimes\nu_0^{\otimes(n-j)}\big). \tag{8}
\]
Here \(X^{(i)}\) is the string in column \(i\). Write \(b_j=b_j^{\varnothing}\) for the coefficients in [the sparse calculation](../paper/sparse.tex). The constant center contributes
\[
 \mathcal L_m=\sum_{j=0}^{J_*}\frac{(m)_j}{(n)_j}b_j. \tag{9}
\]
The falling factorial is zero if \(j>m\).

For \(\ell\ge\lambda n\) one has instead \(R_m=\mathcal L_m+O(e^{-cn})\) with \(J_*=\lfloor\delta n\rfloor\). To see this, repeat the proof of coefficient localization with
\[
 X^m A_0^\ell-\sum_{j\le\delta n}\binom mj A_0^{n-j}(X-A_0)^j.
\]
All derivative and volume estimates apply at the constant center. On the bounded ball in that proof, divide by its radial product \(V^n\). Outside the constant center's angular neighborhood of radius \(\eta=\delta^{2/5}\), the first term is at most \((1+\gamma)^m e^{-\ell\eta^2/3}\) and the second at most \(e^{-n\eta^2/5}\). Inside the neighborhood the binomial tail is at most
\(2^{-\delta n}(1+5\gamma+32\eta^3)^n\).
Take \(\gamma\) sufficiently small depending on \(\lambda,\delta\), and then take the remaining contour parameters as in the paper. The radial and outer estimates are unchanged. This proves the assertion, including \(m=0\). This argument at positive vacancy density requires only the pair projection property of the four-column design.

## 3. Sparse estimates with extra positions

We give the details for both types of extra positions. The estimates transfer several bounds from [the sparse proof](../paper/sparse.tex). Write \(\Pi_A\) for the centered projection onto support \(A\). For any four supports with a total of \(s_0\) singleton label fibers and at most \(k\le n/2\) positions in their union, the fiber formula gives
\[
 \prod_i |\Pi_{A_i}F|\le C^k(k/n)^{\lceil s_0/2\rceil}. \tag{10}
\]
We use this also when the union size is bounded above by a larger \(k\le n/2\). All constants in this section are absolute unless a dependence is indicated.

In either application the \(j\) ordinary positions integrated against \(\mu\) must have at least three active columns, since all pairs are independent. The subtraction of \(\nu_0\) at those positions can then be discarded by centering. Other ordinary positions have no active columns. Write \(E_i\) for the selected extra positions in column \(i\), and \(h'=\sum_i|E_i|\) for the number of selected extra labels.

### Independent extra positions

Fix the sets \(E_i\) in (8). At every unselected extra label the phase contributes its mean \(u_i=\mathbb E_x\phi_i(x)\). Suppress these means and take absolute values of the projections before averaging over the remaining labels. With the choices of ordinary positions and all ordinary supports included, the result at degree \(j\) is bounded by
\[
 C^{j+h'}\sum_{2a+r=j}\frac1{a!}
     \left(\frac{j+h'}n\right)^{\lceil r/12+h'/2\rceil}. \tag{11}
\]
Use the convention \(0^0=1\).

Indeed, first expose the ordinary labels. If they have \(s_0\) singleton fibers, exposing the \(h'\) independent extra labels with \(R\) old labels costs at most \(((j+h')/n)^R\) for each specified set of old occurrences. The new singleton count is at least \(s_0+h'-2R\). Thus (10), after averaging, contributes at most \(C^{j+h'}((j+h')/n)^{\lceil(s_0+h')/2\rceil}\). Now remove the \(a\) isolated pairs of ordinary vertices whose active labels all repeat within their pair, leaving \(r\) ordinary vertices. For fixed supports and \(s_0\), the random ordering argument of the sparse proof bounds the assignment count on the residual vertices by
\[
 C^r n^{2r}(r/n)^{2r-B},\qquad B=\min(2r,\lfloor r+s_0/2-r/12\rfloor).
\]
The pairs cost \(n^{-2a}\) in probability, and choosing the positions and pairing costs at most \(n^j/(2^a a!r!)\). Replace \(r\) by \(j+h'\) inside the small ratio and use \((j+h')^r/r!\le e^{j+h'}\). This proves (11), including the sums over all supports and possible singleton counts.

For every fixed integer \(H\ge0\) and every fixed \(K>0\), by taking \(\delta\) small enough, (11) for \(h'\ge H\) is bounded by
\[
 C_{H,K,\delta}\, n^{-\lceil H/2\rceil}e^{-Kj}\epsilon^{h'}, \tag{12}
\]
where \(\epsilon>0\) may be made arbitrarily small. In fact \(j+h'\le4\delta n\) in (8). Extract the indicated integer power of \(1/n\), absorb \((j+h')^{\lceil H/2\rceil}\) into a constant times \(e^{j+h'}\), and bound the remaining power by \((4\delta)^{r/12+h'/2-\lceil H/2\rceil}\). The sums over \(a,r\) are controlled by a factorial and a geometric series. The same reasoning gains \(n^{-2}\) when \(h'=2\) and \(r\ge1\).

Summing over the choices of \(E_i\), the part with \(h'\ge H\) in \(L_h\) is therefore at most
\[
 C_H n^{-\lceil H/2\rceil}\prod_{i=1}^4 (|u_i|+\epsilon)^\ell . \tag{13}
\]
For any nonconstant center at least three means have modulus at most \(1/\sqrt3\). This follows from the quadratic mean bound when \(B\ne1\), and otherwise from the fact that two trivial characters among the four force all four trivial. Thus \(L_h=O(e^{-c\ell})\) for each nonconstant center, uniformly.

### Prescribed extra labels

For fixed \(D_i\) list its labels in an arbitrary order at the \(\ell\) extra positions in column \(i\). The indicator of a uniformly random permutation of the complement normalized by its probability on \(G^m\) equals \(U_\ell^{-1} F(X,D_i)\), with \(U_\ell=n^\ell/(n)_\ell\). Its projection on an ordinary support \(A_i\) is
\[
 U_\ell^{-1}\sum_{E_i\subseteq[\ell]} (\Pi_{A_i\cup E_i}F)(X,D_i),
\]
where the two support sets use disjoint position indices. For every fixed \(K>0\), after decreasing \(\delta\) if needed, we claim
\[
 |b_j^D|\ll_K e^{-Kj}\qquad(0\le j\le J_*,\ \ell\le n^{1/200}). \tag{14}
\]

Fix the extra supports. Call an ordinary active label pinned when it equals a selected extra label in its own column. Remove the \(a\) isolated ordinary pairs from the previous argument only if they have no pins. Let \(r=j-2a\), let \(s_0\) count the singleton ordinary labels in the combined fibers, and let \(f\) count the selected extra labels which are singletons. No two extra labels in one column agree, so \(h'\le4r+f\).

In a random order of the residual ordinary vertices count an active label as old if it is pinned or has already appeared in its column. With \(R_v\) old labels, put \(z_v=(2-R_v)_+\). Let \(k_v\) be the number of active labels and \(t_v\) the number of them repeated somewhere, pins included. Then
\[
 \mathbb E\sum_v z_v\le r+s_0/2-r/12.
\]
Indeed the deficit \(1-\mathbb E z_v+(k_v-t_v)/2\) of a pinned vertex is at least \(1/2\). Two pins give \(z_v=0\). With one pin and another repeated label, its other witness is earlier with probability at least \(1/2\). With just the pin repeated there are at least two singletons. For an unpinned vertex the same calculation as in the sparse proof gives deficit at least \(1/6\) unless all active labels repeat and there is only one neighbor. For clarity, with at most two repeated labels the deficit is at least \(k_v/2-1\). With at least three and two different neighbors, choose three witnesses using at least two neighbors. Their relative order gives \(\mathbb E z_v\le5/6\). With one neighbor and at least three repeated labels the expectation is one. Exceptional vertices inject into nonexceptional neighbors, since adjacent exceptions would have been removed and two exceptions sharing one neighbor would share an active label. This proves the bound.

At least \(1/(48r+24)\) of the orders satisfy \(\sum z_v\le B\) with \(B\) as above, by Markov at \(B+1\) and the denominator twelve. At each vertex, after specifying its old columns, at most \(n^{z_v}(j+h')^{2-z_v}\) choices are possible. Arguing as for (11), the bound at fixed \(a,r,h',f\), now including the choices of extra supports, is
\[
 \binom{4\ell}{h'}\frac{C^{j+h'}}{a!}
      \left(\frac{j+h'}n\right)^{\lceil r/12+f/2\rceil}. \tag{15}
\]
Here the factor \(U_\ell^{-4}\) is at most one.

For \(j\le n^{1/4}\) we have \(j+h'\le2n^{1/4}\). Use
\(\binom{4\ell}{h'}\le4^{h'} n^{(4r+f)/200}\).
The remaining small power is at most \(C^{r+f} n^{-(r+f)/40}\). Summing \(h'\le4r+f\) and then \(f\) gives a geometric series, and summing \(a,r\) yields (14). For \(j>n^{1/4}\), the total cost of the factors depending on \(h',f\) outside the small power is at most \(e^{O(\ell)}=e^{o(j)}\). Use \((j+h')/n\le2\delta\), followed again by a geometric and a factorial series. This proves (14).

## 4. Connected patterns meeting prescribed sets

Define
\[
 \log\left(\sum_{j\ge0} W_j^D\frac{z^j}{j!}\right)
     =\sum_{j\ge1} C_j^D\frac{z^j}{j!}.
\]
Use \(C_j=C_j^{\varnothing}\). We will need
\[
 |C_j^D-C_j|\le (j!)^4(1+\ell)^{4j} n^{-\lceil j/2\rceil}
 \qquad (j\ge1). \tag{16}
\]
The improvement by one power over the ordinary connected bound comes from anchoring the equalities at a prescribed label.

As in [the connected proof](../paper/expansion.tex), expand the injectivity indicator by four partitions of the rows. For each block require that its common label avoid the corresponding set. Write this condition as one minus the sum of the indicators of the individual prescribed values. Call a block using one such indicator marked. Weights and integrals factor over connected components of the row partitions, so the logarithm selects connected patterns. The difference in (16) uses exactly those with at least one marked block.

For a fixed connected pattern and choice of marks, expand each unmarked equality block in characters with the zero-sum constraint on its frequencies. On a marked block requiring the label \(a\), use the character expansion of the individual tests of equality to \(a\) in all its positions. There is no zero-sum constraint on that block. All Fourier multipliers of the row law \(\mu\) are zero or one. A surviving assignment has a nonzero row in every position and satisfies the two usual row relations. The integral in absolute value is bounded by the probability under \(\nu^{\otimes j}\) of the same equalities with every mark replaced by zero. Indeed this replaces each phase by one and admits zero rows in the Fourier sum. If there is no surviving assignment the original integral vanishes.

Fix one surviving assignment. Join rows whenever they occur with nonzero frequencies in a common block. Take its components before adding any additional vertex. A component is marked if any nonzero frequency in it belongs to a marked block. In each marked component add a vertex \(*\) joined to every row having such a frequency, representing the fixed label zero. Each resulting graph has no cut vertex. In a marked component deleting \(*\) leaves the original component connected. If removing a row \(v\) splits a component, take a part of the remainder which does not contain \(*\), choosing either part in the unmarked case. Sum the row relations on that part. Full unmarked blocks cancel, and no nonzero incidence of a marked block occurs there. The other blocks contribute the negatives of the frequencies at \(v\) from the blocks incident to the part. Their nonzero rows in any one block form a clique, so no such block can also meet another part at a nonzero row. This yields a nonempty relation on those directions at \(v\). The complementary directions with nonzero frequency also form a nonempty relation by subtraction from the row relation. Each relation needs at least three directions out of four, which is impossible.

An unmarked component of size \(b\) costs at least \((3b-2)/2\) powers of \(1/n\) by the ordering proof of the paper. For a marked component with \(b\) ordinary vertices the cost is at least \(3b/2\). For \(b=1\) at least three pinned labels prescribe a cell, costing two powers. Otherwise choose an order starting at \(*\) and ending at one of its neighbors, with each internal vertex having earlier and later neighbors. Start on a cycle containing \(*\), delete one edge at \(*\) and order its path. Such a cycle exists since the graph is connected without a cut vertex and has at least three vertices. Every remaining connected piece attaches at two or more vertices of the ordered set, so a path through it can be inserted between two attachments until the order is complete. Expose the ordinary rows in this order and its reverse with \(*\) already exposed in both. At each ordinary vertex there is at least one prescribed direction from each order and at least three distinct directions in their union. Two distinct directions determine a cell. The sum of the two costs is therefore at least three per vertex, including the endpoint adjacent to \(*\).

Finally contract each unmarked component to one vertex and all the marked components together with \(*\) to a root, including the root even if no marked component occurred. Use the original connected equality graph, joining each marked block to the root regardless of its frequencies. If there are \(b_0\) unmarked components, a spanning tree gives \(b_0\) further powers of \(1/n\). Indeed conditional on the internal nonzero equalities the unmarked components are independent, with every individual label uniform by translation, so one can peel the unmarked leaves. This gives cost at least \(3j/2\) overall, rounded up since each actual exposure cost is integral. The normalization contributes \(n^j\), the sum of absolute partition weights is at most \((j!)^4\), and the number of mark choices is at most \((1+\ell)^{4j}\). This proves (16).

### The one-row and two-row terms

Put \(a=1-\ell/n\) and let \(p_D=\nu(I_1^D)\). Pairwise independence and inclusion-exclusion give
\[
 p_D=1-4\ell/n+6\ell^2/n^2+J_D/n^2,\qquad
 C_1^D=n(p_D-a^4)=J_D/n+O((1+\ell)^4/n^2). \tag{17}
\]
Here \(|J_D|\le 4\ell^2\) because any two labels determine the cell. We also have
\[
 C_2^D=-3+(4+24\ell)/n+O((1+\ell)^4/n^2). \tag{18}
\]
To verify this, select a nonempty set of \(k\) tied columns in the two-row connected formula, with sign \((-1)^k\). For \(k\ge2\) two actual cells with these equalities coincide. The normalized signed integral before that sign is
\[
 p_D+n^{2-k}(a^{8-k}-2p_Da^{4-k})
   =p_D(1-n^{2-k}a^{4-k})+n^{2-k}a^{4-k}(a^4-p_D).
\]
For \(k=2,3,4\) these expressions are, respectively,
\(2\ell/n,\ 1-(4\ell+1)/n,\ 1-4\ell/n\), each up to \(O((1+\ell)^4/n^2)\).
For a single tied label in column \(i\), put \(b(x)=\nu(I_1^D\mid L_i=x)\) on \(x\notin D_i\). The unsigned contribution equals
\(\sum_{x\notin D_i}(b(x)-a^3)^2\).
Here \(b(x)\ge1-3\ell/n\) by the union bound, with total excess over that lower bound at most \(3\ell^2/n\) by summing the three possible pair intersections over \(x\). Thus \(\sum|b(x)-a^3|=O(\ell^2/n)\) and \(\max|b(x)-a^3|=O(\ell/n)\). The resulting contribution is \(O(\ell^3/n^2)\). Summing the signs and multiplicities yields (18).

## 5. Evaluation of the local series

For the ordinary connected coefficients, the paper gives
\[
 C_1=0,\quad C_2=-3+4/n-1/n^2,\qquad
 |C_j|\le (j!)^4 n^{-\lceil j/2-1\rceil}\quad(j\ge3).
\]
Only pairwise invertibility is used in their bound. For odd groups the [calculation of the first coefficients](../paper/corrections.tex) gives
\[
 C_3=48/n+O(n^{-2}),\qquad
 C_4=(-408+48s)/n+O(n^{-2}). \tag{19}
\]
There is just one adjustment there. For a triple intersection of crosses, in the notation \((a,0),(0,b),(c,c)\) of that calculation, the coincidences \(b=2a\) and \(b=a/2\) are distinct allowed choices exactly when \(3a\ne0\). If \(3a=0\) they both equal the forbidden value \(-a\). Thus the count for fixed intersection and directions is
\((n-1)(n-3)(n-5)+2(n-|G[3]|)\).
The change to \(H_4\) is \(48(|G[3]|-1)n^{-6}\), which adds \(48s/n\) in \(C_4\). The lower counts are unchanged.

For (7), discard terms above \(L=\lceil A\log n\rceil\) by (14) with \(A\) sufficiently large. In the power series norm \(\|f\|_* =\sum_j 2^j|[z^j]f|\), the exponential of the connected series cut at \(L\) agrees with \(\sum W_j^D z^j/j!\) through degree \(L\). By (16)–(19), its value as a power series in this norm is
\[
 g(z)\left(1+\frac{J_D z+(2+12\ell)z^2+8z^3+(-17+2s)z^4}{n}\right)
    +O_*((1+\ell)^{16}/n^2). \tag{20}
\]
For detail, the majorants \(2^j(j!)^3 n^{-\lceil j/2-1\rceil}\) for the ordinary tail starting at five have ratio at most \(4L^6/n\) two steps apart. For the marked tail starting at three, the analogous ratio is at most \(4(1+\ell)^8L^6/n=o(1)\). The first two terms of each parity estimate suffice. The norm is submultiplicative, so exponentiation preserves these errors and the square of the first-order perturbation is also covered.

At \(j\le L\) the finite population multiplier in \(b_j^D\) equals
\[
 1+\frac{3\ell j+3\binom j2}{n}
       +O((1+\ell+j)^4/n^2).
\]
This follows by expanding the logarithm, since \((1+\ell+L)^2/n=o(1)\). Polynomial weights in \(j\) at \(z=1\) are bounded by the norm \(\|\cdot\|_*\), and extending (20) beyond \(L\) costs \(O(n^{-2})\) after increasing \(A\). Using \(g'(1)=-3g(1)\) and \(g''(1)=6g(1)\), the contribution of the multiplier to the first correction is \(-9\ell+9\). Combining with (20) proves (3).

Likewise, in (9) the multiplier of \(W_j/j!\) is
\[
 \prod_{a=0}^{j-1}\frac{t-a/n}{(1-a/n)^4}
   =t^j+\frac{\binom j2}{n}(4t^j-t^{j-1})+O((1+j)^4/n^2),
\]
where the second term is zero for \(j=0,1\). This is uniform even for small \(m\), by the bound on the product with \(1/n\) replaced by a complex variable of modulus at most \(1/(8(1+j)^2)\), followed by Cauchy's estimate. The ordinary sparse bound controls the tail because \((m)_j/(n)_j\le1\). We obtain throughout the range
\[
 \mathcal L_m=g(t)\left(1+\frac{P(t)+2s t^4}{n}
                 +O(n^{-2})\right). \tag{21}
\]
Indeed the change from the multiplier is \((4t^2-t)g''(t)/(2g(t))\), added to \(2t^2+8t^3+(-17+2s)t^4\). For cyclic groups \(s\le2/n\), so the \(s\) term can be omitted at this accuracy.

## 6. Orthogonality for random missing labels

For each center continue to write \(u_i=\mathbb E_x\phi_i(x)\). Set \(d=d_B\) and let \(V_B\) be the image of \(x\mapsto B(x,\cdot)\). By differencing a quadratic phase, the squared modulus of \(\mathbb E q_B\chi\) is \(d^{-1}\) if \(\chi\in V_B\) and zero otherwise. Indeed averaging the difference leaves just the kernel of the map, on which \(q_B=1\), and its annihilator is \(V_B\). The same image occurs for \(B^{-2}\). The change of variables \((x,y)\mapsto(x+y,x-y)\) gives \(u_1u_2=\overline{u_3u_4}\). Hence
\[
 U_h=\prod_i u_i=\begin{cases}d^{-2}&\chi,\psi\in V_B,\\0&\text{otherwise}.\end{cases} \tag{22}
\]
Exactly \(d^2\) character pairs satisfy the first case. Otherwise at least three of the means vanish, since in the quotient of \(\widehat G\) by \(V_B\) any two of the four trivial character conditions imply all four.

Sample \(\ell\ge1\) independent uniform labels in each column, with replacement. Let \(\mathcal K\) denote compatibility (2) for these lists and \(\mathcal V\) distinctness in each column. By (6) and (22),
\[
 N\mathbb P(\mathcal K)=\sum_h\Omega_B U_h^\ell=\Theta_\ell(G),\qquad
 S_\ell=N\mathbb P(\mathcal K\mid\mathcal V)
     =N\mathbb P_D(D\text{ compatible}). \tag{23}
\]
The unscaled probabilities go to zero for fixed \(\ell\ge1\), since the two sum conditions determine the last labels in columns three and four once the other labels are fixed. The normalized quantity \(S_\ell\) need not have a universal limit. For example, at fixed \(\ell\ge2\) it tends to one on growing prime boards and to \(1+\sum_{k\ge1}\varphi(5^k)5^{k(2-2\ell)}>1\) along the powers of five by (23)–(26).

For every \(\ell\ge2\),
\[
 \tfrac23\sum_B d_B^{2-2\ell}\le\Theta_\ell(G)\le\sum_B d_B^{2-2\ell}. \tag{24}
\]
Only the case of a nontrivial cyclic three-component needs verification. The sum factors over primary components. With \(3^a\) the order of that component, its factor is
\[
 \sum_{k=0}^{a-1}\varphi(3^k)3^{k(2-2\ell)}
   -\tfrac12\varphi(3^a)3^{a(2-2\ell)}.
\]
Indeed the mean of \(e_3(bv)\) over \(v\) of additive order \(3^a\) is \(-1/2\). This factor is at least \(8/9\) while the unrestricted positive factor is at most \(4/3\), proving (24).

Write \(v_i=\mathbb E\phi_i^2\). A prescribed equality of two labels in the same column has probability \(1/n\) and replaces two single means there by \(v_i\) in (23). The untouched columns force the nonzero case of (22). In that case
\[
 \frac{v_i}{u_i^2}=\gamma(B^{c_i}),\qquad
 \gamma(C)=\frac{\mathbb E q_C^2}{(\mathbb E q_C)^2},
 \qquad |\gamma(B^{c_i})|=\sqrt d . \tag{25}
\]
Indeed the character in the image can be removed by a translation, contributing the same scalar to numerator and denominator. By a union bound the cost of excluding collisions before division by \(\mathbb P(\mathcal V)\) is at most
\[
 \frac{4\binom\ell2}{n}\sum_B d_B^{5/2-2\ell}
    \ll\ell^2 n^{-1/2}\Theta_\ell(G). \tag{26}
\]
For \(2\le\ell\le(1+\log n)^3\), (3), (4), (23)–(26) and \(\mathbb P(\mathcal V)=1+O(\ell^2/n)\) imply (5). For larger \(\ell\), (8), (13), the macroscopic estimate following (9), and the bound on \(N\) give \(R_m=\mathcal L_m+O(n^{-A})\) for any fixed \(A\). Likewise \(\Theta_\ell(G)=1+O(n^{-A})\) because \(d_B\ge3\) for nontrivial \(B\). This proves (5) by (21).

At \(\ell=0\), compatibility is exactly the vanishing of the obstruction described in Section 2, so (3) proves the remaining assertion for \(R_n\). At \(\ell=1\) the two linear constraints force the four missing labels to form one cell. Every such placement extends uniquely. Counting the choices of the deleted cell and orderings gives \(R_{n-1}=R_n/n^2\), completing Theorem 3.

## 7. Cyclic arithmetic and the cases of two to four missing labels

For a cyclic group, symmetric bicharacters are parametrized by \(q_B(x)=e_n(vx^2)\). Here \(d=n/\gcd(n,v)\), so the parameter of conductor \(d\) has the form \(v=(n/d)b\) with \(b\) a unit modulo \(d\). Its weight is one if \(3\nmid n\), and \(e_3(v)\) otherwise. The mean of these weights at fixed \(d\) is \(w_d\), giving Theorem 1's formula for \(\Theta_\ell\).

To evaluate (25) let \(G_d(b)=d^{-1}\sum_x e_d(bx^2)\) for unit \(b\). Then
\[
 G_d(b)=\chi_d(b)G_d(1),\qquad G_d(1)^2=\chi_d(-1)/d .
\]
For a prime this first identity follows by counting the square roots of each residue. For prime powers \(p^k\) with \(k\ge2\), summing over lifts \(x=y+p^{k-1}z\) gives \(G_{p^k}(b)=p^{-1}G_{p^{k-2}}(b)\). The Chinese remainder theorem multiplies the local sums, twisting their arguments by units independent of \(b\). This proves the first identity, including \(G_1=1\). The second follows by conjugation and \(|G_d(1)|^2=1/d\). Thus the ratio in (25), for a slot of type \(c_i\), is
\[
 \gamma_i(b)=\frac{G_d(2c_i b)}{G_d(c_i b)^2}
       =\frac{\chi_d(2)\chi_d(c_i b)}{G_d(1)}. \tag{27}
\]
At fixed conductor the mean of \(\Omega_B\gamma_i(b)\) is precisely \(z_d\), for each of the four slots. For a square \(d\), the prime power recurrence gives \(G_d(1)=1/\sqrt d\). If any prime above three occurs to odd valuation the mean vanishes on averaging that component's units. In the remaining nonsquare case \(d=3a^2\), one has \(G_d(1)=\mathrm i/\sqrt d\) by \(G_3(1)=\mathrm i/\sqrt3\), the recurrence and the square twist from the other components. Then \(\chi_d(c_i)=1\), giving \(\gamma_i(b)=\mathrm i\sqrt d\,\chi_3(b)\). Its weighted mean vanishes unless \(3\nmid n/d\), when the mean of \(\chi_3(b)e_3((n/d)b)\) is \(\mathrm i\sqrt3\,\chi_3(n/d)/2\). These calculations also cover orders divisible by nine.

In particular for any prescribed collision in one column,
\[
 N\mathbb P(\mathcal K,\ \text{that collision})=\Lambda_\ell/n. \tag{28}
\]
We record several useful estimates. For \(\ell\ge3\), the defining divisor sums give
\[
 |\Theta_\ell-1|+|\Lambda_\ell-1|\ll 3^{-2\ell}.
 \tag{29}
\]
Indeed \(|z_d|\ll\sqrt d\), and after extracting \(3^{-2(\ell-3)}\) from \(d>1\) the remaining majorant is summable. At \(\ell=2\) one has \(0\le\Lambda_2\ll\Theta_2\). Nonnegativity follows from (28). For the bound, a square \(d=a^2\) gives a summand of absolute value at most \(\varphi(a)/a^2\), and a term with \(d=3a^2\) has absolute value at most a constant times the same quantity, by \(\varphi(3a^2)\le3a\varphi(a)\). Sum over \(a\mid n\) and apply (24). In particular \(\Theta_\ell\ge 2/3\) for every \(\ell\ge2\).

For fixed \(\ell=3,4\), two distinct collision constraints contribute \(O(n^{-2})\) after multiplication by \(N\) and restriction to \(\mathcal K\). Indeed the two equalities cost \(n^{-2}\) and collapse two pairs or a triple. Two untouched slots force all characters into the image, and the changed product of means has modulus at most \(\sqrt3\,d^{1-2\ell}\). A triple mean costs at most \(\sqrt{3/d}\) by differencing the phase with multiplier three. After summing the \(d^2\) character choices and conductors, the bound uses \(\sum_{d\mid n}\varphi(d)d^{3-2\ell}=O(1)\). Applying the first two inclusion-exclusion bounds and dividing by \(\mathbb P(\mathcal V)\) gives
\[
 S_\ell=\Theta_\ell+\frac{4\binom\ell2}{n}(\Theta_\ell-\Lambda_\ell)
                 +O(n^{-2}) \qquad (\ell=3,4). \tag{30}
\]

We next control \(J_D\). For one specified choice of positions from three distinct columns let \(\mathcal T\) be the event that their labels occur together at a cell. Its probability under the independent labels is \(1/n\). Conditional on that event the cell is uniform and the three phase factors at these positions multiply to the inverse phase at the remaining column \(k\). Thus
\[
 N\mathbb P(\mathcal K,\mathcal T)
    =\frac1n\sum_h\Omega_B U_h^{\ell-1}|u_k|^2
    =\frac1n\sum_{d\mid n}w_d\varphi(d)d^{3-2\ell}. \tag{31}
\]
For \(\ell=3,4\) this is \(O(n^{-1})\). On \(\mathcal V\) the four counts \(A_J\), \(|J|=3\), enumerate these incidences exactly. By (24), (30) and (31),
\[
 N\mathbb E_D[\mathbf1_{\rm compatible}|J_D|]=O(n^{-1}) .
\]
Combining with (3), (4) and (30) proves (1) at \(\ell=3,4\), since for any fixed \(\ell\)
\[
 g(t)(1+P(t)/n)=g(1)(1+(2+3\ell)/n+O_\ell(n^{-2})). \tag{32}
\]

### Two missing labels

At \(\ell=2\) the corresponding divisor sum in (31) may be unbounded. Put
\[
 D_* =\sum_{d\mid n} w_d\frac{\varphi(d)}d,\qquad
 B_* =\sum_{d\mid n} w_d\frac{\varphi(d)}d
                      (2\chi_d(-1)+4\chi_d(2)).
\]
There are four possible collisions, one in each column. Use full inclusion-exclusion on these four events. At degree \(k\) in the collisions the signed contribution to \(N\mathbb P(\mathcal K,\mathcal V)\) is
\[
 (-1/n)^k\sum_B \Omega_B d_B^{-2}
       \sum_{\substack{I\subseteq[4]\\ |I|=k}}\prod_{i\in I}\gamma_i(b).
\]
In fact \(\mathbb E\phi_i^2\) is nonzero precisely when \(\mathbb E\phi_i\) is, since two is invertible. At \(k=1\) the term is \(-4\Lambda_2/n\). At \(k=2\), (27) gives \(\gamma_i^2=d\chi_d(-1)\) and the product of the two different types is \(d\chi_d(2)\), hence this term is \(B_*/n^2\). At \(k=3,4\) the absolute contribution is at most
\(\binom4k n^{-k}\sum_{d\mid n}\varphi(d)d^{k/2-2}\le\binom4k n^{1-k}\).
Dividing by \(\mathbb P(\mathcal V)=(1-1/n)^4\) and using \(\Lambda_2\ll\Theta_2\), \(|B_*|\le6n\), gives
\[
 S_2=\Theta_2+4(\Theta_2-\Lambda_2)/n+B_*/n^2
       +O(\Theta_2/n^2). \tag{33}
\]

There are \(4\cdot2^3=32\) choices of triples in (31), each contributing \(D_*/n\). Restricting any one of them to \(\mathcal V\) loses at most \(4\Lambda_2/n\) by (28). Each of the \(2^4\) possible four-column incidences contributes at most \(1/n\), since before requiring distinctness its weighted probability is \(n^{-2}\sum_h\Omega_B U_h=n^{-2}\sum_B\Omega_B\). As \(|D_*|\le n\), division by \(\mathbb P(\mathcal V)\) now gives
\[
 N\mathbb E_D[\mathbf1_{\rm compatible}J_D]
       =-32D_*/n+O(\Theta_2/n). \tag{34}
\]
Together (3), (4), (32)–(34) prove (1) at \(\ell=2\), since \(E(n)=B_*-32D_*\). Its magnitude is at most \(38\tau(n)\), where \(\tau(n)\) counts divisors. For completeness \(\tau(n)\ll_\epsilon n^\epsilon\) follows by \(k+1\le2^k\le p^{\epsilon k}\) at all sufficiently large primes and a finite constant per smaller prime.

## 8. Uniformity for five or more missing labels

For \(\ell\ge\lambda n\), (21), the macroscopic localization and (29) already prove (1). Consider \(5\le\ell\le\lambda n\) in (8). We give the uniform estimates needed to avoid any logarithmic loss in (1).

Fix a center and use the extra supports of Section 3. With no selected extra label the contribution is \(U_h^\ell\mathcal L_m\). With exactly one selected extra label the integral is zero. To see this, average the ordinary labels first. Their law and every projection are invariant under simultaneous translation of all labels by a fixed board point, with that point's respective label added in each column. Thus the resulting function of the selected extra label is constant, and its mean is zero by centering. With two selected labels in different columns the same argument gives zero, since any two labels can be translated independently.

For two selected labels in the same column \(i\), with the other means suppressed, the result is
\[
 \frac{u_i^2-v_i}{n}\mathcal L_m+O(n^{-2}) . \tag{35}
\]
We include the approximation details. The patterns with \(r\ge1\) in (11) contribute \(O(n^{-2})\) by the strengthened bound after (12). In the ordinary sum their total is \(O(n^{-1})\), by extracting one power from (11) at \(h'=0, r\ge1\). Thus it suffices to prove (35) when every ordinary position belongs to an isolated pair with all its active labels repeated inside that pair.

In the affected column with \(b\) such active pairs the original projection is \(Q=(-1)^b\mathsf U((2z-1)^b)\), where \(\mathsf U(z^j)=n^j/(n)_j\) as in the fiber formula. Let \(x,y\) be the two selected independent uniform extra labels. If both are fresh and distinct, the new projection is
\[
 (-1)^b\mathsf U((2z-1)^b(z-1)^2)
       =Q/n+O(C^{j+2}(j+2)^2/n^2).
\]
Indeed \(\mathsf U(z-1)=0\), \(\mathsf U((z-1)^2)=1/(n-1)\), and for powers \(k\ge3\) through \(j+2\) the bound from the paper is \(6^k((j+2)/n)^{\lceil k/2\rceil}\). Expand around \(z=1\), also using \(Q=(-1)^b+O(C^{j+2}(j+2)/n)\). If \(x=y\) is fresh the new projection is \(-Q+O(C^{j+2}(j+2)/n)\). If exactly one is old, there is a singleton, giving \(O(C^{j+2}(j+2)/n)\) by (10), on an event of probability \(O((j+2)/n)\). If both are old the probability is \(O((j+2)^2/n^2)\). Thus the new projection averaged against \(\phi_i(x)\phi_i(y)\) equals \(Q(u_i^2-v_i)/n\) up to \(O(C^{j+2}(j+2)^2/n^2)\). The other projections are bounded by \(C^{j+2}\). The number of position choices times the probabilities of the required ordinary pairs, summed over supports, is at most \(C^j/(j/2)!\) for even \(j\), and zero for odd \(j\). This proves (35) after summation.

We check that all the errors in using these formulas are summable over the centers. The constant center has exactly zero contribution with any selected extra labels, by centering. For \(h'\ge9\), (13) with \(H=9\) gives \(O(n^{-5})\) per nonconstant center, which suffices since \(N=n^3\). With \(1\le h'\le8\), the unselected means force the nonzero case of (22), since otherwise at least \(3\ell\) selected extra labels would be needed. For \(d>1\), their product has modulus \(d^{-2\ell+h'/2}\). The sum over the possible centers and extra supports is bounded by
\[
 \binom{4\ell}{h'}\sum_{\substack{d\mid n\\d>1}}
          \varphi(d)d^{2-2\ell+h'/2}=O(1)\qquad(\ell\ge5,\ h'\le8).
\]
Indeed at \(\ell=5,h'=8\) the summand is at most \(d^{-3}\), with exponential decay in further \(\ell\) absorbing the binomial. Therefore (12) with \(H=3\) bounds the terms for \(3\le h'\le8\) by \(O(n^{-2})\) in total, and the same holds for the error in (35).

It remains to sum the two main terms. Equations (22), (25) and (27) give
\[
 R_m=\mathcal L_m\left(\Theta_\ell+
            \frac{4\binom\ell2}{n}(\Theta_\ell-\Lambda_\ell)\right)
        +O(n^{-2}).
\]
Applying (21) and (29) proves (1) uniformly. This finishes the cyclic theorem.

## 9. Computing through any fixed order

Here is one consequence of the bounds above that does not require more arithmetic classification. For compatible prescribed sets with \(\ell\le n^{1/200}\), fix \(q\ge0\), write \(D_z=z\,d/dz\) and let
\[
 V_{\ell,a}(j)=[u^a]\prod_{b=0}^{j-1}(1-(\ell+b)u)^{-3}.
\]
This is a polynomial in \(j\) of degree at most \(2a\), by expanding the logarithm. Then
\[
 \frac{R(D)}{N}=
 \left.\sum_{a=0}^q n^{-a} V_{\ell,a}(D_z)
       \exp\left(\sum_{j=1}^{2q+2} C_j^D \frac{z^j}{j!}\right)\right|_{z=1}
       +O_q\left(\frac{(1+\ell)^{8(q+1)}}{n^{q+1}}\right). \tag{36}
\]
Indeed take \(L=\lceil A_q\log n\rceil\) and apply (14). With the same norm as in Section 5 the omitted ordinary connected terms through \(L\) cost \(O_q(n^{-q-1})\). By (16) the omitted marked terms cost at most \(O_q((1+\ell)^{8q+16}n^{-q-2})\), using the first two tail indices and the two-step ratio bound. This fits in the stated error since \((1+\ell)^8=O(n)\). The retained exponent has bounded norm. For \(j\le L\) the Taylor remainder of the finite population product is \(O_q((1+\ell+j)^{2q+2}n^{-q-1})\) by Cauchy's estimate on radius \(1/(8(1+\ell+j)^2)\). Polynomial weights are summable against the series norm, and extending the result beyond \(L\) costs less than the stated error for sufficiently large \(A_q\). These statements prove (36). All its inputs can be computed by summing over at most \(2q+2\) ordinary positions in the definition of \(W_j^D\).

For \(\ell\le(1+\log n)^3\), average (36) over compatible \(D\) by (4) using the zero value for incompatible sets. Taking one extra order absorbs the polylogarithmic factor and yields relative error \(O_q(n^{-q-1})\) whenever the count is nonzero, by the uniform lower bound in (3) on compatible sets.

Above this threshold, Section 6 gives \(R_m=\mathcal L_m+O_A(n^{-A})\) for every fixed \(A\). Define
\[
 f(z)=\exp\left(\sum_{j=2}^{2q+2}C_j z^j/j!\right).
\]
The expansion of (9) to the same accuracy is
\[
 R_m=\sum_{a=0}^q n^{-a}
   \sum_{j\ge0} [z^j]f(z)\ [u^a]\prod_{b=0}^{j-1}\frac{t-bu}{(1-bu)^4}
          +O_q(n^{-q-1}). \tag{37}
\]
The proof uses the Taylor bound in Section 5 to order \(q\) and the ordinary connected and sparse bounds just invoked. The inner series is a finite derivative expression at \(t\). Expanding the numerator and denominator separately, its weights are sums over \(0\le k\le a\) of \(t^{j-k}\) times polynomials in \(j\) vanishing for \(0\le j<k\), because choosing \(k\) terms from the numerator gives an elementary symmetric sum. Express each polynomial in falling factorials \((j)_b\) with \(b\ge k\), obtaining multiples of \(t^{b-k}f^{(b)}(t)\). This works also at \(t=0\). On cyclic groups one may lower the threshold to \(C_q\log n\) for a sufficiently large constant depending on \(q\), by (13) and \(N=n^3\).

The estimates (36)–(37) provide uniform approximations through arbitrary fixed orders. For the near-complete range the averaging step may still involve many missing sets. The explicit arithmetic profile (1) eliminates that step through the first correction on cyclic boards.

## 10. Completion with up to a constant times \(n^{2/3}\) missing lines

For a larger prescribed set a density adjustment and a sum of squares give a uniform completion theorem. Write \(b=\ell/n\), \(a_0=1-b\), and \(p_D=\nu(I_1^D)\) as in (17). For a cell \(z\) put
\[
 F_i^*(z)=\mathbf1_{L_i(z)\notin D_i}
       \left(\sum_{k\ne i}\mathbf1_{L_k(z)\in D_k}-1\right)_+,
 \qquad
 \rho_i(y)=\mathbb E_{z:L_i(z)=y}F_i^*(z),\qquad
 \Gamma=\sum_{i,y}\rho_i(y)^2.
\]
On an allowed line \(y\) the fraction of cells avoiding all the forbidden labels is exactly \(1-3b+\rho_i(y)\). This follows by subtracting the three separate forbidden fractions and adding the repeated subtractions. In particular \(0\le\rho_i(y)\le3b\) and \(\sum_y\rho_i(y)\le3nb^2\), using pairwise independence to bound \(F_i^*\) by the number of forbidden pairs among the other three labels. Hence \(\Gamma\le36nb^3\).

**Theorem 4.** Fix \(A>0\). Uniformly for odd abelian groups and compatible prescribed sets with \(0\le\ell\le A n^{2/3}\),
\[
 \boxed{\displaystyle
 R(D)=N \exp\left(-\frac32-\frac{\Gamma}{2}\right)
          \left(\frac{p_D}{a_0^4}\right)^m
       \left(1+O_A\left(\frac{1+\ell}{n}\right)\right).} \tag{38}
\]
In particular the extension statement of Theorem 2 holds throughout this larger range. For \(\ell\le A\sqrt n\) this simplifies to
\[
 R(D)=N\exp(-3/2+J_D/n)\left(1+O_A((1+\ell)/n)\right)
\]
by (17) and \(\Gamma\le36nb^3\). The sharper coefficient in (3) remains useful for bounded \(\ell\).

### Direct projections on the complement

The localization in (7) still applies since \((n/\ell)^{2\ell}=\exp(o(n))\) uniformly here. We now center the normalized indicator of permutations of each complement on its own \(m\) positions, using uniform labels on \(G\). For an active support \(U\) in one column, call a label pinned if it belongs to that column's \(D_i\). Let \(\pi^+\) consist of the fibers on the unpinned positions. The centered projection equals
\[
 (-1)^{|U|-|\pi^+|}\mathsf V\left(\prod_{B\in\pi^+}(|B|z-1)\right),
 \qquad \mathsf V(z^k)=\frac{n^k}{(m)_k}. \tag{39}
\]
Indeed the conditional expectation on \(k\) coordinates is \(n^k/(m)_k\) times the distinctness and avoidance test. Its alternating sum over subsets of \(U\) can choose at most one index per allowed fiber and no pinned index. This proves (39) even when several pins coincide.

In the sum for \(b_j^D\) the ordinary active sets still have size three or four per row. As in Section 3 the integrals are now over independent uniform cells. A row with *all* its active labels pinned contributes just its sign from (39). Summing the active set and its cell gives
\[
 K=J_D/n^2,\qquad |K|\le4b^2.
\]
Let \(T_j\) denote the integral summed over the supports on \(j\) specified rows with at least one unpinned active label in every row. The signs and fibers in (39) give the exact identity
\[
 b_j^D=\binom mj\sum_{k=0}^j\binom jk K^{j-k}T_k. \tag{40}
\]
Here \(T_0=1\). Extracting this binomial factor before estimating absolute values is important, since \(m|K|\) may grow as \(n^{1/3}\).

For a second quantity put
\[
 f_i(z)=a_0^{-1}\mathbf1_{L_i(z)\notin D_i}-1,\qquad
 Q=\mathbb E_z\sum_{\substack{J\subseteq[4],\ |J|\ge3\\
                   \exists i\in J:\ L_i(z)\notin D_i}}\prod_{i\in J} f_i(z)
     =\frac{p_D}{a_0^4}-1-K. \tag{41}
\]
Indeed the terms of sizes one and two have mean zero by pairwise independence, and the all-pinned terms give \(K\). In particular \(Q=O(b^3)\) by (17).

We prove the following estimates. Constants may depend on \(A\). For any fixed \(L_0>0\) take \(\delta>0\) sufficiently small. Uniformly for \(0\le j\le J_*\),
\[
 \begin{split}
 \binom mj |T_j|&\ll_{A,L_0}e^{-L_0 j},\\
 \binom mj T_j
 &= (m)_j\sum_{2u+v=j}
       \frac{[-(3+\Gamma)/n^2]^u Q^v}{2^u u!\,v!}
       +O_{A,L_0}\left(e^{-L_0 j}\frac{1+\ell}{n}\right).
 \end{split} \tag{42}
\]

### Bounds for the projection

Suppose \(1\le j\le J_*\), write \(x=j/n\), \(T=b+\sqrt x\), and let \(\theta=b/(1-b)\). We have \(T\le C_A x^{1/3}\) and
\[
 n T^3\le C_A(1+j\sqrt\delta).
\]
With \(h_k=\mathsf V((z-1)^k)\), the monomial identity
\(m\mathsf V((z-1)f)=\ell\mathsf V(f)+\mathsf V(z^2 f')\) gives
\[
 h_0=1,\qquad h_1=\theta,\qquad
 (m-k)h_{k+1}=(\ell+2k)h_k+k h_{k-1}\qquad(1\le k<j).
\]
Thus
\[
 0\le h_k\le C^k\sum_{d+2e=k}(b+x)^d x^e\le C_1^k T^k
 \qquad (k\le j). \tag{43}
\]
The first bound follows by induction since the recurrence coefficients are at most constant multiples of \(b+x\) and \(x\).

If there are \(s_0\) singleton unpinned fibers, expand the factors in (39) around \(z=1\). The absolute value is at most \(C^j T^{s_0}\). More precisely, one may use a sum of at most \(C^j\) terms, each bounded by
\(C^j (b+x)^d x^e\) with \(d+2e\ge s_0\), using (43). This allows assigning one factor from the \(d\) copies of \(b+x\) and \(2e\) copies of \(\sqrt x\) to each singleton. The remaining factors cost at most one. The number of \(\sqrt x\) factors before discarding any is even, a fact used below.

If all unpinned fibers have sizes one or two, write \(s_0\) for the number of singles and \(u_0\) for the number of pairs in this column. We also need
\[
 \begin{split}
 &\left|\mathsf V((2z-1)^{u_0}(z-1)^{s_0})-\theta^{s_0}\right|\\
 &\hspace{4mm}\le C^j\left[(b+x)T^{s_0}
 +\mathbf1_{s_0\ge1} xT^{s_0-1}
 +\mathbf1_{s_0\ge2} xT^{s_0-2}\right]. \tag{44}
 \end{split}
\]
For \(s_0\ge2\), subtracting \(\theta h_k\) from the recurrence for \(h_{k+1}\) and using (43) gives \(|h_{s_0}-\theta^{s_0}|\le C^j x T^{s_0-2}\) by telescoping. The difference vanishes at smaller \(s_0\). For \(s_0\ge1\), the other terms from expanding \((2z-1)^{u_0}\) cost \(C^j T^{s_0+1}\), bounded by a constant times \(C^j(b T^{s_0}+xT^{s_0-1})\). At \(s_0=0\) use \(h_1=\theta\) and \(T^2\le2(b^2+x)\). This proves (44).

### Classifying the ordinary rows

Join rows if they share an unpinned active label in its column. Remove the following components.

* Remove isolated rows. Write \(v\) for their number.
* Remove isolated pairs with no pins at either row and with every active label repeated at its partner.
* Also remove isolated pairs in which each row has just one unpinned active label, this common label is shared, and both rows have at least two pins.

Write \(u\) for the total number of removed pairs and \(r=j-2u-v\). Every remaining vertex has at least one repeated unpinned label. The two different kinds of pairs each cost \(O_A(n^{-2})\) in probability for fixed supports and pin patterns. The first type specifies equal cells. For the second type, given a choice of shared column \(i\), both cells have at least two other labels pinned. Their probability of sharing the allowed label is bounded by \(n^{-2}\sum_y\rho_i(y)^2\), since \(F_i^*\ge1\) on each of those cells.

At an isolated row with \(p\) pinned active labels and \(q\ge1\) unpinned active labels, the probability of the pins is at most \(b^{\min(2,p)}\). Its singleton factors from (43) give a further \(C^j T^q\), with a single overall exponential constant for all rows. Since \(\min(2,p)+q\ge3\), the cost per such row including its position choice is at most a constant times \(nT^3\).

For a residual vertex let \(p\) count its pins, \(t'\ge1\) its repeated unpinned active labels and \(s'\) its singleton unpinned labels. In a uniformly random order of the residual vertices let \(R\) count its unpinned active labels seen earlier, and put
\[
 c(R)=\min(2,R)+\tfrac13\min(p,(2-R)_+),\qquad
 Z=\sum_{\rm residual}\big(c(R)+s'/3\big).
\]
For any specified earlier-label flags the probability cost at that vertex is bounded by
\[
 x^{\min(2,R)} b^{\min(p,(2-R)_+)}.
\]
This uses up to two old labels first and then any remaining capacity for pins, since two directions determine the cell. Each singleton factor in (43) is bounded by \(C_A x^{1/3}\).

We claim \(\mathbb E Z\ge r+r/54\). The following verification lists the cases for the deficit \(\mathbb E c(R)+s'/3-1\).

* If \(p=0\), then for \(t'=1,2\) the deficit is at least \(t'/2+(3-t')/3-1\ge1/6\). For \(t'\ge3\) with at least two neighbors, the three-witness argument in Section 3 gives deficit at least \(1/6\). For a single neighbor and \(t'\ge3\), the deficit is \(s'/3\).
* If \(p=1\), then \(c(0)=1/3,c(1)=4/3,c(2)=2\), with the cost capped at two. For \(t'=1\), one has \(s'\ge1\) and the deficit is at least \(1/6\). With two or more repeated labels, use two witnesses. The expected cost is at least \((1/3+2)/2=7/6\) if they coincide, and at least \((1/3+4/3+2)/3\) otherwise.
* If \(p\ge2\), then \(c(R)=2/3+(2/3)\min(2,R)\). With \(t'\ge2\) the deficit is at least \(1/3\). With \(t'=1\) and two or more neighbors it is at least \(1/9\), because the active fiber has size at least three. For \(t'=1\) with a single neighbor the deficit is \(s'/3\).

Thus a zero deficit can occur only for two kinds of leaves, the all-unpinned leaves with every active label repeated, or the leaves with at least two pins and exactly one unpinned active label. Adjacent zero-deficit leaves would have been removed as a pair, since the two kinds cannot be adjacent to one another. At most one leaf of the first kind attaches to a given neighbor, by the overlap of any two sets of three columns. At most four of the second kind attach there, one per column. Consequently at least \(r/6\) vertices contribute \(1/9\) or more, proving the claim.

For \(r>0\), at least a constant times \(1/r\) of all orders have \(Z\ge r+r/54\). Indeed \(Z\) lies in \(\tfrac13\mathbb Z\), the next smaller lattice point is below the threshold by at least \(1/54\), and \(Z\le4r\). Average the exposure bounds over these orders as in Section 3. Specifying supports, pins, singleton flags and old-label flags costs at most \(C^j\) choices. Choosing all positions and their decomposition costs at most \(n^j/(2^u u!v!r!)\). Using \(j^r/r!\le e^j\) gives the common bound, at fixed \(u,v,r\),
\[
 \frac{C_A^j}{u!}\frac{(nT^3)^v}{v!}\,x^{r/54}, \tag{45}
\]
including \(r=0\). A sufficiently small \(\delta\) gives an arbitrary fixed exponential decay in \(j\) after summing. Indeed
\[
 \frac{(1+j\sqrt\delta)^v}{v!}
   \le e^j\sum_{f+k=v}\frac{(\sqrt\delta)^k}{f!}.
\]
Thus one can sum factorial series in \(u,f\) and geometric series in \(r,k\) even after inserting \(e^{L_0j}\). This proves the first line of (42).

### The residual error

For \(r>0\), the bound just proved already gains \(O_A(n^{-1/3})\) after summation, because \(Z-r\) is a positive multiple of \(1/3\). We detail the stronger \(O_A((1+\ell)/n)\) bound in (42). Take one of the monomial bounds from (43) and a good order. Up to the factor in (45) coming from the isolated vertices and pairs, the estimate uses \(x^{Z-r}\). If a pin in the residual exposure is paid for by \(b\), or a residual singleton has factor \(b+x\), extract \(b+x\) in place of the corresponding \(x^{1/3}\). The remaining exponent is nonnegative and at least \(r/54-1/3\).

Otherwise the residual singleton factors are all \(\sqrt x\), and no pin is needed for the exposure bound. If there are \(s_R\) such singletons the actual exponent is
\(Z-r+s_R/6\), a positive half-integer or integer. At exponent at least one, extract \(x\). At exponent \(1/2\) we must have \(s_R=1\), since \(Z-r\ge1/3\). Among the other factors in (43) there is another \(\sqrt x\) by parity. If unused it gives the desired power \(x\). If assigned to an isolated vertex, that vertex now contributes at most \(n\sqrt x T^2\) in place of \(nT^3\). Including the residual \(\sqrt x\) gives \(j T^2\le2j(b^2+x)\).

All these bounds are summable with an exponential weight as in (45). They have at worst a polynomial in \(j\), a reduction by one in \(v\) or a reduction by one in the small exponent \(r/54\), always keeping that exponent nonnegative. Since \(b+x\le j(1+\ell)/n\) for \(j\ge1\), this proves the desired residual bound.

### Evaluation of the isolated vertices and pairs

There are now no residual rows. Use (44) to replace the unsigned factors in (39) by \(\theta^{s_0}\), retaining their signs. This costs \(O_{A,L_0}(e^{-L_0 j}(1+\ell)/n)\) after including the position choices. To check this, telescope one column at a time. The first term of (44) gives a factor \(b+x\) in (45). The second and third pay \(x\) while removing respectively one or two singleton factors \(T\). Such singletons are in isolated rows and two in the same column are in different rows. The affected contributions are thus bounded, respectively, by
\[
 x n T^2=j T^2,\qquad
 x n^2 T^4=j n T^4\ll_A j(b+j x).
\]
The last inequality uses \(nb^4\le A^3 b\) and \(nx^2=jx\). There are only polynomially many choices of affected rows and the remaining terms sum as in (45).

After the replacement, an isolated vertex contributes the product of its \(f_i\) on the active columns, since every pin contributes \(-1\) and every unpinned singleton \(\theta\). If we ignore coincidences of unpinned labels across distinct components, its integral summed over supports is \(Q\) by (41). For a pair of the first kind all pinned labels are excluded from its active columns, and the two cells coincide. Up to \(O(b/n^2)\) its contribution is
\(n^{-2}\sum_{|J|\ge3}(-1)^{|J|}=-3/n^2\).
For a pair of the second kind, fix the common unpinned column \(i\). Each row sums the signs of the choices of two or more pinned active labels among its other columns. This gives exactly \(F_i^*\), since two available pins give one and three available pins give \(3-1=2\). The common unpinned pair has sign minus. Summing over its common label gives a contribution \(-n^{-2}\sum_y\rho_i(y)^2\), hence \(-\Gamma/n^2\) from all such pairs.

For completeness, discarding restrictions against further unpinned coincidences costs at most the error in (42). Expose the components in any fixed order. In a first-kind pair each prior label in any active column costs at most \(1/n\) conditional on the cells coinciding, so its total additional loss after position choices is \(O(j/n)\). In a second-kind pair a forbidden previous value of its common label costs at most \(\rho_i(y)^2\le9b^2\) after position choices, giving \(O(jb^2)\). The same estimate up to an absolute constant holds when summing absolute signs, since the number of choices of two or three pins is at most twice \(F_i^*\). In an isolated row with \(p\) pins and \(q\) unpinned active labels, an old unpinned label costs at most \(j/n\) and one pin can still be charged if \(p>0\). The weighted loss after position choices is \(O(jb^{\min(1,p)+q})=O(jb^2)\), since \(q\ge1\), \(p+q\ge3\) and \(\theta=O(b)\). Apply a union bound over components with the other factors bounded as in (45). This proves the error assertion. Counting the components by \((m)_j/(2^u u!v!)\) now gives the second line of (42).

### Summing the pure pin contribution

Insert (40) in (7) and extend the binomial sum on the all-pinned rows to its full range. The absolute cost of the added terms is at most
\[
 2^{-J_*}(1+2|K|)^m
       \sum_{k\le J_*}2^k\binom mk |T_k|=e^{-\Omega(n)}
\]
by (42) and \(m|K|=O_A(n^{1/3})\). Therefore
\[
 \frac{R(D)}N=(1+K)^m
   \sum_{j\le J_*}\binom mj T_j(1+K)^{-j}+O_A(e^{-cn}).
\]
Use (42), and replace \((m)_j\) in the main terms by \(m^j\). The relative change against the absolute majorant is at most \(\binom j2/m\) by the union bound for repeated draws. Since \(\Gamma=O_A(1)\), \(m|Q|=O_A(1)\) and \((1+K)^{-1}=1+O(b^2)\), both factorial series can be extended to infinity at exponentially small cost. The expression in the last sum becomes
\[
 \exp\left(-\frac{(3+\Gamma)m^2}{2n^2(1+K)^2}
                  +\frac{mQ}{1+K}\right)
       +O_A((1+\ell)/n).
\]
The exponential is bounded above and below by positive constants depending only on \(A\). In its first summand in the exponent replace \(m^2/(n^2(1+K)^2)\) by one, at cost \(O_A(b)\). In the second summand replace \(Q/(1+K)\) by \(\log(1+Q/(1+K))\), at cost \(O_A(nQ^2)=O_A(n^{-1})\) in the exponent. By (41), after multiplying back by \((1+K)^m\), the resulting density factor is exactly \((p_D/a_0^4)^m\). The exponentially small absolute error is negligible in relative terms since \((1+K)^m\ge\exp(-O_A(n^{1/3}))\). This proves (38).

## Checks

[The small exact checks](../experiments/holes.py) enumerate the congruence for pairs of missing labels by writing each ordered pair as \(c_i\pm u_i\). The center conditions fix \(c_3,c_4\), and the remaining congruence is
\[
 u_3^2+u_4^2-2u_1^2-2u_2^2=-\sum_{x\in G}x^2\pmod n.
\]
The script compares the total count, one collision, a sum of double collisions and a specified triple incidence with \(\Theta_2,\Lambda_2,B_*,D_*\), respectively. It also checks the one- and two-row connected formulas with prescribed sets, the four-cell probability including its three-torsion correction, and the contribution of isolated pairs to \(\Gamma\) in (38). The proofs do not use numerical inputs.
