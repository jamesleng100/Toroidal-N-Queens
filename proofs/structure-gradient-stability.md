# Two uniform lemmas for the four-direction tensor

Let \(n\ge 5\), \((n,6)=1\), \(G=\mathbb Z/n\mathbb Z\). Use counting measure for \(\ell^p(G)\), probability measure for \(L^p(G)\), and write \(e_n(x)=\exp(2\pi i x/n)\). Set
\[
 (L_1,L_2,L_3,L_4)=(a,b,a+b,a-b),\qquad
 X(z)=\sum_{(a,b)\in G^2}\prod_{j=1}^4 z_j(L_j(a,b)).
\]
Thus \(X(z)=\mathbb E_{a,b}\prod_j A_j(L_j)\) for \(A_j=\sqrt n\,z_j\). Every pair of the four linear forms is invertible, since each determinant is \(\pm1\) or \(\pm2\). Cauchy–Schwarz separating any two from the other two proves
\[
 |X(z)|\le \prod_j\|z_j\|_{\ell^2}.
\]
Write \(D_i\) for the algebraic trilinear derivative with respect to the input \(z_i\), with components
\[
 D_i(z)(t)=\sum_{u\in G^2:L_i(u)=t} \prod_{j\ne i}z_j(L_j(u)).
\]
In particular \(\|D_i(z)\|_{\ell^2}\le\prod_{j\ne i}\|z_j\|_{\ell^2}\).

## S1. A quantitative small net for all trilinear derivatives

For any \(0<\varepsilon\le 1\), the image under \(D_i\) of three complex \(\ell^2\) unit balls has an \(\varepsilon\)-net in \(\ell^2\) of cardinality at most
\[
 \exp\big(C n^{3/4}\varepsilon^{-1/2}\log(2n/\varepsilon)\big)
\]
for an absolute constant \(C\). A joint net for all four derivatives satisfies the same bound with another absolute constant. For bounded radii the estimate rescales by trilinearity.

**Proof.** Put \(K=n^{1/8}\varepsilon^{1/4}\), \(q=K^{-2}=n^{-1/4}\varepsilon^{-1/2}\). If \(q\) exceeds a sufficiently small positive absolute constant, use the elementary \((1+2/\varepsilon)^{2n}\) volume bound for a net of the output unit ball. Otherwise split each input into the part of modulus at most \(K/\sqrt n\) and the part of larger modulus. Trilinearity gives eight terms. The term with three larger parts takes its inputs from the unit ball restricted to supports of size at most \(qn\).

For each other term, write the inputs as \(w_j\). At least one has \(\|w_j\|_{\ell^\infty}\le K/\sqrt n\). Thin each input to an independent random support with coordinate retention probability \(\rho=Bq\le1\), for a large absolute \(B\), and write \(w'_j=\rho^{-1}w_j 1_{S_j}\). For fixed \(t\), any two distinct summands in \(D_i(w')(t)\) use disjoint Bernoulli variables, since any \((L_i,L_j)\) is invertible. Their expectations are the original summands, and summing their variances gives
\[
 \mathbb E\|D_i(w')-D_i(w)\|_{\ell^2}^2
 =(\rho^{-3}-1)\sum_{u\in G^2}\prod_{j\ne i}|w_j(L_j(u))|^2
 \le \frac{K^2}{n\rho^3}=\frac{\varepsilon^2}{B^3}.
\]
The inequality uses the bounded input and invertibility of the other pair. Choose \(B\) sufficiently large. By Markov's inequality some choice has error at most \(\varepsilon/16\) and all three supports of size at most \(12\rho n\), since each has mean \(\rho n\).

It remains to discretize the sparse inputs. An \(\ell^2\) ball of radius \(1/\rho\) on a fixed support of size \(m\) has a net of mesh \(\varepsilon\rho^2/48\) inside the ball of size at most \((1+96/(\varepsilon\rho^3))^{2m}\) by disjoint ball packing in real dimension \(2m\). Taking the union over supports of size \(\le12\rho n\) costs at most \((n+1)^{12\rho n+1}\). Each triple is then approximated to within \(\varepsilon/16\) at the output, by telescoping and the trilinear bound. This net also covers the three-larger-parts term without thinning. Adding the seven thinned terms and this last term costs a total error at most \(15\varepsilon/16\). The logarithm of the total number of choices is \(O(\rho n\log(2n/\varepsilon))\), as required. If centers are required to come from the original image, apply this construction with half the radius and replace any nonempty ball's center by a covered point. \(\square\)

**Convex hull corollary.** Let \(K_i\) be the closed convex hull of all derivatives just considered. For \(R>0\) fixed the sets \(R K_i\) have nets of every fixed accuracy and log cardinality \(o(n)\). Indeed, approximate any point of \(K_i\) by a convex combination of unit-ball atoms and sample \(m\) independent atoms from this combination. The expected squared error in \(\ell^2\) of their mean is at most \(1/m\). Take \(m\ge 16R^2/\varepsilon^2\), then replace each sampled atom by a point in an \(\varepsilon/(4R)\)-net, when \(R\ge\varepsilon\). The number of choices is at most the \(m\)-th power of that net size. For \(R<\varepsilon\) use the zero vector. The same bound holds under conjugation and scalar phase rotation since the original atoms are closed under these operations.

## S2. A stable inverse theorem for near equality

Let \(0\le \delta\le 10^{-6}\), \(\|z_j\|_{\ell^2}\le1\), and suppose
\[
 |X(z)|\ge 1-\delta,\qquad
 \prod_{j=1}^4\prod_{x\in G}|\sqrt n z_j(x)|\ge \exp(-\delta n).
\]
Then there exist \(t,r,s\in G\) and constants \(c_j\in\mathbb C\) of unit modulus such that, with
\[
 (t_1,t_2,t_3,t_4)=(-2t,-2t,t,t),\qquad
 (r_1,r_2,r_3,r_4)=(-r-s,-r+s,r,s),
\]
we have
\[
 \max_j\|z_j-n^{-1/2}c_j e_n(t_j x^2+r_j x)\|_{\ell^2}
 \le 50\sqrt\delta .
\]
The same conclusion holds if the second hypothesis is replaced by the weaker condition
\[
 \sum_j\big\||z_j|-n^{-1/2}\mathbf1\big\|_{\ell^2}^2\le2\delta .
\]
The three parameters determine disjoint orbits under phase rotations, at mutual distance at least \(\sqrt{2-2/\sqrt5}\) in the maximum of the four \(\ell^2\) distances. For every such tuple of phases the two hypotheses hold with equality at \(\delta=0\). If desired the \(c_j\) can be chosen with \(\prod c_j=X(z)/|X(z)|\) at the cost of a larger absolute constant in the estimate.

**Proof.** Put \(U_j=A_j/|A_j|\), taking \(U_j=1\) at zeros, where \(A_j=\sqrt n\,z_j\). We may assume the weaker condition above because the product hypothesis and AM–GM give
\[
 \sum_j\|A_j-U_j\|_{L^2}^2
 \le 8-2\sum_j\mathbb E|A_j|\le8-8e^{-\delta/4}\le2\delta.
\]
Writing \(\theta=X(z)/|X(z)|\), the \(L^2(G^2)\) distance between \(A_1(L_1)A_2(L_2)\) and \(\theta\overline{A_3(L_3)A_4(L_4)}\) is at most \(\sqrt{2\delta}\) by expanding the square. Replacing the four \(A_j\) by \(U_j\) costs at most \(\sum_j\|A_j-U_j\|_{L^2}\le2\sqrt{2\delta}\) by pairwise independence. Consequently
\[
 \left\|\prod_j U_j(L_j)-\theta\right\|_{L^2(G^2)}\le\eta,
 \qquad \eta=3\sqrt{2\delta}.
\]

For unimodular functions let \(\Delta_v f(u)=f(u+v)\overline{f(u)}\). Each such difference multiplies the \(L^2\) distance between two unimodular functions by at most two. Fix \(i\) and take three differences of the preceding product, one along the kernel of each \(L_j\) with \(j\ne i\). They kill the other factors. Since \((L_j,L_i)\) is invertible, this gives, for **every** \(h,k,l\in G\),
\[
 \|\Delta_h\Delta_k\Delta_l U_i-1\|_{L^2(G)}\le8\eta.
\]
For any unimodular \(f\) the normalized Fourier coefficients \(\hat f(\xi)=\mathbb E_x f(x)e_n(-\xi x)\) satisfy
\[
 \mathbb E_{x,k,l}\Delta_k\Delta_l f(x)
 =\mathbb E_k|\mathbb E_x \Delta_k f(x)|^2
 =\sum_\xi |\hat f(\xi)|^4.
\]
This follows from Fourier orthogonality and Parseval. Apply it to \(f=\Delta_h U_i\). The sum is at least \(1-32\eta^2\), so \(\max_\xi|\hat f(\xi)|^2\ge1-32\eta^2\). There is a phase \(b_h\) and frequency \(\omega(h)\) with
\(\|\Delta_h U_i-b_h e_n(\omega(h)x)\|_2\le8\eta\).
The cocycle law
\(\Delta_{h+k}U_i(x)=\Delta_h U_i(x+k)\Delta_k U_i(x)\)
gives a distance at most \(24\eta<\sqrt2\) between unit multiples of characters at frequencies \(\omega(h+k)\) and \(\omega(h)+\omega(k)\). Orthogonality forces exact equality of frequencies. Hence \(\omega(h)=2t_i h\) since \(G\) is cyclic and 2 is a unit.

Set \(V_i(x)=U_i(x)e_n(-t_i x^2)\). Then \(|\mathbb E_x \Delta_h V_i(x)|^2\ge1-32\eta^2\) for every \(h\) by the preceding bound on the selected Fourier coefficient. A second application of the fourth moment identity gives a phase \(c_i\) and \(r_i\in G\) such that
\[
 \|U_i-c_i e_n(t_i x^2+r_i x)\|_2\le 8\eta.
\]
This plus the initial estimate for \(A_i-U_i\) proves the claimed distance with room to spare.

Let \(Q(a,b)=\sum_j(t_j L_j^2+r_j L_j)\). Telescoping yields
\(\|(\prod c_j)e_n(Q)-\theta\|_{L^2(G^2)}\le33\eta\),
so \(|\mathbb E e_n(Q)|\ge1-(33\eta)^2/2>1/\sqrt5\). A nonzero quadratic part would give a nonzero Hessian \(H\), as 2 is a unit. Averaging over a shift \(v\) gives
\[
 |\mathbb E_u e_n(Q(u))|^2
 =\mathbb E_v\mathbb E_u e_n(Q(u+v)-Q(u))
 \le \mathbb P_v(Hv=0)=|\operatorname{im}H|^{-1}\le1/5.
\]
The inequality uses orthogonality in \(u\), and every nontrivial subgroup has size at least the smallest prime dividing \(n\). A nonzero linear part would have mean zero once the quadratic part vanishes. Hence all coefficients vanish. Equating the coefficients of \(a^2,b^2,ab,a,b\) gives exactly the asserted relations. The bound \(|\prod c_j-\theta|\le33\eta\) permits adjustment of any one phase if needed. A difference between distinct parameter choices gives a nonconstant univariate polynomial in at least one slot. Applying the same complete sum bound in dimension one proves the separation. Direct substitution proves exact equality for all indicated tuples. \(\square\)

In particular if each \(z_j\) is unit and \(h_j=n^{-1/2}e_n(t_jx^2+r_jx)\), then
\[
 \sum_j (1-|\langle z_j,h_j\rangle|^2)
 \le \sum_j \|z_j-c_j h_j\|_{\ell^2}^2\le 10^4\delta .
\]
For arbitrary unit \(z_j,h_j\) the squared distance to the phase orbit is \(2(1-|\langle z_j,h_j\rangle|)\le 2(1-|\langle z_j,h_j\rangle|^2)\). Thus the corresponding angular neighborhoods are disjoint for sufficiently small fixed angular radius.

## S3. Arithmetic phases

For any permutation vector \(x\), the sums \(\sum_j x_j\) and \(\sum_j x_j^2\) vanish in \(G\), by the integer formulas for these sums and \((n,6)=1\). Consequently, for every \(t_j,r_j\in G\),
\[
 \prod_{x\in G} e_n(t_j x^2+r_j x)=1.
\]
In coefficient extraction for a squarefree monomial this makes the \(n^3\) phase tuples of S2 contribute identical rotated integrals, provided the integration regions and measure are transformed equivariantly. This identifies the multiplicity of geometric extrema. It does not by itself estimate those integrals or prove domination by them.

## S4. Extension to arbitrary finite abelian groups of admissible order

Let \(G\) be finite abelian of order \(n\) coprime to six. Write \(\widehat G\) for its characters into the unit circle and \(\mathcal B(G)\) for its symmetric bicharacters, meaning maps \(B:G^2\to\mathbb T\) multiplicative in each additive argument and satisfying \(B(h,k)=B(k,h)\). For \(B\in\mathcal B(G)\) define
\[
  q_B(x)=B(x,x/2).
\]
Halving is unique in \(G\) and commutes with every endomorphism. In particular
\(B(x,h/2)=B(x/2,h)\), by evaluating \(B(x/2,h/2)^2\). Thus
\[
 q_B(x+y)=q_B(x)q_B(y)B(x,y),\qquad
 q_B(2x)=q_B(x)^4.
\]

**Claim.** S1 and S2 hold with the same numerical constants, with exact phase representatives now given by
\[
 h_i(x)=n^{-1/2} \chi_i(x) q_{B_i}(x),
 \quad (B_1,B_2,B_3,B_4)=(B^{-2}, B^{-2},B,B),
 \quad (\chi_1,\chi_2,\chi_3,\chi_4)=((\chi\psi)^{-1},\chi^{-1}\psi,\chi,\psi).
\]
The parameters are \(B\in\mathcal B(G)\), \(\chi,\psi\in\widehat G\). If \(G=\bigoplus_{i=1}^r\mathbb Z/d_i\mathbb Z\), with \(d_i>1\), the number of phase orbits is
\[
 n^2 |\mathcal B(G)|= n^2 \prod_{i\le j}\gcd(d_i,d_j)
 = n^3 \prod_{i<j}\gcd(d_i,d_j).
\]
Consequently the contour proof and sparse expansion give, for \(T(G)\) counting bijections \(f:G\to G\) such that \(f(x)\pm x\) are both bijective,
\[
 T(G)=n^2|\mathcal B(G)|\,\frac{(n!)^3}{n^{2n}}
    \big(e^{-3/2}+O(n^{-1})\big).
\]
This bound is uniform over these groups. For cyclic \(G\), including cyclic \(G\) of non-squarefree order, the additional product is one. For elementary abelian \(G=(\mathbb Z/p\mathbb Z)^r\) with \(p\ge5\), \(|\mathcal B(G)|=p^{r(r+1)/2}\).

**Proof.** Pair invertibility uses only the automorphism \(x\mapsto2x\), so S1 and S2 through the character cocycle step are unchanged. The latter gives an exact homomorphism \(\omega:G\to\widehat G\) with
\(\|\Delta_hU_i-b_h\omega(h)\|_{L^2}\le8\eta\)
for all \(h\). Put \(B_i(h,k)=\omega(h)(k)\), initially a possibly nonsymmetric bicharacter. A further difference gives
\(\|\Delta_k\Delta_h U_i-B_i(h,k)\|_2\le16\eta\).
Commutation bounds \(|B_i(h,k)-B_i(k,h)|\le32\eta<\sqrt2\) for every \(h,k\). For fixed \(h\), the ratio is a character in \(k\). A nontrivial character would have mean squared distance two from one, a contradiction. Hence \(B_i\) is symmetric. Dividing \(U_i\) by \(q_{B_i}\) removes the selected derivative frequency for every \(h\). The fourth moment argument gives the distance bound as in S2.

For any finite abelian group \(A\) of order coprime to six, a function \(q_C\chi\) associated to a nontrivial symmetric bicharacter \(C\) has mean of modulus at most \(1/\sqrt5\). Indeed the squared modulus is the mean over \(h\) of the mean of its multiplicative derivative, bounded by the fraction of \(h\) for which \(C(\cdot,h)\) is trivial. This subgroup has index at least five. If \(C=1\), a nontrivial \(\chi\) has zero mean. Apply this argument on \(A=G^2\) to the product of the four approximating phases on the four forms. Its mean has modulus \(>1/\sqrt5\) as before, forcing its polarization to be trivial and then its character to be trivial. Evaluating the polarization on \((a,0),(0,b)\) gives \(B_3=B_4\), and evaluation on pairs on each axis gives \(B_1=B_2=B_3^{-2}\). The character constraints are immediate on the two axes. The same bound for \(A=G\) proves orbit separation. Conversely the displayed phase relations yield exact equality by the polarization identity.

For every \(\chi\), negation pairs the factors in \(\prod_x\chi(x)\), so that product is one. For \(q_B\) the product \(P=\prod_x q_B(x)\) satisfies \(P=P^4\) by doubling. It also satisfies \(P^n=1\) by the bicharacter property. Therefore \(P=1\). This proves invariance of the squarefree monomial under all listed rotations.

If \(e_i\) are cyclic generators in the decomposition, each value \(B(e_i,e_j)\) with \(i\le j\) can be chosen independently as an arbitrary root of unity of order dividing \(\gcd(d_i,d_j)\). Symmetry and multiplicativity determine all remaining values and are well-defined because of the order restriction. This proves the count, using \(|\widehat G|=n\). As \(r\le\log_5 n\), this multiplicity has logarithm \(O((\log n)^3)=o(n)\), sufficient for every exponential absorption in [the localization argument](contour.md). The identical-array sparse estimate uses only pairwise invertibility, and counts ordered tuples by \(n!T(G)\) just as for cyclic groups. Substitution gives the stated asymptotic with the same error. \(\square\)
