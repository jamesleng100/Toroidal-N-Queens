# Independent audit of the cyclic count and both localization proofs

I read the source of *paper/short.tex* and every input, then *paper/smooth-short.tex* and its replacement section *paper/smooth.tex*. I used the mathematical arguments in these files and my own calculations. The other manuscripts, prior referee opinions, literature claims, and numerical fits play no role in this assessment.

**Verdict.** Both routes support the labelled count, uniformly through composite as well as prime orders with \(\gcd(n,6)=1\),
\[
 T(n)=e^{-3/2} n^3\frac{(n!)^3}{n^{2n}}
 \left(1+\frac{2}{n}+O(n^{-2})\right).
\]
I found no proof gap. The smooth section stands on its own and is the version I would use. Its trace bound removes the need for a second covering argument, a real change of variables, and boundary cancellation at the faces of a polytope. One statement about fixed parameters in the smooth section should be qualified as explained below. This is a mathematical audit by an AI agent. It does not establish novelty or constitute formal verification.

## 1. The coefficient that must be controlled

Use \(\langle z,w\rangle=\sum z_j\bar w_j\), counting norms on vectors, and probability norms on functions. The four labels are \(x,y,x+y,x-y\) in that order. Their pair maps on \(G^2\) have determinants in \(\{\pm1,\pm2\}\), so every pair is independent and uniform. Cauchy–Schwarz applied to the first two and last two labels gives norm at most one for \(X=\sum_{x,y}\prod_i z_i(L_i(x,y))\). The coefficient of the product of all variables in \(X^n\) counts ordered lists of legal cells. Permuting a list gives exactly \(n!\) orders per labelled board, with the difference sign immaterial.

For \(k\) blocks of length \(n\), put \(d=kn\), \(Q(w)=n^{d/2}\prod w_j\), and \(\mathcal C(P)=n^{-d/2}[\prod z_j]P\). For \(k=4\),
\[
 \mathcal C(X^n)=n^{-2n}n!T(n)=p^4 R,\qquad
 p=n!/n^n,\qquad R=\frac{n^{2n}T(n)}{(n!)^3}.
\]
There is a useful exact comparison at the constant tuple. Here \(A_0=n^{-2}\prod_i\sum_x z_i(x)\), giving \(\mathcal C(A_0^n)=p^4\). The inequality \(\log(n!)\ge\int_1^n\log t\,dt\) gives \(p\ge e^{-n}\), so an absolute error \(O(e^{-(4+b)n})\) survives division by \(p^4\) with an exponential saving.

The existence criterion also checks out. Summing residues forces their sum to vanish, hence odd order. Adding the two sums of squares gives \(2\sum_x x^2=0\) in \(G\). At odd order this excludes \(3\mid n\) by the integer formula for the sum of squares. Otherwise \(f(x)=2x\) works.

## 2. Independent proof of the contour identity

This checks *localization.tex* lines 59–90 and *smooth.tex* lines 77–103. The following divergence calculation verifies the deformation directly, including its signs and the possibility of nonsmooth walls.

Let \(q\in\mathbb C^d\) have real coordinate vector \(\xi\in\mathbb R^{2d}\), and let \(\Phi_t(\xi)=(z,w)\) be either of the two homotopies, with \(w\) the conjugated argument. Write \(A=D_\xi\Phi_t\) as a complex \(2d\)-by-\(2d\) matrix on real coordinate directions and \(A_*=D_\xi(q,\bar q)\). The relative determinant is \(\det A/\det A_*\). Indeed, on arranging both the input and output differentials in pairs, \((i/2)dq_j\wedge d\bar q_j\) gives ordinary positive area. The two permutations from paired to grouped order cancel. There is no further power of two or absolute square of the determinant.

Set \(F(z,w)=P(z)Q(w)e^{-nz\cdot w}\) and let \(C_{ij}\) denote the cofactor at entry \(ij\) of \(A\). On a smooth piece,
\[
 \partial_t(F(\Phi_t)\det A)
 =\sum_{j=1}^{2d}\partial_{\xi_j}
 \left(F(\Phi_t)\sum_{i=1}^{2d} C_{ij}\partial_t\Phi_{t,i}\right).
\]
In the product rule the derivative on \(F\) uses holomorphicity and \(\sum_j A_{\ell j} C_{ij}=\delta_{i\ell}\det A\). The derivative on \(\partial_t\Phi\) gives the derivative of the determinant. The remaining terms vanish by \(\sum_j\partial_{\xi_j}C_{ij}=0\), obtained by expanding minors and pairing mixed partials with opposite signs. This last identity is immediate on affine pieces.

At a fixed wall separating affine pieces, continuity makes the difference of the two matrices \(b\nu^T\), where \(\nu\) is a real normal to the wall. The contraction \(\sum_j C_{ij}\nu_j\) is the determinant with row \(i\) replaced by \(\nu^T\). Adding multiples of that row to the other rows leaves it unchanged. Since \(\partial_t\Phi_t\) agrees on both sides, the two boundary fluxes cancel. Lower dimensional intersections have zero surface measure. One may integrate over boxes and subdivide them into polytopes, avoiding any issue about a sphere tangent to a face.

In both homotopies the real part of \(z\cdot w\) is at least \(\varepsilon\|\xi\|^2\). For each fixed \(n\) the derivative factors are bounded or have polynomial growth in \(\xi\), uniformly in the homotopy parameter. Box boundary flux therefore tends to zero. This proves invariance of the integral with relative determinant. It requires no uniform bound on the number of cells as \(n\) varies and no assertion that a complex Jacobian is the volume Jacobian of a graph.

The initial pair is \((q,a\bar q)\) with \(a=1\) in the polytope proof and \(a=\varepsilon\) in the smooth proof. Its relative determinant is \(a^d\). After multiplication by \((n/\pi)^d\), each coordinate has circular Gaussian law of density \(na e^{-na|q_j|^2}/\pi\). The moment of \(q_j^\ell \sqrt n\,a\bar q_j\) is \(n^{-1/2}\mathbf1_{\ell=1}\). Thus the initial integral really is \(\mathcal C(P)\) for every polynomial \(P\), including the difference of local approximants.

## 3. Polytope deformation

For fixed \(R,\tau\), take nets for the phase-closed derivative sets at radius \(\tau/(2R)\), with centers in the sets. Halving the radius first permits recentering. Include the signed real coordinate normals along both axes in each complex coordinate. There are \(\exp(o(n))\) normals in \(E\), all of norm at most one. The inequalities \((r,s)_{\mathbb R}\le\tau/2\) define a bounded full-dimensional polytope \(K\). Project \(z\) onto it, writing \(r=\operatorname{proj}_K z\), \(y=z-r\). Testing the projection condition with zero gives \((r,y)_{\mathbb R}\ge0\), so \(\|r\|^2+\|y\|^2\le\|z\|^2\).

**Small sets of residual directions.** Every \(y\) belongs to the cone on the active normals. The cone is closed because all active normals have the same positive scalar product with \(r\), which bounds the total coefficients in convergent conic combinations. Separation outside this cone would give a feasible short step increasing \((y,\cdot)_{\mathbb R}\), contradicting projection. Thus on \(\|z\|\le R\) the sum of coefficients is \(2(r,y)_{\mathbb R}/\tau\le B=2R^2/\tau\). Padding by mass at zero represents \(y/B\) as the mean of a vector in \(E\cup\{0\}\). The mean of \(a\) independent samples has expected squared error at most \(1/a\). For fixed \(\beta>0\), \(a>B^2/\beta^2\) gives a \(\beta\)-net for \(y\) of size at most \((1+|E|)^a=\exp(o(n))\). This covers the whole range, even if individual normal cones have high dimension.

**Jacobian.** For each face, its relative interior plus its normal cone describes the projection fiber region. The projection there equals projection onto the affine span of the face. Thus \(H=D_{\mathbb R}y\) is a real orthogonal projector almost everywhere. The homotopy is \(z=q,\ w=\overline{y+s r}\), with \(s\) running from 1 to \(\varepsilon\). Its exponent has real part \(s\|z\|^2+(1-s)(z,y)_{\mathbb R}\ge\varepsilon\|z\|^2\). At the endpoint write \(W=y+\varepsilon r\), \(c=\varepsilon^{-1}-1\), \(v=r+\varepsilon^{-1}y=z+cy\). The unchanged first argument makes the relative Jacobian block triangular. For \(T=(I,-iI)^T/\sqrt2\) written as a block column, the Wirtinger derivative is \(\partial_z y=T^*HT\). In real blocks \(H=\left(\begin{smallmatrix}A&B\\ B^T&D\end{smallmatrix}\right)\) this is \((A+D+i(B^T-B))/2\). Consequently
\[
 J=\varepsilon^d\det(I+c\,\overline{T^*HT}),\qquad
 0<J\le\min\{1,\varepsilon^d\det_{\mathbb R}(I+cH)\}.
\]
In fact \(T^*HT\) is a positive contraction of rank at most \(\min(d,\operatorname{rank}_{\mathbb R}H)\), and \(\det_{\mathbb R}(I+cH)=(1+c)^{\operatorname{rank}_{\mathbb R}H}\). This argument allows odd-dimensional real normal spaces and faces oblique to the complex axes.

**Volume.** Scaling a normal by a positive scalar preserves its projection point. Hence \(z\mapsto v\) is a bijection with inverse \(v\mapsto r(v)+\varepsilon y(v)\), and the real volume Jacobian on a cell is \(\det_{\mathbb R}(I+cH)\). For a net center \(a\) within \(\beta\) of \(y\), one has
\[
 \varepsilon\|v-a/\varepsilon\|^2
 \le\varepsilon\|r\|^2+2R\beta+\beta^2/\varepsilon .
\]
Changing variables in the integral on \(\|z\|\le R\) and majorizing by a sum over all centers gives
\[
 (n/\pi)^d\int_{\|z\|\le R}e^{-n\varepsilon\|r\|^2}J\,dz
 \le \#\text{centers}\cdot e^{n(2R\beta+\beta^2/\varepsilon)}.
\]
Each translated Gaussian on the right has total mass one with density factor \((n\varepsilon/\pi)^d\). Taking the upper limit in \(n\) first and then sending \(\beta\) to zero proves the required subexponential upper bound. In particular there is no assumption of a uniformly small volume for each fiber of \(z\mapsto y\).

## 4. Smooth deformation

This derivation is independent of projection or covering the output range. Use the symmetric union \(E\) of derivative nets and their negatives, \(L=4\log(2|E|)/\tau\), \(D=4R^2/\tau\), and
\[
 \Psi(r)=L^{-1}\log\left(|E|^{-1}\sum_{s\in E}e^{L(r,s)_{\mathbb R}}\right),
 \qquad y=D\nabla_{\mathbb R}\Psi .
\]
The gradient is the weighted mean of \(s\), before multiplication by \(D\). Differentiating again gives \(H=D_{\mathbb R}y=DL\,\operatorname{Cov}(s)\). Thus \(\|y\|\le D\), \(H\ge0\), and \(\operatorname{tr}H\le DL=o(n)\) uniformly in \(r\), since the second moment of \(s\) is at most one. This trace estimate is dimension-free for fixed \(L,D\).

Evenness and convexity give \(0=\Psi(0)\le\Psi(r)\le(r,y)_{\mathbb R}/D\). Keeping a largest summand gives \(\max_s(r,s)_{\mathbb R}\le\Psi(r)+\tau/4\). With \(z=r+y\), the bound \(\|z\|\le R\) implies \(\|r\|^2+\|y\|^2\le R^2\) and \((r,y)_{\mathbb R}\le R^2\). Hence every net constraint is at most \(\tau/2\), as needed for the same weak approximation as in the polytope proof.

The homotopy is now \(q=r,\ z=r+t y,\ w=\overline{\varepsilon r+t y}\). Its exponent has real part
\[
 \varepsilon\|r\|^2+t(1+\varepsilon)(r,y)_{\mathbb R}+t^2\|y\|^2
 \ge\varepsilon\|r\|^2 .
\]
The derivative of \((r,\bar r)\) with respect to real coordinates is \(\sqrt2 U\) where \(U=2^{-1/2}\left(\begin{smallmatrix} I&iI\\ I&-iI\end{smallmatrix}\right)\) is unitary. Thus, for \(B=\operatorname{diag}(I,\varepsilon I)\), the relative determinant at time \(t\) is exactly \(\det(B+tUHU^*)\). Both rows of blocks move here. At \(t=1\), positivity and \(\log(1+x)\le x\) give
\[
 0<J\le\varepsilon^d\exp\big(\operatorname{tr}(B^{-1}UHU^*)\big)
 \le\varepsilon^d\exp(DL/\varepsilon).
\]
This bound is global in \(r\), including where many directions have comparable exponential weights. Integration with \(e^{-n\varepsilon\|r\|^2}(n/\pi)^d\) costs at most \(\exp(DL/\varepsilon)=\exp(o(n))\). There is no change of variables from \(r\) to \(z\), so a bound for an inverse map or its fibers is unnecessary. All subsequent restrictions such as \(\|z\|\le R\) simply select points of the parameter domain.

## 5. Common localization bounds and the order of choices

In both constructions \(z=r+y,\ W=\varepsilon r+y,\ (r,y)_{\mathbb R}\ge0\). On \(\|z\|\le R\), phase closure of the derivative nets gives \(|\langle r_i,g\rangle|\le\tau/2+R\tau/(2R)=\tau\) for every \(g\in\mathcal D_i\). The representing vector with other arguments fixed at \(h_j\) equals \(h_i\) by equality in Cauchy–Schwarz and \(X(h)=1\). Telescoping after scaling each other input by \(R\) bounds each of \(|X(z)-X(y)|\), \(|A_h(z)-A_h(y)|\) by \(k\tau R^{k-1}\).

Write \(y_i=\rho_i u_i\) with arbitrary unit \(u_i\) when \(\rho_i=0\). Choose \(\varepsilon R\le\gamma\), \(k\tau R^{k-1}\le\gamma^{k+1}\), and \(V=\prod_i(\rho_i+\gamma)\). Division by \(V\ge\gamma^k\) gives respective bounds \(|X(u)|+\gamma,\ |A_h(u)|+\gamma,\ |B_h(u)|+2\gamma\) for \(|X(z)|/V,\ |A_h(z)|/V,\ |B_h(z)|/V\). This avoids any inverse power of a small \(\rho_i\).

For \(\eta=\delta^{2/5}\) consider one local polynomial \(P_h=\sum_{j\le\delta n}\binom nj A_h^{n-j}B_h^j\).

* If \(d_h(u)\ge\eta\), the product of the projection lengths is at most \(e^{-\eta^2/2}\). For \(\gamma\) small the ratios for \(A_h,B_h\) are at most \(e^{-\eta^2/3},3\). The binomial sum then bounds \(|P_h|/V^n\) by \(\exp(n[H_{\rm bin}(\delta)+\delta\log3-(1-\delta)\eta^2/3])\le e^{-n\eta^2/5}\). Here \(H_{\rm bin}\) is binary entropy and \(\delta\log(1/\delta)=o(\eta^2)\).
* If \(d_h(u)<\eta\), the perpendicular terms with one or two slots vanish. Every remaining term of \(B_h(u)\) has at least three factors of norm at most \(\eta\), giving \(|B_h(u)|\le 2^k\eta^3\). Weighting the omitted terms by \(2^{j-\delta n}\ge1\) gives \(|X^n-P_h|/V^n\le 2^{-\delta n}(1+5\gamma+2^{k+1}\eta^3)^n\le e^{-n\delta\log2/2}\), since \(\eta^3=o(\delta)\). At most one \(h\) needs this estimate. Both estimates allow nonintegral \(\delta n\).

The other factor satisfies \(|Q(\bar W)|^{1/n}\le\prod_i\|W_i\|\le V\) by the geometric mean bound and \(\|W-y\|\le\gamma\). Furthermore
\[
 -\|y\|^2+2\log V\le-k+2k\gamma-\sum_i(\rho_i-1)^2 .
\]
When every \(h\) is far, it remains to bound \(X^n\). If \(|X(u)|<1-\kappa\), the normalized factor contributes at most \(e^{n(-\kappa+\gamma)}\). If some \(\rho_i<1/2\), the radial term gives \(e^{-n/4}\) and \((1+\gamma)^n\le e^{n\gamma}\) suffices for \(X^n\). In the remaining case \(M(u)>\kappa\). For \(\gamma<1/2\), \(w_i^*=W_i/\|W_i\|\) exists and
\[
 \left(\sum_i\|w_i^*-u_i\|^2\right)^{1/2}\le4\|W-y\|\le4\gamma .
\]
The modulus map is 1-Lipschitz, so \(\sqrt{M(w^*)}\ge\sqrt\kappa-4\gamma\). For sufficiently small \(\gamma\), \(M(w^*)\ge\kappa/2\). For a unit vector \(a\), averaging \(\log(\sqrt n|a_x|)\le\sqrt n|a_x|-1\) gives at most \(-\||a|-n^{-1/2}\mathbf1\|^2/2\), including the product-zero case by continuity. This supplies \(e^{-n\kappa/4}\) in \(Q\).

For explicit simultaneous slack, first fix a sufficiently small \(\delta\), then \(\eta,\kappa\) with \(0<\kappa<1\). Take \(\gamma\) small enough for the preceding inequalities and
\[
 (2k+1)\gamma<\tfrac12\min\{\eta^2/5,\delta\log2/2,\kappa/4,1/4\}.
\]
These choices leave a fixed gain in all cases, including an empty family of local tuples. The factor \(\exp(o(n))\) from summing tuples and the integral costs can be absorbed. The real exponent splits as \(\Re\langle z,W\rangle\ge\|y\|^2+\varepsilon\|r\|^2\), exactly what the two volume estimates require.

On \(\rho=\|z\|>R\), \(\|W\|\le\rho\), \(\Re\langle z,W\rangle\ge\varepsilon\rho^2\), and the absolute polynomial product is bounded by \((1+|\mathcal H|)3^n\rho^{2kn}\). Use half the Gaussian for this product. For the polytope, \(J\le1\) and the remaining integral in \(z\) gives \((2/\varepsilon)^d\). For the smooth map, \(\rho\ge\|r\|\) and \(J\le\varepsilon^d e^{o(n)}\), giving \(2^d e^{o(n)}\). With \(R=\varepsilon^{-3/4}\), the common supremum of \(3\rho^{2k}e^{-\varepsilon\rho^2/2}\) is \(3\varepsilon^{-3k/2}e^{-1/(2\sqrt\varepsilon)}\) for small \(\varepsilon\). Even the larger integral cost leaves a bracket tending to zero after taking the \(n\)-th root. Choose \(\varepsilon\) small for the tail and \(\varepsilon R\le\gamma\), then fix \(\tau\) last. All entropy bounds are thus at fixed positive resolutions. This proves localization with some \(b>0\) for every sufficiently small fixed \(\delta\).

## 6. Why the four-label tensor satisfies the hypotheses

**Derivative nets.** Up to conjugation the derivative in one slot is a sum of products of the other three functions \(f,g,h\) on each label fiber. For \(0<\alpha\le1\), use a ball packing bound if \(\alpha<n^{-1/2}\). Otherwise put \(m=B n^{2/3}\alpha^{-2/3}\). For each nonzero input coordinate independently retain it with probability \(\min(1,m|f_x|^2)\), dividing by this probability on retention. The estimate is unbiased, its second moment is at most \(|f_x|^2+1/m\), and the expected support is at most \(m\). Use independent samples for the three inputs. Two different terms of a fixed output coordinate use different samples in all three inputs by pair bijectivity. This is the only within-sum independence needed. The expected squared error of the derivative is at most
\[
 3/m+3n/m^2+n^2/m^3
 \le \alpha^2(3/B+3/B^2+1/B^3).
\]
The three coefficients count the contributions with one, two and three variance factors. The other two labels range over all pairs in the first case, and a single label occurs \(n\) times in the second. With \(B=400\), the right side is below \(\alpha^2/100\). Markov's inequality bounds failure of error \(\le\alpha/3\) by \(9/100\) and failure of any support or squared norm bound by at most \(6/20\) in total for support \(20m\) and norm \(R_0=\sqrt{20(1+n/m)}\). Hence one good realization exists. On each of these supports a mesh \(\alpha/(10R_0^2)\) in the ball costs an additional \(3\alpha/10\) in the output by telescoping. Counting supports and packing each real ball of dimension at most \(40m\) gives logarithmic cost \(O(m\log(2n/\alpha))\), uniformly \(o(n)\) for each fixed \(\alpha\). Centers can be recentered in the derivative set as in Section 3.

**Quadratic rigidity.** For the cyclic group all symmetric bicharacters are \(B(x,y)=e_n(cxy)\). Their normalized quadratic phases are \(q_B(x)=B(x,x/2)\), with \(\Delta_a q_B(x)=q_B(a)B(x,a)\). For any nontrivial \(B\), averaging the multiplicative differences of \(q_B\chi\) over increments gives
\[
 |\mathbb E q_B\chi|^2\le\Pr_a(B(a,\cdot)=1)\le 1/5 .
\]
The last inequality uses the minimum prime divisor of \(n\), without an assumption that nonzero coefficients are units. It holds on \(G^2\) as well. Nontrivial pure characters have zero mean.

For a unit-modulus \(V\) with all third differences within \(\lambda\le1/10\) of 1 in probability \(L^2\), take \(f=\Delta_a V\). Fourier expansion of \(\mathbb E_x\Delta_b f(x)\), followed by orthogonality in \(b\), gives
\[
 \sum_\chi|\hat f(\chi)|^4
 =\mathbb E_b|\mathbb E_x\Delta_b f(x)|^2
 =\mathbb E_{b,c,x}\Delta_c\Delta_b f(x)
 \ge 1-\lambda^2/2 .
\]
By Parseval some \(\omega(a)\) has squared coefficient at least \(1-\lambda^2/2\), giving \(L^2\) distance \(\le\lambda\) to a unit scalar times \(\omega(a)\). The increment identity for \(a+b\) compares the corresponding scalar characters within \(3\lambda<\sqrt2\), forcing \(\omega(a+b)=\omega(a)\omega(b)\). A further difference approximates \(\Delta_b\Delta_a V\) by \(B(a,b)=\omega(a)(b)\) within \(2\lambda\). Commutation bounds \(|B(a,b)-B(b,a)|\) by \(4\lambda\) pointwise. For fixed \(a\) their ratio is a character in \(b\), hence trivial by orthogonality. Now the means of \(\Delta_a(V/q_B)\) have squared modulus at least \(1-\lambda^2/2\). Repeating the fourth moment bound gives \(V\) within \(\lambda\) of a unit scalar times \(q_B\chi\).

Suppose \(|X(u)|\ge1-\kappa\) and \(M(u)\le\kappa\). Put \(f_i=\sqrt n u_i\), \(V_i\) their unit phases, chosen arbitrarily at zeros. The functions \(f_1 f_2\) and \(\overline{f_3 f_4}\) on the pair space, evaluated on their labels, are unit in \(L^2\) and have inner product \(X(u)\). After a scalar rotation the distance is at most \(\sqrt{2\kappa}\). Pair independence lets us replace the four factors by their phases at combined cost at most \(\sum_i\|f_i-V_i\|_2\le2\sqrt\kappa\). Thus the product of phases on \(G^2\) is within \(4\sqrt\kappa\) of a unit constant. For each slot, take one difference along each of the other three kernels. Every prescribed increment in the selected slot can be realized along each kernel by pair bijectivity. Each difference multiplies the error by at most two and removes the factor constant along that kernel. Hence the preceding argument applies with \(\lambda=32\sqrt\kappa\) separately in each slot.

The resulting product of four normalized quadratic phases is within \(132\sqrt\kappa\) of a unit constant. For small \(\kappa\) the mean gap on \(G^2\) forces this product to be identically 1, since its value at zero is 1. In cyclic notation its exponent has quadratic coefficients \(t_1+t_3+t_4,\ t_2+t_3+t_4,\ 2(t_3-t_4)\) and linear coefficients \(a_1+a_3+a_4,\ a_2+a_3-a_4\). Evaluating on the two axes at \(1,-1\) and then at \((1,1)\) forces all five coefficients to vanish, since 2 is a unit. Thus \(t_3=t_4=t,\ t_1=t_2=-2t,\ a_1=-a_3-a_4,\ a_2=-a_3+a_4\). There are exactly \(n^3\) choices, and \(d_h(u)\le(1+64)\sqrt\kappa\). This argument also explains why an extra collection of phases supported on a proper quotient of a composite group contributes no additional multiplicity.

Each compatible tuple has \(X(h)=1\). Replacing up to two slots by perpendicular directions inserts zero-mean ratios with independent labels, giving zero. Different tuples have a slot with correlation modulus at most \(1/\sqrt5\). A unit vector within angular distance \(\eta\) in that slot can be rotated to within \(\sqrt2\eta\) in Euclidean distance. This gives uniform disjointness for small \(\eta\). Finally \(\prod_x\chi(x)=1\) by pairing opposites, and \(P=\prod_x q_B(x)\) obeys \(P=P^4\) by doubling and \(P^n=1\), hence \(P=1\). Twisting the variables by the phases preserves \(X\) and the squarefree coefficient, sending \(A_h\) to \(A_0\). The localized result is therefore
\[
 R/n^3=\mathcal C(P_0)/p^4+O(e^{-bn}).
\]

## 7. Local coefficients and connected patterns

Use \(\nu\) for the uniform four labels of a board cell, \(\nu_0\) for independent uniform labels, and \(\mu=\nu-\nu_0\). Write \(I_m\) for columnwise injectivity on \(m\) labelled rows, \(H_m=\int I_m d\nu^{\otimes m}\), \(W_m=n^m\int I_m d\mu^{\otimes m}\). With \(U_m=n^m/(n)_m,\ u=1/n\), the normalized coefficient of \(t^m\) in \(\mathcal C((A_0+t(X-A_0))^n)/p^4\) is
\[
 b_m=\binom nm U_m^4 n^{-m} W_m=U_m^3 W_m/m!,\qquad
 W_m=u^{-m}\sum_{j=0}^m(-1)^{m-j}\binom mj H_j\prod_{i=j}^{m-1}(1-iu)^4 .
\]
Indeed \(A_0,X\) each integrate the label monomial times \(n^2\) against their respective laws. Marking \(m\) rows leaves independent unmarked labels with normalized completion factor \((n-m)!n^{-(n-m)}/p=U_m\) per column. Expanding the signed laws on the marked rows gives the second identity. Thus \(\mathcal C(P_0)/p^4=\sum_{m\le\delta n}b_m\).

Let \(C_m/m!\) be the coefficient of \(t^m\) in \(\log\sum_{j\ge0} W_j t^j/j!\). Expand each column's injection test into equality blocks, using weight \((-1)^{|B|-1}(|B|-1)!\) per block. Summing permutation signs within the equal-value classes proves the expansion. Equality patterns, weights, and integrals factor over connected components of rows. Expanding the formal exponential over labelled decompositions therefore identifies \(C_m\) with the sum over connected patterns, including the same \(n^m\) factor as \(W_m\).

I checked in detail the implication from one Fourier assignment to an upper bound for the whole signed integral.

1. A block equality on \(B\) has Fourier coefficients \(n^{1-|B|}\) on frequencies summing to zero and zero elsewhere. Integrating a row under \(\nu\) tests the two equations \(\alpha_1+\alpha_3+\alpha_4=\alpha_2+\alpha_3-\alpha_4=0\). Under \(\mu\) it additionally removes the all-zero row. All summands are nonnegative. Thus the signed pattern integral lies between zero and its probability under \(\nu\).
2. If positive, fix one assignment. Every row has at least three nonzero entries by pair invertibility. Join the nonzero rows of each block into a clique. No vertex is isolated. If deleting \(v\) disconnects its component, sum the two row equations on one remaining part. Every block cancels except contributions opposite a nonzero entry at \(v\) incident with that part. A block can meet only one part through nonzero entries away from \(v\), by the clique condition. Each part consequently requires a nonempty relation on at least three distinct directions at \(v\). Two such disjoint sets cannot fit in four directions. This argument uses only invertible pairs and allows zero divisors in the frequencies.
3. A connected component with \(s\ge3\) vertices and no cut vertex has a cycle. Order it along a path deleting one cycle edge. Each remaining connected piece attaches to at least two distinct ordered vertices, or its sole attachment would be a cut vertex. Insert a path through that piece between two attachments and continue. This gives earlier and later neighbors for every internal vertex. For \(s=2\) either order works.
4. Under \(\nu\), expose independent row points in this order. If the vertex has \(a\) distinct nonzero columns shared with earlier rows, the conditional factor is at most \(n^{-\min(2,a)}\), even if the targets disagree. In reverse order the analogous count is \(b\). At an internal vertex \(a,b\ge1\), \(a+b\ge3\), so the two costs sum to at least three powers. Endpoints contribute at least two each across both orders. Taking the better order gives at least \(\lceil(3s-2)/2\rceil\) powers per component.
5. If there are \(h\) components, their internal equality events are independent and invariant under independent translations of all cells in each component. A selected single label is therefore uniform in each conditioned component. The full pattern supplies a tree of equalities connecting these components. Integrate out a leaf against its parent first, paying \(1/n\) independently of the parent's value, and repeat. This costs \(h-1\) more powers, even if two tree edges inside a component use correlated labels.

The total exponent is an integer at least \(3m/2-h+h-1\). Multiplication by \(n^m\) and summation of absolute weights, equal to \((m!)^4\) by cycle counting, give \(|C_m|\le(m!)^4 n^{-\lceil m/2-1\rceil}\) for \(m\ge3\). Also \(C_1=0\) by zero mass and \(C_2=-3+4u-u^2\) directly.

## 8. Uniformity after freezing arithmetic

For \(m\) rows, each attack is an integer linear equation of Euclidean row norm at most 2. Integer row and column operations in Smith form are invertible modulo \(n\), so a rank \(r\) subset with nonzero Smith factors \(d_j\) has probability \(u^r\prod_j\gcd(n,d_j)\). The product of the Smith factors divides each nonzero rank-size minor, whose modulus is at most \(2^r\) by Hadamard's inequality.

Freeze those gcd factors and use \(z\) for \(u\). To bound coefficients of the resulting \(H_m(z;n)\), group each subset by the saturated lattice \(L\) in its rational span and by a homomorphism \(L\to\mathbb Z/n\) vanishing on that subset. The number of such maps is precisely the gcd product by the Smith form inside \(L\). For a fixed pair of lattice and map the allowed list consists of attack rows lying in its kernel, and the contributing subsets span the rational space of \(L\). Under a fixed order, each spanning set has a greedy basis. The freely optional rows giving the same basis are exactly the nonbasis rows spanned by earlier basis elements. Their alternating sum is zero if there is any such row, and otherwise the basis contributes sign \((-1)^r\). Every independent \(r\)-subset determines its saturated lattice and allows at most \(2^r\) maps by the minor bound applied to that basis. Thus
\[
 |[z^r]H_m(z;n)|\le 2^r\binom{4\binom m2}{r}.
\]

Form the Laurent polynomials \(W_m,C_m\) by the displayed sum and formal logarithm. For each fixed \(m,n\), take \(M\) divisible by six and every nonzero Smith factor on at most \(m\) rows. Evaluation at \(z=1/(n+\ell M)\) uses exactly the same arithmetic factors and valid cyclic groups. The bound in Section 7 forces every power below \(\lceil m/2-1\rceil\) in \(C_m\) to vanish for \(m\ge2\). Exponentiation shows \(W_m\) is polynomial. Neither the size of \(M\) nor the factorial loss in the connected bound enters the following uniform estimates.

Write \(\|f\|_{(m)}=\sum_j |[z^j]f|m^{-j}\). For \(a\le m\) one has \(\|H_a\|_{(m)}\le e^{4m}\). The product of fourth powers in \(W_m\) costs at most \(16^m\). Division by \(z^m\) on the divisible numerator costs \(m^m\), so \(\|W_m/m!\|_{(m)}\le B_0^m\) with \(B_0=32e^5\). Compositions in the formal logarithm and monotonicity \(\|f\|_{(m)}\le\|f\|_{(a)}\) for polynomials give \(\|C_m/m!\|_{(m)}\le(2B_0)^m\). For \(|z|\le\rho/m\) and \(2\le a\le m\),
\[
 |C_a(z;n)|/a!\le(2B_0)^a\rho^{\lceil a/2-1\rceil}.
\]
Choose \(\rho>0\) with \(16B_0\sqrt\rho<1\) and \((1-\rho)^{-3}<2\). Then the sum of these bounds times \(8^a\) is bounded independently of \(n,m\). Cauchy's estimate at \(|t|=8\) for the exponential truncated in its exponent at \(a=m\) gives \(|W_m|/m!\ll8^{-m}\). The denominator product \(\prod_{i<m}(1-iz)^{-3}\), with \(i=0,\ldots,m-1\), gives \(|b_m(z;n)|\ll4^{-m}\) on the same disk.

Fix \(\delta<\rho/2\) small enough for localization. At \(m\le\delta n\) the ratio of the evaluation radius to the disk radius is \(m/(\rho n)<1/2\). Thus the sum of Taylor remainders after degree one is \(O(\sum_m4^{-m}m^2/n^2)=O(n^{-2})\). The two Taylor coefficients have summable tails \(O(\sum_{m>\delta n}(1+m)4^{-m})\). Only the coefficients at zero are extended to all \(m\). No claim of analyticity at \(z=1/n\) for \(m>n\) is needed.

## 9. Direct recovery of the correction

A cell's four lines have union of size \(4n-3\). For two nonattacking centers, different directions have 12 ordered intersections. A repetition would force one center to attack the other. This gives
\[
 H_2=(1-u)(1-3u),\qquad H_3=H_2(1-8u+18u^2).
\]
For three centers the legal fourth count is \(n^2-12n+45-I\) with \(I\) their common intersection size. Count incidences by choosing a common point and three distinct directions in \(24n^2\) ways. Translation, the invertible map \((x,y)\mapsto(x-y,x+y)\) cycling directions, and reordering the centers reduce to \((a,0),(0,b),(c,c)\). Here \(a\ne0,\ b\notin\{0,a,-a\}\), and \(c\) avoids \(0,a,a/2,b,b/2\). Collisions arise only at \(b=2a,a/2\). These are distinct and legal since two and three are units. Each assignment has \((n-1)((n-3)(n-5)+2)\) possibilities. Division of the incidence count by \(n^8\) yields
\[
 H_4=H_3(1-12u+45u^2)-24u^3(1-u)(1-8u+17u^2).
\]
These are polynomial identities in the frozen variable by evaluation along the same progressions. I obtain \(W_3=48u-240u^2+352u^3-192u^4+32u^5\), \(W_4=27-480u+2400u^2+O(u^3)\). Hence \(C_3=W_3\), \(C_4=W_4-3W_2^2=-408u+O(u^2)\).

All \(C_a\) with \(a\ge5\) have zero constant and linear coefficients. The generating function of \(W_m/m!\) has constant term \(g(t)=e^{-3t^2/2}\) and linear term \(g(t)(2t^2+8t^3-17t^4)\) in \(z\). The derivative at zero of the denominator product is \(3m(m-1)/2\), adding \(3t^2g''(t)/2\) to the linear term. Since \(g''/g=9t^2-3\), the combined polynomial multiplying \(g\) is \(-5t^2/2+8t^3-7t^4/2\), equal to 2 at \(t=1\). The preceding absolute summability justifies evaluation there. Sections 1 and 6 now give the claimed count.

## 10. Adversarial checks actually run

These finite checks are independent diagnostics. The proof above supplies the asymptotic and uniform error.

- **Jacobian and scale.** In dimensions \(d=1,2,3\) I tested every real rank \(0,\ldots,2d\) at \(\varepsilon=1/17,1/2,19/20\), giving 45 exact algebraic tests for each contour. For reproducibility I used full-column-rank matrices \(M\) with entries from Python's Random(23) drawn uniformly in the integers from \(-4\) to \(4\), in increasing dimension and rank, redrawing singular choices. I used \(M(M^TM)^{-1}M^T\) for the projection derivative and \(MM^T\) for the smooth positive derivative, taking zero for empty matrices. I formed the real coordinate derivative of \((z,\bar W)\) directly and divided its complex determinant by that of \((q,\bar q)\). Both formulas agreed exactly, as did the projection bounds and the smooth upper bound \(\varepsilon^d(1+\operatorname{tr}H/(2d\varepsilon))^{2d}\).
- **Detecting an erroneous determinant.** I separately integrated the one-coordinate Gaussian identity for powers \(0,\ldots,6\), weight parameter 3 and \(\varepsilon=1/4\). The polytope test projects onto the rectangle with half-widths \(0.31,0.57\), so its endpoint Jacobian is the average of the two diagonal derivatives of \(W\). The smooth test uses \(y(x+iu)=5\tanh(5\log(4)x)\), with endpoint Jacobian \(\varepsilon+(1+\varepsilon)y'(x)/2\). Product Gauss–Legendre quadrature on \([-12,12]^2\), split at the projection walls or around the smooth transition, with 64, 96 and 128 nodes per interval, gave absolute errors below \(6\cdot10^{-14}\) against \(\mathbf1_{\ell=1}/\sqrt3\). Substituting the real volume determinant of \(W\) in the first test, or \(\varepsilon(1+y')\) in the second, gave errors above \(0.18\) and \(0.34\) respectively at power one. This is a sensitivity check for the contour alone.
- **Connected graph bound.** I enumerated all four-tuples of set partitions at \(m=2,3,4,5\). Discard a row singleton in two or more columns and discard disconnected patterns. For each prime \(p=5,7,11\), let \(A\) impose all block sums on the \(2m\) free variables in row frequencies \((-a-b,-a+b,a,b)\). With \(h\) blocks in total, the probability exponent under \(\nu\) is \(r_\nu=2m-h+\operatorname{rank}_{\mathbb F_p}A\) by Fourier counting. A viable assignment exists exactly when no row has both coordinates forced zero in the null space. For this finite test \(p\ge m\), so \(m\) proper subspaces cannot cover the null space, by counting their union with the common zero removed. The table gives numbers of viable patterns and the least exponent among them. Prime five changes the count at \(m=5\), while the exponent still excludes any linear contribution there.

| \(m\) | All patterns | Connected after singleton test | Viable at 5 | Viable at 7 and at 11 | Minimum \(r_\nu\) |
|---:|---:|---:|---:|---:|---:|
| 2 | 16 | 5 | 5 | 5 | 2 |
| 3 | 625 | 77 | 77 | 77 | 4 |
| 4 | 50,625 | 8,013 | 7,365 | 7,365 | 5 |
| 5 | 7,311,616 | 1,187,935 | 945,445 | 945,205 | 7 |

- **Partial counts and torsion.** I fixed the first cell at zero and formed a bitset \(S_a\) of legal cells against each cell \(a\) by direct label comparisons. For each \(b\in S_0\) and \(c\in S_0\cap S_b\), adding \(|S_0\cap S_b\cap S_c|\) gives the fixed-first ordered count for four. The formulas for \(n^{2(m-1)}H_m\), \(m=1,\ldots,4\), matched the exact counts for \(n=5,7,11,13,25,35,49\). The fourth counts in this order were \(48,\ 1200,\ 126720,\ 554064,\ 86289888,\ 889797408,\ 8313360576\). Separately, exact polynomial arithmetic reproduced the expansions in Section 9 using the recurrence \(C_m=W_m-\sum_{j=1}^{m-1}\binom{m-1}{j-1}C_jW_{m-j}\).
- **Self-containment.** Both short source targets compiled twice in an isolated output directory. Each produced 12 pages with no unresolved references or warnings on the second pass. The cited prior results give context and are unnecessary for the proof.

## 11. Suggested edits

1. The closing sentence of the audited *smooth.tex* says that all parameters are independent of \(n\). The smoothing parameter \(L\) in line 46 can depend on \(n\). A precise ending would be “With \(\delta,\eta,\kappa,\gamma,\varepsilon,R,\tau\) fixed, \(DL/\varepsilon=o(n)\) uniformly, which completes the proof.” This is a wording correction. The actual determinant estimate already permits this dependence.
2. Optionally add the explicit bound \(\sqrt{M(w^*)}\ge\sqrt\kappa-4\gamma\) and use \(H_{\rm bin}\) for binary entropy to keep it distinct from the derivative matrix \(H\).
3. If retaining the polytope version, a short explanation that the determinant of the graph pullback is relative to \((z,\bar z)\), while the change of variables uses the real determinant of \(v\), would help avoid confusing the two operations. Section 2 provides a direct alternative check if desired.

I found no reason to alter the range of orders, symmetry factor, constant, first correction, or claimed uniform relative remainder.
