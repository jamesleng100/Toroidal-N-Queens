# Referee report on A relative asymptotic for toroidal queens

## Verdict

I found **no error invalidating Theorem 1.1 or its first correction**. I obtain
\[
 T(n)=n^3\,\frac{(n!)^3}{n^{2n}}e^{-3/2}
 \left(1+\frac{2}{n}+O(n^{-2})\right)
 \quad ((n,6)=1).
\]
The most consequential checks were the Jacobian with real and complex dimensions distinguished, the cost of joining different components of the frequency assignment, and the uniform control of the signed local series. I give my calculations below. I would make several clarifications before publication. None requires a change to the theorem.

I examined `paper/short.tex`, its eight inputs and all 12 pages of `paper/short.pdf`, whose SHA-256 is `8cbdfbdf0cda5351ddb2d8ff05bac76c780a0ec46e346edc36be95c4d4e0288b`. Equation and page references below correspond to that PDF. I checked the conjugations in the rendered displays on pages 3 and 7, where plain text extraction drops overbars. I used no other manuscript version or previous review. This report evaluates the mathematical argument. It does not establish priority or constitute formal verification.

## 1. Board model and scale, page 1

Write \(S_j=\sum_{x\in G}x^j\) in the residue ring. Summing \(f(x)+x\) gives \(S_1=2S_1\), which rules out even order. Summing the squares of both diagonal labels gives \(2S_2=4S_2\), so \(S_2=0\) for odd order. When \(3\mid n\) and \(n\) is odd, \((n-1)(2n-1)/6\) is not integral, contradicting \(n\mid \sum_{x=0}^{n-1}x^2\). For the remaining orders the three slopes \(2,3,1\) of \(f,f+x,f-x\) are units.

Each successful pair of strings \((a,b)\) specifies one board and one ordering of its \(n\) cells. The fourth string has the sign reversed from one diagonal, which preserves distinctness. Thus
\[
 \Pr(\text{all four strings bijective})=\frac{n!T(n)}{n^{2n}},\qquad
 R=p^{-4}\frac{n!T(n)}{n^{2n}}=\frac{n^{2n}T(n)}{(n!)^3}.
\]
The coefficient of the full squarefree monomial in \(X^n\) counts the same ordered lists. With \(d=4n\), \(n^{-d/2}=n^{-2n}\), giving (1.2). The later exponential error survives division by \(p^4\) because \(\sum_{j=1}^n\log j\ge\int_1^n\log x\,dx\) implies \(p\ge e^{-n}\).

## 2. Coefficient localization, pages 2–5

### 2.1. Projection and small nets

Every member of \(E\) has norm at most one. The signed coordinate normals make the polytope bounded and the radius \(\tau/2\) ball lies in it. The nearest-point inequality applied at zero gives \((y,r)_{\mathbb R}\ge0\). Thus both \(\|r\|\) and \(\|y\|\) are at most \(\|z\|\). For each derivative vector choose the phase that makes its pairing with \(r_i\) real and nonnegative. On the radius \(R\) ball the net adds at most \(R\tau/(2R)\) to the half-space bound \(\tau/2\). The representing vector with the other slots equal to \(h_j\) is exactly \(h_i\), by equality in Cauchy–Schwarz and \(X(h)=1\). Telescoping with the other \(k-1\) slots divided by \(R\) now gives both inequalities in (2.3).

The normal cone is the positive span of the active normals. A separating direction otherwise improves the distance while respecting the finitely many inactive constraints for a short step. In any such positive representation the sum of coefficients is \(2(r,y)_{\mathbb R}/\tau\le 2R^2/\tau=B\). The empirical mean of \(a\) samples representing \(y/B\) has squared error in expectation at most \(1/a\), as the samples have norm at most one. Thus \((1+|E|)^a\) centers suffice for radius \(\beta\) after rescaling, with any fixed \(a>B^2/\beta^2\). This argument counts possible averages and incurs no factor for the number of faces.

### 2.2. Deformation and the two determinants

For one coordinate of variance \(1/n\) the moment of \(z^a\sqrt n\,\bar z\) is \(\mathbf 1_{a=1}n^{-1/2}\). Multiplication gives the required coefficient functional. In the homotopy the variables in the entire form are \(z,w\), with \(w=\overline{y+sr}\) only on the graph. Pullback of the wedge kills every \(dz\) term in \(dw\). The remaining permutations of the \(d\bar z_j\) have exactly the determinant signs, since \((i/2)dz_j\wedge d\bar z_j=dx_j\wedge dy_j\) in one complex coordinate. This yields \(J=\det_{\mathbb C}(\partial\bar W/\partial\bar z)\) with a positive orientation.

For every fixed \(n\) a finite polyhedral subdivision suffices. On a common cell boundary the two maps agree and have the same tangential derivatives. The internal boundary integrals therefore cancel. Along the homotopy
\[
 \Re\langle z,y+sr\rangle=s\|z\|^2+(1-s)(z,y)_{\mathbb R}
 \ge\varepsilon\|z\|^2.
\]
The factors from the form, its derivatives under pullback, and the boundary area grow at most polynomially in the truncation radius at fixed \(n\). This justifies taking the outer boundary to infinity before estimating dependence on \(n\).

On the cell associated to a face, the residual \(y\) has real derivative \(H\) equal to the orthogonal projection perpendicular to the face's tangent space. In real and imaginary blocks write
\[
 H=\begin{pmatrix}A&B\\C&D\end{pmatrix},\qquad
 U=\frac{\partial y}{\partial z}
   =\tfrac12(A+D+i(C-B))=T^*HT,\qquad
 Ta=(a,-ia)/\sqrt2.
\]
The last expression uses the complexification of the real projector. Hence both \(U\) and \(\overline U\) are Hermitian positive contractions, of complex rank at most \(q=\operatorname{rank}_{\mathbb R}H\). The actual comparison is
\[
 0<J=\varepsilon^d\det_{\mathbb C}(I+c\overline U)
 \le \varepsilon^d(1+c)^{\min(d,q)}
 \le \min\{1,\varepsilon^d\det_{\mathbb R}(I+cH)\}.
\]
Here \(1+c=1/\varepsilon\) and \(\det_{\mathbb R}(I+cH)=(1+c)^q\). The rank estimate works for real faces of odd codimension as well. Under the map \(v=r+y/\varepsilon\), the projection is still \(r\) by the cone condition. The inverse scales the residual of \(v\) by \(\varepsilon\). Both maps are piecewise affine and the positive real determinant is the change-of-variables factor.

In (2.6) the resulting normalization is \((n\varepsilon/\pi)^d\) in \(2d\) real dimensions. On the original ball choose \(\|y-a\|\le\beta\). Then
\[
 \varepsilon\|v-a/\varepsilon\|^2
 \le \varepsilon\|r\|^2+2R\beta+\beta^2/\varepsilon.
\]
A sum of translated Gaussians bounds the transformed integrand, and each normalized Gaussian has integral one. The upper limit of the logarithm per \(n\) is at most \(2R\beta+\beta^2/\varepsilon\) for every fixed \(\beta>0\). No net at a radius tending to zero with \(n\) is needed. This is where an unchecked factor exponential in dimension would have changed the result.

### 2.3. Pointwise savings and the tail

On the ball, \(V\ge\gamma^k\) and \(\prod_i\rho_i\le V\). Dividing the errors from (2.3) by \(V\) gives (2.8), including at zero blocks. For a distant tuple,
\[
 |A_h(u)|\le e^{-d_h(u)^2/2},\qquad |B_h(u)|\le2.
\]
Thus the \(\delta n\) truncation costs at most \(\exp(n[H(\delta)+\delta\log 3-(1-\delta)\eta^2/3])\) after division by \(V^n\). For a close tuple the exact expansion in perpendicular vectors has zero terms involving one or two replacements. Its constant term is \(A_h(u)\), giving \(|B_h(u)|\le 2^k\eta^3\). Multiplying each omitted term by \(2^{j-\delta n}\ge1\) bounds the complementary sum by \(2^{-\delta n}(1+5\gamma+2^{k+1}\eta^3)^n V^n\). The exponent \(2/5\) in \(\eta=\delta^{2/5}\) works in both directions, since \(H(\delta)=o(\eta^2)\) and \(\eta^3=o(\delta)\). Strict and weak cutoffs at \(\delta n\) are consistent. At most one close tuple contributes.

Blockwise arithmetic-geometric mean gives \(|Q(\bar W)|^{1/n}\le\prod_i\|W_i\|\le V\). Applying \(\log t\le t-1\) to each \(\rho_i+\gamma\) gives (2.11). For a unit vector \(a\), the sharper bound follows from the exact identity
\[
 \frac1n\sum_x(\sqrt n\,|a(x)|-1)
   =-\frac12\big\||a|-n^{-1/2}\mathbf1\big\|^2.
\]
When all \(\rho_i\ge1/2\) and \(\gamma<1/2\), the total Euclidean error on normalizing \(W_i\) is at most \(4\gamma\). Thus \(\sqrt{M(w^*)}\ge\sqrt{M(u)}-4\gamma\). With no close tuple, the \(X^n\) term has one of the three losses from \(|X(u)|<1-\kappa\), a radial deviation at least \(1/2\), or \(\sqrt{M(u)}>\sqrt\kappa\). The last case gives an extra \(\exp(-n\kappa/4)\) for small \(\gamma\). The radial and comparison errors cost at most \((2k+1)\gamma\) in the exponent per \(n\). The remaining integral is covered by (2.6), since the omitted cross term in \(\Re\langle z,W\rangle\) is \((1+\varepsilon)(r,y)_{\mathbb R}\ge0\).

Outside the ball we have \(\|W\|\le\|z\|=\rho\), \(|Q|\le\rho^{kn}\), and \(|P|\le(1+|\mathcal H|)3^n\rho^{kn}\). Integrating half the Gaussian gives precisely \((2/\varepsilon)^{kn}\). The supremum of \(\rho^{2k}e^{-\varepsilon\rho^2/2}\) on the tail is its value at \(R\) for small \(\varepsilon\), since \(R=\varepsilon^{-3/4}>\sqrt{2k/\varepsilon}\). Its exponential loss dominates all fixed powers of \(1/\varepsilon\).

## 3. The four-form tensor, pages 5–8

### 3.1. Norm and covering numbers

Each pair of forms has determinant \(\pm1\) or \(\pm2\), a unit on the group here. The sum of \(|z_i(L_i)z_j(L_j)|^2\) over cells is exactly \(\|z_i\|^2\|z_j\|^2\). Cauchy–Schwarz with the complementary pair gives (3.1) and the norm bound on the derivative.

In the sparsification, distinct terms of one output entry use disjoint coordinates in all three input slots. Slots are sampled independently even if two deterministic inputs coincide. Hence the expected squared error is the sum of the individual variances. Expanding \(\prod(|f|^2+1/m)\) with the corresponding factors for \(g,h\), then subtracting the product of squared means, gives the upper bound \(3/m+3n/m^2+n^2/m^3\) after summation. Dividing by \(\alpha^2\) gives at most \(3/B+3/B^2+1/B^3\) when \(n\alpha^2\ge1\). One may use \(B=400\). Markov's inequality and the union bound give failure probability at most \(9/100+6/20<1\) for the simultaneous claims.

The mesh error is bounded by three copies of \(R_0^2\alpha/(10R_0^2)\). A support of size at most \(20m\) has real dimension at most \(40m\), giving the displayed packing bound. The logarithm including the support choices is \(O(m\log(2n/\alpha))\). If centers inside the derivative set are required, run the construction at half the radius and recenter occupied balls. For \(\alpha<n^{-1/2}\) the ordinary ball estimate already suffices since \(n\le n^{2/3}\alpha^{-2/3}\). The fixed-radius logarithm is \(o(n)\).

### 3.2. Stability and classification

Unique halving and symmetry imply the polarization in (3.2). The average in (3.3) follows by differencing and averaging over the base point. A nontrivial bicharacter gives a proper radical of index at least five. A pure nontrivial character has zero mean. Both statements apply on \(G^2\).

For \(f=\Delta_a V\), unimodularity turns the squared third-difference error into a lower bound \(1-\lambda^2/2\) on the real part of the mean of every second difference of \(f\). Averaging increments gives the real number \(\sum_\chi|\widehat f(\chi)|^4\). Parseval yields a frequency with squared modulus at least \(1-\lambda^2/2\). The squared distance to its best phase multiple is at most \(2-2\sqrt{1-\lambda^2/2}\le\lambda^2\). In the identity for \(\Delta_{a+b}\), translation changes the candidate character by a scalar. The two candidates are within \(3\lambda<\sqrt2\), which forces equality of frequencies. In particular \(B(a,b)=\omega(a)(b)\) is additive in each input in the character sense. A further difference doubles the error. Interchanging \(a,b\) shows that the ratio \(B(a,b)/B(b,a)\), a character of \(b\), stays within \(4\lambda<\sqrt2\) of one. Orthogonality forces symmetry. Finally
\[
 \big|\mathbb E_x\Delta_a(V/q_B)(x)\big|^2
 =|\widehat{\Delta_a V}(\omega(a))|^2\ge1-\lambda^2/2.
\]
Averaging this and repeating the Parseval argument recovers the same error \(\lambda\) for \(V\) up to a quadratic, character and phase.

For Proposition 3.3 the \(L^2\) norms of the two paired products are one and their inner product is \(X(u)\), because the four factors \(\sqrt n\) cancel the probability normalization on \(G^2\). The second product is conjugated. Aligning phases costs at most \(\sqrt{2\kappa}\). In replacing the four factors, independence within each pair makes the total cost at most \(\sum_i\|f_i-V_i\|_{L^2}\le2\sqrt\kappa\). After this replacement all factors have modulus one, so each difference multiplies the error by at most two. The restriction of \(L_i\) to each other kernel is onto, giving the full uniform hypothesis of Lemma 3.2 with \(\lambda=32\sqrt\kappa\).

The product of the candidate phases on \(G^2\) is within \(4\sqrt\kappa+4\cdot32\sqrt\kappa=132\sqrt\kappa\) of a unit constant. The mean gap and normalization at zero force the product to be one. The mixed polarization yields \(B_3=B_4\), each axis gives \(B_1=B_2=B_3^{-2}\), and the two character equations are \(\chi_1\chi_3\chi_4=1\) and \(\chi_2\chi_3\chi_4^{-1}=1\). These are exactly (3.4). In the direct sum of four slots the angular error is at most \((1+2\cdot32)\sqrt\kappa\), within the stated \(100\sqrt\kappa\).

Conversely the phases in (3.4) have product one on every cell. A perpendicular replacement divided by \(h_i\) has mean zero. For two replacements pair independence gives zero again. Distinct tuples differ in a slot with inner product at most \(1/\sqrt5\) in modulus, so distances modulo phase in that slot are at least \(\sqrt{2-2/\sqrt5}\). This gives disjoint angular neighborhoods.

### 3.3. Multiplicity and phase of the squarefree coefficient

The independent generator-pair values of \(B\) give exactly the product in (3.5). Recovering the polarization and then the characters from a tuple proves injectivity of the parametrization. For a cyclic group there are \(n\) distinct symmetric bicharacters and \(n^2\) choices of the last two characters. Individual normalized characters multiply to one over \(G\) by pairing inverses. The product of \(q_B\) over \(G\) is both an \(n\)-th root and a cube root of unity, hence one. The substitution \(z_i(x)\mapsto\phi_i(x)z_i(x)\) therefore preserves the squarefree coefficient, fixes \(X\) and takes \(A_h\) to \(A_0\). Thus all \(n^3\) local contributions have the same sign and size in the cyclic case. Dividing (2.1) by \(p^4|\mathcal H|\) gives (3.6).

## 4. Interpolation and connected patterns, pages 8–9

One has \(A_0=n^{-2}\prod_i\sum_x z_i(x)=n^2\int\prod z_i\,d\nu_0\), and the corresponding formula for \(X\) uses \(\nu\). The \(n^{2n}\) cancels in the coefficient functional. For each of the four columns, given \(m\) distinct marked labels, the normalized completion factor is
\[
 p^{-1}\frac{(n-m)!}{n^{n-m}}=U_m.
\]
Thus \(\binom nm U_m^4 n^{-m}W_m=U_m^3W_m/m!\). Expanding the signed row laws leaves \(H_j\) and four factors \(U_j/U_m=\prod_{i=j}^{m-1}(1-iu)\). This recovers both identities in (4.2) and explains the power three in the later denominator.

Within one column the sign sum of permutations preserving every fiber is zero if any fiber has at least two elements and one otherwise. Sorting by cycle partition gives the stated weights. Weights and signed integrals factor over components of the full pattern, so the labelled exponential formula gives (4.3), even though the actual \(W_m\) vanish beyond \(n\). The logarithm is formal.

For a block of size \(s\), imposing the zero-sum condition on the frequencies leaves \(s-1\) free characters. Orthogonality gives the normalization \(n^{1-s}\). The transform of \(\mu\) is exactly the indicator of the two displayed row equations with the zero row excluded. Thus each pattern integral is nonnegative and bounded by its counterpart with \(\nu\). For a positive integral choose a surviving assignment. Each row has at least three nonzero entries by invertibility of any two directions on the dual group. Each nonzero entry has a companion in its block.

I checked two possible sources of lost powers of \(n\) in the graph argument.

1. **Cut vertices and orders.** In a component split by removing \(v\), sum the row equations over one resulting part. A block with a nonzero entry in that part either contributes zero or contributes the negative of the frequency at \(v\) times its direction. Its nonzero support away from \(v\) cannot meet two parts, since it forms a clique. Every part has a neighbor of \(v\), so the resulting relation is nonempty and uses at least three directions. The subsets of directions at \(v\) for distinct parts are disjoint, impossible with four directions. A connected graph of size at least three without a cut vertex contains a cycle. The proposed insertion of paths works because each remaining piece attaches at two distinct vertices, and insertion preserves the relative order of previously ordered vertices. At a row with \(a\) earlier shared columns the conditional success probability is at most \(n^{-\min(2,a)}\). For the reverse order the corresponding count \(b\) satisfies \(a+b\ge3\), even when some columns contribute to both. Internal vertices have \(a,b\ge1\), so the two orders have combined exponent at least \(3(s-2)+4=3s-2\). For \(s=2\) one row already forces the second board point, giving exponent two.
2. **Joining components.** Retain only the equalities between nonzero incidences and condition on them separately in each component. The independent row laws here are \(\nu\). Each component admits a common translation of all its cells by \(G^2\), so every individual label, including one at a zero incidence, is uniform. The full pattern induces a connected graph of these components. Retain one equality for each edge of a spanning tree and discard the other restrictions for an upper bound on probability. Integrate out a leaf first, paying exactly \(1/n\) whatever the rest of the tree does. Iterate. No joint independence of labels within a component is required.

Together the exponents sum to at least \(3m/2-h+h-1\) for \(h\) components. Rounding up, reducing the exponent of \(1/n\) by \(m\) when we multiply by \(n^m\), and using \(\sum_\pi|w(\pi)|=(m!)^4\) proves (4.4). The zero mass gives \(C_1=0\), and \(n^2[H_2-(1-u)^4]=-3+4u-u^2\) gives \(C_2\).

## 5. Arithmetic and convergence, pages 10–11

The Smith form gives \(n^{2m-r}\prod_i\gcd(n,d_i)\) solutions among \(n^{2m}\) inputs. Each attack row has Euclidean norm at most two. Hadamard bounds an \(r\)-row nonzero minor by \(2^r\), and the determinantal divisor \(\prod_i d_i\) divides it.

For a subset \(S\), the finite group \(L/\langle S\rangle_{\mathbb Z}\) for the saturated lattice \(L\) has invariant factors \(d_i\). Its homomorphisms into \(\mathbb Z/n\) count the frozen weight, without a factor for any free directions. For fixed \(L,\alpha\) the contributing subsets are exactly the rationally spanning subsets of the allowed list in \(\ker\alpha\). In the fiber of any fixed greedy basis the other elements in the span of the earlier basis elements are freely optional, and every other nonbasis element must be absent. Hence the alternating sum per basis is zero or \((-1)^r\). Each independent \(r\)-subset determines \(L\) and permits at most \(2^r\) choices of \(\alpha\), applying the minor bound to that subset. This proves (5.2), including for composite board sizes.

For each fixed \(m,n\), one progression preserving all Smith factors through \(m\) preserves every frozen gcd. Eventually its board size \(n'\) is at least \(m\). At \(z=1/n'\) the frozen logarithm coefficient is exactly the actual \(C_m\). A nonzero earlier Laurent term would dominate along this sequence and contradict (4.4) or the explicit \(C_2\). This gives the stated divisibility and exponentiation proves polynomiality of \(W_m\). The progression length need have no uniform bound in \(m\).

The weighted coefficient norms satisfy
\[
 \|H_a\|_{(m)}\le e^{4m},\qquad
 \|W_m/m!\|_{(m)}
 \le (2\cdot16\cdot e^4)^m\,m^m/m!
 \le B_0^m,\quad B_0=32e^5.
\]
Here \(2^m\) is the sum of the binomial coefficients, \(16^m\) bounds the fourth powers, and division by \(z^m\) costs \(m^m\) after cancellation. Polynomiality justifies monotonicity of the norms for different indices. The \(2^{m-1}\) ordered compositions in the logarithm give the \((2B_0)^m\) bound.

Take \(\rho=(32B_0)^{-2}\). For \(|z|\le\rho/m\),
\[
 \sum_{a=2}^m 8^a |C_a(z;n)/a!|
 \le \rho^{-1}\sum_{a=2}^\infty (16B_0\sqrt\rho)^a<\infty.
\]
In obtaining \(W_m/m!\) use the exponential of the polynomial in \(t\) truncated in the exponent at \(a=m\). Its coefficient of \(t^m\) is unchanged, and its maximum modulus on \(|t|=8\) is bounded by the exponential of the last display. Thus \(W_m/m!=O(8^{-m})\) uniformly. The denominator costs at most \((1-\rho)^{-3m}<2^m\). Cauchy's estimate on the resulting disk for \(b_m\), using \(mu/\rho\le1/2\), bounds the Taylor remainder by \(2C4^{-m}(mu/\rho)^2\) for an absolute \(C\). The constant and linear coefficient tails beyond \(\delta n\) cost \(O((1+n)4^{-\delta n})\) for fixed \(\delta\). This justifies passing to infinite sums separately in the first two powers of \(z\), with total error \(O(n^{-2})\). No common disk for all \(m\) or evaluation of \(b_m(1/n;n)\) for \(m>n\) enters the proof.

### An explicit compatible choice of parameters

To test for circular dependencies, I used the above \(B_0,\rho\) and the following constants in the four-slot application.
\[
 \delta=10^{-15}<\rho/2,\quad \eta=10^{-6},\quad
 \kappa=\eta^2/40000,\quad \gamma=\kappa/100,\quad
 \varepsilon=\gamma^4,\quad R=\gamma^{-3},\quad
 \tau=\gamma^{14}/4 .
\]
Here \(100\sqrt\kappa=\eta/2\), \(32\sqrt\kappa<1/10\), and \(132\sqrt\kappa\) is well inside the phase gap. Also \(H(\delta)+\delta\log3<37\delta\), \(\eta^2=1000\delta\), and \(5\gamma+32\eta^3<0.034\delta\). The comparison conditions (2.7) hold with equality. The smallest of the losses \(\eta^2/5,\delta\log(2)/2,\kappa,1/4,\kappa/4\) is \(25\gamma\), against at most \(9\gamma\) in radial and comparison costs. Taking \(\beta=\gamma^4/100\) in the volume estimate costs less than \(0.021\gamma\) per \(n\) apart from \(o(1)\). The tail bracket is \(48\gamma^{-40}\exp(-1/(2\gamma^2))\). These constants are deliberately inefficient. They exhibit one fixed cutoff working in both the localization and analytic estimates.

## 6. First correction, pages 11–12

A cross has \(4n-3\) cells. Two nonattacking centers yield \(4\cdot3=12\) distinct pair intersections by invertibility of any two different directions. A duplicate would be a center in the other cross. This gives (5.4). Three crosses exclude \(12n-45+I\) cells by inclusion-exclusion. In counting their common intersection the point cannot be a center, and the three directions must be distinct. The direction cycle from the displayed map and a reordering reduce all \(24\) assignments to the given triple. The horizontal and vertical points require \(a\ne0\) and \(b\notin\{0,a,-a\}\). The diagonal point must avoid the five stated values of \(c\). The only possible coincidences are \(b=2a\) and \(b=a/2\), each costing one fewer prohibition. These cases are distinct and admissible even for nonunit \(a\), since \(2,3\) are units. Thus the correction to \(H_3(1-12u+45u^2)\) is
\[
 -\frac{24n^2(n-1)((n-3)(n-5)+2)}{n^8}
 =-24u^3(1-u)(1-8u+17u^2).
\]

I separately enumerated ordered placements with the first cell fixed to zero by translation, using bit sets of cells whose four labels all differ from those of each prior cell. Multiplying by \(n^2\) gives these direct integer counts. They match (5.4)–(5.5).

| \(n\) | \(n^4H_2\) | \(n^6H_3\) | \(n^8H_4\) |
|---:|---:|---:|---:|
| 5 | 200 | 600 | 1,200 |
| 7 | 1,176 | 12,936 | 58,800 |
| 11 | 9,680 | 493,680 | 15,333,120 |
| 25 | 330,000 | 146,190,000 | 53,931,180,000 |

Independent integer polynomial arithmetic using (4.2) gave
\[
 \begin{aligned}
 H_3&=1-12u+53u^2-96u^3+54u^4,\\
 H_4&=1-24u+242u^2-1296u^3+3807u^4-5568u^5+2838u^6,\\
 W_2&=-3+4u-u^2,\\
 W_3&=48u-240u^2+352u^3-192u^4+32u^5,\\
 W_4&=27-480u+2400u^2+O(u^3),\\
 W_4-3W_2^2&=-408u+2334u^2+O(u^3).
 \end{aligned}
\]
The arithmetic progression argument promotes the \(H_j\) identities to frozen polynomials. By divisibility, \(C_a\) for \(a\ge5\) has no constant or linear term. The first-order term from the exponential divided by \(g(t)=e^{-3t^2/2}\) is \(2t^2+8t^3-17t^4\). The factor \(U_m^3\) contributes \(3m(m-1)/2\) in degree one, hence \((3/2)t^2g''(t)/g(t)\). At \(t=1\) these two contributions are \(-7\) and \(9\), giving \(+2\). Equations (4.1), (3.6) and (1.1) then yield the claimed relative expansion.

## Clarifications recommended

- Carry the assumption \((|G|,6)=1\) explicitly into Section 4. Section 3 says “in this section” and Section 5 restates the cyclic restriction. The pairwise invertibility used in Lemma 4.1 is essential. For example, if one read that lemma as extending to \(G=\mathbb Z/2\), its formula for \(H_2\) would be negative while the actual probability is zero. This does not affect the theorem's range.
- In the cut-vertex argument on page 9, say that the **nonzero support of a block away from \(v\)** meets only one part. Zero-frequency members of that block need not be in that part.
- On page 11, insert the one-line Cauchy bound on the exponential truncated at \(a=m\), as in Section 5 of this report. This makes it clear why the shrinking disks do not obstruct the use of radius eight in the separate variable \(t\).
- On page 12, show \(W_4=27-480u+O(u^2)\) before subtracting \(3W_2^2\). This makes the sign and size of the first correction particularly easy to check.
- The symbol \(e_n\) on page 7 would benefit from a definition, and the reference to mixed cubic moments at the start of Section 2 appears unnecessary in the short proof.
