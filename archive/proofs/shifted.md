# Uniform enumeration with two arbitrary diagonal shifts

Let \(G=\mathbb Z/n\mathbb Z\), \((n,6)=1\), \(n\ge5\), \(p=n!/n^n\), and \(F=p^{-1}1_{\rm perm}\) on \(G^n\). For arbitrary vectors \(u,v\in G^n\), write \(w_i=(u_i,v_i)\) and
\[
 R(u,v)=\mathbb E_{a,b\in G^n} F(a)F(b)F(a+b+u)F(a-b+v).
\]
The two inputs are uniform and independent. Thus the number of successful ordered pairs of permutations is \((n!)^4 R(u,v)/n^{2n}\). The exact answer is zero unless \(\sum_i w_i=0\), by summing the columns. Assume this condition throughout.

Define
\[
 \begin{split}
 g&=\gcd\big(n,\{u_i-u_1,v_i-v_1:1\le i\le n\}\big),\\
 W&=n^{-2}\sum_{i<j}\left(1_{w_i=w_j}
 -\sum_{f\in(u,v,u+v,u-v)}1_{f_i=f_j}\right).
 \end{split}
\]
The inner sum counts all four forms with multiplicity. Each summand in parentheses is \(-3,-1\) or \(0\), so \(-3/2\le W\le0\). These are the pair weights in [the sparse calculation](fourier_sparse.md#5-fourier-consequence).

**Theorem.** Uniformly over all such shifts,
\[
 \boxed{R(u,v)=n^2 g\,e^W\left(1+O(n^{-1/2})\right).} \tag{1}
\]
In particular the two sum conditions suffice for existence once \(n\) is sufficiently large. A positive \(\liminf\) for \(R(u,v)/n^3\) along a sequence as \(n\to\infty\) is equivalent to bounded \(n/g\). Equivalently, all shifts lie in a coset of \(H^2\) for some subgroup \(H\le G\) of bounded order.

There is a sharper formula. Use the four vectors
\[
 b_1=(1,1),\qquad b_2=(1,-1),\qquad b_3=(1,0),\qquad b_4=(0,1).
\]
For a two-element position set \(E=\{a,b\}\) and \(1\le j\le4\), let \(h_{E,j}\) be the largest divisor \(h\mid n\) such that for some \(c\in(\mathbb Z/h)^2\), \(A\in\mathbb Z/h\),
\[
 w_i=c\ (i\notin E),\qquad w_a=c+A b_j,\qquad w_b=c-A b_j\pmod h.
\]
The conditions are closed under least common multiples, as is also seen from the subgroup argument below. Put \(d_{E,j}=h_{E,j}/g\). Then
\[
 \boxed{\frac{R(u,v)}{n^2g\,e^W}
   =1-\frac1n\sum_{E,j:\ d_{E,j}>1}
       \left(d_{E,j}1_{d_{E,j}\mid g}-1\right)+O(1/n).} \tag{2}
\]
For example, take \(n=P^2\) for primes \(P\ge5\), \(u=(P,-P,0,\ldots,0)\) and \(v=0\). Then \(g=P\), and the only nontrivial ratio is \(d_{\{1,2\},3}=P\). The relative error in (1) is \(-1/P+O(1/P^2)\), so its exponent is sharp. For prime \(n\) the error in (1) is \(O(1/n)\).

The proof gives two additional conclusions.

* The ordinary sparse Fourier sum, after multiplication by \(g\), determines the full answer up to exponentially small normalized error whenever the shifts, after removing their common divisor, stay a positive fractional Hamming distance from constant modulo every remaining prime. Section 3 gives a quantitative inverse statement at any fixed power of \(1/n\).
* For any fixed integer \(q\ge0\), one can compute \(R(u,v)/(n^2g)\) up to \(O_q(n^{-q-1})\) with integrals over at most \(2q+2\) positions. Section 5 gives the finite formula. Its coefficients may depend on the shifts.

## 1. Localization of a product of different tensors

Write \(L(x,y)=(x,y,x+y,x-y)\), \(s_i=(0,0,u_i,v_i)\), and let \(P_i\) be the law of \(L(x,y)+s_i\) for independent uniform \(x,y\). Let \(P_*\) be the product law of four independent uniforms. Following [coefficient localization](contour.md), put
\[
 X_i(z)=\sum_{x,y\in G}\prod_{j=1}^4 z_j(L_j(x,y)+s_{ij}),\qquad
 \mathcal C(P)=n^{-2n}\left[\prod_{j,x}z_j(x)\right]P.
\]
Then \(p^4 R=\mathcal C(\prod_i X_i)\).

Consider tuples \(h\) indexed by \(t,r,s\in G\) and \(c=(c_1,c_2)\in G^2\), with \(c=t w_i\) for at least one \(i\). Their blocks are
\[
 h_j(x)=n^{-1/2}e_n(q_j x^2+\ell_j x),\quad
 q=(-2t,-2t,t,t),\quad
 \ell=(-r-s-2c_1-2c_2,-r+s-2c_1+2c_2,r,s),
\]
where \(e_n(z)=\exp(2\pi\mathrm i z/n)\). Define
\[
 \begin{split}
 (\alpha_i,\beta_i)&=t w_i-c,\qquad
 \lambda_i=(2(\alpha_i+\beta_i),2(\alpha_i-\beta_i)),\\
 \gamma_i&=e_n\big(t(u_i^2+v_i^2)+r u_i+s v_i\big).
 \end{split}
\]
The product of the four phases \(\sqrt n h_j\) on row \(i\) is \(\gamma_i e_n(\lambda_i\cdot(x,y))\). Call a row aligned if \(t w_i=c\). Set
\[
 A_h(z)=\prod_j\langle z_j,h_j\rangle,\qquad
 A_{ih}=1_{t w_i=c}\,\gamma_i A_h,\qquad B_{ih}=X_i-A_{ih}.
\]
Use \(\langle z,h\rangle=\sum_x z(x)\overline{h(x)}\). For small fixed \(\delta>0\) put
\[
 T_h(z)=\sum_{I\subset[n],\ |I|\le\delta n}
       \prod_{i\notin I}A_{ih}(z)\prod_{i\in I}B_{ih}(z).
\]
There is an absolute \(b>0\), depending only on the fixed cutoff, such that
\[
 \mathcal C\Big(\prod_i X_i\Big)=\sum_h\mathcal C(T_h)+O(e^{-(4+b)n}). \tag{3}
\]

Here are the details of the changes to [the contour proof](contour.md). Use the union of all derivative sets in each block. Each tensor is obtained from the original by coordinate translations, so taking this union multiplies covering numbers by at most \(n\). Every \(h_j\) is represented up to phase by such a derivative at an aligned row. Thus the polytope, contour identity, Jacobian and volume bound there apply unchanged, with comparison (6) valid simultaneously for all \(X_i,A_{ih},B_{ih}\). Every \(X_i\) has norm at most one.

For an individual row, translating the last two coordinates in [the stability lemma](structure-gradient-stability.md#s2-a-stable-inverse-theorem-for-near-equality) gives exactly the displayed candidates with \(c=t w_i\), up to scalar phases on each block. Distinct candidates differ in some block by a nonconstant quadratic or linear phase and therefore have inner product of modulus at most \(1/\sqrt5\) in that block. The angular neighborhoods of small radius \(\eta=\delta^{2/5}\) are disjoint. Outside all neighborhoods, if the moduli are close to uniform, every \(|X_i|\) on the unit directions is at most \(1-\kappa(\eta)\). Otherwise the same geometric mean saving as in the contour proof applies. The estimate (7) there for a distant \(T_h\) uses only \(|A_{ih}|\le |A_h|\) and \(|B_{ih}|\le2\) on unit directions.

Inside the neighborhood of \(h\), write \(U\) for the unit directions and \(V,\gamma\) for the radial product and small comparison error of that proof. On an aligned row the terms with one or two perpendicular factors vanish by pairwise independence after removing the constant phase. Thus \(|B_{ih}(U)|\le5\eta^3\). On an unaligned row \(X_i(h)=0\), so expansion in perpendicular factors gives \(|B_{ih}(U)|=|X_i(U)|\le15\eta\). Here \(A_{ih}=0\) identically. Consequently
\[
 \frac{|\prod_i X_i(z)-T_h(z)|}{V^n}
 \le 2^{-\delta n}\prod_i\frac{|A_{ih}(z)|+2|B_{ih}(z)|}{V}
 \le 2^{-\delta n}(1+5\gamma+10\eta^3)^n .
\]
Indeed the factor for each unaligned row is at most \(30\eta+2\gamma<1\). This proves the required replacement for (8) there. The radial and tail estimates absorb the polynomial number of tuples. This proves (3) uniformly.

## 2. The local sums and rows with forced support

For each \(t\) let \(d_t=n-\max_c|\{i:t w_i=c\}|\). If \(d_t\le\delta n\), the maximizing \(c\) is unique. Use this \(c\) and put \(D_t=\{i:t w_i\ne c\}\). All other choices give \(T_h=0\), since every unaligned row is forced into \(I\). Define row measures
\[
 \nu_{ti}=\begin{cases}
 P_i-P_* & i\notin D_t,\\
 e_n(\lambda_i\cdot(x,y)) P_i & i\in D_t.
 \end{cases}
\]
In the second line \(x,y\) are the first two coordinates. Let \(I_A\) mean the indicator of injectivity in each column on the positions of \(A\). Write
\[
 U_m=\frac{n^m}{(n)_m},\quad M_t(A)=\int I_A\prod_{i\in A}d\nu_{ti},\quad
 S_t=\sum_{D_t\subseteq A,\ |A|\le\delta n} U_{|A|}^4 M_t(A),\qquad
 Q=\sum_i(u_i^2+v_i^2).
\]
The empty integral is one. Then
\[
 \frac{R(u,v)}{n^2}
 =\sum_{t:\ d_t\le\delta n}e_n(tQ)S_t+O(e^{-b n}). \tag{4}
\]
Indeed substitute \(z_j(x)\mapsto\sqrt n h_j(x)z_j(x)\) in \(T_h\). The extracted monomial is fixed because the first two power sums vanish. After division by \(n^2\) per row and removal of \(\gamma_i\), the aligned \(A_{ih}\) gives \(P_*\), and every \(B_{ih}\) gives \(\nu_{ti}\). The product of the \(\gamma_i\) is \(e_n(tQ)\) by balance. Averaging the other positions against \(P_*\) turns each normalized permutation indicator into \(U_{|A|}\) times injectivity on \(A\). Summing over \(r,s\) gives \(n^2\). Finally \(p^4\ge e^{-4n}\).

The coherent parameters form
\[
 K=\{t:t w_i=t w_1\text{ for every }i\},\qquad |K|=g .
\]
For \(t\in K\), \(tQ=(t w_1)\cdot\sum_i w_i=0\), and \(S_t=S_0\). The contribution to (4) is exactly \(g S_0\). By the Fourier interpretation in [the sparse calculation](fourier_sparse.md#5-fourier-consequence), \(n^2S_0\) is the sum over the ordinary balls about constant frequency pairs, and \(S_0=e^W+O(1/n)\). No parameter has \(d_t=1\), since \(\sum_i(t w_i-c)=0\).

### Uniform bound with prescribed positions

For fixed sufficiently small \(\delta\), there are absolute constants \(C,c_0>0\) such that
\[
 \begin{split}
 \sum_{D_t\subseteq A,\ |A|=m} U_m^4|M_t(A)|&\le C e^{-c_0m}
       &&(m\le\delta n),\\
 |S_t|&\le C^{d_t}(d_t/n)^{\lceil d_t/2\rceil}
       &&(1\le d_t\le\delta n).
 \end{split} \tag{5}
\]
In particular for fixed \(D\ge1\), \(|S_t|=O_D(n^{-\lceil D/2\rceil})\) whenever \(d_t\ge D\) in this range.

To verify this, use the projection decomposition and the notation for active labels in [Sections 2–4 of the sparse proof](fourier_sparse.md#2-projection-weights). For each specified \(A\), integrating \(\prod_j F\) with the rows \(\nu_{ti}\) on \(A\) and \(P_*\) elsewhere gives \(U_m^4 M_t(A)\). All rows of \(A\) have zero mass and must be active. At ordinary rows in \(A\setminus D_t\) at least three columns must be active. At a prescribed row in \(D_t\) at least one must be active. Once these conditions hold, the product-law subtraction vanishes and the character weights have modulus one, so the same absolute projection bound applies.

Write \(d=d_t\). Remove only isolated full pairs of ordinary rows. Suppose there are \(a\) such pairs, leaving \(r\) ordinary and \(d\) prescribed vertices, so \(m=2a+r+d\). Put \(N=r+d\), let \(s\) be the number of singleton active labels, and use \(k_i,t_i,z_i\) of the random exposure argument there (number of active labels, number of repeated active labels, and positive part of two minus the number already seen). The deficit for a residual row is now
\[
 1+1_{i\in D_t}-\mathbb E z_i+(k_i-t_i)/2 .
\]
At an ordinary row this is at least \(1/6\) except when the row has just one neighbor and all its active labels repeat there, in which case it is zero. At a prescribed row it is at least \(1/2\) when \(k_i=1\), and at least one when \(k_i\ge2\). For \(t_i\le2\) the latter estimates follow from \(\mathbb E(2-z_i)\ge t_i/2\). For \(t_i\ge3\) the witness argument of the sparse proof gives \(\mathbb E z_i\le1\). Exceptional ordinary rows inject into their nonexceptional neighbors as before, and any prescribed neighbor of such a row has at least three active labels. Hence the deficits sum to at least \(r/12+d/2\). In particular
\[
 \mathbb E\sum_i z_i\le r+2d+s/2-r/12-d/2 .
\]

Let \(B\) be the floor of this last upper bound capped at \(2N\). The averaging over orders in the sparse proof bounds the number of residual assignments by \(C_1^N n^{2N}(N/n)^{2N-B}\). There are at most \(n^{2a+r}/(2^a a!r!)\) choices of ordinary positions and their pairs. The prescribed positions are fixed. Including the choices of active sets, the pair probabilities and the singleton bound (4) of that proof gives the following bound at each \(s\),
\[
 \frac{C_2^m}{a!}\frac{n^r}{r!}
       (m/n)^{2N-B+\lceil s/2\rceil}
 \ \le\ \frac{C_3^m}{a!}
       (m/n)^{\lceil d/2+r/12\rceil}. \tag{6}
\]
We used \(m^r/r!\le e^m\). The number of choices of \(s\) is absorbed into \(C_3^m\). For \(N=0\) the residual factor is one.

Choose a small fixed upper cutoff \(\delta_0\) so that \(C_3 e^2\delta_0^{1/12}<1/2\). The factorial and geometric sums in (6) give the first part of (5), even with a fixed exponential weight in \(m\). For the second part extract \((d/n)^{\lceil d/2\rceil}\) and bound \((m/d)^{\lceil d/2\rceil}\le e^{2a+r}\), and the remaining power of \(m/n\) by \(\delta_0^{r/12-1}\). Summation proves (5) with a constant independent of further decreases in \(\delta\). For the stated fixed-\(D\) consequence one can instead extract \(n^{-\lceil D/2\rceil}m^{\lceil D/2\rceil}\) in (6) and sum the remaining geometric and factorial bounds.

## 3. An inverse criterion for the contribution beyond the coherent parameters

Let \(N_0=n/g\), \(w'_i=(w_i-w_1)/g\in(\mathbb Z/N_0)^2\). Define
\[
 \Delta=\min_{\substack{P\mid N_0\\P\ {\rm prime}}}
       \left(n-\max_z|\{i:w'_i=z\bmod P\}|\right),
\]
with the minimum \(+\infty\) when \(N_0=1\). Then \(\Delta=\min_{t\notin K}d_t\). Indeed \(t w_i=t w_j\) is equivalent to \(w'_i=w'_j\) modulo \(N_0/\gcd(N_0,t)\). Every nontrivial such modulus has a prime divisor, and each prime divisor occurs as a modulus. Consequently (4)–(5) give
\[
 \left|\frac{R}{n^2g}-S_0\right|
 \le O(e^{-b n})+
 \frac1g\sum_{\substack{t\notin K\\d_t\le\delta n}}
 C^{d_t}(d_t/n)^{\lceil d_t/2\rceil}. \tag{7}
\]
If \(\Delta\ge\epsilon n\) for some \(\epsilon>0\) the error is \(O_\epsilon(e^{-b_\epsilon n})\) by the first part of (5). At any fixed \(D\ge1\), \(\Delta\ge D\) implies error \(O_D(g^{-1}n^{1-\lceil D/2\rceil})\). Thus an excess larger in magnitude than this bound forces constancy outside fewer than \(D\) rows modulo some prime of the quotient. For \(g=1\) this directly estimates the entire complement of the ordinary sparse Fourier balls, divided by \(n^2\).

## 4. The two exceptional rows and the arithmetic correction

For \(d_t=2\), \(E=D_t=\{a,b\}\), we will use
\[
 S_t=e^W M_t(E)+O(n^{-2}). \tag{8}
\]
This is the order-zero case of the connected calculation in Section 5. For clarity, a direct proof follows. By (6), terms with \(r\ge1\) contribute \(O(n^{-2})\), by extracting two powers of \(m/n\) and summing. The same holds if either prescribed row has at least two active labels. In that case its deficit has an additional \(1/2\), of which at most \(1/12\) is needed for a neighboring exceptional ordinary row. Thus the exponent in (6) increases to at least \(\lceil d/2+r/12+1/3\rceil\).

When each prescribed row has a single active label, its character must be a function of that label or integration over the other coordinate gives zero. Write \(L_j\) also for its coefficient vector. Since \(\lambda_a=-\lambda_b\ne0\) and every pair of directions is invertible, the two labels must be in the same column \(j\), with \(\lambda_a=kL_j\), \(k\ne0\). Their joint character is
\[
 e_n(-k(s_{aj}-s_{bj}))\, e_n(k(y-z)),
\]
where \(y,z\) are these two labels. Fix the ordinary pairs and their values with no active collisions across pairs. Let \(B\) be their used labels in column \(j\), so \(|B|\le a_0\) if there are \(a_0\) pairs. Isolation requires \(y,z\notin B\). The probability of \(y=z\notin B\) is \(1/n+O(a_0/n^2)\). All fibers are then pairs, so (5) of the sparse proof gives the product of the ordinary pair signs times \(-1+O(C^m m/n)\). For \(y\ne z\) outside \(B\), the projection product is constant in \(y,z\), of size \(O(C^m m/n)\) by the two singleton labels and (4) there. The sum of \(e_n(k(y-z))/n^2\) over these choices has modulus at most \((a_0^2+n)/n^2\) by orthogonality. Thus only the equal case contributes to order \(1/n\).

Summing the signed probabilities of the ordinary pair assignments gives \(e^W+O(1/n)\) by the matching calculation in Section 4 of the sparse proof. Omitting the two prescribed rows changes the exponent by \(O(1/n)\), and the cutoff is only reduced by two. The absolute probabilities at \(a_0\) pairs sum to at most \(C^{2a_0}/a_0!\), so all errors above sum to \(O(n^{-2})\). We have shown
\[
 S_t=-\frac{e^W}{n}\sum_{j,k:\ \lambda_a=kL_j}
 e_n(-k(s_{aj}-s_{bj}))+O(n^{-2}). \tag{9}
\]
To recognize (8), expand the two-row injection test in \(M_t(E)\) by inclusion-exclusion. The unrestricted term is zero. Each single equality contributes precisely the corresponding negative character in (9) divided by \(n\), since the difference of the two board points is uniform. Two or more equalities have probability at most \(n^{-2}\) by pairwise invertibility.

### Summation over the quadratic parameter

For \(E=\{a,b\}\) and \(j\), let \(H_{E,j}\le G\) consist of the \(t\) such that all \(t w_i\) off \(E\) have one common value \(c\), and \(t w_a-c\in G b_j\). Then \(t w_b-c=-(t w_a-c)\) by balance. These are additive constraints and \(K\le H_{E,j}\). Its order is precisely \(h=h_{E,j}\) from the statement, since membership of \(n/h'\) for a divisor \(h'\mid n\) is exactly the congruence condition there modulo \(h'\). For \(t\in H_{E,j}\setminus K\), we have \(D_t=E\) and \(\lambda_a\) is a nonzero multiple of \(L_j\). Conversely these conditions imply membership in \(H_{E,j}\setminus K\), by the formula for \(\lambda_a\). These sets are disjoint, since \(n-2>n/2\) and the direction \(j\) is unique.

Fix \(H=H_{E,j}\) of order \(h\), and take \(A\) as in the congruence condition modulo \(h\). At \(t=(n/h)\ell\) the multiple \(k\) is \((n/h)\ell A\) times \(4\) for \(j=1,2\), or times \(2\) for \(j=3,4\). Also \(tQ=(t w_a-c)\cdot(w_a-w_b)\) by balance. It follows that
\[
 e_n(tQ-k(s_{aj}-s_{bj}))=e_h(\ell\,\rho_j A^2),
 \qquad (\rho_1,\rho_2,\rho_3,\rho_4)=(4,4,-2,-2).
\]
Indeed \(w_a-w_b=2A b_j\bmod h\), and \(s_{aj}-s_{bj}\) is zero in the first two columns and \(2A\bmod h\) in the indicated last column. The kernel of \(\ell\mapsto \ell A\bmod h\) corresponds exactly to \(K\), whence \(\gcd(h,A)=g\). Summing the phase over \(H\setminus K\) now gives
\[
 h1_{h\mid A^2}-g=h1_{h\mid g^2}-g
 =g\left(d_{E,j}1_{d_{E,j}\mid g}-1\right).
\]
Here each \(\rho_j\) is a unit.

By (5), all \(d_t\ge3\) in (4) cost \(O(n^{-2})\) each. Together with (9) this proves the slightly more precise formula
\[
 \frac R{n^2g}=S_0-\frac{e^W}{n}
 \sum_{E,j:\ d_{E,j}>1}\big(d_{E,j}1_{d_{E,j}\mid g}-1\big)
 +O(1/(ng)). \tag{10}
\]
Substitution of \(S_0=e^W+O(1/n)\) gives (2).

Distinct subgroups in this list with order greater than \(g\) intersect in \(K\), so their nontrivial ratios \(d_{E,j}\) are pairwise coprime divisors of \(n/g\). There are at most \(\omega(n/g)\) of them, where \(\omega\) counts distinct prime factors. Those dividing \(g\) have sum at most their product, which divides \(\gcd(g,n/g)\le\sqrt n\). This proves (1), and more precisely the error there is \(O((1+\omega(n/g)+\gcd(g,n/g))/n)\).

On squarefree moduli the \(\omega(n/g)\) term can be necessary. Take \(n\) to be a product of distinct primes at least five. Assign disjoint pairs of rows to the primes. Set \(v=0\) and modulo each prime let \(u\) be \(1,-1\) on its assigned pair and zero elsewhere. The Chinese remainder theorem gives balanced shifts with \(g=1\). The nontrivial ratios are exactly those primes, each for its own pair and \(j=3\), so the relative correction is \(+\omega(n)/n+O(1/n)\).

As an exact check in the opposite arithmetic regime, let \(u=(a,-a,0,\ldots,0)\), \(v=0\), with \(a\) a unit modulo \(n\). Then
\[
 R(u,v)=R(0,0)/(n-1).
\]
Indeed, write the first two columns as \(x,y\) and put \(z=x+y\). Summing the quadratic identity over rows, the four permutation conditions imply \(2a(z_1-z_2+a)=0\), so \(z_2-z_1=a\). The shift therefore simply interchanges the first two entries of \(z\). Conversely this difference condition on an unshifted solution suffices. Under uniform simultaneous reordering of an unshifted solution, the difference is uniform on the \(n-1\) nonzero elements. The same calculation for a nonunit \(a\) only forces the difference modulo \(n/\gcd(n,a)\), which explains why this exact check is specific to units.

## 5. A finite formula to every fixed precision

This section strengthens the asymptotic without assuming the shifted laws are identical. We give details so that the normalization and the cost of summing over \(t\) remain explicit.

For a nonempty set \(B\) of rows define \(C_t(B)\) by the moment identity
\[
 M_t(A)=\sum_{\pi\ {\rm partition\ of}\ A}\prod_{B\in\pi} C_t(B).
\]
This determines the connected coefficients recursively. Write \(r=|B\setminus D_t|\), \(d=|B\cap D_t|\), \(m=r+d\). Singletons have coefficient zero. For \(m\ge2\) we claim
\[
 |C_t(B)|\le (m!)^4
 \begin{cases}
 n^{-m-\lceil m/2-1\rceil},&d=0,\\
 0,&d=1,\\
 n^{-r-\lceil m/2\rceil},&d\ge2.
 \end{cases} \tag{11}
\]

### Proof of the connected bounds

Use [the connected expansion](connected.md#signed-measure-and-logarithm) on these particular rows. Each term imposes equalities according to four partitions. The full equality graph is connected and the sum of the absolute combinatorial weights is at most \((m!)^4\). Fourier expansion of the equalities requires the frequencies in each column to sum to zero separately within each block of that column. At row \(i\) the frequencies \(\xi_{ij}\) must satisfy
\[
 \sum_j\xi_{ij}L_j=-\lambda_i .
\]
For ordinary rows \(\lambda_i=0\) and the all-zero row is excluded by \(P_i-P_*\). For prescribed rows \(\lambda_i\ne0\). Shifts only add phases of modulus one. Dropping these phases and the exclusion of zero rows leaves at most the number of solutions for the unshifted homogeneous system, because a nonempty affine solution space is a translate of the kernel. Thus the absolute integral for each pattern is bounded by the probability of its equalities on independent, unshifted board points.

For a contributing pattern fix one witnessing assignment of frequencies, retaining the exclusion of zero rows. Form a graph by making the rows with nonzero frequency in each block a clique. Each ordinary row is incident in at least three columns and each prescribed row in at least one. In every component the \(\lambda_i\) sum to zero, so none contains exactly one prescribed row. This proves the zero case of (11).

We measure a probability cost \(n^{-b}\) by its exponent \(b\). For a component with only ordinary rows the cost of the nonzero incidences is at least \(3r/2-1\), by the ordering argument in [the connected proof](connected.md#a-rank-saving-from-the-nonzero-fourier-relations). We show that for a component with \(r\) ordinary and \(d\ge2\) prescribed rows it is at least \((3r+d)/2\).

First consider the possibility that deleting a vertex \(v\) cuts off a nonempty connected piece \(A\) containing only ordinary rows. In the sum of the row relations over \(A\), all internal frequencies cancel. Each nonzero block meeting both \(A\) and \(v\) contributes the negative of its frequency at \(v\) times its direction, since a nonzero block is a clique. The resulting relation at \(v\) uses at least three distinct directions. If \(v\) were ordinary, the remaining directions at \(v\) would form a second nonempty zero relation, which cannot fit in the one remaining column. Thus \(v\) is prescribed. The incidences inside \(A\cup\{v\}\), including those from \(A\) to \(v\), satisfy the ordinary zero relations even at \(v\). The ordinary component bound gives cost at least
\[
 3(|A|+1)/2-1=3|A|/2+1/2.
\]
It holds also conditional on the point at \(v\), by joint translation invariance of these internal unshifted equalities. Delete the rows of \(A\) and their incident blocks of nonzero frequencies. At \(v\) the deleted frequencies sum to zero with their directions, so its remaining relation is unchanged. The remaining component stays connected. Repeat until no such piece exists.

Now add a new vertex joined to every prescribed row of the remaining component. This enlarged graph has no cut vertex. Removing the new vertex leaves the connected component, and on removing any old vertex each remaining piece meets a prescribed row. As in the connected proof, order the vertices with the new vertex first, one of its neighbors last, and every internal vertex having both an earlier and a later neighbor. To prescribe the endpoints, start with a cycle through their edge and order the path complementary to that edge. Repeatedly insert paths between two distinct ordered attachments of any remaining piece, which exist by the absence of a cut vertex.

Discard the new vertex from the order. Each ordinary row still has an earlier and a later neighbor. Exposing the remaining points in this order and in its reverse, a row with \(a\) distinct columns shared with earlier rows costs at least \(\min(2,a)\) in that order. Adding the two costs gives at least three for each ordinary row and at least one for each prescribed row. Take the better order and restore the previously removed pieces, proving the claimed bound for a mixed component.

Finally, if the graph of nonzero incidences has \(k\) components, the full connected pattern contains a tree of \(k-1\) additional equalities between components. These cost \(k-1\) by independent translations of the components and integration from the leaves, exactly as in the ordinary proof. For \(d=0\) this yields at least \(3m/2-1\). For \(d>0\) there is at least one mixed component, giving at least \((3r+d)/2\) in all. The exposure exponents are integers. This proves (11).

### Formula and error

For \(J\subseteq[n]\) define the ordinary polynomial and its truncated formal logarithm
\[
 G_J(z)=\sum_{A\subseteq J} M_0(A)z^{|A|},
 \qquad L_{J,q}(z)=[\log G_J(z)]_{\le2q+2},
\]
where brackets retain degrees up to the indicated bound. For \(d_t\le 2q+2\) let \(\mathcal B\) run over unordered families of disjoint subsets \(B\subseteq[n]\), each meeting \(D_t\), whose union \(U\) contains \(D_t\) and has \(|U|\le2q+2\). For \(D_t=\varnothing\) the only family is empty. Set
\[
 Z_{t,q}(z)=
 \sum_{\mathcal B} z^{|U|}
   \left(\prod_{B\in\mathcal B} C_t(B)\right)
   \exp L_{[n]\setminus U,q}(z).
\]
Finally let \(\mathcal D=z\,d/dz\), and let \(V_j\) be the polynomial of degree at most \(2j\) given by
\[
 V_j(m)=[x^j]\prod_{i=0}^{m-1}(1-ix)^{-4}.
\]
Polynomiality follows by taking the logarithm and using the power sums. The exponent here is four, since the rows already have specified indices.

For fixed integer \(q\ge0\) and \(n\) sufficiently large,
\[
 \boxed{\frac{R(u,v)}{n^2g}=
 \frac1g\sum_{t:\ d_t\le2q+2}e_n(tQ)
 \left.\sum_{j=0}^q n^{-j}V_j(\mathcal D)Z_{t,q}(z)\right|_{z=1}
 +O_q(n^{-q-1}).} \tag{12}
\]
Only the moments on at most \(2q+2\) rows are needed. For \(q=0\) and \(d_t=2\), the formula for the individual \(S_t\) below reduces to (8), since the exponent on the remaining rows is \(W+O(1/n)\). Indeed \(M_0(\{a,b\})\) is the difference between the two-row injectivity probability under \(P_a,P_b\) and \((1-1/n)^4\). Inclusion-exclusion gives \(n^{-2}\) times the pair weight in \(W\), plus \(O(n^{-3})\), and removing two positions costs only \(O(1/n)\) after summation.

To prove (12), first discard \(d_t>2q+2\) in (4) using (5), at cost \(O_q(n^{-q-2})\) per parameter. For the others truncate \(S_t\) at \(m\le L=\lceil A_q\log n\rceil\) with \(A_q\) large enough for the same error, again using (5). We use the norm \(\sum_m2^m|a_m|\) on formal series through \(L\) with multiplication truncated at \(L\). This norm is submultiplicative.

Uniformly in \(J\) we have
\[
 |[z^m]\log G_J|\le m^{O(m)} n^{-\lceil m/2-1\rceil}\qquad(m\ge2). \tag{13}
\]
Indeed \(G_J\) is the sum over disjoint families of nonempty \(B\subseteq J\) of the products of \(C_0(B)z^{|B|}\). The formal logarithm retains only lists with connected intersection graph. To check this explicitly, for an ordered list \(B_1,\ldots,B_k\) (repetitions allowed), the multiplier of the product in the ordered-list sum is
\[
 \frac1{k!}\sum_{\pi\ {\rm partition\ of}\ [k]}
  (-1)^{|\pi|-1}(|\pi|-1)!
  \prod_{T\in\pi}1_{\{B_i:i\in T\}\ {\rm pairwise\ disjoint\ as\ a\ list}} .
\]
This follows by expanding the logarithm. Up to \(1/k!\) it is the squarefree coefficient of \(x_1\cdots x_k\) in the logarithm of the polynomial summing \(\prod_{i\in T}x_i\) over pairwise disjoint sublists. This polynomial factors over components of the intersection graph, proving the vanishing assertion. The multiplier is bounded by \(k^{O(k)}\).

For total size \(m\) and connected intersection graph, \(|\cup_i B_i|\le m-k+1\). There are at most \(m^{O(m)}n^{m-k+1}\) such lists, by specifying sizes and a partition of the \(m\) slots by equality of row indices. By (11) the product is at most \((m!)^4 n^{-3m/2+k}\), with the exponent of the denominator rounded up to an integer. This proves (13). The linear coefficient is zero.

It follows that \(\log G_J\) through \(L\) has bounded norm, and replacing it by \(L_{J,q}\) costs \(O_q(n^{-q-1})\) in this norm. For detail, the majorant \(2^m m^{C m} n^{-\lceil m/2-1\rceil}\) drops by a factor \(O_C(L^{2C}/n)\) every two steps, using one fixed sufficiently large \(C\). Sum the two parities starting at \(2q+3\) and \(2q+4\). Exponentiation preserves the order of the error by submultiplicativity.

Before the factor \(U_m^4\), the generating polynomial for \(S_t\) is
\[
 \sum_{A\supseteq D_t}M_t(A)z^{|A|}
 =\sum_{\mathcal B} z^{|U|}\left(\prod_{B\in\mathcal B} C_t(B)\right)
    G_{[n]\setminus U}(z),
\]
where the restriction \(|U|\le2q+2\) is omitted on the right. This identity just separates the blocks of a partition that meet the prescribed rows. For \(d_t>0\) and \(|U|=s\), the sum of the absolute products over these families is bounded by \(s^{O(s)} n^{-\lceil s/2\rceil}\). There are at most \(n^{s-d_t}\) choices of the ordinary rows and at most \(s^s\) partitions. Equation (11) pays for all the ordinary indices and supplies the remaining saving. Thus through \(L\) the total weighted mass of these products is \(O_q(n^{-\lceil d_t/2\rceil})\), and sizes \(s>2q+2\) cost \(O_q(n^{-q-2})\) by the same two-step ratio bound. Replacing \(G_{[n]\setminus U}\) by \(\exp L_{[n]\setminus U,q}\) now costs \(O_q(n^{-q-2})\) in the mixed case, and \(O_q(n^{-q-1})\) in the ordinary case. These arguments prove the desired approximation by \(Z_{t,q}\) through \(L\).

For \(m\le L\) we have
\[
 U_m^4=\sum_{j=0}^q n^{-j} V_j(m)
       +O_q((1+m)^{2q+2}n^{-q-1})
\]
by Cauchy's estimate on \(|x|=1/(4(1+m)^2)\) for the product defining \(V_j\). Its logarithm there is bounded by an absolute constant. Any fixed polynomial in \(m\) divided by \(2^m\) is bounded. The remainder after summation is therefore \(O_q(n^{-q-1})\) for \(d_t=0\), and \(O_q(n^{-q-2})\) for \(d_t>0\) because the mixed mass saves at least one power. The full \(Z_{t,q}\) has bounded norm even without the degree cutoff \(L\), by its fixed-degree exponents and the estimates just proved. After applying the differential operators, its tail at \(z=1\) is \(O_q(2^{-L/2})\), made \(O_q(n^{-q-2})\) by increasing \(A_q\). This proves the individual approximation to \(S_t\) with the stated errors. There are \(g\) ordinary parameters and at most \(n\) others. Substitution in (4) and division by \(g\) prove (12).
