# Fixed image of doubling in the strong complete mapping count

I checked the fixed-\(h\) part of checkpoint 8. The proposed leading factor survives the checks. In fact this argument gives a relative error \(O_h(1/n)\) for fixed \(h\). The steps most liable to change the answer are the treatment of the common Fourier character, the denominator of the lattice probability, and the extra projection that enforces sampling the block indices without replacement. I give the full derivation below. There is a short proof of the needed permanent bound and a direct proof that all lattice peaks agree, so neither step needs an existence theorem.

Call a group admissible if each of its Sylow subgroups at two and three is trivial or noncyclic. The obstructions are direct. A unique involution would give a nonzero sum of all group elements, incompatible with summing \(P=x+y\) over a board. For a nontrivial cyclic Sylow three-subgroup of order \(m\), project onto that primary factor. Each column has square sum \(S=(n/m)m(m-1)(2m-1)/6\bmod m\), which has 3-adic valuation one less than that of \(m\). The identity \(P^2+Q^2=2x^2+2y^2\) would force \(2S=0\bmod m\), impossible. In the calculation below the group is assumed admissible. Write \(p_j=j!/j^j\).

## Sample space and normalization

Write \(G=A\oplus V\) with \(V\) elementary abelian of exponent two. Put all cyclic primary factors of order two into \(V\), leaving the rest in \(A\). Use
\[
 g=|A|,\qquad b=|V|,\qquad H=2A,\qquad h=|H|,\qquad
 d_0=|A[2]|=g/h,\qquad d=bd_0,\qquad n=bg.
\]
Each retained cyclic primary factor of even order contributes at least two to the order of the image of doubling. Thus \(d_0\le h\), \(g\le h^2\), and fixed \(h\) allows just finitely many \(A\). We can fix \(A\) and send \(b\) to infinity. In particular \(4\mid b\) eventually.

Index the rows by \(P=(p,v)=x+y\). For each \(v\in V\) and each coset \(C\in A/H\) take an independent uniform bijection from the \(p\in C\) to the \(q\in C\). This sets \(Q=(q,v)=x-y\). In each row draw independently
\[
 i\in\{a:2a=p+q\},\qquad j=p-i,\qquad u\in V,
 \qquad x=(i,u),\quad y=(j,v-u),
\]
with \(i,u\) uniform on their respective sets. The pattern \(\omega_v=((i_p,j_p))_{p\in A}\) is iid over \(v\). For each fixed \(p\), the marginal \(i_p\) is uniform on \(A\), and \(j_p=p-i_p\). The probability \(\mathsf P\) that \(x,y\) are both permutations satisfies
\[
 T(G)=(h!)^d d^n\mathsf P.
\]
There is exactly one row ordering for each successful board. The two local fiber sizes are \(d_0\) and \(b\).

## Common Fourier character and coefficient extraction

Take two Euclidean input vectors \(z,w\in\mathbb C^{A\times V}\), use \(f=\sqrt n z,\ k=\sqrt n w\), and put
\[
 Y(z,w)=\mathbb E\prod_{p,v} f(i_p,u_{p,v})k(j_p,v-u_{p,v}).
\]
Here and below pattern subscripts \(v\) are implicit when determined by the row. The two-block coefficient functional from the paper has \(\mathcal C(Y)=\mathsf P\), since its prefactor \(n^{-n}\) cancels the product of all the square roots. For \(\lambda\in\widehat V\) let
\[
 f_\lambda(i)=\mathbb E_u f(i,u)\overline{\lambda(u)},\qquad
 a_\lambda=\mathbb E_i|f_\lambda(i)|^2,
\]
and define \(k_\lambda,c_\lambda\) in the same way. Then \(\sum a_\lambda=\|z\|^2\), \(\sum c_\lambda=\|w\|^2\). For multipliers \(t_\lambda\), define a matrix on each \((v,C)\) by
\[
 M_{p,q,v}=\sum_\lambda t_\lambda\lambda(v)
 \mathbb E_{2i=p+q} f_\lambda(i) k_\lambda(p-i).
\]
With all multipliers one this is the conditional row mean, by convolution. Write \(Y_{t_\bullet}\) for the product over \((v,C)\) of their permanents divided by \(h!\) individually. The unmarked product is \(Y\).

For a complex matrix of size \(h\), the normalized permanent in absolute value is at most the product of the row root mean squares. Here is an elementary proof. The absolute permanent is bounded by the permanent of the entrywise absolute values, which have the same row norms. On nonnegative Euclidean unit rows maximize the symmetric multilinear form \(L=\operatorname{per}/h!\), and among maximizing tuples maximize the norm of the sum of the rows. Denote the optimum of \(L\) by \(M_*\). Its absolute value on signed unit rows is at most \(M_*\) as well. For two rows \(x,y\), freezing the rest gives
\[
 4M_*=L(x+y,x+y)-L(x-y,x-y)
 \le M_*(\|x+y\|^2+\|x-y\|^2)=4M_* .
\]
Thus the two rows can both be replaced by \((x+y)/\|x+y\|\), preserving the maximum. If the rows differ, this strictly increases the norm of the sum, since \(x+y\) is nonzero, has norm less than two and has nonnegative inner product with the other rows. Consequently all rows agree and \(M_*\le h^{-h/2}\) by AM-GM. Scaling proves the claim, including zero rows.

Applying AM-GM again over the \(n\) rows gives
\[
 |Y_{t_\bullet}|\le \|M\|_{L^2}^n,\qquad
 \|M\|_{L^2}^2:=\mathbb E_{v,p,\ q\in p+H}|M_{p,q,v}|^2
 \le \sum_\lambda |t_\lambda|^2 a_\lambda c_\lambda .
 \tag{1}
\]
The last step uses Parseval over the full list of \(v\)'s, then Jensen in \(i\). Averaging a uniform \(p\), uniform \(q\in p+H\), and uniform \(i\) in that fiber gives independent uniform \(i,j\). The permanents have already been bounded before Parseval is used.

Fix \(\lambda\), take \(t_\lambda=1,\ t_\mu=t\) for \(\mu\ne\lambda\), call the polynomial \(Y_{\lambda,t}\), and set
\[
 D_0=\lfloor\delta n\rfloor,\qquad P_\lambda=\sum_{m=0}^{D_0}[t^m]Y_{\lambda,t}.
\]
At unit inputs call a character near if \(a_\lambda,c_\lambda>7/8\). There is at most one. The following estimates all concern the matrix norm in (1).

* For a near character and \(|t|=2\), put \(A'=1-a_\lambda,\ C'=1-c_\lambda\). The bound squared is at most \(1-A'-C'+5A'C'\le1\).
* For any other character and \(|t|=1/2\), the squared bound is at most \(7/8\). Indeed one can bound it by either \(\max(a_\lambda,1/4)\) or \(\max(c_\lambda,1/4)\).
* If there is no near character, the unmarked squared bound is also at most \(7/8\). This is immediate if \(\max a_\lambda\le7/8\). Otherwise use \(a_\lambda c_\lambda+(1-a_\lambda)(1-c_\lambda)\) for the maximizing \(\lambda\). This is at most \(\max(1/2,c_\lambda)\) since \(a_\lambda>1/2\).

These inequalities suffice on the deformed contour. Use the polytope of the localization section with unit normals covering the unit spheres of each of the \(b\) Fourier subspaces in each slot, each of complex dimension \(g\). Include the signed real coordinate vectors in both real and imaginary directions. A mesh \(\tau/(2R)\) costs \(O_g(\log n+\log(1+R/\tau))\) in logarithmic size. On the ball of radius \(R\) the residual \(r\) from that projection satisfies \(\sup_\lambda\|\operatorname{proj}_\lambda r_i\|\le\tau\) in both slots. In (1), comparison of the matrices at the original point and its effective part \(y=(y_1,y_2)\) costs at most \(4R\tau\) in root mean square whenever \(|t_\mu|\le2\). This follows by bilinear telescoping in the matrix, before taking the product of permanents.

Put \(y_i=\rho_i u_i\), using arbitrary unit directions at zero, and \(L_0=(\rho_1+\gamma)(\rho_2+\gamma)\). With \(4R\tau\le\gamma^3\), the bounds on the matrix norm divided by \(L_0\) are the three unit-direction bounds plus \(\gamma\). Cauchy's inequality gives
\[
 \frac{|Y-P_\lambda|}{L_0^n}
 \le 2^{-D_0}(1+\gamma)^n \quad(\text{near}),\qquad
 \frac{|P_\lambda|}{L_0^n}
 \le 2^{D_0+1}(\sqrt{7/8}+\gamma)^n \quad(\text{far}).
\]
With no near character, \(|Y|/L_0^n\le(\sqrt{7/8}+\gamma)^n\). Choose \(\delta>0\) sufficiently small, for instance at most \(1/64\), subject also to the sparse estimate below. Choose \(\gamma\) much smaller than \(\delta\). This gives an exponential saving even after the \(b\) summands and the radial loss \(\exp(4\gamma n)\) of localization. The contour identity, Jacobian and subexponential volume estimate use only the polytope and apply as stated in that section. On the outer region of radius \(\rho>R\), (1) at \(|t|=1/2\) gives \(|P_\lambda|\le 2^{D_0+1}\rho^{2n}\), sufficient for the same Gaussian tail with \(R=\epsilon^{-3/4}\). In particular for some \(c>0\),
\[
 \mathsf P=\sum_{\lambda\in\widehat V}\mathcal C(P_\lambda)
       +O(e^{-(2+c)n})=b\mathcal C(P_1)+O(e^{-(2+c)n}).
 \tag{2}
\]
For the last equality modulate both inputs by \(\lambda(u)\). This permutes the marked character and multiplies each row by \(\lambda(v)\). The product \(\prod_v\lambda(v)^g=1\) since \(4\mid b\). The target monomial acquires the factor \(\prod_v\lambda(v)^{2g}=1\) too.

## Balance of the finite patterns

For one pattern let \(D(\omega)\) be the two occupancy vectors of \(i_p,j_p\) minus a one in every coordinate. Delete the coordinate indexed by zero in each vector, giving \(2g-2\) integer coordinates. The common balance event \(\mathcal E\) is \(\sum_v D(\omega_v)=0\). All the increments have mean zero.

### Covariance

Use real, mean-zero functions \(F,G\) on \(A\) to test the two full count vectors. This is equivalent to the deleted coordinates by an invertible change of dual basis, used on both covariance forms. Let \(\widetilde F,\widetilde G\) be their means on fibers of doubling, viewed as functions on \(H\), and write
\[
 S_p=F(i_p)+G(j_p),\qquad
 m_p(q)=\mathbb E(S_p\mid q)=\widetilde F(p+q)+\widetilde G(p-q).
\]
The diagonal second moments sum to \(\sum_i F(i)^2+\sum_j G(j)^2\), by averaging \(p,i_p\) and using \(j_p=p-i_p\). For distinct \(p,r\) in a common coset \(C\), sampling the \(q\)'s without replacement gives
\[
 \mathbb E S_p S_r=-\frac1{h-1}\mathbb E_{q\in C} m_p(q)m_r(q).
\]
Indeed each \(m_p\) has zero mean over its coset. For each fixed \(q\), the sum over \(p\in C\) is zero as well. Summing all the off-diagonal terms therefore adds
\[
 \frac1{h-1}\sum_p \mathbb E_{q\in p+H}m_p(q)^2
 =\frac1{h-1}\bigg(\sum_i \widetilde F(2i)^2+\sum_j \widetilde G(2j)^2\bigg).
\]
Here \((p+q,p-q)\) in the averaged pair law are independent uniform elements of \(H\), since they are \((2i,2j)\) for independent uniform \(i,j\). The cross term vanishes after averaging all cosets.

Relative to the covariance \(\Sigma_0\) of two independent histograms of \(g\) iid uniform draws apiece, this is precisely identity plus \(1/(h-1)\) times two orthogonal projections of rank \(h-1\) each. Therefore
\[
 \sqrt{\det\Sigma_0/\det\Sigma}=(1-1/h)^{h-1}.
 \tag{3}
\]
For \(h=1\) the off-diagonal calculation is omitted and the right side is one. In deleted coordinates each baseline diagonal block of \(\Sigma_0\) is \(I-J/g\), of determinant \(1/g\).

### Lattice peaks and compatibility

Represent a dual point of the deleted integer coordinates by phases \(f,k:A\to S^1\) with \(f(0)=k(0)=1\). It is a peak of modulus one precisely when \(\prod_p f(i_p)k(j_p)\) is constant on the pattern support. Every allowed pair \(p,q\) occurs in a coset permutation. Changing its fiber choice independently shows that \(f(i)k(j)\) descends to a function of \((p,q)\). Swapping two images in one coset permutation shows that all two by two minors vanish on that coset's square. These two conditions are sufficient as well. They say exactly that
\[
 f(i)k(j)R(i+j)S(i-j)=1
\]
for some phases \(R,S\).

For clarity, three multiplicative differences, along the kernels of the other three slots, give third multiplicative differences equal to one in arbitrary directions for \(f\) and \(k\). For example the kernels acting on \(f\) allow the directions \((a,0),(b,-b),(c,c)\). Thus \(\Delta_b\Delta_a f\) is constant, and \(\Delta_a f(x)/f(a)\) is a character of \(x\). Since this is the symmetric normalized polarization \(f(x+a)/(f(x)f(a))\), it is a bicharacter. The same applies to \(k\). Mixed differences in directions \((s,-s),(t,t)\) force equality of the polarizations. Invariance under \((a,a)\) for \(a\in A[2]\) forces this common bicharacter to be trivial on \(A[2]\times A\), and gives \(f(a)k(a)=1\). It follows that
\[
 f(i)=q_B(2i)\chi(i),\qquad
 k(j)=q_B(2j)\psi(j),\qquad
 B\in\mathcal B(H),\qquad \chi|_{A[2]}=\psi|_{A[2]} .
 \tag{4}
\]
Here \(B\) is the common polarization descended along \(A/A[2]\simeq H\), and \(q_B\) is any fixed normalized refinement of \(B\). On cyclic generators \(e_l\) of orders \(m_l\), an explicit choice is
\[
 q_B\bigg(\sum_l x_l e_l\bigg)=
 \prod_l \alpha_l^{x_l} B(e_l,e_l)^{\binom{x_l}{2}}
 \prod_{l<t} B(e_l,e_t)^{x_l x_t},
 \qquad \alpha_l^{m_l}=B(e_l,e_l)^{-\binom{m_l}{2}} .
\]
This is periodic in every coordinate and has the desired polarization. Conversely (4) gives invariance in the fiber and constant mixed differences one. The directions \((s,-s),(t,t)\) allow arbitrary separate shifts of \(q,p\) inside a coset, proving rank one there. Thus the number of dual points is
\[
 J_*=g h|\mathcal B(H)|.
 \tag{5}
\]
There are \(g\) choices for \(\chi\) and \(h\) for \(\psi/\chi\). The free factors in \(R,S\) contribute no dual points.

Let \(\phi\) be the characteristic function of the centered increment. Evaluate a peak on the pattern \(i_p=p,j_p=0,q_p=p\). It gives exactly
\[
 \phi(\theta)=\bigg(\prod_{j\in A} k(j)\bigg)^{-1}.
\]
In particular the lattice phase is governed by the entire group \(G\), through the power \(b\). It is unsafe to assume that \(A\) by itself admits a board.

Here is a direct product check. For a group \(H\) with trivial or noncyclic Sylow three-subgroup and any normalized refinement \(q_B\), one has
\[
 \bigg(\prod_{x\in H}q_B(x)\bigg)^4=1.
 \tag{6}
\]
Indeed \(q_B(x)^2/B(x,x)\) is a character, whose total product has square one by inversion. In \(\prod_x B(x,x)^2\), use a primary cyclic decomposition of \(H\). The exponent of the off-diagonal \(B(e_l,e_t)\) is \(|H|(m_l-1)(m_t-1)\), a multiple of both orders. The diagonal exponent of \(B(e_l,e_l)\) is \(|H|(m_l-1)(2m_l-1)/3\). It is divisible by \(m_l\), since if \(3\mid m_l\) then \(3\mid |H|/m_l\). This proves (6). If \(H\) is odd, every value of \(q_B\) has odd order by evaluating the refinement on the order of its argument, so the total product equals one.

The character in \(k\) contributes a product with square one. The remaining product over \(A\) is \((\prod_H q_B)^{d_0}\). As \(4\mid b\), all peaks satisfy \(\phi(\theta)^b=1\). The same check proves global product compatibility in the growing-\(h\) argument. Normalize the first two phases at zero, absorbing scalars in the last two. Multiply the phase equation with the second input zero over all first inputs. The full product in all four slots reduces to the total product of the second phase. On the full admissible group every character has product one since the sum of all group elements vanishes. The refinement product has exponent \(d\), which is divisible by four in the even case and multiplies a trivial product in the odd case.

### Local Gaussian estimate, including conditioning

For \(g>1\), write \(k_0=2g-2\). The peaks are finite, the covariance is positive definite, and
\(\phi(\theta+\xi)=\phi(\theta)\phi(\xi)\) at each peak. For \(N\) iid increments and integer \(d'\) satisfying \(e^{i\theta\cdot d'}\phi(\theta)^N=1\) at every peak, Fourier inversion gives
\[
 \mathbb P\bigg(\sum_{l=1}^N D_l=-d'\bigg)
 =
 \frac{J_*}{(2\pi N)^{k_0/2}\sqrt{\det\Sigma}}
 \left(1+O_g\Big(\frac{1+|d'|^2}{N}\Big)\right).
 \tag{7}
\]
For the stated error, outside fixed small peak neighborhoods the integral is exponentially small. Near zero the real part of \(\log\phi(\xi)\) is \(-\xi^T\Sigma\xi/2+O_g(|\xi|^4)\), and the imaginary part is \(O_g(|\xi|^3)\). Take the real part of the integrand by symmetry. Its error from the Gaussian is bounded by
\[
 C_g e^{-c_g N|\xi|^2}
 \big(N|\xi|^4+N^2|\xi|^6+|d'|^2|\xi|^2\big)
\]
using \(1-\cos u\le u^2/2\). Integration gives (7). At \(g=1\) the balance event is automatic and the zero-dimensional formulas hold directly.

The baseline histogram law has one peak and exact balance probability
\[
 \left(\frac{n!}{(b!)^g g^n}\right)^2
 =\left(\frac{p_n}{p_b^g}\right)^2.
\]
Comparison of (7) with the same estimate for the baseline and (3) gives
\[
 \mathbb P(\mathcal E)=
 \left(\frac{p_n}{p_b^g}\right)^2
 g h|\mathcal B(H)|(1-1/h)^{h-1}(1+O_g(1/b)).
 \tag{8}
\]
For any specified patterns on \(s\le b/2\) blocks, let \(d'\) be their total increment. At a peak \(e^{i\theta\cdot d'}=\phi(\theta)^s\), so (7) applies with \(N=b-s\). Since \(|d'|\le C_gs\), dividing by the balance probability proves that the density of the conditioned patterns relative to their iid law is
\[
 1+O_g((1+s^2)/b).
 \tag{9}
\]
This uniform absolute bound on the density error is useful when summing pair terms. Only fixed-\(s\) convergence is needed for the leading asymptotic.

## Exact local projection and the block order estimate

For the trivial character the row law at fixed pattern and fixed \(v\) is
\[
 U\otimes U+t\big(\mathcal L(u,v-u)-U\otimes U\big),
 \qquad u\sim U=\operatorname{Unif}(V).
 \tag{10}
\]
The squarefree coefficient is zero unless the pattern is balanced. For a balanced pattern use the \(2g\) permutation indicators in the \(A\)-fibers of \(x\) and \(y\), writing each as \(p_b F_b\) with \(F_b=p_b^{-1}\mathbf 1_{\mathrm{perm}}\). Define
\[
 \mathcal C(P_1)=\mathbb P(\mathcal E)p_b^{2g}\sum_{m=0}^{\lfloor\delta n\rfloor} L_m .
 \tag{11}
\]
Here \(L_m\) is the coefficient of \(t^m\) in the conditional expectation of the product of the \(2g\) normalized indicators under (10).

Use the centered projections \(\Pi_E\) of the sparse section separately in every fiber. For a choice of \(m\) rows marked by the difference in (10), both endpoint coordinates must be active in each marked row, since the difference kills tests depending on just one of them. At an unmarked row independence kills any active endpoint. After these restrictions the product part of the difference vanishes by centering as well, so one can use the law \((u,v-u)\) on every marked row. These operations precede all absolute values.

Let \(s\) be the number of nonempty marked \(v\)-blocks. Give them labels \(l=1,\ldots,s\), choose nonempty \(M_l\subseteq A\) with \(\sum_l|M_l|=m\), and divide by \(s!\) for the ordering. Conditional on balance, patterns are exchangeable in \(v\). The joint law of these \(s\) ordered patterns is independent of the actual distinct \(v\)'s assigned to them. Moreover each projected indicator depends only on the active labels of that fiber, with no dependence on the order or identities of the remaining unmarked rows. These observations give
\[
 L_m=
 \sum_s\frac{(b)_s}{s!}
 \sum_{M_1,\ldots,M_s}
 \mathbb E_{\omega_1,\ldots,\omega_s\mid \mathcal E}
 \mathbb E_{v_1,\ldots,v_s,\ u_{l,p}}
 \left[U_s(b)I_s(v)
 \prod_{i\in A}(\Pi_{E_i} F_b)(u)
 \prod_{j\in A}(\Pi_{E'_j} F_b)(v-u)\right].
 \tag{12}
\]
The inner variables are all independent uniform \(V\) labels, \(I_s\) tests distinctness of the \(v_l\), and \(U_s(b)=b^s/(b)_s\). Here \(E_i\) consists of the marked positions \((l,p)\) with \(i_p=i\) in \(\omega_l\), and \(E'_j\) is defined using \(j_p\). A projected indicator is evaluated on those abstract positions, so (12) is well defined even if the independent \(v_l\)'s repeat. The test \(I_s\) discards those assignments before the next expansion.

Because \(U_s(b)I_s\) is the conditional mean of \(F_b\) given \(s\) positions, it equals
\[
 \sum_{D'\subseteq[s]}(\Pi_{D'}F_b)(v).
 \tag{13}
\]
If \(M_l\) is a singleton, necessarily \(l\in D'\). Otherwise the average over \(u_{l,p}\) and \(v_l\) makes that row's endpoints independent uniforms, giving zero by centering. With two or more marks per block, retain both options for \(l\in D'\).

### Counting assignments

Work at fixed \(s,M_l,\omega_l,D'\) after the zero terms have been discarded. The active labels, with their column identities, are
\[
 (X,i_p,u_{l,p}),\qquad (Y,j_p,v_l-u_{l,p})
       \quad(p\in M_l),\qquad (V,v_l)\quad(l\in D').
\]
All equality and singleton tests require the same column, so an \(X\)-label can never collide with a \(Y\)-label. Put \(T\) equal to the total number of singleton fibers across these \(2g+1\) columns. Assume \(m\le b/2\). The projection estimate of the paper, applied in dimension \(b\) in each column, bounds the absolute product by
\[
 C^{3m}(m/b)^{\lceil T/2\rceil}.
 \tag{14}
\]
Indeed there are at most \(2m+s\) active coordinates. The sum of the separate rounded exponents is at least the rounding of the total.

Join two different blocks if they share an active label. Remove every isolated two-block component consisting of two singly marked blocks with all three labels repeated. Write \(a\) for the number of removed pairs and \(r=s-2a\) for the number of remaining blocks. Such a pair requires the same endpoint colors \(i,j\), hence the same \(p=i+j\). Its two independent labels \(v,u\) must agree across the pair, at probability \(b^{-2}\). The third label then agrees automatically. The product probability cost for the \(a\) specified pairs is at most \(b^{-2a}\), ignoring exclusions between pairs and the remainder for this upper bound. No singleton in (14) is lost.

For each residual assignment take a uniform random order of its \(r\) blocks. A label is old if it appeared in its column in an earlier residual block. Define an integer \(z_l\) for each block so that, for any prescribed order and prescribed choice of which constraints to use there, its fresh uniform variables have probability at most \((m/b)^{z_l}\) to satisfy the constraints. The choices of old labels and internal comparisons use at most \(C_g\) possibilities per block. In particular they do not require recording an unbounded set of witnesses. Each old label can be tested for membership in its list of at most \(m\) earlier values.

* For a singly marked block take \(z_l=\min(2,R_l)\), with \(R_l\) the number of old labels among its three. Any two labels are independent uniform, proving the cost bound. If \(t_l\le2\) labels repeat somewhere, then \(\mathbb E z_l\ge t_l/2\) and adding half the block's singleton count gives at least \(3/2\). If all three repeat with at least two neighbors, choose one witness per label using at least two different neighbors. For three distinct witnesses the expected capped count is at least \((0+1+2+2)/4=5/4\). For multiplicities two and one it is at least \(2\cdot(1/2)+1/6=7/6\). If all three repeat with just one neighbor, the expectation is one. Call this last block exceptional.
* For a multiply marked block with at least two distinct internal equalities, impose two of them and use \(z_l=2\). An equality between two \(X\)-labels or two \(Y\)-labels in the block is the equation \(u_{l,p}=u_{l,p'}\). A given row pair cannot have both equalities, since its \(p\)'s are distinct and equal colors \(i,j\) would imply equal sums. Two distinct row pairs give independent equations, even when the pairs meet. Thus the cost is \(b^{-2}\).
* With exactly one internal equality impose it and take the opposite endpoint of one of its rows. This endpoint has no internal repetition. Its value is independent uniform conditionally on the equality. Use \(z_l=1\) plus the indicator that this endpoint is old. The probability bound follows from \(b^{-1}\le m/b\). The expected count, adding half the singleton count, is at least \(3/2\), whether the endpoint repeats externally or is a singleton.
* With no internal equality in a multiply marked block, fix two rows and three of their four endpoint labels. They are jointly independent uniform, since they determine \(v_l,u_{l,p},u_{l,p'}\) bijectively. Use the number of old labels among those three for \(z_l\). Each is either a singleton or has an earlier witness with probability at least \(1/2\). The expectation after adding half the singleton count is again at least \(3/2\).

The exceptional blocks inject into the nonexceptional blocks by their sole neighbor. Two adjacent exceptional blocks would have been removed. If two exceptional blocks had the same neighbor, each would have its active \(V\)-label equal to that neighbor's \(V\)-label. They would be adjacent to each other as well, contradicting uniqueness. This argument needs the extra column (13).

It follows that for each residual assignment,
\[
 \mathbb E_{\mathrm{order}}\left(\sum_l z_l+\lceil T/2\rceil\right)
 \ge r+r/12 .
\]
For \(r>0\) the random variable inside the expectation is bounded by \((g+5)r\), since \(z_l\le3\) and \(T\le(2g+1)r\). A fraction at least \(1/(24(g+5))\) of orders therefore satisfy
\[
 \sum_l z_l+\lceil T/2\rceil\ge r+\lceil r/24\rceil,
 \tag{15}
\]
using integrality. The case \(r=0\) uses the empty order.

For any specified order, sum over the \(C_g^r\) possible descriptions of the imposed constraints. For each description the sequential probability is at most \((m/b)^{\sum z_l}\). On assignments with (15), (14) supplies any remaining power needed to reach \(r+\lceil r/24\rceil\). This bounds the weighted probability for good orders. Average over orders and use the lower bound on the good fraction for each assignment. There is no additional ordering factorial. Including the removed pairs gives at most
\[
 C_g^m b^{-2a}(m/b)^{r+\lceil r/24\rceil}.
\]
This bound is uniform in the fixed patterns, so averaging them conditionally on balance costs no additional factor. In (12), include the choices of supports and of \(D'\) in \(C_g^m\), and count the possible pair decompositions by \(s!/(2^a a! r!)\). The resulting absolute contribution at fixed \(m,s,a\) is at most
\[
 C_g^m\frac{(b)_s b^{-2a}}{2^a a!r!}
       (m/b)^{r+\lceil r/24\rceil}
 \le \frac{(C'_g)^m}{a!}(m/b)^{\lceil r/24\rceil}.
 \tag{16}
\]
Here \(m^r/r!\le e^m\). Also \(2a+r\le m\le 2a+gr\), since removed blocks are singly marked.

Take \(g\delta\le1/2\) small enough that \((C'_g)^g(g\delta)^{1/24}<1/2\). The sum of (16) with \(r\ge1\) and \(m\le\delta n\) is \(O_g(1/b)\). Extract \(m/b\) and use \((g\delta)^{r/24-1}\) for the remaining power, with at most \(1+gr\) choices of \(m\). The remaining sums converge by the exponential series in \(a\) and the geometric series in \(r\). The same choice of \(\delta\) is allowed in the contour argument.

## Contribution with no residual blocks

Only \(s=m=2a\) contributes here and all \(V\)-coordinates are active. For two given patterns put
\[
 W(\omega,\omega')=\sum_{p,p'\in A}
  \mathbf 1_{\{i_p=i'_{p'},\,j_p=j'_{p'}\}}
 =\sum_{p\in A}\mathbf 1_{\{i_p=i'_p\}} .
\]
The equality uses the sums of the colors. For independent patterns its expectation is \(g/g=1\). Thus the expected number of choices of the marks compatible with a specified pairing of \(2a\) blocks is
\[
 \mathbb E\left(\prod_{\{l,l'\}}W(\omega_l,\omega_{l'})\ \middle|\ \mathcal E\right)
 =1+O_g((1+a^2)/b).
 \tag{17}
\]
This follows from (9) and the nonnegativity and exact iid mean one of the product. It does not require independence within a pattern.

For a compatible choice, the probability of the required \(a\) equalities of the pairs \((v,u)\) is \(b^{-2a}\). Given this event, the variables on different pairs are independent uniform, so the probability of some additional collision between pairs is \(O(a^2/b)\) by a union bound. If there is none, a column with \(k\) pair fibers gives the projection
\[
 (-1)^k \mathcal U_b((2z-1)^k),\qquad
 \mathcal U_b(z^j)=\frac{b^j}{(b)_j}.
\]
Across the columns the sum of the \(k\)'s is \(3a\), so the product is
\[
 (-1)^{3a}\big(1+O(C^{a}a^2/b)\big).
\]
For example, expand the product of the polynomials. The absolute coefficients sum to at most \(3^{3a}\), and the product of the \(U_j(b)\) differs from one by at most \(e^{(3a)^2/b}(3a)^2/b\), using \(j\le b/2\) individually. A fixed exponential in \(a\) absorbs this bound because \(2a\le b/2\).

The assignment without additional collisions has a unique pairing. Incorporate (17), the pairing count, and \((b)_{2a}/b^{2a}=1+O(a^2/b)\) in (12). This gives
\[
 \frac{(b)_{2a}}{(2a)!}\,
 \frac{(2a)!}{2^a a!}\,
 b^{-2a}\,(-1)^a
 \left(1+O_g(C_g^a(1+a^2)/b)\right)
 =
 \frac{(-1)^a}{2^a a!}
 +O_g\left(\frac{C_g^a(1+a^2)}{a!\,b}\right).
\]
The errors are summable and the omitted main tail beyond the linear cutoff is negligible. With (16) this gives
\[
 \sum_{m\le\delta n}L_m=e^{-1/2}+O_g(1/b).
 \tag{18}
\]

As an independent check before expansion (13), the only two-row choices surviving both endpoint projections have common \(i,j\), hence common \(p\) in two distinct \(v\)'s. Each order-two projection is \(U_2(b)\mathbf 1_{\mathrm{distinct}}-1\). For distinct \(v\)'s the collisions of the two \(X\)-values and of the two \(Y\)-values are mutually exclusive, each with probability \(1/b\). Thus their product has mean \(-1/(b-1)^2\) and
\[
 L_2=-\binom b2\frac{\mathbb E(W\mid \mathcal E)}{(b-1)^2}
 =-\frac12+O_g(1/b).
\]
This checks both the negative sign and the factor \(1/2\).

There is another independent test in degree three. A fiber with just one marked position has zero projection, so the three rows must share both endpoint colors and hence the same \(p\), in three distinct blocks. For three nontrivial characters \(\lambda_i\) of \(V\), averaging \(\prod_i\lambda_i(u_i)\) on three distinct ordered labels gives zero unless \(\prod_i\lambda_i=1\), and then it gives \(2/((b-1)(b-2))\). This follows by inclusion-exclusion, since the terms with a free singleton average to zero and the triple diagonal has weight two. There are \((b-1)(b-2)\) such ordered character triples. Expanding the two endpoint projections in Fourier characters imposes a common triple by orthogonality in the \(u_i\). Averaging over distinct \(v_i\) contributes the same character mean a third time. Hence the label expectation is \(8/((b-1)^2(b-2)^2)\). The iid expected number of compatible \(p\)'s in the three patterns is \(g/g^2=1/g\), yielding
\[
 L_3=\binom b3\frac{8}{(b-1)^2(b-2)^2}
      \left(\frac1g+O_g(1/b)\right)
    =\frac4{3gb}+O_g(1/b^2).
\]
In particular this odd term vanishes at the predicted rate.

## Result and independent finite checks

Combining (2), (8), (11) and (18) yields
\[
 T(G)=(h!)^d d^n p_n^2\,n h|\mathcal B(H)|
        e^{-1/2}(1-1/h)^{h-1}\big(1+O_h(1/n)\big)
\]
on admissible groups with fixed \(h\), interpreting \(0^0=1\). The contour error is exponentially small relative to the displayed term by \(p_n\ge e^{-n}\). The replacement of \(O_g(1/b)\) by \(O_h(1/n)\) uses the finite list of possible \(A\)'s. There is no bound here uniform in unbounded \(h\).

The standard-library script `experiments/hfixed_lattice.py` checks the covariance entry by entry from the row and row-pair distributions. It also computes the index of the lattice generated by changing a single fiber choice and swapping two images in a coset, and the order of the centered identity pattern modulo that lattice. The swap vectors with a fixed base row and column generate all rectangle moves by subtraction, and every permutation is a product of swaps. Together the moves generate the whole difference lattice. The computation uses integer elimination and rational arithmetic. I ran it with `python3 -B experiments/hfixed_lattice.py`. All covariance and index checks passed. The periods illustrate why one must keep the phase of each peak up to the power \(b\).

| Cyclic factors of \(A\) | \(h\) | Lattice index | Period |
|---|---:|---:|---:|
| Trivial | 1 | 1 | 1 |
| 2 | 1 | 2 | 2 |
| 4 | 2 | 16 | 2 |
| 5 | 5 | 125 | 1 |
| 8 | 4 | 128 | 2 |
| 3, 3 | 9 | 2187 | 1 |
| 4, 4 | 4 | 512 | 1 |
| 8, 4 | 8 | 4096 | 1 |
| 3 | 3 | 27 | 3 |
| 9 | 9 | 729 | 3 |
| 4, 3 | 6 | 432 | 6 |

The order-two factor alone is a redundant split used to test \(h=1\). The last three examples have a nontrivial cyclic Sylow three-subgroup. Their periods obstruct balance for every \(b\) that is a power of two.
