# Audit of the higher-power contour and an extension to bounded pair densities

This is an independent check of the argument in [directions.tex](../paper/directions.tex). The proposed generalization below is a separate argument. The main toroidal result and the manuscript on multiple directions do not require the generalization.

## Verdict on the contour

I find no fatal flaw or incorrect displayed estimate in the higher-power argument through equation (locd). The most consequential change from [localization.tex](../paper/localization.tex) is the use of a higher power **on both sides** of the Gaussian graph. The term $s_\sigma$ reflects a power of a structured component, while $\lambda G(z)$ controls large coordinates of the unmodified vector in the integrand. The latter cannot be discarded just from the bound on the Euclidean norm.

I checked the following points.

* The change of scale from Euclidean to probability normalization is consistent. Substituting $z=\sqrt n\,z_{\rm old}$ in the four-slot case changes $X_{\rm old}=\sum_{\rm cells}\prod z_{{\rm old},i}$ to $X=\mathbb E_\nu\prod z_i$. Squarefree coefficients scale by $n^{-2n}$, exactly as in the four-slot functional. The $n$ in the Gaussian exponent is absorbed by the factor $1/n$ in the scalar product. Thus the undeformed measure is $\pi^{-kn}\exp(-\sum_j|z_j|^2)$, with monomial test $\prod\bar z_j$.
* The sparse sampling estimate uses only disjointness of the samples **within** each output coordinate. Correlations between different outputs do not enter the expected squared norm. Centering the net points inside the derivative sets can be achieved by halving the mesh and selecting one actual point in each relevant ball. Adding the negatives gives the required symmetry.
* The polyhedron of inequalities need not be bounded. On the ball of radius $R$ its minimizing argument is bounded by $2R$ in the block-sum $L^p$ norm. For the first-order condition the sign is $s\in N_{\mathcal K}(r)$, since the derivative with respect to $r$ has sign $-s$. Every conical representation of $s$ therefore has coefficient sum $2\operatorname{Re}\langle r,s\rangle/\tau\le 4R^p/\tau$. The net approximates $s=G(y)$ in $L^2$, without asserting that $y$ itself is sparse.
* In ordinary real-coordinate derivatives $D\Phi$ has a factor $1/n$. In the specified gradient convention $\nabla\Phi=s$ this cancels. The same cancellation gives $H_\sigma=n\,\operatorname{Hess}_{\rm usual}\Phi_\sigma$. Convolution preserves $\nabla\Phi$ in this convention. Bounding the second symmetric difference by that of $F$ at the old minimizer before averaging gives the trace estimate, independent of derivatives of the smoothing density and of its radius. There is no required uniform rate of convergence to $s$ because all constants in the estimates are independent of that radius.
* If $H=\left(\begin{smallmatrix}A&B\\B^\top&D\end{smallmatrix}\right)$ is a real Hessian in gradient coordinates, $T^*HT=(A+D+i(B^\top-B))/2$ equals the complex linear part of the differential. The determinant in the wedge pullback is that of its conjugate. Positivity and the trace estimate bound growth of first derivatives on the whole homotopy, including the sphere at infinity in the Stokes argument. The complex determinant is a compression of a positive real derivative and is not itself the latter real Jacobian. Interlacing applies to $\operatorname{Id}+H_\sigma/\epsilon$ after factoring out exactly $\epsilon^{kn}$. The other $kn$ real eigenvalues are at least one.
* For $u=\sqrt\epsilon\,|z_j|$, the auxiliary cost is bounded by $\lambda\epsilon^{-p/2}\sup_{u\ge0}(p u^{p-2}-u^p/2)$. This is precisely of order $\epsilon^{p/2}$ per coordinate. The term absorbed into the exponent is $\lambda n\|z\|_p^p/2$. In the change of variables $v=z+s_\sigma/\epsilon$ the extra term $\lambda G$ does not occur, because its cost in the determinant has already been paid. Consequently the Gaussian volume bound uses the net for $s_\sigma$, which follows from the net for $s$ and the small uniform smoothing error.
* The two exterior cutoffs obey $\epsilon R_2^2=\lambda R^p=\epsilon^{-1/2}$, $\epsilon R_2=\epsilon^{1/4}$, and $\lambda R^{p-1}=\epsilon^{(p+1)/(2p)}$. Thus one half of the exterior decay can absorb every polynomial cost to power $n$. On the inner region the error in the exponent from smoothing is at most $R_2$, fixed when $n$ grows. The arithmetic-geometric mean on each block uses $L^{p'}$ with $p'=p/(p-1)$ and gives $\rho_i^{p-1}+\gamma^{p-1}\le(\rho_i+\gamma)^{p-1}$.
* For unit $L^p$ inputs, near extremality of $X$ forces flatness even before the geometric-mean estimate, because $k/2<p$. At a nearby compatible phase, an $l$-fold perpendicular term with $l>4$ has exponent $l(2/l-1/p)/(1/2-1/p)=(4p-2l)/(p-2)>3$ at $p=2k$. The cases $l=3,4$ follow from $l/2\le2$. Thus the near and far binomial estimates do meet, since $\eta^3=\delta^{6/5}$ and $\eta^2=\delta^{4/5}$. The parameters can be selected in the order $\delta,\eta,\kappa,\gamma,\epsilon,\tau$, then $n$ large and smoothing sufficiently fine at each $n$.

The subsequent abelian argument also passes these checks. In particular $D_bD_a=U_a(b)^{-1}D_{a+b}$, with the reciprocal, and the normalized derivative count includes the character kernel. The obstruction at $k-1=p$ prime uses $p$-adic valuation $a-1$ rather than only a mod-$p$ power sum. This is necessary when $p^a\parallel n$ and $a>1$.

## A stronger weighted theorem

Here is an extension of both the contour and its local evaluation. It allows arbitrary fixed bounded pair densities and substantial correlations between pairs. It does require phase stability. The case when all pairs are uniform is particularly simple and applies to linear forms in arbitrarily many underlying variables.

Let $k\ge3$ and $M\ge1$ be fixed. Let $\nu=\nu_n$ be a probability distribution on $[n]^k$ with all one-coordinate marginals uniform. Write $\nu_S$ for its marginal on coordinates in $S$. Assume
\[
 \max_{x,y}\nu_{ij}(x,y)\le M n^{-2}
 \qquad(i\ne j). \tag{A}
\]
For distinct coordinates put
\[
 K_{ij}(x,y)=n^2\nu_{ij}(x,y)-1,\qquad
 \mathsf K_{ij}(x,y)=K_{ij}(x,y)/n,\qquad \mathsf K_{ii}=0 .
\]
Use ordinary matrix multiplication with the $1/n$ included in each off-diagonal block. Define
\[
 D_S=n^2\sum_{x_S}\nu_S(x_S)^2 \quad (|S|\ge2),\qquad
 E=\frac12\sum_{|S|\ge3}(-1)^{|S|}D_S .
\]
In particular $0\le D_S\le M$. Let $\mathcal H$ consist of the compatible tuples of phases, modulo constant phase rotations of product one. Compatibility means $\prod_i\phi_i(X_i)=1$ almost surely for $X$ of law $\nu$. Assume the two uniform conditions (i),(ii) of the transversal design theorem in [directions.tex](../paper/directions.tex), with this law. They require uniform separation of distinct representatives and that arbitrary phases whose product has mean of modulus $1-o(1)$ approach some representative up to phase rotations on the individual slots.

**Claim.** One has $\log|\mathcal H|=o(n)$ and $I+\mathsf K\ge\beta I$ for some fixed $\beta>0$ for all large $n$. Write $\pi_n=n!/n^n$. If a compatible tuple has $\prod_{i,x}\phi_i(x)\ne1$ then $\Pr_{\nu^{\otimes n}}(I_n)=0$, where $I_n$ is injectivity in all columns. Otherwise,
\[
 \Pr_{\nu^{\otimes n}}(I_n)=|\mathcal H|\pi_n^k\,
       \frac{\exp(E)}{\sqrt{\det(I+\mathsf K)}}(1+O(1/n)). \tag{B}
\]
Constants can be taken uniformly over families with fixed $k,M$ and uniform phase separation and stability. The proof below gives two more individual facts that do not require the phase hypotheses. The spectral lower bound alone suffices for the local evaluation, and a centered spectral upper bound is unnecessary.

For an index-one orthogonal array each $D_S=1$ for $|S|\ge2$, $\mathsf K=0$, and $E=-\binom{k-1}{2}/2$. In the weighted completion setting with pair-injective support, each $D_S$ for $|S|\ge2$ equals $n^2\sum_x\nu(x)^2$, giving the exponent from the four-column completion theorem. The determinant term also agrees. In (B), one need not assume smallness of $\|\mathsf K\|_{\rm op}$. For example, let $n$ be even, give each column a balanced sign function, and with probability $a\in(0,1)$ draw a uniform common sign and then independent labels of that sign. With the remaining probability $1-a$ sample the full uniform product. This has $M=1+a$, the kernel on the sign modes is $a(\mathbf1\mathbf1^\top-I)$ and all other modes give zero. The largest eigenvalue $a(k-1)$ may exceed one. The independent component forces stability at the trivial phase, since a product with mean near unit modulus under the mixture must also have mean near unit modulus on the independent component. An ordinary power series for the cycle contribution need not converge at the desired parameter in this example.

### 1. Uniform entropy and spectral gap

Only uniform marginals are needed for the initial derivative $L^2$ bound and truncation in [directions.tex](../paper/directions.tex). For bounded inputs sample each coordinate independently with probability $q=n^{-1/(2(k-1))}$ as there. Conditional on $X_i=x$, draw two independent copies of the other labels. The probability they coincide in any slot is at most $(k-1)M/n$ by (A). If they share no coordinates the covariance of the corresponding sampled products is zero. Otherwise it is bounded in absolute value by $2B^{2(k-1)}q^{-(k-1)}$ for inputs bounded by $B$, since in each slot one can share at most one sample. The same variance bound $O_{B,k,M}(n^{-1/2})$ follows, giving the same net conclusion. In fact the entropy alone would follow from maximum conditional atom bounded by $n^{-c}$ in every other slot for any fixed $c>0$, by using $q=n^{-c/(2(k-1))}$. Each compatible input in each slot is a derivative. Taking the product of fixed-radius derivative nets over all slots and using (i) now gives $\log|\mathcal H|=o(n)$.

The matrix $I+\mathsf K$ is the identity on blockwise constants. On the real subspace of blockwise mean-zero vectors its quadratic form in probability normalization is
\[
 \langle f,(I+\mathsf K)f\rangle=\mathbb E_\nu\left(\sum_i f_i(X_i)\right)^2 .
\]
If there were eigenvalues $\lambda\to0$, take real mean-zero eigenvectors $f$ normalized by $\sum_i\|f_i\|_2^2=1$. Their entries are bounded by a uniform constant since $(1-\lambda)f=-\mathsf K f$ and the pair densities are bounded. Then the phases $\exp(i t f_i)$ have product tending to one in mean square at every fixed real $t$. For small fixed positive $t$ the sum of the squared angular distances from the trivial tuple is $t^2+O_{k,M}(t^3)$ by Taylor expansion and the normalization. This contradicts (i),(ii) by taking $t$ small enough, since no other representative can approach this tuple by separation. Here angular distance up to scalar and Euclidean distance after scalar rotation are within a factor of $\sqrt2$ of each other on unit phases. This proves the spectral lower bound.

### 2. A variable change for the interpolation

Throughout this argument $k,M,\beta$ are fixed, and $C$ denotes constants that can increase. In addition to $\|\mathsf K\|_{\rm op}\le k-1$ by the marginal conditions and blockwise Cauchy–Schwarz, one has $\|\mathsf K\|_{\rm HS}=O(1)$ and $\operatorname{tr}\mathsf K=0$. All arguments below use the lower bound $I+\mathsf K\ge\beta I$, decreasing $\beta$ to at most one.

For the tensor of $\nu$ we still have $|X(u)|\le\prod_i\|u_i\|_k$ by ordinary Hölder on the probability space. At blockwise $L^{2k}$ norm one, near equality therefore forces flat moduli as before. The estimate for $l\ge3$ perpendicular insertions in the contour argument also still holds, since the pair Hölder inequality gains just a factor $M$ by (A). One insertion vanishes by the marginals. The two-insertion term need not vanish.

Fix a compatible phase and write $A=A_\phi$, $B=X-A$. I claim that for some fixed $a,c>0$, for all small enough $d=d_\phi(u)$ on blockwise $L^{2k}$ unit inputs, one has
\[
 |A(u)+tB(u)|\le1-cd^2
 \qquad\text{whenever}\quad \operatorname{dist}(t,[0,1])\le a . \tag{C}
\]
Multiply away the compatible phases and rotate each block by a scalar so that $m_i=\mathbb E u_i\ge0$. Put $w_i=u_i-m_i$. Then $\sum_i\|w_i\|_2^2\le d^2$ and $\|w_i\|_{2k}\le2$. Uniformly as $d\to0$,
\[
 X(u)=A(u)+\sum_{i<j}\mathbb E_\nu w_i(X_i)w_j(X_j)+O(d^3),
 \qquad A(u)=1-d^2/2+O(d^4).
\]
In particular $|B(u)|\le C d^2$. Suppose $1-|X(u)|=o(d^2)$ along a sequence with $d>0$ tending to zero. Hölder gives $\|u_i\|_k=1-o(d^2)$, whence
\[
 \mathbb E (|u_i|^k-1)^2=2(1-\mathbb E|u_i|^k)=o(d^2).
\]
Thus $\|\operatorname{Re}w_i\|_1=o(d)$ by
$2\operatorname{Re}(u_i-1)=|u_i|^2-1-|u_i-1|^2$,
$\|u_i-1\|_2^2\le2(1-m_i)$ and $||u_i|^2-1|\le||u_i|^k-1|$. Consequently the real-real pair terms are $o(d^2)$ by (A). Writing $y_i=\operatorname{Im}w_i$, one obtains
\[
 |X(u)|=1-d^2/2-\tfrac12\langle y,\mathsf K y\rangle+o(d^2)
       \le 1-\beta d^2/2+o(d^2),
\]
a contradiction. This proves a uniform quadratic loss for $X$ near the representative. Both $X$ and $A$ now have that loss, hence so do their convex combinations, and (C) follows by $|B|\le Cd^2$.

For a large fixed $L$ put $\alpha=1-e^{-L}$, $\rho=(1-e^{-L}/2)/\alpha>1$, and
\[
 \zeta(w)=-\log(1-\alpha w)/L .
\]
Then $\zeta(0)=0,\ \zeta(1)=1$, all Taylor coefficients are nonnegative, and $\zeta$ maps $|w|\le\rho$ into any prescribed fixed neighborhood of $[0,1]$ by increasing $L$. Indeed the real part lies between $-\log(2)/L$ and $1+\log(2)/L$ and the imaginary part has magnitude at most $\pi/(2L)$. Choose $L$ large enough for (C) and the further small-neighborhood requirements in the local evaluation below.

Write $\mathcal T_N g=\sum_{j=0}^{N}[w^j]g(w)$ for Taylor truncation followed by evaluation at one, where $N=\lfloor\delta n\rfloor$ for small fixed $\delta>0$. Use the models
\[
 P_\phi=\mathcal T_N (A_\phi+\zeta(w)B_\phi)^n .
\]
For a far representative, the coefficient of $\binom nj A^{n-j}B^j$ in this truncation lies between zero and one, vanishing for $j>N$. The far estimate of the manuscript is unchanged. In the near region, (C), the weak tensor comparison and $|\zeta|\le2$ give
\[
 |X(z)^n-P_\phi(z)|/V^n
 \le (1+5\gamma)^n\,\rho^{-N}/(\rho-1)
\]
by Cauchy on $|w|=\rho$, where $V$ is the product of the perturbed radii used there. This is exponentially small with $\gamma$ chosen sufficiently small after $\delta$ is fixed. All volume and exterior estimates of the contour are the same, so (locd) holds with these models.

For $\nu_0$ the independent uniform law, define
\[
 R(t)=\pi_n^{-k}\int I_n\,d(\nu_0+t(\nu-\nu_0))^{\otimes n}.
\]
The obstruction follows by multiplying phase identities. If all global phase products are one, all local contributions agree by changing variables. Since $\pi_n\ge e^{-n}$, we obtain
\[
 \frac{\Pr_{\nu^{\otimes n}}(I_n)}{\pi_n^k|\mathcal H|}
    =\mathcal T_N R(\zeta(w))+O(e^{-c n}). \tag{D}
\]

### 3. Centering and two integral transforms

The rest of this proof evaluates the truncated expression in (D). It uses (A), the marginals and the spectral lower bound. It does not appeal to the phase conditions. It is important that the truncation is in $w$. A direct Taylor estimate at $t=1$ may fail when $\mathsf K$ has an eigenvalue greater than one.

Let $F$ denote the normalized permutation indicator on a single column, and $\Pi_A$ its centered projection on the positions in $A$, as in the manuscripts. For each active position specify its set of active columns. The expansion of $R(t)$ in these projections gives a factor $t$ for every active position, and restricts the other positions to have no active columns. Every active position has at least two active columns by one-label uniformity. Call those with at least three active columns ordinary, those with just two binary. For an arrangement with $q$ ordinary and $b$ binary positions there is a factor
\[
 \frac{(n)_{q+b}}{q! b!}\,t^{q+b}.
\]
Here the ordinary and binary positions are numbered separately, and we sum their choices of active sets. Only $q+b\le N$ matters prior to resumming.

Integrate ordinary positions with their actual marginals from $\nu$. At a binary position with active columns $i,j$, replace the marginal by the signed density $K_{ij}$ against independent uniforms on the two endpoints. This holds by centering. Thereafter each individual binary endpoint has to occur in the conditional-expectation term for its active column. Indeed if one is omitted, integration in that variable gives zero by the columnwise zero sums of the kernel.

Put $U_j=n^j/(n)_j$ for $j\le n$. Introduce independent auxiliary variables $Z_i=n/Y_i$ with $Y_i$ of Gamma density $y^n e^{-y}/n!$ for $y>0$. Then $\mathbb E Z_i^j=U_j$. In a fixed column $i$ let $\mathcal F_i$ be the set of labels seen at ordinary active positions there, $a_{ix}\ge1$ their multiplicities, $a_i=\sum_{x\in\mathcal F_i}a_{ix}$, and $b_i$ the number of binary endpoints there. Let $B_i$ be the tuple of these $b_i$ labels. For a fixed ordinary assignment the projection in column $i$, under the binary kernel integrals, can be replaced by
\[
 (-1)^{a_i-|\mathcal F_i|}
 \mathbb E_{Z_i}
 \left[ Z_i^{b_i} I(B_i)
      \prod_{x\in\mathcal F_i}\big(a_{ix}Z_i\mathbf1_{x\notin B_i}-1\big)\right]. \tag{E}
\]
Here $I(B_i)$ is injectivity on the binary endpoints, and $x\notin B_i$ tests all of those values. For the verification, the conditional expectation of $F$ on $j$ positions equals $U_j$ times injectivity there. In the alternating projection sum include all binary endpoints, then choose at most one ordinary position in each fiber, avoiding binary labels. This gives exactly (E).

To represent the falling factorial in the position count, put $\Theta=e^{i\theta}$ and introduce the complex measure
\[
 d\varpi(\theta)=\frac{n!e^n}{n^n}
 \exp\!\big(n(e^{i\theta}-1-i\theta)\big)\frac{d\theta}{2\pi},
 \qquad -\pi\le\theta\le\pi .
\]
Expanding the exponential gives $\int\Theta^m d\varpi=(n)_m/n^m$ for $m\le n$. This measure has total mass one, total variation bounded by an absolute constant, and
$\int|\Theta-1|^2 |d\varpi|=O(1/n)$ by Stirling and $1-\cos\theta\gg\theta^2$. The weight on an ordinary or binary position is now $n t$ with $t=\Theta\zeta(w)$, and the remaining prefactor is $1/(q!b!)$.

Fix a sufficiently small $\xi>0$. Restrict all the integrals to
\[
 |\theta|\le \xi,\qquad |Z_i-1|\le\xi\quad(1\le i\le k). \tag{F}
\]
The error after $\mathcal T_N$ is $O(e^{-c n})$ for all sufficiently small $\delta$. For the angular variable the tail has exponentially small total variation by the displayed density. For $Y_i$ this follows by an exponential moment estimate, using $\mathbb E e^{sY_i}=(1-s)^{-n-1}$ for $s<1$ and taking a small fixed $s$ of each sign. Polynomial factors in the $Z_i$ of degree at most $N$ in each variable cost at most $C^{q+b}$ in second moment times an absolute constant when their absolute coefficient sums are at most $C^{q+b}$. This follows from $U_j\le2^j$ for $j\le2N\le n/2$. The absolute coefficient sums in (E) satisfy such a bound, since $a+1\le2^a$ for $a\ge1$. Apply Cauchy–Schwarz on each tail. The kernels and the choices of active sets cost at most $C^{q+b}$, and $\mathcal T_N\zeta(w)^m\le1$. The remaining sum is bounded by
\[
 \sum_{q+b\le N}(Cn)^{q+b}/(q!b!)\le
       \exp\big(O(\delta\log(1/\delta))n+O(\log n)\big),
\]
absorbed by the tail estimates.

For powers of a single $Z_i$ the following bounds will be useful. With $j\le 2N$,
\[
 |\mathbb E (Z_i-1)^j|\le C^j(j/n)^{\lceil j/2\rceil},\qquad
 \mathbb E |Z_i-1|^j\le C^j(j/n)^{j/2}. \tag{G}
\]
For the first one set $h_j=\mathbb E(Z_i-1)^j$. As $n(U_{j+1}-U_j)=j U_{j+1}$, applying the identity $n\mathbb E[(Z_i-1)f(Z_i)]=\mathbb E[Z_i^2 f'(Z_i)]$ to $f(z)=(z-1)^j$ gives $(n-j)h_{j+1}=j(h_{j-1}+2h_j)$. Use $h_0=1,h_1=0$ and induction, bounding all ratios through $j$ by $2j/n$. The second bound follows by Cauchy–Schwarz and the first with $2j$, which is valid by the same argument for $2j\le4N\le n/2$. The signed estimate still holds on the restricted set (F), with an increased $C$, because the discarded expectation of an odd power is bounded by $\xi^{-1}\mathbb E|Z_i-1|^{j+1}$ outside the restriction in this variable. We always take $\delta$ small enough for all the indicated moments.

### 4. Resumming the binary positions

The following derivation treats the series first as a formal Taylor series in $w$, retaining the terms that can influence degrees at most $N$. We then exhibit analytic continuations to the disk $|w|\le\rho$ of the resummed expressions. The constants $\xi$ in (F) and $1/L$ in the choice of $\zeta$ are taken small enough that $t=\Theta\zeta(w)$ remains in a sufficiently small neighborhood of $[0,1]$ on this disk.

For each ordinary fiber expand
\[
 a_{ix}Z_i\mathbf1_{x\notin B_i}-1
       =(a_{ix}Z_i-1)-a_{ix}Z_i\mathbf1_{x\in B_i}.
\]
Call the fibers selecting the second term pins. Write $P_i$ for their labels, $p=\sum_i|P_i|$. Since $B_i$ is injective, for each pin we can assign one of the binary endpoints in its column to this specified label, summing over distinct endpoints. All still free endpoints in column $i$ must avoid $P_i$. Impose injectivity on them by the partition inclusion-exclusion formula, with weight $(-1)^{j-1}(j-1)!$ on each block of size $j$. This is the cycle-partition formula obtained from signed permutations of the endpoints.

Draw each binary position as an edge connecting its two endpoints. Each pin is a marked degree-one vertex with fixed color and label. Each free block is a vertex with its degree the block size. It has one freely summed color $i$ and a uniform label summed over the complement of $P_i$, using the measure $n^{-1}\sum_{x\notin P_i}$ without renormalization. Same-color endpoints connected by an edge receive weight zero by defining $K_{ii}=0$. Each edge carries $t Z_i K_{ij}(x,y)Z_j$. If the graph has $b$ edges and $v$ free vertices the remaining power of $n$ is $n^{v-b}$. Indeed binary positions give $n^b$, uniform endpoint probabilities give $n^{-2b}$, and each free vertex gives back $n$.

For precision on multiplicities, one can start with $2b$ numbered endpoint slots, consecutive pairs forming oriented edges. Sum over both orientations of every edge and divide by $2^b b!$, which includes the original $1/b!$. Equivalently, form a vertex list with distinguishable pins, an ordered list of $h$ free leaves, an ordered list of $d_2$ free degree-two vertices and an ordered list of $v_*$ free vertices of degrees $d_j\ge3$. Pair all the vertex stubs. Divide by
\[
 h!\,d_2!\,v_*!\,(2!)^{d_2}\prod_j d_j!.
\]
The high degrees are summed as an ordered list. Indeed a pairing can be assigned to the original edge slots in $2^b b!$ ways before forgetting the order of the stubs at free vertices and the order of each list. The factors for vertex degrees must still be multiplied by the inclusion-exclusion weights. In particular a degree-two vertex gets a negative sign.

Collapse all chains of degree-two vertices into paths between the remaining stubs, retaining pure cycles as separate components. Set
\[
 \mathsf Z_{ix,ix}=Z_i,\qquad \mathsf S_{ix,ix}=\mathbf1_{x\notin P_i},
 \qquad B=\mathsf Z\mathsf K\mathsf Z,\qquad A=\mathsf S B\mathsf S ,
\]
with $\mathsf Z,\mathsf S$ diagonal. The sum of all pure cycles is
\[
 \exp\!\left(\frac12\sum_{\ell\ge2}
         \frac{(-1)^\ell t^\ell}{\ell}\operatorname{tr}(A^\ell)\right)
          =\det(I+tA)^{-1/2}. \tag{H}
\]
Every length-$\ell$ cycle has the sign $(-1)^\ell$. Its free-label integrations give exactly the trace, since $B$ includes $1/n$. Ordering its vertices from a start in one of the two directions gives the divisor $2\ell$, and each vertex stub order cancels its $2!$. For the double edge this gives $1/4$, also seen by the two possible pairings joining the two degree-two vertices divided by $2!(2!)^2$. A self-loop gives zero. An unordered collection of cycles exponentiates the connected sum by the vertex-list factorials.

For each oriented listing of a path from one specified stub to another, with the listing direction fixed by the two distinguishable stubs, the internal degree-two vertices likewise contribute just their negative signs. Summing all lengths at least one gives the following kernel on endpoint color-label pairs, keeping the power $n^{v-b}$ outside:
\[
 \mathcal R=n t\big(B-tB\mathsf S (I+t A)^{-1}\mathsf S B\big). \tag{I}
\]
Indeed a length-$\ell$ path uses $\ell-1$ internal uniform averages and $\ell$ unscaled kernels, giving an overall $n$ when the latter are replaced by $B$. The series for the inverse proves (I) formally. Distributing the internal degree-two vertices among the ordered paths and the cycles exactly uses their list factorial. Inserting such a vertex increments $v$ and $b$ by one, leaving $n^{v-b}$ unchanged. Loops of the collapsed pairing are permitted, with their two different endpoint stubs at the same vertex.

These expressions are uniformly bounded and analytic in $w$ on the required disk. For real $Z_i$ in (F), $A$ is real symmetric, with Hilbert–Schmidt norm $O(1)$ and trace zero. Its eigenvalues stay in a fixed compact subinterval of $(-1,\infty)$. Indeed $\mathsf S\mathsf K\mathsf S$ has minimum eigenvalue at least $-1+\beta$, and $\|\mathsf Z-I\|_{\rm op}\le\xi$. Thus for $t$ in the specified small neighborhood, $(I+t A)^{-1}$ has bounded operator norm. The branch in (H) is chosen from value one at zero. A uniform bound on (H) follows from $\sum_\lambda|\log(1+t\lambda)-t\lambda|\ll\sum_\lambda\lambda^2$ over the eigenvalues, with the logarithm continued from zero. For (I), each row of $B$ has Euclidean norm $O(n^{-1/2})$ and every entry is $O(1/n)$, so every entry of $\mathcal R$ is $O(1)$. These bounds also hold for the first two derivatives in each of the $Z_i$ and in $t$. This follows by differentiating the inverse and using the same bounds for derivatives of $B$ and $A$. In differentiating the log determinant use
\[
 \operatorname{tr}\big((I+t A)^{-1}\partial(t A)\big)
 =-\operatorname{tr}\big((I+t A)^{-1}t A\,\partial(t A)\big),
\]
where the trace of the differentiated matrix vanishes. The two Hilbert–Schmidt bounds suffice also for a second derivative.

The kernel $\mathcal R$ has vanishing row and column sums on each individual opposite color, because both outer copies of $B$ have that property. A free leaf summed over the complement of $P_i$ at the end of a path therefore gives a factor at most $C|P_i|/n$. If both endpoints are free leaves both gains apply by taking the complement on each side. These facts persist for derivatives.

### 5. A summable bound for the collapsed terms

Write $\tau=\sum_{j=1}^{v_*}(d_j-2)$ and $R=p+h+\tau$. Here $R$ is the excess parameter for the collapsed graph. The number of remaining stubs is $R+2v_*$, so $R$ is even. There are $(R+2v_*)/2$ paths and
\[
 n^{v-b}=n^{(h-p-\tau)/2}=n^{h-R/2}.
\]
Only $q+(R+2v_*)/2\le N$ affects the truncated series. We therefore keep exactly those choices of the ordinary position count and the remaining graph data satisfying this last bound. For each fixed $n$ there are finitely many such choices, with $R\le2N$. The cycles and paths within each choice are resummed as in (H),(I), whose Taylor expansions are the exact original ones. In particular retaining arbitrary lengths in them is legitimate even when they produce some powers above $N$.

For prescribed ordinary labels, active sets and pins, omit for now the ordinary factors in (E), the $n^q/q!$ position factor and $t^q$. At fixed $R>0$, sum absolute values over the remaining graph data **after** resumming paths and cycles. The result, uniformly on $|w|\le\rho$, is bounded by
\[
 C^R (R/n)^{R/2}. \tag{J}
\]
In fact free label integrations cost only a constant per vertex apart from a gain $(p/n)^h$ for the free leaves, and the colors cost at most $k$ choices per free vertex. Since $v_*\le\tau\le R$, the number of pairings of the remaining stubs is at most $(3R)^{R/2+v_*}$. The high-vertex weights after division by $d_j!$ have absolute value $1/d_j\le1$. The numbers of choices of the degree composition and counts are at most $C^R$. The remaining bound follows from
\[
 n^{h-R/2}(p/n)^h
       \frac{(3R)^{R/2+v_*}}{h!\,v_*!}
 \le C^R(R/n)^{R/2}
\]
using $p^h/h!\le e^p$ and $R^{v_*}/v_*!\le e^R$. Differentiating in a $Z_i$ costs at most another factor $C^R$. For $R=0$ the bound is a constant, since only (H) remains. All constants are independent of the choices in (F).

For a fixed ordinary assignment let $s$ be the total number of its singleton active fibers. Let $j$ of those be pins. The ordinary factors in (E) after pin selection, apart from their signs and the position factors, are
\[
 \prod_{(i,x)\ \mathrm{unpinned}} (a_{ix} Z_i-1)
 \prod_{(i,x)\ \mathrm{pinned}} (-a_{ix}Z_i).
\]
Remove the $s-j$ unpinned singleton factors. The resulting product and its first derivatives on (F) are bounded by $C^q$ using $\sum_{i,x}a_{ix}\le kq$. Upon integrating in the $Z_i$, the removed factors contribute a bound
\[
 C^q (q/n)^{\lceil(s-j)/2\rceil}
\]
in addition to the bounds just obtained for the remaining integrand, with absolute values taken after integration. If $s-j$ is even, (G) suffices directly. If it is odd, choose a column with an odd number of such factors, say $u$. Holding all other variables fixed, freeze the rest of the integrand at $Z_i=1$ and use the signed estimate in (G) on $(Z_i-1)^u$. The error costs the first derivative bound times the absolute estimate at $u+1$. Each gives the additional half power. Use the absolute estimates on the other columns. The cost of $t^q$ is at most $C^q$.

Summing (J) over even $R\ge p\ge j$ with $R\le 2N$ pays at most $C^{q+1}(q/n)^{\lceil j/2\rceil}$ when $j>0$. Indeed the ratio of the bounds two steps apart is at most $C^2 e(2N+2)/n$, less than $1/2$ for sufficiently small fixed $\delta$. Use $j\le kq$ for the initial term. For $j=0$ the bound is constant, improving to $O(1/n)$ if $R>0$ is required. Thus the bound for all binary decorations together with (E), including the choices of pins and integrations (F), is
\[
 C^{q+1}(q/n)^{\lceil s/2\rceil}. \tag{K}
\]
For $s=0$, requiring a nonempty collapsed graph, equivalently $R>0$, improves this to $C^{q+1}/n$. At $q=0$ use the convention $0^0=1$.

### 6. The ordinary positions and evaluation

Now sum over ordinary assignments, their active sets and their count $q$, restoring the factor $n^q/q!$. Join two ordinary positions when they share an active label in an active column. Remove the $a$ two-vertex components in which all active labels are repeated, leaving $r=q-2a$ positions. Members of each removed pair have the same active set $S$, of size at least three. The probability they agree in all those columns is $D_S/n^2\le M/n^2$. This bound suffices even though the pair of cells need not agree outside $S$.

For completeness the residual estimate used in [directions.tex](../paper/directions.tex) holds here in probability form. Given the residual assignment, expose its vertices in a random order. For vertex $v$ let $k_v$ count active labels, $t_v$ the ones repeated elsewhere, $R_v$ the ones already seen, and $z_v=(2-R_v)_+$. With $d_v=1-\mathbb E z_v+(k_v-t_v)/2$, if $t_v\le2$ then $\mathbb E R_v\ge t_v/2$ gives $d_v\ge1/2$. If $t_v\ge3$ with at least two neighbors, choose three repeated labels with witnesses using at least two distinct neighbors. For three distinct witnesses $\mathbb E z_v\le3/4$, while for witness multiplicities two and one it is at most $2/3+1/6=5/6$, so $d_v\ge1/6$. Otherwise $t_v\ge3$ with exactly one neighbor, and $d_v\ge1/2$ except when all labels repeat, in which case $d_v=0$. Two of these exceptions cannot be neighbors after the removal. All exceptions pointing to the same neighbor use disjoint sets of active columns, as otherwise they would be adjacent themselves. Therefore
\[
 \mathbb E\sum_v z_v\le r+s/2-\beta_k r,\qquad
 \beta_k=\frac{1}{6(1+\lfloor k/3\rfloor)} .
\]
When $r>0$ a fraction at least $c_k/r$ of orders have their sum at most $B=\min(2r,\lfloor r+s/2-\beta_k r\rfloor)$ by Markov at $B+1$ and the fixed rational denominator. In any one order the pattern of repeated labels can be specified by the subsets of active columns already seen. This costs at most $2^{kr}$ choices. If the pattern requires one old label the probability at that step is at most $r/n$, and if it requires two or more the probability is at most $M(r/n)^2$ by (A). Averaging over the orders bounds the residual probability at fixed $s$ by $C^r(r/n)^{2r-B}$.

Choosing the residual vertices and removed pairings in $q!/(2^a a!r!)$ ways, and using (K), bounds the total with $r>0$ at fixed $q,a,s$ by
\[
 \frac{C^q}{a!}\frac{n^r}{r!}(r/n)^{2r-B}(q/n)^{\lceil s/2\rceil}
 \le \frac{C^q}{a!}(q/n)^{\lceil\beta_k r\rceil}.
\]
Here $r!\ge(r/e)^r$ and $(q/r)^r\le e^{q/e}$ cover the case $B>r$. The number of possibilities for $s$ is at most $kr+1$. Removing one factor $q/n$ and bounding the remaining powers by $\delta^{\beta_k r-1}$ gives $O(1/n)$ on summing, for $\delta$ sufficiently small. For $r=0$ the same pair estimate alone gives the bound $C^{2a+1}/a!$, improving by $1/n$ for a nonempty collapsed graph by the last assertion after (K).

We are left with $q=2a$ ordinary positions in removed pairs only and pure binary cycles. Their pin set is empty and their free-block projection factors from the ordinary positions have one factor $-(2Z_i-1)$ for each active pair in column $i$. In the ordinary integral permit additional active collisions between distinct pairs but keep these factors for the given pairing. This changes the result by $O(1/n)$ in total. Indeed in the rescaled weight of one pair with active set $S$, the mass at any given value $x$ of an active column $i$ is at most
\[
 n^2\sum_{x_S:(x_S)_i=x}\nu_S(x_S)^2\le M/n
\]
by (A) and the marginal condition. The unrestricted mass is at most $M$. Thus additional collisions between any two pairs cost at most $O(C^{2a}a^2/n)$ before the division by $2^a a!$, and the other factors on (F) have uniform exponential bounds in $a$. Once these collisions are allowed the pairs are independent, and the remaining $a$ sum extends to infinity with exponentially small error by the factorial.

For clarity, all the bounds starting with (J) have been uniform in $|w|\le\rho$ and for analytic expressions in that disk after resumming. Before integration or resummation the ordinary weight is $n^q t^q/q!$. The resulting analytic approximation to $R(\zeta(w))$ has the same Taylor coefficients through degree $N$ up to the exponentially small tail error in (F) and the discarded analytic terms of size $O(1/n)$ on the disk. Precisely, for a bounded analytic $g$ there,
\[
 |\mathcal T_N g|\le \frac{\rho}{\rho-1}\sup_{|w|\le\rho}|g(w)|,\qquad
 |g(1)-\mathcal T_N g|\le\frac{\rho^{-N}}{\rho-1}\sup_{|w|\le\rho}|g(w)|.
\]
The estimates therefore justify evaluation at $w=1$ of the following leading expression:
\[
 \int_{\text{restrictions (F)}}\!
 \det(I+t\mathsf Z\mathsf K\mathsf Z)^{-1/2}
 \exp\!\left\{\frac{t^2}{2}\sum_{|S|\ge3}
              (-1)^{|S|}D_S\prod_{i\in S}(2Z_i-1)\right\}
       d\varpi(\theta)\prod_i d\Pr(Z_i),
 \qquad t=\Theta\zeta(w).
\]
At $w=1$ the integrand and its first two derivatives in $\Theta,Z_i$ are uniformly bounded by the estimates after (I), with the same proof on the line segments to $(1,\ldots,1)$. The auxiliary measures have mean one, absolute second deviations $O(1/n)$ and total variation bounded, with exponentially small first-moment and mass errors after restriction. Taylor expansion to linear order therefore replaces all variables by one at error $O(1/n)$. This yields $\exp(E)\det(I+\mathsf K)^{-1/2}$. The quantity and its reciprocal are bounded by constants since $D_S\le M$, $\operatorname{tr}\mathsf K=0$, the Hilbert–Schmidt norm is bounded and the eigenvalues stay away from $-1$. Thus the error is relative $O(1/n)$. Together with (D) this proves (B).

### 7. Immediate specialization to multidimensional linear systems

Let $G$ be a finite abelian group of order $n$ and $\Lambda$ any finite abelian group. Take surjective homomorphisms $L_i:\Lambda\to G$ with $(L_i,L_j)$ onto $G^2$ for each pair. The pushforward $\nu$ of uniform measure on $\Lambda$ has $\mathsf K=0$. The proof of phase stability in [directions.tex](../paper/directions.tex) uses only that each $L_i$ maps the kernel of $L_j$ onto $G$ for $i\ne j$. This follows from pair surjectivity and all its other steps, including polynomial phase separation on $\Lambda$, are unchanged. With the same obstruction test and the same definition of $\mathcal H$ using these compatible normalized phases, the count of unordered $n$-subsets of $\Lambda$ projecting bijectively in each column is
\[
 \frac{|\Lambda|^n}{n!}\,\pi_n^k\,|\mathcal H|\,
 \exp\!\left(\frac12\sum_{|S|\ge3}
       \frac{(-1)^{|S|}n^2}{|\operatorname{im}L_S|}\right)
 (1+O_k(1/n)) ,
\]
provided the phase product obstruction is absent. Indeed $\nu_S$ is uniform on the image of the joint map $L_S$. No rank two hypothesis is needed. A joint kernel has already been accounted for in the factor $|\Lambda|^n$.

For example, take the $k=2^d$ Boolean cube forms $(x,h_1,\ldots,h_d)\mapsto x+\omega\cdot h$ with $d\ge2$ fixed. Any pair is onto and any triple is onto: translating one vertex to zero by coordinate flips leaves two distinct nonzero binary vectors, with a $2$ by $2$ minor equal to $\pm1$. Thus the exponent in the last formula is $O_d(1/n)$. In particular the normalized Gowers $U^d$ moment is $|\mathcal H|(1+O_d(1/n))$ whenever the global product test holds. For a cyclic group with smallest prime divisor greater than $k-1$, the phase argument for (poly) applies. At homogeneous degree $j\le k-2$ the coefficient equations on the $k$ vertices have rank $\sum_{i=0}^{\min(j,d)}\binom di$ over $\mathbb Z/n$. Indeed they are the evaluations of the binary monomials on supports of size at most $j$, with invertible multinomial scalars, and restricting to these supports gives the triangular inclusion matrix with diagonal one. Hence
\[
 |\mathcal H|=n^{\,\sum_{j=1}^{d-1}\sum_{i=j+1}^{d}\binom di}
 =n^{\, (d-2)2^{d-1}+1}.
\]
For $d=3$ this gives $n^5$ in agreement with the more precise result in [cube.tex](../paper/cube.tex).

### 8. A stable-law perturbation formula with arithmetic smoothing

Here is a further consequence of the same calculation. It treats possible breaking of exact compatibility by small changes. It supplies an absolute error even in the presence of phase cancellation. The previous theorem need not apply directly to the perturbed law.

Let $\nu^0$ have uniform independent pairs and satisfy the phase stability conditions with group $\mathcal H_0$. Suppose $\nu$ has uniform marginals and satisfies (A), with
\[
 \max_{i,x} n\sum_{y:\,y_i=x}|\nu(y)-\nu^0(y)|\le\eta .
\]
For each $\phi\in\mathcal H_0$ write $g_\phi(y)=\prod_i\phi_i(y_i)$, $P_\phi=\prod_{i,x}\phi_i(x)$ and $\Delta_\phi=1-\operatorname{Re}\mathbb E_\nu g_\phi$. The quantities $g_\phi,P_\phi$ do not depend on the chosen representative. For $\eta$ small enough in terms of the family constants,
\[
\begin{split}
 \frac{\Pr_{\nu^{\otimes n}}(I_n)}{\pi_n^k|\mathcal H_0|}
  &=e^{E_0}\Pr_{\nu^{\otimes n}}\!\left[
       \prod_{a=1}^n g_\phi(X^{(a)})=P_\phi\quad
                              \text{for every }\phi\in\mathcal H_0\right] \\
  &\quad+O\!\left(\frac{\eta+1/n}{|\mathcal H_0|}
                \sum_{\phi\in\mathcal H_0}e^{-c n\Delta_\phi}\right).
                                                        \tag{L}
\end{split}
\]
Here $X^{(a)}$ are the $n$ independent samples, and $E_0$ denotes $E$ computed using $\nu^0$. For example if all global tests hold at the base and $\eta=O(1/n)$, the event on the right has probability bounded below by a positive constant. Indeed each sample lies in the base support with probability $1-O(1/n)$, which suffices. In that case (L) gives relative error $O(1/n)$. When cancellation occurs a stronger formula in terms of balanced complex laws may be preferable.

To prove this, fix $\phi$ and suppress its subscript. Choose complex mean-zero functions $f_i$ by solving the equations that make
\[
 b_i(x)=\phi_i(x)e^{f_i(x)},\quad
 c_\phi=\mathbb E_\nu\prod_i b_i(X_i),\qquad
 \mu_\phi(y)=\nu(y)\prod_i b_i(y_i)/c_\phi
\]
have uniform marginals as a complex law. The fixed point map on $f$ takes the negative logarithm of
\[
 H_i(f)(x)=\mathbb E_\nu\left[g(X)e^{\sum_{j\ne i}f_j(X_j)}\mid X_i=x\right]
\]
and subtracts its uniform mean in each slot. On the ball $\max_i\|f_i\|_\infty\le C_0\eta$ the $H_i$ are $1+O_{C_0}(\eta)$, and we use the logarithm near one. At $f=0$ the fixed point map has supremum norm $O(\eta)$ independently of $C_0$. Its partial derivatives before mean subtraction are conditional averaging matrices divided by $H_i(f)(x)$ with a negative sign and complex weights in the numerator. Each differs from the negative uniform averaging matrix by a matrix of absolute row and column sums $O_{C_0}(\eta)$. For row sums use the assumption on the conditional total variation, $g=1$ on the base support, and the uniform multiplicative perturbations. For column sums use the same assumption in column $j$, and the uniform bound on the denominator. The base pair marginal is independent. Thus on mean-zero inputs, after subtracting the mean, the fixed point map is a contraction both in supremum and in block-sum $L^2$ norm, by the row and column bounds. Choose $C_0$ large enough, then $\eta$ small. The fixed point gives the claimed marginals by summing over each slot.

Since $g$ can differ from one only on the extra support, whose conditional mass in each slot is at most $\eta$, Cauchy–Schwarz gives
\[
 \mathbb E_x |H_i(0)(x)-1|^2\le 2\eta\Delta_\phi,\qquad
 |\mathbb E_\nu g-1|^2\le2\eta\Delta_\phi .
\]
The $L^2$ contraction therefore gives $\sum_i\|f_i\|_2^2=O(\eta\Delta_\phi)$. Expanding the exponential in $c_\phi$, the linear term is $\sum_i\mathbb E_x[(H_i(0)(x)-1) f_i(x)]$ and the higher-order terms are $O(\sum_i\|f_i\|_2^2)$. Hence
\[
 |c_\phi-\mathbb E_\nu g|=O(\eta\Delta_\phi),\qquad
 |c_\phi|,\ |\mathbb E_\nu g|\le e^{-\Delta_\phi/2}
\]
after reducing $\eta$. At the trivial tuple $c_\phi=1$.

In the contour use the variables in the original scale with tensor $X_\nu(z)=\mathbb E_\nu\prod_i z_i(X_i)$ and local models
\[
 A_\phi(z)=c_\phi\prod_i\mathbb E_x\big[z_i(x)/b_i(x)\big].
\]
These differ from the respective base tensors by $O(\eta)\prod_i\|z_i\|_p$. For $X_\nu$ this follows by applying ordinary $k$-factor Hölder under $|\nu-\nu^0|$, whose marginals are bounded by $\eta$ times uniform. Use the base near neighborhoods in the higher-power contour and include the rotated vectors $\overline{1/b_i}$ in the nets. Their norms are bounded and the group has subexponential size. The derivative nets for $X_\nu$ were proved under (A). Near each base representative use the $O(d^3)$ remainder at the base, with an additional $O(\eta)$ in the new tensor ratios. In the far estimate use the base bound for $|A_\phi|$ plus $O(\eta)$, and away from all representatives use the base fixed gap on $|X_\nu|$, reduced by $O(\eta)$. This allows the same contour proof for a fixed sufficiently small $\delta$, followed by choosing the perturbation threshold $\eta$ sufficiently small. Take the original Taylor truncation, corresponding to $\zeta(w)=w$; the near estimate uses the circle $|w|=2$. For each $\phi$ substitute $z_i\mapsto b_i z_i$ in its individual model. The coefficient of the transformed polynomial is $P_\phi$ times the old coefficient because the $f_i$ have mean zero. The transformed tensor is $c_\phi X_{\mu_\phi}$ and the transformed model is $c_\phi$ times the product of uniform means.

The local proof in Sections 3–6 above remains valid for $\mu_\phi$, using $t=\Theta w$ on $|w|\le2$. Its total variation is dominated by $(1+C\eta)\nu$. Thus the ordinary-row upper estimates hold with larger constants, and the leading pair weights use squares of the complex marginal entries without conjugation. The pair kernel of $\mu_\phi$ has absolute row and column sums $O(\eta)$ in matrix normalization, by the same estimates as for the contraction. Its operator norm is $O(\eta)$, so all needed resolvents are uniformly bounded for the indicated complex $t$, and the log determinant can be expanded by its absolutely convergent matrix series. The path reductions use symmetry under transpose and do not require a conjugation. The resulting stronger formula is
\[
 \frac{\Pr_{\nu^{\otimes n}}(I_n)}{\pi_n^k}
   =\sum_{\phi\in\mathcal H_0}\frac{c_\phi^n}{P_\phi}
       \frac{\exp(E_{\mu_\phi})}{\sqrt{\det(I+\mathsf K_{\mu_\phi})}}
     +O\!\left(\frac1n\sum_{\phi\in\mathcal H_0}|c_\phi|^n\right). \tag{M}
\]
The exponentially small contour error is absorbed using the trivial tuple. The square root uses continuation from the identity.

Finally $\|\mu_\phi-\nu^0\|_1=O(\eta)$ and the pair density bounds imply $E_{\mu_\phi}=E_0+O(\eta)$. The squared Hilbert–Schmidt norm of $\mathsf K_{\mu_\phi}$ is $O(\eta)$ by its entrywise and row bounds, so the determinant factor is $1+O(\eta)$. Also
$|c_\phi^n-(\mathbb E_\nu g)^n|\ll \eta e^{-c n\Delta_\phi}$ by telescoping the powers and using the previous damping. Replacing these factors in (M) and using orthogonality of the finite phase group gives (L), since $\phi\mapsto \prod_{a=1}^n g_\phi(X^{(a)})/P_\phi$ is a character.

### 9. A two-coordinate check

The derivation of (B) also works with $k=2$. The ordinary positions disappear, and the binary cycle determinant survives. In this case take $\nu_{ij}=A_{ij}/n$ for a doubly stochastic matrix $A$ with entries bounded by $M/n$ and second singular value at most $1-b$. The phase near-equality condition follows by decomposing the two inputs into constants and centered parts. If $a,c$ are the moduli of their means, the absolute average is at most
\[
 ac+(1-b)\sqrt{1-a^2}\sqrt{1-c^2}.
\]
Cauchy–Schwarz, first in one variable and then in the other, forces both means to approach modulus one when the average does. Thus only the trivial compatible tuple occurs. Writing $A_0=A-\mathbf1\mathbf1^\top/n$, the matrix $I+\mathsf K$ has diagonal blocks $I$ and off-diagonal blocks $A_0,A_0^\top$. Also the permutation probability equals $\pi_n\operatorname{per}(A)$. Hence
\[
 \operatorname{per}(A)=\frac{n!}{n^n}
       \frac{1+O_{M,b}(1/n)}{\sqrt{\det(I-A_0 A_0^\top)}} .
\]
This is a normalization and sign check on the cycle formula.

## Further audit of the completed directions manuscript

The later version of [directions.tex](../paper/directions.tex) covers arbitrary pairwise independent laws, mixed averages, all fixed cube dimensions and lifting. I checked the changes and the following points.

1. The covariance argument with two independent draws from the same conditional law is correct. The repeated-label event has probability at most $(k-1)/n$ under pair independence, even with many cells sharing two labels. The sampling expectation and the tail estimate still use the original probability normalization. No injectivity of the pair map is needed.
2. In the sparse bound the residual order argument only specifies up to two previous labels. It uses uniformity of one label and of each pair, and therefore still holds. For a removed pair with active set $J$, the rescaled collision mass on a specified value of column $i\in J$ is $n^2\sum_{x_J:(x_J)_i=a}\nu_J(x_J)^2\le1/n$. Thus the claimed probability bound for extra coincidences is valid without a lower bound on the unconditioned collision probability. Taking absolute error at this point, with no division by the probability of the removed pair, is essential.
3. With prescribed phases in the mixed theorem one should use the derivative nets of the original tensor in its **variable slots**, hence retaining all phase rotations even in the one-variable case. The original nets contain every needed derivative. The multiplier $Y$ consumes at most $(4^k(R/\gamma)^a)^l$ and this can indeed be absorbed after fixing the other parameters. The $a=0$ case can be read as the constant coefficient in zero variables. The reciprocal products from changing the variables are correct. Including the $\overline{P(\phi_i)}$ of the fixed slots matters at even orders.
4. I derived the same cube count independently by taking differences on the restriction to $h_j=0$ for $j\notin S$. These conditions describe the products over supersets exactly. In the cyclic phase count the $n$ choices of the scalar of a discrete primitive, rather than a monomial parametrization, give $|\mathcal P_j|=n^j$ even in small characteristic. There is no remaining obstruction on a cube, by taking all increments zero. The first correction comes from $D$-dimensional Boolean subsets of size four. The rational planes are parametrized by $6^D-2\cdot4^D+2^D$ coordinate maps from the binary square, divided by eight for the automorphisms of the square. The other binary planes have fourth Smith factor two. This matches $P_D$ and $B_D$ in the manuscript.
5. In the residual bound, the cap of three works uniformly for growing $m$. For fixed $m$ take exact partitions first and retain only their equalities, then optimize the order separately on each Sylow subgroup. This makes a separate integer gain at each prime available. In dimension three the binary rank is a lower bound for every prime because every nonzero binary minor with at most four rows and the constant column has a unimodular lift. For one through three independent rows, select a minor including that column using affine projection. Every four-point affine binary plane has exactly the same projection signs on the two members of a matched pair as calculated in the paper. My independent computation of the leading coefficient gives $1/(2^r r!)$ outside dimension three and $[z^r]\exp(z/2)I(z)^6 I(z/|2G|^2)$ in dimension three.
6. The top-derivative uniqueness argument works on composite groups. The single-slot probability of a nontrivial final character is at least $2^{1-d}$ even if the group has elements of many different orders. The analytic rank implication over prime fields is exactly [Cohen and Moshkovitz, Theorem 1](https://arxiv.org/pdf/2102.10509#page=3), which allows the threshold on field size to depend on $d$ and on the fixed rank bound, independently of the ambient dimension. The elementary subadditivity proof in the manuscript is enough here as well.

**One qualification needed in the lifting statement.** A polynomial phase need not itself be $e_n(P)$ unless its constant scalar is an $n$th root of unity. The hypotheses in the current draft allow arbitrary scalar multiples. Replace the relevant sentence by “For prime $n$, after dividing by $\varphi(0)$, write $\varphi=e_n(P)$ with $P$ a polynomial of degree at most $d$.” This scalar does not affect any correlation modulus, top derivative or decomposition claim. A direct justification of the classical representation when $n>d$ is to write the top derivative as $e_n(T)$ for a symmetric multilinear form $T$ over $\mathbb F_n$. Its polarization is realized by $P_d(x)=T(x,\ldots,x)/d!$. Divide out this phase and induct on degree, finishing with the scalar value at zero. All the other conclusions in the lifting proof are valid.

## Sharper lifting over prime fields

The following argument improves the support cutoff to $2\lfloor a\rfloor$, and the loss in global bias to $n^{-(d-1)}$, with this degree loss necessary even when the bias on permutations is one. It uses just the results already proved in the manuscript and elementary finite-dimensional regularization. The constants and threshold on $n$ in this refinement are ineffective for numerical purposes.

**Theorem.** Let $d\ge2$ and $a\ge0$ be fixed, $p$ a sufficiently large prime, $G=\mathbb F_p$, $H=G^p$, and $S$ the permutation vectors. Set $M_j(x)=\sum_{i=1}^p x_i^j$. For $\varphi=e_p(P)$ of degree at most $d$, suppose
$|\mathbb E_S\varphi|\ge p^{-a}$. Then for a unique leading coefficient $q$ as in the lifting corollary and some character $\chi$ supported on at most $2\lfloor a\rfloor$ coordinates one has
\[
 \left|\mathbb E_H \varphi(x)e_p(-qM_d(x))\overline{\chi(x)}
       \prod_{j=1}^{d-1}p\mathbf1_{M_j(x)=0}\right|
       \gg_{a,d} p^{-a}. \tag{N}
\]
In particular, for some $q_1,\ldots,q_{d-1}\in\mathbb F_p$ and $q_d=q$,
\[
 \left|\mathbb E_H\varphi(x)\overline{\chi(x)}
           e_p\!\left(-\sum_{j=1}^{d}q_j M_j(x)\right)\right|
       \gg_{a,d} p^{-a-d+1}. \tag{O}
\]

### 10. An estimate for arbitrary functions of a bounded number of linear forms

Write $\mathbf1$ for the all-ones vector and let $U_0\le\mathbb F_p^p$ be a subspace of dimension at most $m$ with $U_0\cap\mathbb F_p\mathbf1=0$. Here $m$ is fixed. Suppose $g:H\to\mathbb C$ has $|g|\le1$ and Fourier support in $U_0$. Put $U=U_0\oplus\mathbb F_p\mathbf1$, and let $\mathrm{pr}:U\to U_0$ be projection. I claim that
\[
 |\mathbb E_S g|\ge \tfrac12 p^{-a}
 \quad\Longrightarrow\quad
 \max_{\eta\in U,\ |\operatorname{supp}\eta|\le2\lfloor a\rfloor}
      |\widehat g(\mathrm{pr}\,\eta)|\gg_{a,m} p^{-a}. \tag{P}
\]
Fourier coefficients use normalized probability and the negative sign in the exponent.

First, for a sufficiently large fixed $K=K(a,m)$ any character of support greater than $K$ modulo constant vectors has permutation mean $O_{a,m}(p^{-a-m-2})$. Indeed use the fixed-support residual theorem at cube dimension two with $s=K$, where $K=2r-2$ and $(r-1)/4>a+m+2$. The model has no Fourier coefficient at such a frequency, by its explicit linear phase expansion. The residual correlation is bounded by its $U^2$ norm, which is $O_r(p^{(1-r)/4})$. Over at most $p^m$ coefficients of $g$ this gives negligible total contribution.

Every remaining frequency $\xi\in U_0$ has a unique representative $\eta=\xi+c\mathbf1$ supported on at most $K$ coordinates, since $p>2K$. The shift by a constant leaves its restriction to $S$ unchanged. All such supports lie in a set of at most $(m+1)K$ coordinates. Indeed the span of all vectors of weight at most $K$ in $U$ admits a basis of at most $m+1$ such vectors. Thus even the **number of distinct supports** is bounded independently of $p$.

For one exact support $T$ of size $t\le K$, use the partition expansion of injectivity on those positions. Its entire contribution to the permutation mean of $g$ is
\[
 \frac{p^t}{(p)_t}\sum_{\pi\ \mathrm{partition\ of}\ T}
   w(\pi)p^{|\pi|-t}\!
   \sum_{\substack{\eta\in U,\ \operatorname{supp}\eta=T\\
                      \sum_{i\in B}\eta_i=0\quad(B\in\pi)}}
       \widehat g(\mathrm{pr}\,\eta),\qquad
 w(\pi)=\prod_{B\in\pi}(-1)^{|B|-1}(|B|-1)! . \tag{Q}
\]
For a singleton block the inner set is empty. Otherwise $t-|\pi|\ge\lceil t/2\rceil$. With the support condition relaxed to containment in $T$, the inner list of $\eta$ is a subspace of dimension at most $t-|\pi|$, and projection to $U_0$ is injective since $T$ is proper. By inclusion-exclusion on zero coordinates within $T$, the inner sum is a combination of at most $2^t$ sums of Fourier coefficients on subspaces $W\le U_0$. Each is bounded by one because $\sum_{\xi\in W}\widehat g(\xi)=\mathbb E_{W^\perp}g$. Thus (Q) is $O_K(p^{-\lceil t/2\rceil})$. This disposes of $t>2\lfloor a\rfloor$ with an $o(p^{-a})$ error, even after summing over supports.

For smaller $t$, use instead the cardinality bound $p^{t-|\pi|}$ on the inner set. It cancels exactly against the displayed power. Thus (Q) is bounded by a fixed constant times the maximum in (P), proving the claim.

### 11. Removing nonlinear factors of high rank

We use as inputs the decomposition assertion in [directions.tex](../paper/directions.tex) and its usual ambient-space counterpart. Specifically, for fixed $j\ge2$ and $b>0$, if a polynomial phase of degree at most $j$ has bias of modulus at least $p^{-b}$ on permutations or on $H$, then its degree-$j$ part is of the form
\[
 c M_j+\sum_{\ell=1}^{C_j(1+b)}A_\ell B_\ell
                                                        \tag{R}
\]
with the positive degrees of homogeneous $A_\ell,B_\ell$ adding to $j$. In ambient space one may take $c=0$ by bounding the analytic rank of the top derivative by $2^j b$ and applying [Cohen and Moshkovitz, Theorem 1](https://arxiv.org/pdf/2102.10509#page=3). We only use finitely many fixed bounds $b$ below.

By the decomposition in the paper,
\[
 P=q M_d+P_*,\qquad
 P_*=\text{a function of }O_d(1+a)
       \text{ polynomials of degrees at most }d-1.
\]
Indeed use both factors of each product and the lower-degree part as generators. Include the protected polynomials $M_1,\ldots,M_{d-1}$, which all vanish on $S$. Call all other generators auxiliary. We are free to replace generators by a list from which they can still be computed. With $m$ generators in total let
$b(m)=\lceil a\rceil+2m+2d+10$. Whenever a nonzero linear combination of the degree-$j$ auxiliary parts for some $2\le j\le d-1$ admits representation (R) with bound $b(m)$, solve for one participating auxiliary. Remove that generator, add all factors on the right and the single lower-degree polynomial given by the difference of the linear combination of the original polynomials and its top part. All new degrees are less than $j$. The protected $M_j$ is already available. This works also for vanishing combinations of the leading parts, using zero products.

This process stops with $m\le C_{a,d}$. For the uniform bound, record counts of auxiliary generators by degrees $d-1$ down to one. Each move strictly decreases this tuple lexicographically, and there are only finitely many possible child tuples from any given tuple, by the bound in (R). The tree of possible tuples from the finitely many possible initial tuples is finite. Otherwise one could repeatedly choose a child with infinitely many descendants, obtaining an infinite strictly decreasing sequence. This also justifies choosing $p$ sufficiently large for all uses of (R) in advance, independently of the actual polynomial.

After the process replace the linear generators by $M_1$ and a basis of linear forms $Y$ on a frequency space $U_0$ complementary to the constant vectors in their span. Discard constant generators. These last simplifications may reduce the count. Keep the bound $b(m)$ from just before simplifying. Let $W$ denote the auxiliary generators of degrees at least two. On the common level set $M_1=\cdots=M_{d-1}=0$ we have
\[
 e_p(P_*(x))=\Gamma(Y(x),W(x)),\qquad |\Gamma|=1,
\]
for a function extended to all values of its arguments using the recovered expression (or arbitrary unit values outside the attainable set). Define $g(x)=\mathbb E_w\Gamma(Y(x),w)$ using a uniform vector $w$ of independent field values. Then $|g|\le1$ with Fourier support in $U_0$.

For every nontrivial linear combination of $W$ and arbitrary linear form in $x$, the resulting phase has bias less than $p^{-b(m)}$ on $S$ and on $H$, by the defining stopping rule at its highest participating degree and (R). The same ambient bound holds after adding any combination of the protected powers $M_j$, provided their largest added degree does not exceed that highest degree. Indeed (R) includes an arbitrary multiple of the corresponding $M_j$. If a larger degree $j\ge2$ occurs, then the degree-$j$ part is just a nonzero multiple of $M_j$. Its top derivative has exponentially small bias
\[
 \big(1-(1-1/p)^{j-1}\big)^p,
\]
since a coordinatewise product of $j-1$ increments must vanish at every position. Thus the ambient bias of the phase is still less than $p^{-b(m)}$ by the $U^j$ bound. This last argument also handles any nonzero protected higher power when there is no $W$ term.

Expanding $\Gamma$ in its Fourier series on the generator values, at cost at most $p^m$ in the sum of absolute coefficients, gives
\[
 \mathbb E_S e_p(P)=\mathbb E_S g + O(p^{m-b(m)}).
\]
For every $\eta\in U$, expanding the indicators of the protected powers in addition gives
\[
 \mathbb E_H e_p(P_*(x)-\eta\cdot x)
       \prod_{j=1}^{d-1}p\mathbf1_{M_j(x)=0}
   =\widehat g(\mathrm{pr}\,\eta)+O(p^{m+d-1-b(m)}).
\]
Indeed only pure linear terms survive to main order, and each frequency of $g$ has a unique shift by the $M_1$ direction that can equal $\eta$. Both errors are $o(p^{-a})$. Now (P) proves (N), and expanding its $d-1$ indicators proves (O). The coefficient $q$ is unique by the top-derivative argument in the manuscript, which works at any fixed inverse-power threshold and agrees with the initially selected coefficient.

### 12. Sharpness checks

The support bound in (O) cannot generally be decreased. For an integer $t\ge1$ take a linear phase on $2t$ coordinates with $t$ coefficients $1$ and $t$ coefficients $-1$. Its permutation mean is $(-1)^t t!p^{-t}+O_t(p^{-t-1})$ by the partition formula (Q), since precisely the opposite-sign pairings give the top power. At $t=1$ the exact modulus is $1/(p-1)$. Thus this meets the threshold $p^{-a}$ for $t=\lfloor a\rfloor\ge1$ and sufficiently large $p$. No smaller support can give the required ambient correlation. A nonzero diagonal power of degree at least two gives an exponentially small mean by its top derivative, and a linear shift by a constant frequency cannot decrease the support below $2t$ when $p>4t$.

For sharpness of the degree loss at $a=0$, take
\[
 P(x)=\sum_{j=1}^{d-1}x_j M_j(x).
\]
This phase is identically one on permutations. Condition on the first $d-1$ coordinates in the ambient average in (O). The polynomial on the remaining variables has pure-power coefficients $x_j-q_j$ for $j<d$ and $-q_d$ for degree $d$, besides the character. If a coefficient of degree at least two is nonzero the average is exponentially small by the top derivative on the remaining $p-d+1$ coordinates. If the linear coefficient differs from zero, with no higher coefficient left, a character of bounded support cannot cancel it on every remaining coordinate. The only residual possibility has $q_d=0$ and $x_j=q_j$ for all $j<d$, of probability $p^{-(d-1)}$. Hence the largest possible correlation is at most $p^{-(d-1)}+O_d(e^{-c_d p})$, with equality up to this error at zero character and zero diagonal polynomial.

### 13. Uniform approximation on polynomial factors with the optimal support cutoff

The same reasoning gives a strengthening tailored to normalized permutation tests. Fix integers $d\ge1,\ m\ge1,\ q\ge0$. For $H=\mathbb F_p^p$, $p$ prime, let
\[
 D_d(x)=\prod_{j=1}^d p\mathbf1_{M_j(x)=0},\qquad
 L_s(x)=\sum_{|A|\le s}\Pi_A F(x).
\]
Here $F$ is the normalized permutation indicator. For arbitrary polynomials $P_1,\ldots,P_m$ on $H$ of degree at most $d$, and **any** function $\Gamma:\mathbb F_p^m\to\mathbb C$ bounded in modulus by one,
\[
 \left|\mathbb E_S \Gamma(P_1,\ldots,P_m)
      -\mathbb E_H \Gamma(P_1,\ldots,P_m)D_d L_{2q}\right|
       \ll_{d,m,q} p^{-q-1}. \tag{S}
\]
In particular, when $q=0$, the joint distribution of any fixed number of bounded-degree polynomials on permutations has total variation distance $O_{d,m}(1/p)$ from the distribution under the uniform ambient law conditioned on the first $d$ power sums vanishing. The approximation in (S) for larger $q$ uses a signed weight.

To see this, repeat the factor reduction of Section 11, this time starting with the $m$ given polynomials and the protected powers through $d$. Do not remove the initial top degree separately. For a current list of size $l$, use $b(l)=2l+3q+2d+10$ in (R). The same termination proof gives a list of bounded size. On the vanishing-moment set the composed test is a function of the linear generators $Y$ and nonlinear auxiliaries $W$ bounded by one. Extend by zero if necessary. Averaging out $W$ over independent uniform values gives a bounded function $g$ of $Y$. Under permutations the replacement costs $O(p^{l-b(l)})$ by Fourier expansion and the stopping rule. Under $D_d L_{2q}$ the cost is at most
$O((2q+1)p^{l+d+2q-b(l)})$
by the same rule in ambient space, since the absolute Fourier sum of $L_{2q}$ is at most $(2q+1)p^{2q}$. Whenever the highest surviving nonlinear term is a protected power alone, use its exponentially small bias as in Section 11. In particular, after replacing the test by $g$, the protected powers of degrees $2,\ldots,d$ may also be omitted at negligible cost.

It remains to compare $\mathbb E_S g$ and $\mathbb E_H g D_1 L_{2q}$. The Fourier transform of $L_{2q}$ agrees with that of $F$ on frequencies of support at most $2q$ and vanishes elsewhere. The factor $D_1$ extends this equality to their constant shifts. Each such frequency has at most one representative of weight at most $2q$ when $p>4q$, and $F$ is invariant under the diagonal modulation. Therefore the difference consists exactly of the frequencies of $g$ at distance greater than $2q$ from the constant vectors. The proof of (P), using a sufficiently large fixed $K$ for the tail, shows that these contribute $O(p^{-q-1})$ in total by the bound on (Q). This proves (S).

The mass $\mathbb E_H D_d=1+O_d(e^{-c_d p})$ follows by expanding the powers and using the top derivative bound for every nonlinear combination and character orthogonality for a nonconstant linear combination. This justifies the total variation interpretation. For $q=0$ the event $x_1=x_2$ gives the sharp error order. In fact its ambient probability subject to $D_d$ is $p^{-1}+O_d(e^{-c_d p})$, as one sees by expanding the equality in characters, and its permutation probability is zero. For all $q$ the linear example of Section 12 with $t=q+1$ gives an error of order $p^{-q-1}$. Taking instead $t=q$ shows that $2q$ cannot be lowered to $2q-1$ in (S) for $q\ge1$. Indeed the nonconstant diagonal powers have exponentially small mean under any linear shift, and the constant-frequency shifts cannot make that example have support at most $2q-1$.

### 14. Linear factors on all finite abelian groups

There is a useful group version of Section 10. Suppose $G$ is any abelian group of order $n$, $H=G^n$, $L_s$ is as above, and put $D_1=n\mathbf1_{\sum_i x_i=\sum_{x\in G}x}$. Let $g$ be bounded by one with Fourier support in a subgroup $V\le\widehat H$ of size at most $n^m$ for fixed $m$. Put $U=V+\operatorname{diag}(\widehat G)$, writing the dual group additively. If $|\mathbb E_S g|\ge n^{-a}$, then for some $\eta\in U$ of support at most $2\lfloor a\rfloor$,
\[
 |\widehat{gD_1}(\eta)|\gg_{a,m} n^{-a}. \tag{T}
\]

Indeed the dimension-two residual estimate from the manuscript still removes frequencies farther than a fixed $K$ from diagonal shifts. For the remaining frequencies aggregate diagonal translates by replacing $\widehat g(\mathrm{pr}\,\eta)$ in (Q) by $\widehat{gD_1}(\eta)$. This is exactly the convolution with the Fourier transform of $D_1$, including its scalar from the required sum, and accounts for the value of the diagonal shift on $S$. The number of supports of size at most $K$ here may grow. All are contained in a set of size at most $K\log_2|U|=O_{K,m}(\log n)$. To prove this, successively adjoin to the generated subgroup one such vector outside it, each time at least doubling the size. Thus there are $O_{K,m}((1+\log n)^K)$ possible supports. The estimate by summation over subgroups in (Q) still holds. For a subgroup $W$ supported on a proper set, the average of $D_1$ over $W^\perp$ is one, since $W$ contains no nonzero diagonal character. Hence $\left|\sum_{\eta\in W}\widehat{gD_1}(\eta)\right|\le1$. This gives an $o(n^{-a})$ total contribution from $t>2\lfloor a\rfloor$ as before.

For the remaining supports of size $t$ and a partition $\pi$ without singletons, put $r=t-|\pi|$. Let $W_{T,\pi}$ be the subgroup of $U$ supported on $T$ and satisfying the within-block zero-sum equations. Its size is at most $n^r$. The groups of size less than $n^{r-1/2}$ give only $O_{K,m}(n^{-1/2}(1+\log n)^K)$ in the sum of normalized cardinalities $\sum_{T,\pi}|W_{T,\pi}|/n^r$ over the possible low-weight supports. For one of the larger groups each coordinate projection in $T$ has size at least $n^{1/2}$, since fixing the coordinate leaves at most $n^{r-1}$ choices. Whenever a large group involves a new coordinate, adjoining it multiplies the size of the generated subgroup by at least $n^{1/2}$. This can happen at most $2(m+1)$ times. Thus all large groups together involve at most $2K(m+1)$ coordinates. The total sum of normalized cardinalities is bounded independently of $n$. This proves (T) by the small-support argument in (Q). The empty support is included separately with unit normalized cardinality.

For instance, (T) applies to arbitrary bounded functions of at most $m$ homomorphic images to groups of order at most $n$. At the level of a full approximation, the proof of (S) for the linear part alone gives an $O_{m,q}(n^{-q-1}(1+\log n)^{K})$ error in replacing $\mathbb E_S g$ by $\mathbb E_H gD_1 L_{2q}$, for some fixed $K=K(m,q)$. If $G$ is cyclic and $V$ is generated by at most $m$ elements, for each prime divisor one needs at most $m+1$ generators for the low-weight part of the projected frequency group. This last observation is unnecessary for (T).

