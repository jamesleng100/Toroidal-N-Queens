# Optional lines, large pair correlations and the squarefree coefficient

This is an independent proof audit of the argument in [root checkpoint 11](../checkpoints/root-11.md). The main issue is whether the analytic resummation of arbitrarily many low-degree correlations is valid before Taylor truncation. I give my own derivation below, allowing the several sampling laws mentioned at the end of the checkpoint. In particular a pair of labels need not determine the other labels. The square board and toroidal regularity are treated as applications of the same statement. Throughout, an estimate uniform over a family may depend on any of its fixed constants. I use counting norms for matrices and probability norms on each individual block of coordinates.

## Statement and normalization

There are a bounded number of disjoint alphabets $V_i$ and a bounded number of sample types $a$. Each sample of type $a$ produces one letter in every alphabet indexed by a nonempty set $I_a$, with joint law $\nu_a$. There are $m_a$ independent samples of this type, also independent across types. Assume $m_a\asymp n$ and $|V_i|=N_i=\sum_{a:i\in I_a}m_a\asymp n$. Let $d=\sum_i N_i$. For fixed $C$, suppose
\[
 \max_v \nu_{a,i}(v)\le C/n,\qquad
 \max_{v,w}\nu_{a,\{i,j\}}(v,w)\le C/n^2,\qquad
 \sum_{a:i\in I_a}m_a\nu_{a,i}(v)=1.                                      \tag{1}
\]
Here $\nu_{a,J}$ is the marginal on $J\subseteq I_a$ and $i,j$ in the pair condition are distinct. Define
\[
 X_a(z)=\mathbb E_{\nu_a}\prod_{i\in I_a}z_i(L_i),\quad
 P(z)=\prod_a X_a(z)^{m_a},\quad
 K=\nabla^2_{z=0}\log P(\mathbf 1+\Pi z).
\]
In these definitions $L_i$ is the sampled letter and $\Pi$ subtracts the uniform mean separately in each alphabet. The Hessian uses ordinary coordinate derivatives. Put
\[
 b_J(x_J)=\sum_{a:I_a\supseteq J}m_a\nu_{a,J}(x_J),\qquad
 D_J=\sum_{x_J} b_J(x_J)^2,\qquad
 E=\frac12\sum_{|J|\ge3}(-1)^{|J|}D_J.                                    \tag{2}
\]
Use $\pi_N=N!/N^N$. A compatible phase $\phi$ assigns unit complex numbers to every letter, with $\prod_{i\in I_a}\phi_i(L_i)=\kappa_a(\phi)$ constant almost surely for each type. Take representatives modulo a scalar phase per alphabet, writing $\mathcal H$ for the list. Require the following uniform conditions.

* Distinct representatives have some alphabet with $|\langle\phi_i,\psi_i\rangle|\le1-c$ for some fixed $c>0$.
* Whenever phases $v_i$ have $|X_a(v)|=1-o(1)$ for all types along a sequence, then $\min_{\phi\in\mathcal H}\sum_i(1-|\langle v_i,\phi_i\rangle|^2)=o(1)$.

Here the inner products are uniform averages, linear in their first argument. The desired event is that no letter occurs twice within any alphabet. It is impossible if for some representative $\prod_v\phi(v)\ne\prod_a\kappa_a(\phi)^{m_a}$. Otherwise its probability is
\[
 [\textstyle\prod_v z_v]P(z)
   =|\mathcal H|\left(\prod_i \pi_{N_i}\right)
       \frac{\exp(E)}{\sqrt{\det(I+K)}}(1+O(1/n)).                         \tag{3}
\]
The underlying polynomial has degree $N_i$ in block $i$. Thus its squarefree coefficient equals the event probability exactly. Multiplying the phase identities over all samples gives the obstruction. The local expression in (3) is bounded above and below by positive constants after removing the factorials and $|\mathcal H|$.

## 1. Centering and a spectral gap

Let $C_0$ be the diagonal-block matrix having all entries $1/N_i$ in block $i$. Write $H$ for the Hessian of $\log P$ at $\mathbf1$ without any projection. The log gradient there is $\mathbf1$ by (1). By homogeneity $H$ sends each block's all-ones vector to its negative. Thus
\[
 K=\Pi H\Pi=H+C_0,\qquad
 H=\sum_a m_a\left(A_a-q_aq_a^t\right).
\]
Here $q_a$ lists the one-letter marginals for type $a$, padded by zeros, and $A_a$ has the pair marginals in the appropriate off-diagonal blocks and zero elsewhere. It follows that every entry of $K$ is $O(1/n)$, its Hilbert–Schmidt norm is $O(1)$ and its trace is $O(1)$. The projected Hessian is essential even at an optional alphabet. Without $C_0$ the determinant in (3) would vanish. For every real block-centered $f$,
\[
 f^t(I+K)f=\sum_a m_a\operatorname{Var}_{\nu_a}
                  \left(\sum_{i\in I_a}f_i(L_i)\right).                  \tag{4}
\]
This follows by summing the diagonal second moments with (1).

In fact $I+K\ge\beta I$ for some uniform $\beta\in(0,1]$. Otherwise take a real block-centered eigenvector $f$ of $I+K$ with eigenvalue tending to zero, scaled to $\|f\|_{\ell^2}^2=n$. Its entries are uniformly bounded by the equation $Kf=(-1+o(1))f$ and the entry bound on $K$. By (4) all variances tend to zero. Thus $\exp(it f)$ satisfies the approximate compatibility condition for any fixed real $t$. For sufficiently small fixed $t>0$ its angular distance squared to the constant tuple is between positive multiples of $t^2$, by the Taylor expansion and centering in each alphabet. No different representative can approximate it by separation. Indeed for unit vectors the norm distance up to scalar lies between $\sqrt{1-|\langle u,v\rangle|^2}$ and $\sqrt{2(1-|\langle u,v\rangle|^2)}$. This contradicts the second condition. Also $D_J\ll1$ for $|J|\ge2$, since $\max b_J\ll1/n$ and $\sum b_J\ll n$.

## 2. Uniform local control and interpolation

Let $k$ be the number of alphabets, with $k\ge2$, and choose $p=2k$. Both $\|u_i\|_p$ and the block inner products are in probability normalization. We use tuples of blockwise $L^p$ norm one. Applying Hölder with exponent $k$ in every type, adding factors one where necessary, and using weighted arithmetic-geometric mean on each alphabet gives
\[
 |P(u)|^{1/n}\le \prod_i\|u_i\|_k^{N_i/n}\le1.                            \tag{5}
\]
If the left side tends to one, every $\mathbb E(|u_i|^k-1)^2=2(1-\mathbb E|u_i|^k)$ tends to zero. Replacing by phases costs $o(1)$ in every $X_a$ by (1) and Hölder. By stability, outside sufficiently small fixed disjoint neighborhoods of the compatible list, (5) is bounded away from one.

Let $T_{\phi,\tau}u$ be defined by the projection onto the phase in each alphabet plus $\tau$ times its perpendicular complement. The squared angular distance to the phase is $D^2=\sum_i(1-|\langle u_i,\phi_i\rangle|^2)$. We claim there exist $\eta,A,c>0$ such that
\[
 |P(T_{\phi,\tau}u)|^{1/n}\le 1-cD^2\quad
    (D\le\eta,\ \operatorname{dist}(\tau,[0,1])\le A).                     \tag{6}
\]
To see this, multiply by the conjugate compatible tuple, rotating block scalars to have positive means $\lambda_i$ close to one. Now $u_i=\lambda_i(1+w_i)$ with centered $w_i$ and $\|w_i\|_2\le D/\lambda_i$, $\|w_i\|_p\le3$. Terms in any $X_a$ using $h\ge2$ inserted deviations have absolute value at most $C'\prod\|w_i\|_{h/2}$. This follows by Hölder on the product of all pairs raised to $1/(h-1)$, using (1). For $h\le4$ this gives $O(D^h)$. For $h>4$ interpolate with $L^p$ to get $O(D^{(4p-2h)/(p-2)})=O(D^3)$. One insertion costs $O(D)$. Thus the principal logarithms at the individual types may be Taylor expanded for $|\tau|\le 2$, and
\[
 \frac1n\log|P(T_{\phi,\tau}u)|
    =-\frac12 d_*^2+\frac{1}{2n}\operatorname{Re}(\tau^2 w^t K w)+O(D^3),
 \qquad d_*^2=\sum_i(N_i/n)(1-\lambda_i^2)\asymp D^2.                    \tag{7}
\]
Here $\sum_i N_i\log\lambda_i=-nd_*^2/2+O(nD^4)$, and the linear term vanishes by (1).

For real $\tau=1$ suppose the loss in (5) were $o(D^2)$ along some sequence $D>0$ tending to zero. Then $\mathbb E(|u_i|^k-1)^2=o(D^2)$. Writing $w=f+ig$ with $f,g$ real, we have $\|f_i\|_1=o(D)$ by $2\operatorname{Re}(u_i-1)=|u_i|^2-1-|u_i-1|^2$, the bound $||u_i|^2-1|\le||u_i|^k-1|$, and $\|u_i-1\|_2^2\le2(1-\lambda_i)=O(D^2)$. Therefore $f^t K f/n=o(D^2)$ by the entry bound. On the other hand
\[
 -g^t K g/n\le (1-\beta)\|g\|_{\ell^2}^2/n
     \le(1-\beta)\big(d_*^2+O(D^4)\big).
\]
Substitution in (7) gives a contradiction. The loss at zero is also bounded below by a positive multiple of $D^2$. The leading expression (7) is affine in $\tau^2$ on the real segment, with complex variation bounded by $O(A D^2)$ in its $A$-neighborhood. Taking $\eta,A$ small proves (6). This proof only needs the real part estimate in $L^1$, and handles individual heavy coordinates.

At $D\ge\eta$ there is a fixed $r_0>0$ such that $|P(T_{\phi,\tau}u)|^{1/n}\le 1-c'$ for $|\tau|\le r_0$. At zero this follows from $\prod_i\lambda_i^{N_i/n}\le\exp(-cD^2)$. For the extension use the uniform bounds on $X_a$ and their differences under $T$, and uniform continuity of $x^s$ on a fixed bounded interval with $s=m_a/n$ in a compact subinterval of $(0,\infty)$.

Choose $L$ large, $b=1-e^{-L}$, and
\[
 h(t)=-L^{-1}\log(1-bt),\qquad \rho=(1-e^{-L}/2)/b>1.
\]
Here $h(0)=0$, $h(1)=1$, and its Taylor coefficients are nonnegative. On $|t|\le\rho$, the real part lies in $[-(\log 2)/L,1+(\log 2)/L]$ and the imaginary part has modulus at most $\pi/(2L)$. Thus $h$ maps this disk to the neighborhood in (6), and we can make the neighborhood arbitrarily narrow. Let $M=\lfloor\delta n\rfloor$, write $\mathcal T_M f=\sum_{j=0}^M[t^j]f(t)$ and set $P_\phi(z)=\mathcal T_M P(T_{\phi,h(t)}z)$. The next section proves that for sufficiently small fixed $\delta$,
\[
 [\textstyle\prod_v z_v]P
 =\sum_{\phi\in\mathcal H}[\textstyle\prod_v z_v]P_\phi+O(e^{-d-cn}).       \tag{8}
\]
Only a local bound is needed on the full complex disk near each phase. Elsewhere the Taylor polynomial is small by Cauchy bounds on a smaller circle. This handles many simultaneous phase centers without a global complex deformation of the interpolation.

## 3. Contour audit for the unequal block sizes

I checked the following details of extending the contour of [directions.tex](../paper/directions.tex). In this section only write $|z|_q=(n^{-1}\sum_v|z_v|^q)^{1/q}$ for the full-array norm, and $[z,a]=n^{-1}\sum_v z_v\overline{a_v}$. All block norms retain denominator $N_i$.

**Derivative nets.** Fix all inputs except one letter block $i$ in $X_a$, each in a bounded $L^p$ ball. Its representing vector for $[\, ,\,]$ has entries
\[
 D_v=n\sum_{x:x_i=v}\nu_a(x)\prod_{j\in I_a\setminus\{i\}}\overline{u_j(x_j)}.
\]
By Cauchy–Schwarz at each $v$, then (1) and Hölder on the joint law, $|D|_2\le C'\prod_j\|u_j\|_{2(k-1)}$. Truncating the inputs at a sufficiently large fixed level costs arbitrarily little, uniformly, as $p>2(k-1)$. For bounded inputs, retain each entry independently with probability $q=n^{-1/(2(k-1))}$ and divide retained entries by $q$. The sampled $D_v$ is unbiased. The variance is bounded by a constant times
\[
 n^2 q^{-(k-1)}\sum_{j\ne i}\sum_w \nu_{a,\{i,j\}}(v,w)^2
 \ll q^{-(k-1)}/n=n^{-1/2}.
\]
Indeed terms with no overlap among the sample indicators have covariance zero. On terms with overlap use the largest simultaneous second moment and a union bound. In the singleton case the variance is zero. Thus there are realizations with arbitrarily small fixed $|\,\cdot\,|_2$ error and $O(nq)$ retained entries. Discretizing these entries to mesh $n^{-2k}$ adds $o(1)$ to the error by telescoping, giving nets of size $\exp(o(n))$.

For a compatible tuple the other inputs equal to their phases give $D_v=n\nu_{a,i}(v)\phi_i(v)\overline{\kappa_a(\phi)}$. Include scalar rotations, harmless by an additional fixed mesh. Taking the sum over $a$ with coefficients $m_a/n$, the marginal identity yields $\phi_i$. Thus the number of compatible representatives is $\exp(o(n))$ by the uniform separation. Adjoints of $T_{\phi,\tau}$ preserve the derivative covering conclusion, since $T_{\phi,\tau}$ are uniformly bounded on block $L^p,L^2$ and have uniformly bounded variation per unit of $\tau$ on the compact disk. The new derivative families include both $X_a(T_{\phi,\tau}\cdot)$ and $X_a$.

**Gradient deformation.** Choose a small number $\epsilon>0$, let $\lambda=\epsilon^p$, $R=\epsilon^{-1-1/(2p)}$, $R_2=\epsilon^{-3/4}$. For a small fixed $\zeta>0$ use symmetric $\zeta/(C'R)$-nets for all derivative families on unit inputs including all scalar rotations. Net points $E_0$ can be taken uniformly bounded in $|\,\cdot\,|_2$. Set
\[
 \mathcal K=\{r:\operatorname{Re}[r,a]\le\zeta/2,\ a\in E_0\},
 \quad F(z)=|z|_p^p/p,\qquad
 \Phi(z)=\min_{r\in\mathcal K} F(z-r).
\]
Write $y=z-r$ at the unique minimizer for each $z$, $G(z)_v=|z_v|^{p-2}z_v$ and $s=G(y)$. Then $|y|_p\le|z|_p$, $s$ is the gradient of $\Phi$ in the scalar product $\operatorname{Re}[\, ,\,]$, and $\operatorname{Re}[z,s]\ge |y|_p^p$. Indeed differentiate using the minimizer first as a competitor at nearby arguments, then reverse the roles. The minimizer depends continuously on $z$ by strict convexity and compactness on bounded sets. The last inequality follows by variation toward $r=0$. The function $\Phi$ is convex and even by the definition.

On $|z|_p\le R$ the net gives $|[r,D]|\le\zeta$ for the derivative families at unit inputs, since $|r|_2\le C'R$. Telescoping inputs yields
\[
 |X_a(Tz)-X_a(Ty)|\le C'\zeta R^{k-1}                                  \tag{9}
\]
for every type and every transformation $T$ used above. Also the range of $s$ has nets of size $\exp(o(n))$ in $|\,\cdot\,|_2$ at every fixed radius. Indeed $s$ is a conical combination of the active normals at $r$, since separation would otherwise give a feasible direction of strict decrease. The coefficients sum to $2\operatorname{Re}[r,s]/\zeta\le 4R^p/\zeta$. Divide by this upper bound and include the zero vector. An average of a sufficiently large fixed number of independent samples from the resulting probability distribution approximates the mean with the desired squared error in expectation. The full list of such averages, rescaled, gives the required net.

Smooth $\Phi$ by an even nonnegative probability convolution on a $|\,\cdot\,|_p$ ball of radius $\sigma\le1$. Write $s_\sigma$ for its gradient and $H_\sigma$ for the real derivative of that gradient, with $H_F=G'$. We have
\[
 H_\sigma,H_F\ge0,\qquad
 \operatorname{tr}(H_\sigma+H_F)\le C' n(1+|z|_p)^{p-2}.
\]
Indeed the trace for $H_F$ is $p\sum_v|z_v|^{p-2}$. For $H_\sigma$, bound the second symmetric differences of $\Phi$ from above by those of $F$ at the old minimizer's $y$, convolve, then take the limit after dividing by the squared step size. This argument is valid at each fixed $n$ using bounded second derivatives of $F$ on compact sets. It gives the trace bound by $|y|\le |z|$ in the $p$ norm, also at the smoothing points. We can take $\sigma$ small enough that $|s-s_\sigma|_2\le1/n$ for $|z|_p\le R$.

Use the graph
\[
 W=s_\sigma+\epsilon z+\lambda G(z),\qquad
 J_*=\det_{\mathbb C}(\partial\overline W/\partial\bar z).
\]
For a polynomial $Q$ the squarefree coefficient is
\[
 \pi^{-d}\int_{\mathbb C^d} Q(z)\left(\prod_v\overline W_v\right)
    e^{-n[z,W]}J_*\,d^{2d}z.                                            \tag{10}
\]
For $W=z$ this follows by Gaussian orthogonality. For the deformation, take the closed holomorphic top form on $\mathbb C^{2d}$ with scalar factor $\pi^{-d}Q(z)\prod_v w_v\exp(-\sum_v z_vw_v)$ and volume form $(i/2)^d\bigwedge_v dz_v\wedge dw_v$. Pull back along the graphs interpolating linearly from $w=\bar z$ to $w=\overline W$. Only the indicated Wirtinger determinant survives. The exterior boundary terms vanish by Stokes, since the exponential factor on these graphs is bounded by $\exp(-n\epsilon |z|_2^2)$ using evenness and convexity, and the other factors have polynomial growth at each fixed $n$ by the trace bounds.

Writing $Ta=(a,-ia)/\sqrt2$ in the real and imaginary coordinates, $J_*$ is the determinant of the conjugate of $T^*(\epsilon I+H_\sigma+\lambda H_F)T$. Thus
\[
\begin{split}
 0\le J_*&\le(C'(1+|z|_p)^{p-2})^d,\\
 J_*&\le\epsilon^d\det_{\mathbb R}(I+H_\sigma/\epsilon)
              \exp\{\tfrac12 n\lambda |z|_p^p+C'n\epsilon^{p/2}\}.
\end{split}
\]
The first bound uses arithmetic-geometric mean and the trace. The second omits $\lambda H_F$ initially, then compares compressed eigenvalues with the ordered eigenvalues of $I+H_\sigma/\epsilon$, which are all at least one. Restoring $\lambda H_F$ costs at most $\exp((\lambda/\epsilon)\operatorname{tr}H_F)$, bounded as above by maximizing $p\lambda t^{p-2}/\epsilon-\lambda t^p/2$ on $t\ge0$.

The map $v=z+s_\sigma/\epsilon$ is a diffeomorphism by strong convexity and minimization of $|z-v|_2^2/2+\Phi_\sigma(z)/\epsilon$. Its real Jacobian is $\det_{\mathbb R}(I+H_\sigma/\epsilon)$. On $|z|_p\le R$ choose an arbitrary fixed-radius $\xi$-net for $s_\sigma$, of size $\exp(o(n))$ by the preceding argument. For a matching point $a$,
\[
 \epsilon|v-a/\epsilon|_2^2
 \le\epsilon |z|_2^2+C' R\xi+\xi^2/\epsilon .
\]
Therefore
\[
 (\epsilon/\pi)^d\int_{|z|_p\le R}
        e^{-n\epsilon|z|_2^2}\det_{\mathbb R}(I+H_\sigma/\epsilon)d^{2d}z
       \le\exp(o(n)).
\]
Indeed changing variables and summing the translated Gaussian integrals bounds the upper limit of the logarithm divided by $n$ by $C'R\xi+\xi^2/\epsilon$ for every fixed $\xi>0$.

**Applying the deformation.** In (10) take $Q=P-\sum_\phi P_\phi$. Outside $|z|_p\le R$, $|z|_2\le R_2$, the quantity $\epsilon |z|_2^2+\lambda |z|_p^p$ is at least $\epsilon^{-1/2}$. On all of $\mathbb C^d$ one has
\[
 |Q(z)|\le (1+|\mathcal H|) C'^n(1+|z|_p)^d,
 \qquad\prod|W_v|\le C'^n(1+|z|_p)^{(p-1)d}.
\]
The first follows by the boundedness of the transformations on $|t|=\rho$ and Hölder in each sample. The second uses arithmetic-geometric mean, $|G|_{p/(p-1)}=|z|_p^{p-1}$, and smoothing over increments of norm at most one. With the coarse Jacobian bound, half the available exponential gives $\exp(-n\epsilon^{-1/2}/2)$, and the rest absorbs all powers and integrates the Gaussian at cost $(C'\epsilon^{-C'})^n$. Thus the outer integral is $O(e^{-d-n})$ for sufficiently small fixed $\epsilon$.

On the inner region write $y_i=\rho_i u_i$ with $\rho_i=\|y_i\|_p$ in block probability normalization and choose unit directions arbitrarily at zeros. Let $\gamma>0$ be small and $V=\prod_i(\rho_i+\gamma)^{N_i}$. The choices of $\epsilon$ and then $\zeta$ can ensure $|W-s|_{p/(p-1)}\le\gamma^{p-1}$ and $C'\zeta R^{k-1}\le\gamma^{k+1}$ for large $n$, since $\epsilon R_2,\lambda R^{p-1}\to0$. Thus (9) implies
\[
 \frac{|P(Tz)|^{1/n}}{V^{1/n}}
 \le\prod_a (|X_a(Tu)|+\gamma)^{m_a/n}
 \le |P(Tu)|^{1/n}+o_{\gamma\to0}(1).
\]
Uniformity follows by compactness of all factors and exponents, with exponents bounded away from zero. It is important to compare the individual $X_a$ before taking their powers, especially when some are small.

For a far tuple $D\ge\eta$, take a small fixed circle $|t|=r<1$ with $|h(t)|\le r_0$. Its contribution $|P_\phi(z)|/V$ is at most $(M+1)r^{-M}(1-c'/2)^n$ by the preceding inequality. Choose $\delta$ small to give exponential decay. For a near tuple $D<\eta$, (6) and Cauchy on $|t|=\rho$ give
\[
 |P(z)-P_\phi(z)|/V
 \le (\rho-1)^{-1}\rho^{-M}(1+o_{\gamma\to0}(1))^n.
\]
These neighborhoods are disjoint by separation when $\eta$ is small. If all tuples are far, apply the strict version of (5) directly at $T=I$. These bounds give $|Q(z)|/V\ll e^{-c''n}$ after summing the subexponential number of terms, with $c''>0$ fixed before choosing $\gamma$.

Finally $\prod_v|W_v|\le V^{p-1}$ by the $L^{p/(p-1)}$ bound on each block, noting that the factor converting the global norm to a block norm is bounded and can be allowed for by choosing $\epsilon$ smaller. Moreover
\[
 n\operatorname{Re}[z,s_\sigma]\ge\sum_i N_i\rho_i^p-R_2,\qquad
 V^p e^{-\sum_i N_i\rho_i^p}\le e^{-d+pd\gamma}.
\]
The second follows from $\log t\le t-1$ and the tangent bound on $t^p$ at one. The sharp Jacobian and volume estimates now give (8). The order of choices is the phase neighborhood and interpolation, then $\delta$, then $\gamma,\epsilon,\zeta$, then $n$ large and sufficiently small smoothing. In particular $\delta$ can always be reduced for the local calculation below.

## 4. A squarefree functional and controlled auxiliary moments

Substituting $z_i\mapsto\phi_i z_i$ in $P_\phi$ gives $\prod_a\kappa_a(\phi)^{m_a}P_{\mathbf1}$. Under the global compatibility condition their squarefree coefficients all agree. It remains to evaluate $(\prod_i \pi_{N_i})^{-1}[\prod_v z_v]P_{\mathbf1}$.

Define a formal multiplicative moment functional $\mathcal E$ in the variables $z_v$ by
\[
 \mathcal E z_v^j=(-1)^j(1-j),\qquad j\ge0.
\]
These are the centered moments of the uncentered functional with moments one in degrees zero and one and zero in all higher degrees. In particular $\mathcal E e^{u^tz}=\prod_v(1+u_v)e^{-u_v}$. These functionals are algebraic and require no positivity.

Let $Y_i$ be independent with density $y^{N_i}e^{-y}/N_i!$ on $y>0$, and set $R_i=N_i/Y_i$, writing $R$ for the block scalar matrix. Then $\mathbb E R_i^j=N_i^j/(N_i)_j$ for $0\le j\le N_i$. We have the identity
\[
 \frac{[\prod_v z_v]P_{\mathbf1}}{\prod_i\pi_{N_i}}
 =\mathbb E_R\mathcal T_M \mathcal E P(\mathbf1+h(t)R\Pi z).                \tag{11}
\]
Indeed factor the block means out of $P(T_{\mathbf1,\tau}z)$ by homogeneity, using a formal quotient for each deviation term. A monomial of degree $j$ from the centered substitution in block $i$ is multiplied by the block mean to power $N_i-j$. The squarefree coefficient of this product, divided by $\pi_{N_i}$, vanishes if a letter repeats in the original monomial. Otherwise it is $(N_i-j)!N_i^{j}/N_i!$. This implements the uncentered functional and the moments of $R_i$. Since $\Pi\mathbf1=0$, shifting each indeterminate by one leaves the centered substitution unchanged, yielding exactly $\mathcal E$ as defined.

For every sufficiently small fixed $\xi>0$ we may restrict the auxiliary integral to
\[
 \mathcal A=\bigcap_i\{|R_i-1|\le\xi\}
\]
at cost $O(e^{-cn})$, provided $\delta$ is small depending on $\xi$. Use $\mathbb E e^{sY_i}=(1-s)^{-N_i-1}$ for $s<1$ and small fixed $s$ of either sign to obtain $\Pr(\mathcal A^c)\le e^{-cn}$. Each degree $\ell\le M$ monomial in $R$ has second moment at most $2^{2\ell}$ if $2M\le\frac12\min N_i$. The sum of absolute coefficient costs before these moments can be bounded directly on $P$. Every product of sampled letters contributing to the homogeneous polynomial has $d$ factors. To form degree $\ell$ in $\tau$, choose $\ell$ of them, expand each $\Pi z_v$ with coefficient sum at most two, and apply the moment functional at cost at most $2^\ell$. Since $P$ is an average over the original sample assignments these costs sum to at most $\binom{d}{\ell}4^\ell$. Also $0\le\mathcal T_M h(t)^\ell\le1$ by nonnegative coefficients and $h(1)=1$. By Cauchy–Schwarz the total discarded cost is at most
\[
 \Pr(\mathcal A^c)^{1/2}\sum_{\ell=0}^{M}\binom{d}{\ell}8^\ell
 \le\exp\{-cn/2+O(\delta\log(1/\delta)n)+O(\log n)\}.
\]
This avoids requiring analytic estimates on the resolvent for arbitrary unbounded $R$.

## 5. Exact treatment of the quadratic term

Put $\tau=h(t)$,
\[
 B=\tau^2 RKR,\qquad J=B(I+B)^{-1},\qquad
 \log P(\mathbf1+\tau R\Pi z)=\tfrac12 z^t Bz+\sum_{\ell\ge3}G_\ell(z).
\]
Here $G_\ell$ is homogeneous of degree $\ell$ in $z$ and has a factor $\tau^\ell$. First treat the expression as formal near $t=0$. By (1) and $\Pi\mathbf1=0$ the linear term vanishes.

For a symmetric complex matrix $B$, denote by $\mathcal W_B$ the formal Wick functional on variables $g$. It is zero on odd degrees. On a product of an even number of variables it sums over all perfect pairings the product of the entries of $B$ on the pairs. Thus $\mathcal W_B e^{u^t g}=\exp(u^t B u/2)$. We have the exact source identity
\[
 \mathcal E \exp\{z^tBz/2+u^tz\}=
 \det(I+B)^{-1/2}\mathcal W_J
   \prod_v (1+u_v+g_v)\exp(-u_v-g_v+g_v^2/2).                            \tag{12}
\]
Here is a short verification independent of the differential-operator derivation in the checkpoint. First use $\mathcal W_B e^{g^tz}$ for the quadratic exponential on the left and apply $\mathcal E$ to get $\mathcal W_B \prod_v(1+u_v+g_v)e^{-u_v-g_v}$. Now the formal Gaussian tilt
\[
 \mathcal W_B\big(e^{-g^tg/2}f(g)\big)
   =\det(I+B)^{-1/2}\mathcal W_{B(I+B)^{-1}}f(g)
\]
gives (12). To verify this tilt, take $f(g)=e^{v^tg}$ and first take real positive definite $B$ sufficiently close to zero. Integrating the normal density with the additional quadratic factor replaces $B^{-1}$ by $B^{-1}+I$ and introduces exactly this determinant. Expanding the integrand in $g$ is justified by an absolute exponential majorant $\exp(|g|^2/2+\|v\|\|g\|)$ for $\|B\|<1$. Scaling $B$ by a scalar near zero and comparing homogeneous powers shows the formal identity for polynomial coefficients in the entries of $B$, hence for every complex symmetric matrix. Comparing coefficients in $v$ gives arbitrary monomials. The extension to formal $f$ is degreewise finite since a monomial of degree $b$ costs degree $b/2$ in $B$ when it contributes.

Apply the monomials of $\exp(\sum_{\ell\ge3}G_\ell)$ as derivatives in $u$ in (12), then set $u=0$. For a monomial with multiplicities $h_v$ the factor at letter $v$ becomes
\[
 F_{h_v}(g_v)=(-1)^{h_v}(1+g_v-h_v)\exp(-g_v+g_v^2/2).                   \tag{13}
\]
For example $F_0=1+O(g^3)$, $F_1=-g+O(g^2)$, and $F_2(0)=-1$. In particular there is no factorial growth in the multiplicities of the monomial. The last two formulas follow by ordinary differentiation, with no probabilistic centering convention left unspecified.

Choose the interpolation neighborhood and $\xi$ sufficiently small that throughout $|t|\le\rho$ and complex $|R_i-1|\le2\xi$, $B$ differs in operator norm by at most $\beta/2$ from some $s^2K$ with $s\in[0,1]$. Then $I+vB$ for $0\le v\le1$ has Hermitian part at least $\beta I/2$. All inverses have uniformly bounded operator norm. The trace and Hilbert–Schmidt bounds on $B$ remain $O(1)$, by its entry bound. Consequently
\[
 |\det(I+B)^{\pm1/2}|\ll1,\qquad |J_{xy}|\ll 1/n.                       \tag{14}
\]
For the first use the analytic logarithm
$\operatorname{tr}B-\int_0^1v\operatorname{tr}\big(B^2(I+vB)^{-1}\big)\,dv$ and the product of two Hilbert–Schmidt norms. For the second use $J=B-B(I+B)^{-1}B$ and the Euclidean row and column norms $O(n^{-1/2})$ of $B$. All these functions are holomorphic on a neighborhood of the specified closed disks if the parameters are chosen strictly inside the inequalities.

The resummation needed for (11) is now completely finite. Expand the nonlinear exponential, keeping total inserted degree $\ell$. For every resulting monomial retain the total Wick variable degree $b$ from (13) only for $\ell+b\le M$. Keep the determinant and $J$ unexpanded. Every omitted term vanishes through degree $M$ in $t$ since $J$ starts at order two and $\tau(0)=0$. Call the resulting analytic function $U_M(t,R)$, including the determinant. It agrees in Taylor coefficients through degree $M$ with $\mathcal E P(\mathbf1+h(t)R\Pi z)$. It is unnecessary to claim any convergence of the infinite Wick expansion at $t=1$.

## 6. Wick bounds at linear cutoff

Take multiplicities with $\ell=\sum h_v$, $s=\#\{v:h_v=1\}$. At even total Wick degree $b\ge s$, at most $\lfloor(b-s)/3\rfloor$ previously untouched letters ($h_v=0$) can have positive Wick degree. With $j$ such letters, there are at most $(Cn)^j/j!$ ways to choose them. The degree allocations and Taylor coefficients of all remaining factors in (13) together cost at most $C^{\ell+b}$, by weak compositions on at most $\ell+j$ letters and the bound $\sup_{|z|=1}|F_h(z)|\le C(1+h)$. By (14), one Wick monomial costs at most $(Cb/n)^{b/2}$. Thus for $b>0$ the total at that degree is at most
\[
 C^{\ell+b}(b/n)^{b/2-\lfloor(b-s)/3\rfloor}.                             \tag{15}
\]
Indeed $(n/b)^j$ accounts for the power loss per new letter and $\sum_j b^j/j!\le e^b$. The exponent is an integer, at least $s/2+(b-s)/6$. In particular it is at least $\lceil s/2\rceil+\lfloor(b-s)/6\rfloor$. When $s>0$, $\ell\ge s$ and $(b/\ell)^{\lceil s/2\rceil}\le e^b$. Taking $\delta$ small enough and summing $b\le M-\ell$ now gives
\[
 \left|\mathcal W_J\left[\prod_v F_{h_v}(g_v)\right]_{\deg\le M-\ell}\right|
 \le C'^{\,\ell}(\ell/n)^{\lceil s/2\rceil}\quad (s>0).                   \tag{16}
\]
The notation means truncate the series in $g$ before applying the Wick functional. When $s=0$, the part with $b>0$ is $O(C'^{\,\ell}/n)$, since the exponent in (15) is at least $1+\lfloor(b-1)/6\rfloor$. The $b=0$ part is the exact product of the $F_{h_v}(0)$. These bounds are uniform throughout the complex disks in (14).

## 7. Nonlinear degrees and collisions

For each occurrence of $G_j$, $j\ge3$, call the occurrence a vertex, and its $j$ factors of $z$ incidences. There are no restrictions equating the sampling laws at different vertices. I use the following representation of $G_j/n$ as a signed sum of expectations of $j$ incidences. Inside the logarithm for type $a$, write
\[
 X_a(\mathbf1+\tau R\Pi z)=1+
 \sum_{\varnothing\ne S\subseteq I_a}
 \left(\prod_{i\in S}\tau R_i\right)\mathbb E_{\nu_a}
                 \prod_{i\in S}(z_i(L_i)-\bar z_i).
\]
In $\log(1+v)=\sum_{r\ge1}(-1)^{r-1}v^r/r$, the factors in $v^r$ use independent samples. Expand each centering. A mean $\bar z_i$ uses an independent uniform letter, and the surviving sample factors in one copy of $v$ use their joint marginal. Call each nonempty surviving group from one joint sample and each separate uniform letter a group. All groups are independent and obey the one- and two-letter bounds (1), and each has at most one incidence per alphabet. In particular, letters in two distinct groups are sampled independently even when the groups are at the same vertex.

The total absolute cost of the representation is $C^j$. Indeed a composition of $j$ into positive degrees, choices of slots, centerings, types and bounded coefficients including $m_a/n$ fit this bound. A simple vertex has exactly one group. It must come from the linear term of the logarithm with no mean substitutions, so uses a raw sample marginal of size $j\ge3$ and multiplier $(m_a/n)\prod_{i\in S}\tau R_i$. All other vertices have at least two groups. The expansion on $v$ ordered vertices of total degree $\ell$ has global factor $n^v/v!$ and the number of compositions of $\ell$ into the vertex degrees is at most $2^\ell$.

For an assignment of sampled letters, join groups that share a letter. Remove all isolated two-group components where the two groups are simple vertices, use the same slots, and agree in every one of those slots. Call them matched pairs. Let $a$ be the number of such pairs, $r=v-2a$ the number of residual vertices, and $\ell'$ their total degree. The removed pairs contribute no singleton letter and share no letter with the residual groups. Each required match costs at most $C/n^2$ in absolute probability since even two-letter marginals have this bound.

We next show that when $r>0$ the residual probability and the factor in (16), combined and summed over assignments, cost at most
\[
 C^\ell(\ell/n)^{r+\lceil c\ell'\rceil}                                  \tag{17}
\]
for some fixed $c>0$, with the convention that the $s=0$ Wick bound is $O(C^\ell)$. The paired part's probability cost is separate. In particular $(17)$ applies before any use of cancellation in the nonlinear expansion.

Choose a uniformly random order on the residual groups. For a group of size $h$, let $t$ count its letters that occur also in other groups, and $Y$ those already seen in its slot in this order. Its expected contribution to the exponent is
\[
 c_g=\mathbb E\min(2,Y)+(h-t)/2.
\]
If $t\le2$, $c_g\ge h/2$ as each repeated letter has probability at least one half of having an earlier witness. If $t\ge3$ and there is more than one neighbor, choose three repeated letters with witnesses among at least two different groups. This is possible by first choosing two different letters with different witnesses. When the three witnesses are different, the expected value of $(2-Y)_+$ is at most $3/4$ by the uniform relative order. For witness multiplicities two and one it is at most $2/3+1/6=5/6$. Thus $c_g\ge7/6$. With one neighbor and $t\ge3$ we obtain $c_g=1+(h-t)/2$.

Consequently $c_g\ge\min(h/2,1)\ge h/k$ for every group. For a vertex with multiple groups of total size $j\ge3$ the sum of these lower bounds is at least $3/2$ and at least $j/k$. Its excess over one is at least $j/(3k)$. A simple vertex has excess at least $1/6$ unless it has precisely one neighbor and all its letters repeat. Such an exceptional simple vertex points to a group that cannot be another exceptional simple vertex, since such pairs were removed. At most $k$ exceptional simple vertices can point to the same group, since sharing a slot there would make them adjacent. Write $m$ for the number of nonexceptional simple vertices, $e$ for the number of exceptional ones and $j_*$ for the total degree at vertices with multiple groups. Then
\[
 e\le k(m+j_*),\quad
 \ell'\le(k+k^2)m+(k^2+1)j_*,\quad
 \sum_g c_g-r\ge m/6+j_* /(3k).
\]
In particular $\sum_g c_g\ge r+2c\ell'$ for a fixed $c>0$.

The random variable $\sum_g\min(2,Y)+\lceil s/2\rceil$ has this same expectation lower bound and is at most $2\ell'$. A fixed positive proportion of orders therefore give at least $r+c\ell'$ and hence at least $r+\lceil c\ell'\rceil$, by integrality. To count assignments for a fixed order, specify the set of old incidences within each group, at a cost at most $2^{\ell'}$ over all groups. At the group's exposure, (1) bounds the probability of those matches by $C(\ell/n)^{\min(2,Y)}$, since for $Y\ge2$ one may use only two prescribed slots and each has at most $\ell$ earlier values. Sum the bounds together with (16) over the possible singleton counts $s$, a cost at most $\ell'+1$. At this stage requirements forbidding extra coincidences may be ignored in the probability upper bounds. Averaging over orders and using the fixed proportion of good orders proves (17). This argument does not condition independent samples on a previously chosen equality pattern.

There are at most $v!/(2^a a!r!)$ choices for the matched pairs. Combining the estimates for the residual cost, the paired probability and the prefactor gives
\[
 C^\ell\frac{n^{2a+r}}{2^a a!r!}n^{-2a}(\ell/n)^{r+\lceil c\ell'\rceil}
 \le \frac{C'^\ell}{a!}(\ell/n)^{\lceil c\ell'\rceil},
\]
using $\ell^r/r!\le e^\ell$. The constants already absorb the degree compositions and the total costs of the representations. Since $\ell\le\ell'+2ka$, the sum with $r>0$ is $O(1/n)$ for sufficiently small $\delta$. Extract $\ell/n$, replace remaining powers by $\delta^{c\ell'-1}$, then use a geometric and a factorial sum. The possible choices of the integer counts are at most polynomial in $\ell$ and can also be absorbed.

## 8. Evaluation and errors

Only isolated matched pairs remain. Terms with $b>0$ contribute $O(1/n)$ by (15) and the same factorial sum. At $b=0$ each pair has one factor $-1$ per slot by (13). We can remove the prohibition on extra matches between different pairs at total error $O(1/n)$, keeping these signs. For a prescribed match on $S$, $|S|\ge3$, between types $a,b$, the probability weight with one of its common letters fixed at $v$ is at most
\[
 \sum_{x_S:x_i=v}\nu_{a,S}(x_S)\nu_{b,S}(x_S)
 \le (C/n^2)\nu_{a,i}(v)\le C^2/n^3 .
\]
This is an unnormalized bound. In particular there is no assumption that a normalized common-letter distribution is nonsingular on a match of very small probability. Each other pair has weight $O(1/n^2)$, so an extra match between two distinct pairs costs an extra $1/n$. Sum over $O(a^2)$ tests and the factorial series. Extending the resulting unrestricted sum over pairs to all sizes costs exponentially little since degree exceeding $M$ requires more than $M/(2k)$ pairs.

Now there are $(2a)!/(2^a a!)$ pairings on $2a$ ordered vertices. Choices at each matched pair include the ordered choices of the two sampling types and any common active subset $S$ of at least three slots. The product of the vertex weights, including $n^2$ from the expansion, is $m_a m_b\prod_{i\in S}(\tau R_i)^2$ when the types are named $a,b$. The total after summing the required equalities is therefore exactly the exponential series for
\[
 U_*(t,R)=\det(I+\tau^2 R K R)^{-1/2}
     \exp\left\{\frac12\sum_{|S|\ge3}(-1)^{|S|}D_S
                                \prod_{i\in S}(\tau R_i)^2\right\}.       \tag{18}
\]
We have proved $U_M=U_*+O(1/n)$ on the full disks of (14), with both functions holomorphic and uniformly bounded. This is enough to undo the truncation. For each $R$ in the restricted integral,
\[
 \mathcal T_M\mathcal E P(\mathbf1+h(t)R\Pi z)
   =\mathcal T_M U_M
   =U_M(1,R)+O(\rho^{-M})
   =U_*(1,R)+O(1/n).
\]
In the first equality use only formal agreement through degree $M$. In the second use Cauchy on the disk for the finite analytic function constructed by (12)–(16). In particular no tail bound on the unrestricted, unresummed Wick series at one has been used.

Cauchy in the $R_i$ gives uniform bounds on the first two derivatives of $U_*(1,R)$ on the smaller disks. Each $R_i$ has mean one and variance $1/(N_i-1)$ exactly. Truncating changes the mass and first moments by exponentially small amounts by Cauchy–Schwarz. Taylor's theorem therefore replaces the average in (11) by $U_*(1,I)+O(1/n)$. Finally $\prod_i\pi_{N_i}\ge e^{-d}$, so (8), (11) and (18) give (3) with the asserted relative error. This completes the local and contour verification.

## 9. Specializations and independent checks

For toroidal weights assume there are exactly $n^2$ four-label edges, any pair of labels determining the edge, and choose $\nu(e)=x_e/n$ with $c/n\le x_e\le C/n$ and $\sum_{e\ni v}x_e=1$. Then $K_{vw}=x_e-1/n$ when $v,w$ lie in different alphabets, zero otherwise. Every $D_J$ with $|J|\ge3$ equals $\sum_e x_e^2$. The exponent is $-3\sum_e x_e^2/2$. For the cyclic queen forms at admissible orders the compatible list and the obstruction are unchanged by reweighting everywhere. Uniform stability follows by comparison with the uniform cell law in squared distance of the phase product from a constant, since $\nu(e)\ge c/n^2$. If $x_e=(c_e/n)\prod_{v\in e}a_v$, a matching of $n$ cells with weight $\prod_e c_e$ gives $n!n^{-2n}\prod_v a_v$ times that weight to the probability. This verifies the conversion to the weighted toroidal count.

For the ordinary square one type gives the four labels with $\nu(e)=x_e/n$, $c/n\le x_e\le C/n$, the mandatory row and column marginals exactly uniform. There are two singleton diagonal types of $n-1$ samples each, of laws $s_v/(n-1)$ with $s_v=1-\sum_{e\ni v}x_e\ge c$ on those diagonal alphabets. The compatible phases are constant on both diagonal alphabets, hence constant on the rows and columns because every cell is used. Stability follows quantitatively. If the singleton means have modulus $1-o(1)$ the diagonal phases are within $o(1)$ in the uniform $L^2$ norm of constants by the lower bounds on $s_v$. Replacing them by constants in $X$ changes it by $o(1)$ using (1). The product of the row and column phases is then within $o(1)$ in $\nu$-mean square of a constant, hence in uniform cell measure by the cell lower bound. Independence on the full square forces both means to have modulus $1-o(1)$, as required. The singleton types affect $K$ but contribute nothing to (2).

With $x_e=w_n(x,y)/n$, $w_n=a_n(x)a_n(y)s_n(x-y)s_n(x+y)$ as in [balance-square.tex](../paper/balance-square.tex), the probability of the all-permutations event is
\[
 Q(n)n!\,n^{-2n}\pi_{n-1}^{\,2}
  \left(\prod_{x\in I_n}a_n(x)^2\right)
  \left(\prod_{d\in J_n}s_n(d)^2\right).
\]
There are $(n-1)!$ orderings of the unused labels per diagonal alphabet. Used and unused labels together account for the entire product of the $s_n$. Solving (3) for $Q(n)$ gives
\[
 n!\left(\pi_{2n-1}/\pi_{n-1}\right)^2
 \exp\left[-2\sum_{I_n}\log a_n-2\sum_{J_n}\log s_n\right]
 \frac{\exp(-3\sum x_e^2/2)}{\sqrt{\det(I+K)}}(1+O(1/n)).
\]
By Stirling, $(\pi_{2n-1}/\pi_{n-1})^2=2e^{-2n}(1+O(1/n))$, so the factor two is necessary. This check concerns the finite-dimensional formula and leaves the continuum determinant estimate to the separate argument.

## 10. Extending the local calculation to any requested precision

There is a stronger consequence of (12)–(17). It gives an all-orders, fixed-precision algorithm even when the pair correlation expansion by itself diverges. The coefficients can depend on the entire distribution at the current $n$. No convergence of the sequence of laws is needed. I spell out an explicit cutoff for the first correction.

For now set $\tau=1$ in (14) and allow complex radii $R_i$ in the same small disks. Write
\[
 E_R(x)=\frac12\sum_{|S|\ge3}(-1)^{|S|}D_S x^{2|S|}\prod_{i\in S}R_i^2,
 \qquad A(R)=\det(I+R K R)^{-1/2}\exp E_R(1).
\]
Use the $G_j$ of Section 5 at $\tau=1$. Introduce a linear functional $\mathcal F_{y,g}$ acting on monomials in $z$ by
\[
 \mathcal F_{y,g}\prod_v z_v^{h_v}=\prod_v F_{h_v}(y g_v).
\]
Define the following coefficients, all by formal power series:
\[
 D_{v,\ell,b}(R)=
    [u^v x^\ell y^b]\,
      \exp\{-u^2 E_R(x)\}\,
      \mathcal W_J\mathcal F_{y,g}
            \exp\left(u\sum_{j\ge3}x^j G_j(z)\right),\qquad
 d_L(R)=\sum_{v,\ell+b=L}D_{v,\ell,b}(R).                                 \tag{19}
\]
The subscript $v$ in (19) counts vertices. It is distinct from the letter index of (13). The dependence on $R$ of $J$ and $G_j$ is understood. At $L=0$ there is only $D_{0,0,0}=1$. For any fixed $q\ge0$, (3) has the refinement
\[
 \frac{[\prod_v z_v]P}{|\mathcal H|\prod_i\pi_{N_i}}=
 \sum_{\substack{v\le4q,\ \ell\le(4k+2)q\\ b\le(4k+8)q}}
 \ \sum_{|\gamma|\le 2q+1}
 \frac{\partial_R^\gamma(A(R)D_{v,\ell,b}(R))|_{R=I}}{\gamma!}\,
                  \prod_i \mathbb E(R_i-1)^{\gamma_i}
 +O_q(n^{-q-1}).                                                          \tag{20}
\]
Here $\gamma$ is a multi-index, one component for each alphabet. In particular the coefficient computation for fixed $q$ uses only bounded total degrees and an ordinary determinant and resolvent. For example, for $q=1$ the expression after division by $A(I)$ is
\[
 1+\frac1{2A(I)}\sum_i\frac{\partial_{R_i}^2 A(I)}{N_i-1}
   +\sum_{\substack{v\le4,\ \ell\le4k+2,\ b\le4k+8\\\ell+b>0}}
                 D_{v,\ell,b}(I)+O(n^{-2}).                               \tag{21}
\]
No log vertex of arity two needs to be generated. The term with $v=0$ and $b>0$ is retained. It includes a correction even if all the $G_j$ vanish.

Here is also a quantitative variant. For some fixed $C_*,c_*,B_*>0$, through $0\le q\le c_* n$, use instead the sum over $\ell+b\le C_*(q+1)$ with no other cutoffs besides $|\gamma|\le2q+1$. Then the error in (20) is at most
\[
  B_*^{q+1}(q+1)!/n^{q+1}.                                               \tag{22}
\]
This is a bound on a computable approximation, rather than a statement that the unexpanded determinant is independent of $n$. The proof follows.

### 10.1. Cancellation of isolated ordinary pairs

Use $D_{v,\ell,b}(t,R)$ with factors $\tau=h(t)$ reinstated everywhere, including $\tau^{2|S|}$ in $E_R(x)$, to discuss the analytic bounds. Consider assignments in (19) at fixed $\ell+b\le M$. The extra exponential pairs some of the $v$ vertices as follows. A marked pair uses two simple vertices, with the same active slot set $S$ and identical sampled letters there. It gives a factor $(-1)^{|S|+1}$, in addition to the original coefficients and probabilities of the two vertices. Its incidences do not enter $\mathcal F_{y,g}$. All other vertices are treated in (13) as before. Indeed for $h$ marked pairs there are $v!/(2^h h!(v-2h)!)$ ways to mark them on labelled vertices, and division by $v!$ recovers the coefficient in (19) with ordered type choices for the two endpoints. This presentation allows one to distinguish the chosen sample types even when several give the same law.

Fix all sampled letters and powers of the $g$ variables at each letter. Suppose two simple vertices with the same slot set and identical sampled letters are disjoint in their letters from all other vertices, and every one of their letters has Wick degree zero. Toggle their membership as a marked pair. They cannot be paired to any different vertex. Their value when unmarked is the product of $|S|$ copies of $F_2(0)=-1$, and when marked it has the opposite sign since $F_0(0)=1$. The toggle preserves $v,\ell,b$ and is an involution if one takes the first such pair in a fixed order on the labelled vertices. Every assignment having such a pair cancels exactly. This step takes place before absolute values.

Among unmarked vertices take the separated matched pairs of Section 7, of number $a$. Combine them with the $h$ marked pairs, of total number $m=a+h$. Let $r=v-2m$ and $\ell'$ refer to the residual vertices. Their singleton count $s$ for use in (16) is unaffected by the marked pairs, which were excluded from all the $F$ multiplicities. Let $j$ be the number of letters with zero unmarked multiplicity and positive Wick degree. Then $b\ge s+3j$.

Call a pair separated if neither endpoint shares any letters with any residual vertex or any other pair, counting the marked vertices now as well. If $d_1$ unmarked and $d_2$ marked pairs are separated, all must meet positive Wick powers by the cancellation just proved. They use distinct letters. Hence
\[
 b\ge s+d_1+3j,\qquad d_2\le j,\qquad
 b/2-j\ge s/2+(d_1+d_2)/2.                                               \tag{23}
\]
Write $d'=d_1+d_2$. Expose all residual groups first as in Section 7. Among the remaining $m$ pairs an order can be chosen in which at least $\lceil(m-d')/2\rceil$ meet a preceding letter in their slots. In a uniformly random order each nonseparated pair has a residual witness or at least one witness among the other pairs, giving probability at least one half. The proportion achieving the stated integer bound is at least $1/(2m)$ for $m\ge1$ by the expectation bound. The cost of each pair is $O(1/n^2)$, with an extra $O((\ell+b)/n)$ when a preceding letter is required, by the unnormalized bound in Section 8. For a fixed order the choices of which pairs have such a witness and its slot cost only $C^m$, with the choice of letter already included in the extra factor. Thus these powers can be obtained simultaneously with the good-order bound for the residual groups, averaging over both orders.

Put $L=\ell+b>0$. At fixed $j$ the Wick degree and unused-letter choices in (15) cost at most $C^L(L/n)^{b/2-j}$, also when $b=0$. Let $t_0$ be the sum of the capped old letter counts in the residual order. With the same probability estimates the total at these parameters is bounded by
\[
 C^L (L/n)^e,\qquad
 e=t_0-r+b/2-j+\lceil(m-d')/2\rceil .                                    \tag{24}
\]
Indeed the prefactor after choosing pairs is $n^{2m+r}/(2^m a!h!r!)$. Cancel $n^{2m}$ and bound $L^r/r!\le e^L$ as before. A polynomial number of integer parameter choices, and the costs of selecting the orders by averaging, fit the factor $C^L$. Put $f=t_0-r+s/2$. By (23) and $b\ge s+3j$,
\[
 e\ge f+m/2,\qquad e\ge f+(b-s)/6.                                      \tag{25}
\]
In particular $e$ is an integer at least a fixed positive multiple of $L$. Indeed $f\ge c\ell'$ by (17), $s\le\ell'$ and $\ell\le\ell'+2km$. Therefore there is $c_0>0$ such that
\[
 \sum_{v,\ell+b=L}|D_{v,\ell,b}(t,R)|
                 \le C^L(L/n)^{\lceil c_0 L\rceil},\qquad 1\le L\le M.   \tag{26}
\]

The cancellation by the exponential in (19) is reversible with an exponentially small tail. For total degree use the same marker for $x$ and $y$ and set $u=1$. Multiplication by $\exp E_R(x)$, with $\tau$ included, restores the previous expression for $U_M$ through total degree $M$, apart from the determinant. Its absolute coefficients sum to a bounded constant even with weight $2^L$, since $E_R(x)$ has bounded degree and bounded coefficients. Taking $\delta$ sufficiently small in (26), the coefficients of the other factor in positive degrees through $M$ are at most $2^{-L}$. Thus terms of the product with total degree greater than $M$ cost $O(e^{-cM})$. We have
\[
 U_M(t,R)=U_*(t,R)\sum_{L=0}^M d_L(t,R)+O(e^{-cM}) .
\]
All estimates are uniform on the same complex disks. Inserting this into (11) and undoing the Taylor truncation as in Section 8 proves
\[
 \frac{[\prod_v z_v]P}{|\mathcal H|\prod_i\pi_{N_i}}
   =\mathbb E_R\!\left[\mathbf1_{\mathcal A} A(R)\sum_{L=0}^M d_L(R)\right]
                   +O(e^{-cn}).                                         \tag{27}
\]
Again this requires no convergence of the infinite formal expansion at one.

### 10.2. Quantitative remainders

For $L>2(q+1)/c_0$, extract $(L/n)^{q+1}$ from (26). The remaining bound is at most $2^{-L}$ by taking $\delta$ small. The sum of the tails is at most $C^{q+1}(q+1)!/n^{q+1}$ by $\sum_L L^{q+1}2^{-L}\le C^{q+1}(q+1)!$. The same estimates apply throughout the complex radius disks. In particular the retained sum times $A$ is holomorphic and uniformly bounded there.

For $R$ in the restricted event, the Taylor expansion of this function about $I$ through total degree $2q+1$ has error bounded by $C^{2q+3}\|R-I\|_\infty^{2q+2}$ by one-variable Taylor estimates along the line through $R$. For $Y$ a Gamma variable of shape $N+1$ and rate one, put $h_j=\mathbb E(N/Y-1)^j$. The monomial moments give
\[
 h_0=1,\quad h_1=0,\qquad
 (N-j)h_{j+1}=j(h_{j-1}+2h_j)\quad(1\le j<N).
\]
Indeed $N\,\mathbb E[(R-1)f(R)]=\mathbb E[R^2 f'(R)]$ for $R=N/Y$ and polynomials of degree below $N$. For $j\le l\le N/2$, induction gives $0\le h_j\le 6^j(l/N)^{\lceil j/2\rceil}$. Taking $l=2q+2$ shows the integrated Taylor remainder is $O(C^{q+1}(q+1)!/n^{q+1})$. Removing the restriction on the Taylor polynomial incurs exponentially small error. For each of its monomials use Cauchy–Schwarz with the tail event and the second moments of the monomials, bounded by $C^{2q+2}$ if $4q+2\le\min_i N_i/2$. The sum of absolute coefficient costs is also $C^{2q+2}$ by Cauchy bounds in the polydisk. Choosing $c_*$ sufficiently small absorbs these costs and ensures $2(q+1)/c_0<M$ for $q\le c_*n$ and large $n$. Exponentially small errors satisfy (22) after increasing $B_*$, for example by comparing with the $(q+1)$st term of the exponential series. This proves (22) with $C_*=2/c_0$.

### 10.3. A small fixed-order cutoff

For (20), it remains to improve the power of $1/n$ for bounded total degrees so that the cutoff is explicit. One can then choose any good order without a factorial loss depending on $n$. We give the needed variation of the exposure bound in [odd.tex](../paper/odd.tex). The second ordering below also works for $k>5$, where several private leaves might be forced by one cut vertex.

Use the residual graph on groups before any choices of order. A group of size $H\ge3$ is large, and a smaller one is small. Charge a small group a baseline of $H/2$. Charge a large group $5/4$ except that in a component of two large groups sharing every incidence charge each only one. I claim that some order has $t_0+s/2$ at least the total charge. Work component by component.

For an order and its reverse, a group contributes to the sum of their costs the two capped earlier counts plus its number of singleton incidences. A small group thus contributes at least $H$. A large group contributes at least three unless it has no singleton and fails to have both an earlier and a later neighbor. In that exception it contributes two. Call a large group with no singleton saturated. Components of one or two groups obey the claim immediately by taking the better order. For two saturated groups alone, both must share every incidence. If only one is saturated, its neighbor necessarily has at least three letters as well.

In a component of at least three groups with no cut vertex, choose any two distinct endpoints for an order and arrange for every internal vertex to have an earlier and a later neighbor. To construct the order, start with a path between the endpoints. Each remaining connected piece attaches to at least two distinct ordered vertices, by the cut condition. Insert a path between two attachments with all its internal vertices in the new piece. Repeat until all vertices occur. Choose nonsaturated endpoints whenever possible. If the number $H_0$ of large groups in the component is at least four, at most two losses in the two-order sum suffice for $5H_0/4$ in the better order. If $H_0=1,2$ the endpoint choice gives losses at most zero or one, respectively. For $H_0=3$ at most one loss suffices. Two losses here require exactly three saturated groups and no others. In that case the better order has cost at least $\lceil7/2\rceil=4$ since $s=0$ there.

In a component with a cut, decompose the graph into its maximal connected pieces without a cut vertex, including bridges as pieces with two vertices. The incidence graph of these pieces and cut vertices is a tree. This follows also by recursive splitting at cut vertices, retaining the cut in each child. A private vertex belongs to just one piece. Call a leaf piece bad if all its private vertices are saturated. Let $g$ be the number of bad leaf pieces and $H_0$ the number of large groups. Order the pieces outward from a root leaf. In the root take a private vertex first and the unique cut last. In each subsequent piece take the parent cut first and a child cut last if available, otherwise a private vertex last. Choose nonsaturated private endpoints whenever possible. Concatenate, omitting previously listed first vertices. Every cut has an earlier and a later neighbor. The endpoint construction above within each piece thus gives at most $g$ losses in the two-order sum. Above the baseline of $H_0$ plus the small charges we obtain at least $(H_0-g)/2$ in the better order.

For another order start at a cut vertex and orient the tree away from it, using the same ordering rule for each child piece. Each noninitial vertex has an earlier neighbor, which gives at least one capped count. Every bad leaf has a saturated private endpoint last in its piece, hence gives an extra one. Even losing the entire baseline of the root, this gives an excess at least $g-1$. Thus we have at least
\[
 \max((H_0-g)/2,\ g-1)\ge H_0/4
\]
for $H_0\ge4$, by taking the weighted average $(H_0-1)/3$. It also holds for $H_0=2,3$ since $g$ is integral. For $H_0=1$, $g=0$, since a bad leaf has either two large private vertices or a single large private vertex sharing at least three labels with its cut vertex. The case $H_0=0$ is automatic. This proves the charging claim.

Return to $f=t_0-r+s/2$ in (25). Each simple vertex of charge $5/4$ contributes excess $1/4$. A simple vertex of charge one must be paired in its two-group component to a large group of a nonsimple vertex, since the matched pairs of simple vertices were removed. Assign it to that nonsimple vertex. Now consider a nonsimple vertex with $h$ large groups and $l$ incidences in small groups, together with all simple vertices assigned to it. The number of vertices in this set is at most $1+h$, their total degree at most $2kh+l$, and their excess at least $h+l/2-1$. If $h=0$ we have $l\ge3$, and if $h=1$ then $l\ge1$. In both cases and when $h\ge2$ the excess is at least a quarter of the number of vertices and at least their total degree divided by $4k+2$. This proves $f\ge r/4$ and $\ell'\le(4k+2)f$. Combining with (25),
\[
 v\le 4e,\qquad
 \ell\le\ell'+2km\le(4k+2)e,\qquad
 b\le s+6e\le(4k+8)e.                                                   \tag{28}
\]
For bounded degrees this order can replace the random-order bound in (24). One can sum over every possible order since their number is then bounded. Thus any term omitted by the cutoffs in (20), after first using the bounded-degree cutoff of (22), costs $O_q(n^{-q-1})$ on the entire radius disk. Cauchy bounds permit the same conclusion for all fixed derivatives. This proves (20). For $q=1$, every term of positive $L$ is $O(1/n)$ together with its first three derivatives, and the first centered Gamma moment is zero. The second moment is $1/(N_i-1)$ and the third is $O(n^{-2})$. Substitution in (20) proves (21).

