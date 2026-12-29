# Independent review B of the cyclic proof

I reviewed the 324-line version of $\texttt{paper/elementary.tex}$ dated 29 December 2026, SHA-256 prefix $\texttt{2a0a31a0a961c66d}$. I used the manuscript alone and wrote separate small checks. The audit covers the mathematics of the stated cyclic theorem. Bibliographic claims and priority are outside it.

**Verdict.** I found no gap in the proof of
\[
 T(n)=e^{-3/2}n^3(n!)^3n^{-2n}\bigl(1+2/n+O(n^{-2})\bigr)
 \qquad ((n,6)=1).
\]
The main points I tried to break were the switch from an integrated zero to pointwise cancellation, the cut-vertex argument for signed rows, the composite-modulus estimate, and possible incompatibility between the cutoff and the contour. They all pass. I recommend making the domain of $U_m$ explicit and adding a few short explanations below. Formal verification remains open.

## Signed rows and the rank threshold (lines 202–245)

Under the phase substitution the squarefree monomial picks up
$e_n((\sum q_i)\sum x^2+(\sum r_i)\sum x)=1$.
Every $P_h$ therefore gives the same coefficient as $P_0$. The normalization can be checked by filling $m$ specified signed rows first. Since $A_0=n^2\mathbb E_{\nu_0}\prod_i z_i$, the $n^{2n}$ from all rows cancels the coefficient normalization. The remaining uniform rows succeed with probability $((n-m)!/n^{n-m})^4=(pU_m)^4$ on an injective prefix. Consequently the multiplier of $W_m$ after dividing by $p^4$ is
\[
 \binom nm n^{-m} U_m^4 = U_m^3/m!.
\]
For an independent check of the inversion, expand $\nu=\nu_0+\mu$ on $m$ rows to get
$U_m^4 H_m=\sum_{j\le m}\binom mj U_j^4 n^{-j}W_j$.
Binomial inversion gives the displayed formula for $W_m$.

**Domain clarification.** Define $H_m,W_m$ for all $m\ge0$ and $U_m$ only for $0\le m\le n$. The probability ratios used above are then always defined. For $m>n$ the test $I_m$ vanishes, so $H_m=W_m=0$. The exponential formula can be used in the formal power series ring for each fixed $n$ or proved modulo $t^{M+1}$ throughout. The signed row mass is zero so the one-vertex connected coefficient vanishes.

Here is my reconstruction of the rank lemma.

* Completing each equality class to a clique preserves the event on **all** label assignments, because equalities are transitive. The new rational comparisons telescope along old paths. This completion is used only for the rank proof. The original attack sets and signs remain in the inclusion-exclusion sum. At a vertex with at most two incident colors the other rows leave a test of at most two coordinates. Every such projection of $\mu$ is zero.
* In the absence of a cut vertex the insertion procedure works from any starting edge. A remaining component with just one attachment would be separated by that vertex from the other ordered vertices. Inserting a path between two existing attachments preserves the earlier and later witnesses of all old internal vertices. For each order, projection onto the last vertex of a supposed linear relation isolates one or two independent directions. Thus the two order counts together are bounded above by $2r(S)$. They are bounded below by $3(m-2)+4=3m-2$, including $m=2$.
* At a cut vertex, a color can attach to only one component after clique completion. Choose a component $A$ with $1\le d'\le2$ attachment colors and put $B=V\setminus A$, so $v\in B$. Let $F(b)$ be the signed integral on $A$ including all crossing tests with boundary labels $b\in G^{d'}$ held fixed. Translating every row of $A$ by the same $L(x,y)$ preserves each of $\nu$ and $\nu_0$, hence $\mu$. The map from $(x,y)$ onto the chosen boundary coordinates is surjective even for composite $n$. Thus $F$ is constant. For each internal configuration satisfying $S_A$ exactly one $b$ works, because all neighbors of a given attaching color are already equated inside $A$. Summing $F(b)$ over the boundary gives $D(S_A)$. This proves the factor $n^{-d'}$ without any conditioning on a signed distribution.
* On the rational side the two internal spans are in direct sum. Restrict the crossing comparisons to the two-dimensional space of translations of $A$ with $B$ fixed. Internal comparisons vanish there, and the $d'$ crossing directions are independent there. All other crossing comparisons differ from representatives by internal ones, after consistent orientation. Hence the rank increment is exactly $d'$. Since $D(S_A)D(S_B)\ne0$ both parts have size at least two. Applying induction with $|A|+|B|=m$ yields the claimed threshold after rounding.

## Cancellation and the uniform bound (lines 248–271)

The order of the two operations is essential. First discard every low-rank connected set from the **integrated** sum, where its integral is zero. Only then fix the labels and consider present attacks $E_*$. Nothing requires the low-rank pointwise sum to vanish.

Fix one total order of attacks. For an independent set $B\subseteq E_*$ define
\[
 R(B)=\{e\in E_*\setminus B:v_e\in\operatorname{span}_{\mathbb Q}\{v_f:f\in B,\ f<e\}\}.
\]
Scanning $B\cup T$ returns $B$ for every $T\subseteq R(B)$ by induction through the order. Conversely every skipped vector must lie in the displayed earlier span. The fiber is the whole interval $[B,B\cup R(B)]$. Summing the two-coordinate blocks on a component of $B$ annihilates its span, and detects any comparison leaving that component. Thus the rank and connectivity tests are constant on this entire interval. Its signed sum is exactly
$(-1)^{|B|}\mathbf 1_{R(B)=\varnothing}$.
This argument applies to arbitrary $E_*$. For example, the affine offsets below can keep an attack absent even though its comparison vector belongs to the rational span of present comparisons.

To check the modulus issue independently, choose an $r\times r$ integer minor $K$ nonsingular over $\mathbb Q$. As an endomorphism of $(\mathbb Z/n)^r$ it has kernel and cokernel of equal order. The latter is
\[
 [\mathbb Z^r:K\mathbb Z^r+n\mathbb Z^r]\le
 [\mathbb Z^r:K\mathbb Z^r]=|\det K|.
\]
An affine fiber is empty or a translate of this kernel. This gives the same bound as the manuscript's integer row operations. Row norms are at most two, so the probability conditional on arbitrary offsets and all complementary variables is at most $(2/n)^r$. The offset variation is exactly $2(1-n^{-2})$ per row. Neither step needs a lower bound on the smallest prime factor beyond the earlier invertibility assumptions.

For $q_m=m+\lceil m/2-1\rceil$, $m\le q_m\le 3m/2$. Bounding the binomial sum by a geometric series of ratio $4em/n\le1/2$ gives
\[
 \frac{|C_m|}{m!}
 \le 2(2e)^m(4e)^{q_m}(m/n)^{q_m-m}
 \le 512^m(m/n)^{q_m-m}.
\]
In particular the constant in this estimate has no dependence on any localization parameter.

## First correction and extraction (lines 273–310)

Fixing the first cell at zero leaves $n^2-4n+3$ choices for a second cell. Each pair of nonattacking centers has exactly 12 common forbidden cells, because a second representation would require the intersection to equal a center. Three centers therefore give $n^2-12n+45$ before triple subtraction. A common point cannot itself be a center. The map $(x,y)\mapsto(x-y,x+y)$ cycles the four directions and has determinant two. The normalized triple has $n-1$ choices of $a$, $n-3$ of $b$, and $n-5$ of $c$ with one extra choice for each of $b=2a,a/2$. These two exceptions are distinct for every nonzero $a$, including zero divisors, since $3$ is invertible. Thus the total subtraction from $H_4$ is
$24n^2(n-1)(n^2-8n+17)/n^8$.

Expanding the inversion independently gave
\[
\begin{aligned}
 W_2&=-3+4u-u^2,\\
 W_3&=48u-240u^2+352u^3-192u^4+32u^5,\\
 W_4&=27-480u+2400u^2+O(u^3),\\
 C_4&=W_4-3W_2^2=-408u+2334u^2+O(u^3).
\end{aligned}
\]
The connected sum in the exponent of $F_M$ is consequently
$-3t^2/2+u(2t^2+8t^3-17t^4)+O(u^2)$ in the indicated norm. Indeed $k_a=\lceil a/2-1\rceil\ge2$ for $a\ge5$, and $(a/n)^{k_a}\le n^{-2}a^2\delta^{k_a-2}$. The resulting majorant converges when $8C\sqrt\delta<1$. For the exponential step one may use
$\|\exp V-1-V\|_8\le\|V\|_8^2 e^{\|V\|_8}/2$
on the perturbation. No convergence of the full series of connected integrals at $1$ is assumed.

Write $f_m=[t^m]F_M$. On $0\le x\le 1/n$ and $m\le M$, the product $U_m(x)^3=\prod_{i<m}(1-ix)^{-3}$ is at most $(1-\delta)^{-3m}\le2^m$ for $\delta\le1-2^{-1/3}$. Its logarithmic derivatives have bounds $3\sum_{i<m}i/(1-\delta)$ and $3\sum_{i<m}i^2/(1-\delta)^2$. Thus the second derivative is $O(2^m(1+m)^4)$ uniformly. The following two estimates make the extension completely explicit.
\[
 \sum_m 2^m(1+m)^4 |f_m|
 \le\|F_M\|_8\sup_m\frac{(1+m)^4}{4^m}=O(1),\qquad
 \sum_{m>M}(1+m^2)|f_m|=O(4^{-M}).
\]
The equality $f_m=W_m/m!$ is used only through $M$. The infinite tails belong to $F_M$, whose norm is uniformly bounded. For $g=e^{-3t^2/2}$, $g''(1)=6g(1)$. Hence the polynomial perturbation contributes $2+8-17=-7$ and the falling factorial contributes $9$, giving $2$. Finally $n^{2n}p^4/n!=(n!)^3/n^{2n}$ and $p\ge e^{-n}$ preserves exponential precision after dividing by $n^3p^4$.

## Global part (lines 16–198)

The necessity argument uses odd order to cancel the factor two after summing the square identities. For odd multiples of three, $n(n-1)(2n-1)/6$ is nonzero modulo $n$. For the other odd orders the sums of both powers vanish. The sign reversal between $L_4=x-y$ and $f(x)-x$ preserves bijectivity. Every pair of directions has determinant a unit. This verifies the initial coefficient count and both pairwise Cauchy–Schwarz bounds.

For the derivative net, distinct terms in a single output coordinate use disjoint samples in each input. Correlation across different output coordinates drops out on summing squared errors. The one-, two- and three-variance contributions are bounded by $3/m$, $3n/m^2$ and $n^2/m^3$. Six Markov bounds cost at most $6/20$ in failure probability, leaving room to choose $B$ to control the output error. The trilinear telescoping cost on the support balls is at most three times the mesh times $R_0^2$. Recentering doubles the total radius, and the logarithm of the support and volume counts is $O_\alpha(n^{2/3}\log n)$.

For rigidity the two pair products have unit probability $L^2$ norm. Their phase-aligned distance is at most $\sqrt{2\kappa}$ and phase replacement costs at most $\sum_i\||u_i|-n^{-1/2}\mathbf1\|\le2\sqrt\kappa$. Taking three differences costs at most a factor of eight. Each shift along a kernel permits any increment in the tested coordinate. The fourth moment lower bound implies a squared Fourier coefficient at least $1-\lambda^2/2$ for each derivative. The derivative’s distance to a unit multiple of the character is at most $\lambda$. Distinct characters with arbitrary unit multipliers are at distance $\sqrt2$, so the derivative identity makes the frequency additive. Removing the quadratic leaves all derivative means of squared modulus at least $1-\lambda^2/2$, giving the second fourth-moment step.

I would replace “these four normalized quadratic phases” at line 87 with “the phases $e_n(q_i x^2+r_i x)$ with their scalar multipliers removed.” This specifies the normalization relevant at the origin. If the product were nonconstant its distance to every scalar phase would be at least $\sqrt{2-2/\sqrt5}$ by the shift-kernel bound. For the constant product the $xy$ coefficient gives $2(q_3-q_4)=0$. The other quadratic and linear coefficients then determine the displayed three-parameter family. The same separation bound proves disjointness after allowing independent scalar phases in each slot.

### Contour and interval

The deformation is valid for every fixed $\epsilon>0$ over $0\le s\le1$, since for this entire interval
\[
 \Re ((r+s y)\cdot\overline{\epsilon r+s y})
 =\epsilon\|r\|^2+(1+\epsilon)s(r,y)_{\mathbb R}+s^2\|y\|^2
 \ge\epsilon\|r\|^2 .
\]
Here $s$ denotes the deformation parameter. The later uniform estimates use $0<\epsilon<1$. Stokes only requires sending the lateral radius to infinity for each fixed $n$. Bounded $y,H$ give at most polynomial growth in that radius outside the Gaussian. At zero deformation each coordinate moment is $n^{-1/2}$ for exponent one and vanishes otherwise, yielding $n^{-d/2}=n^{-2n}$ overall.

In real coordinates $\xi=(\Re r,\Im r)$ we have $(r,\bar r)=\sqrt2 U\xi$ and the differential of $(y,\bar y)$ is $\sqrt2 UH\,d\xi$. Thus the complex coefficient matrix relative to $(dr,d\bar r)$ at parameter $s$ is $B+sUHU^*$. Simultaneous interleaving of the input and output pairs changes neither determinant nor orientation. The covariance expression gives $H\ge0$ and $\operatorname{tr}H\le DL_*$. Therefore $J_s\le\epsilon^d\exp(sDL_*/\epsilon)$, uniformly on this interval. For fixed $\epsilon,\tau$ its extra logarithmic cost is $o(n)$.

For $\|z\|\le R$, convexity gives $\Psi(r)\le(r,y)_{\mathbb R}/D$. The maximum over the net exceeds $\Psi(r)$ by at most $\log|E|/L_*\le\tau/4$. Approximating a rotated derivative costs at most another $\tau/2$ after the bound $R^2/D=\tau/4$. The derivative in slot $i$ at $h$ is exactly $h_i$ by equality in Cauchy–Schwarz. These facts justify both telescoping bounds. The terms with one or two perpendicular factors vanish by uniform one- and two-coordinate marginals. Thus at most five terms with three or more perpendicular inputs contribute to $B_h(u)$.

Two scalar inequalities give the needed losses in the paired factor. For a unit vector $a$, averaging $\log(\sqrt n\,|a(x)|)\le\sqrt n\,|a(x)|-1$ gives a bound of $-\frac12\||a|-n^{-1/2}\mathbf1\|^2$, with zero entries handled directly. Also
\[
 2\log(\rho_i+\gamma)-\rho_i^2
 \le 2(\rho_i+\gamma-1)-\rho_i^2
 = -1+2\gamma-(\rho_i-1)^2 .
\]
The first bound applies to each normalized $W_i$, while summing the second absorbs the radial part of $V^2$.

For the opposite tail,
$\Re\langle z,W\rangle=\epsilon\|z\|^2+(1-\epsilon)(\|y\|^2+(r,y)_{\mathbb R})$
and $\|r\|,\|W\|\le\|z\|$. Splitting the lower bound into two halves costs $2^d$ in Gaussian volume. For $\epsilon^{-1/2}>8$ the function $\rho^8e^{-\epsilon\rho^2/2}$ decreases for $\rho\ge R$. This verifies the tail supremum and the factor $2^4$ after taking an $n$th root.

### A common working range of parameters

The original qualitative hierarchy suffices. To test for circular dependence, I used the following deliberately conservative witness.
\[
\begin{gathered}
 0<\delta\le2^{-60}\quad\text{fixed},\qquad
 \eta=\delta^{2/5},\quad \kappa=\eta^2/2^{14},\quad
 \gamma=\delta/2^{12},\\
 \epsilon=\gamma^4,\qquad R=\gamma^{-3},\qquad
 \tau=\gamma^5/(4R^3).
\end{gathered}
\]
Then $\lambda=\eta/4$, $\sqrt\kappa+2\lambda<\eta$ and $4\sqrt\kappa+4\lambda<\sqrt{2-2/\sqrt5}$. Also $\gamma\le\kappa/1024$, $\epsilon R=\gamma$ and $4\tau R^3=\gamma^5$.

* For a far tuple $e^{-\eta^2/2}+\gamma\le e^{-\eta^2/3}$. The ratio $(\mathsf h(\delta)+\delta\log3)/\eta^2$ is bounded by $\delta^{1/5}\log(3e/\delta)\le44/4096$. This gives the claimed gain $\eta^2/5$.
* The near tuple omission satisfies $5\gamma+32\eta^3\le37\delta/4096<\delta(\log2)/2$. The radial cost $8\gamma$ fits inside either gain.
* When all tuples are far, the norm deficit or the small-radius case gives a gain at least $\min(\kappa,1/4)-9\gamma$ for the $X^n$ term. In the remaining case the aggregate Euclidean distance from $w^*$ to $u$ is at most $4\gamma$, so $\sqrt{M(w^*)}\ge\sqrt\kappa-4\gamma\ge\sqrt{\kappa/2}$. The geometric mean then gives a gain at least $\kappa/4-9\gamma$.
* The large-radius bracket is $48\gamma^{-24}e^{-\gamma^{-2}/2}<e^{-5}$. The net radius $\tau/(2R)$ and $D$ are now independent of $n$, whereas $L_*=O_{\delta}(n^{2/3}\log n)$. Both $3\log n$ and $DL_*/\epsilon$ are $o(n)$, so $b=\min(\delta,\kappa)/32$ works eventually.
* The local requirements hold simultaneously since $\delta<1/(8e)$, $\delta<1-2^{-1/3}$ and $8\cdot512\sqrt\delta\le2^{-18}$. One such fixed $\delta$ suffices for the theorem. Uniformity as $\delta$ shrinks with $n$ is unnecessary.

## Independent finite checks

These are diagnostics only. Direct enumeration fixed the first cell at zero, stored every cell's compatible set as a bitset, then intersected the first three sets to count the fourth choices. The entries below are $n^{2(j-1)}H_j$, with the initial translation factored out.

| $n$ | $j=2$ | $j=3$ | $j=4$ |
|---:|---:|---:|---:|
| 5 | 8 | 24 | 48 |
| 7 | 24 | 264 | 1200 |
| 11 | 80 | 4080 | 126720 |
| 25 | 528 | 233904 | 86289888 |
| 35 | 1088 | 1047744 | 889797408 |
| 49 | 2208 | 4475616 | 8313360576 |

All matched. I also enumerated all ordered quadruples of set partitions of $m$ rows for $2\le m\le5$. Keeping connected patterns with at least three colors incident at each vertex left respectively $5$, $77$, $8013$, and $1187935$ patterns. None had rank below $q_m$. The rank calculation used reduction modulo $257$, exact in this range because two translations bound rank by $2m-2\le8$ and every nonzero minor has absolute value at most $2^8=256$. This finite observation gives no reason to omit the signed cut argument for larger $m$.

For three rows I tested all $4096$ subsets of the twelve possible present attacks in three scan orders, including subsets unrealizable as actual equality patterns. Grouping all connected subsets of rank at least four by their greedy basis always gave either zero or the basis sign.
