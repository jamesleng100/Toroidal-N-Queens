# Independent referee review of the short cyclic argument

**Verdict.** I found no mathematical gap affecting the stated theorem. My reconstruction for labelled boards on $G=\mathbb Z/n\mathbb Z$, $(n,6)=1$, gives

$$
T(n)=e^{-3/2}n^3 \frac{(n!)^3}{n^{2n}}
\left(1+\frac{2}{n}+O(n^{-2})\right).
$$

I read `paper/short.tex` and all eight inputs, including the preamble, without using other reviews or the long argument. I checked the assumptions of the localization theorem as used here, the passage to the truncated local sum, and every step from the signed row law to the two asymptotic terms. I also did independent integer computations on small connected coefficients. This is a mathematical referee check of the cyclic theorem. It does not establish priority or constitute formal verification.

The most serious failure scenarios I tested were the following.

| Potential failure | Result |
|---|---|
| The signed row integral might be large after deletion of zero frequencies, or its support graph could have cut vertices. | The Fourier transform is a zero-one filter. Each branch at a cut vertex would need three distinct directions of its own. |
| The equalities joining different active components might become dependent under conditioning. | A tree suffices. Independent translation of each component makes the one label used at a leaf uniform. |
| Torsion at a composite modulus might invalidate cancellation over rationally dependent attacks. | First split each Smith multiplicity into homomorphisms on a saturated lattice. Greedy cancellation is valid separately for each such homomorphism. |
| Fixed-order divisibility might fail to give an estimate when the number of rows grows linearly with $n$. | The arithmetic progression forces exact vanishing. A separate coefficient bound controls the remaining polynomial uniformly. |
| Poles of the population factors at $z=1/n$ for large $m$ could make the infinite series meaningless. | Only the constant and linear Taylor coefficients are extended past the cutoff. Each is absolutely summable. |
| An omitted volume, phase, or ordering factor might change the main term. | The complex Jacobian supplies the required Gaussian normalization, the compatible classes number $n^3$, and each board has exactly $n!$ orderings. |
| A term of order $1/n$ might survive from a larger connected component or a special congruence class. | Components of size at least five vanish modulo $z^2$. The small components and the finite population correction give $+2/n$ together. |

## 1. Normalization and the local polynomial

Summing $f(x)+x$ over $x$ shows that the residue sum vanishes in $G$, forcing odd $n$. Summing the squares of both diagonal permutations gives $2\sum x^2=4\sum x^2$ in $G$. For odd $n$ divisible by three, $n(n-1)(2n-1)/6$ is nonzero modulo $n$, a contradiction. For $(n,6)=1$ the choice $f(x)=2x$ works.

Write $L=(x,y,x+y,x-y)$, $X=\sum_{x,y}\prod_i z_i(L_i)$, $p=n!/n^n$. Every pair of the four linear forms is an invertible map on $G^2$ because its determinant is one of $\pm1,\pm2$. The squarefree coefficient of $X^n$ counts ordered lists of $n$ cells having all four columns injective. Every such list uniquely determines the board and its row ordering. Consequently, with the normalization of `localization.tex`,

$$
\mathcal C(X^n)=n^{-2n}n!T(n)=p^4 R,\qquad
R=\frac{n^{2n}T(n)}{(n!)^3}.
$$

For the all-constant unit tuple, $A_0=n^{-2}\prod_i\sum_x z_i(x)$. Thus $A_0$ and $X$ are respectively $n^2$ times the four-variable monomial averaged under the independent label law $\nu_0$ and cell law $\nu$. With $\mu=\nu-\nu_0$, the normalized extraction on $(A_0+t(X-A_0))^n$ equals the injectivity test integrated against $(\nu_0+t\mu)^{\otimes n}$. Divide by $p^4$ and denote the resulting coefficients by $b_m$. By definition of the binomial truncation,

$$
\frac{\mathcal C(P_0)}{p^4}=\sum_{m\le\delta n} b_m .
$$

The analytic claim needed below is $R/n^3=\mathcal C(P_0)/p^4+O(e^{-bn})$ for each sufficiently small fixed $\delta$. I verify that step in sections 6 and 7.

## 2. Connected coefficients and zero incidences

### 2.1. Finite population factors

Let $I_m$ test injectivity on the first $m$ rows in each column. Write $u=1/n$, $U_m=n^m/(n)_m$, $H_m=\int I_m\,d\nu^{\otimes m}$ and $W_m=n^m\int I_m\,d\mu^{\otimes m}$. For $m\le n$, fixing $m$ distinct entries in a column leaves completion probability $(n-m)!/n^{n-m}=pU_m$. For each fixed realization of the marked entries, the four columns on the unmarked rows are independent under $\nu_0^{\otimes(n-m)}$. Choosing the marked rows and expanding $\mu$ yields

$$
\begin{aligned}
 b_m&=\binom nm n^{-m}U_m^4 W_m=\frac{U_m^3W_m}{m!},\\
 W_m&=u^{-m}\sum_{j=0}^m(-1)^{m-j}\binom mj H_j
          \prod_{\ell=j}^{m-1}(1-\ell u)^4 .
\end{aligned}
$$

In the second line, once the $j$ cell rows pass the test, each of the four independent columns avoids earlier labels with probability $(n-j)_{m-j}/n^{m-j}$. The loss of one power of $U_m$ in the first line matters at order $1/n$.

For a quadruple $\pi$ of partitions of the labelled rows, let $E_\pi$ impose all within-block label equalities, with no restrictions between blocks. The weight $w(\pi)$ is the product of $(-1)^{s-1}(s-1)!$ over all blocks of size $s$. Indeed the sum of permutation signs on a nonempty fiber is zero unless it is a singleton, and the number of cycles supported on $s$ specified elements is $(s-1)!$. This proves $I_m=\sum_\pi w(\pi)\mathbf1_{E_\pi}$. Each weight and signed integral, including its power $n^m$, factors over the connected components of the equality graph. Grouping the rows by these components proves the formal identity

$$
\log\sum_{m\ge0} W_m t^m/m!=\sum_{m\ge1} C_m t^m/m!,\qquad
C_m=\sum_{\pi\ {\rm connected}}w(\pi)n^m\int\mathbf1_{E_\pi}\,d\mu^{\otimes m}.
$$

Here the actual $W_m$ are zero for $m>n$. The connected coefficients need not vanish there. We have $C_1=0$ from the mass of $\mu$ and $C_2=-3+4u-u^2$ from $H_2=1-4u+3u^2$.

### 2.2. A single frequency assignment is enough

For each block $B$ the equal-label test is $n^{1-|B|}$ times the sum of character products over assignments with zero sum on $B$. For one row, with additive frequencies in $\widehat G$, the transform of $\mu$ is precisely the indicator of

$$
 \alpha_1+\alpha_3+\alpha_4=\alpha_2+\alpha_3-\alpha_4=0,
 \qquad (\alpha_1,\ldots,\alpha_4)\ne0 .
$$

Thus every term in the signed integral is nonnegative, and the integral is bounded by the same one with $\nu$, whose transform admits zero rows too. If the signed integral is positive, choose **one** assignment contributing to it. This choice only selects equalities that every realization of $E_\pi$ must obey. There is no union bound over assignments.

Call an incidence active when its frequency is nonzero. Each row has at least three active columns, since two direction vectors already form an invertible pair on $\widehat G^2$. Each block has either no active rows or at least two. Join the active rows of each block into a clique. The resulting simple graph has minimum degree at least one, though multiple active columns can give the same edge.

Suppose deleting a vertex $v$ separates its component into parts $D$. For any one part sum the two frequency relations over its rows. A block whose active rows all belong to $D$ contributes zero. In any block with active rows in $D$ and outside it, the only possible active row outside $D$ is $v$, by the clique construction. Its contribution to the sum on $D$ is therefore $-\alpha_{vj}d_j$, where $d_j$ is the column direction. This gives a zero relation on the set $J_D$ of active columns of $v$ joined to that part. The set is nonempty by connectivity. The sets $J_D$ are pairwise disjoint since all active neighbors of $v$ in one column are mutually adjacent. Invertibility of any direction pair implies $|J_D|\ge3$. Two parts would require at least six columns. This excludes every cut vertex, including when the original blocks contain many inactive rows.

### 2.3. Probability under the unsigned row law

Consider an active component of size $s$. For $s\ge3$ there is a cycle, since a leaf would give a cut vertex. Order the cycle along a path omitting its last edge. Each component of the remaining vertices has at least two distinct attachment vertices in the ordered set, or their unique attachment would be a cut vertex. Insert the interior of a path between two attachments, in order between the earlier and later attachment. The ordered set remains connected, and previously established earlier and later neighbors persist. This gives an order with both kinds of neighbors for every internal vertex. For $s=2$ use the two possible orders directly.

For each vertex let $a$ and $b$ count **columns** with an active neighbor earlier and later respectively. A column can count on both sides, and every active column counts at least once. Under independent uniform cells, the forward order incurs probability at most $n^{-\min(2,a)}$ at this vertex given the previous cells. Any two prescribed distinct column labels determine the cell. Inconsistent prescriptions give probability zero. The reverse bound uses $b$. Each internal vertex contributes at least three to $\min(2,a)+\min(2,b)$, and each endpoint contributes two. The event of all active equalities thus has probability at most $n^{-\lceil(3s-2)/2\rceil}$, using the better order. For $s=2$ the cost is exactly two powers.

Let there be $h$ components. Condition only on these active equalities. This preserves independence of components and invariance under a separate common translation of all cells in each component by an element of $G^2$. Every individual label in each component consequently remains uniform. The original equality graph is connected, so after contraction one can choose a spanning tree of $h-1$ original pair equalities. Given all other components, a leaf must meet one prescribed label and does so with probability $1/n$. Integrating out leaves one at a time proves a further factor $n^{-(h-1)}$. It requires no independence between labels inside a component, even for several tree edges drawn from one original block.

The total integer exponent is at least $3m/2-h+h-1$. Thus after multiplication by $n^m$ and summation using $\sum_\pi|w(\pi)|=(m!)^4$,

$$
 |C_m|\le (m!)^4 n^{-q_m},\qquad q_m=\lceil m/2-1\rceil\quad(m\ge3).
$$

This argument is uniform over admissible cyclic moduli. The factorials here would be too expensive for direct summation. Their role is confined to forcing exact zeros in the next step.

## 3. Freezing the modulus and bounding the attack polynomial

### 3.1. Smith factors and the cancellation problem

Let $E$ be the list of $N=4\binom m2$ pair attacks. Each row lies in $\mathbb Z^{2m}$, has norm at most two, and equates the labels of two cells in one specified direction. For $S\subset E$ of rational rank $r$, unimodular integer row and column operations reduce its equations to $d_i x_i=0$ for its $r$ positive Smith factors. These operations remain invertible modulo every $n$. The exact joint probability is $n^{-r}\prod_i\gcd(n,d_i)$. The product of the $d_i$ divides each nonzero rank-$r$ minor, hence is at most $2^r$ by Hadamard's inequality.

Fix the admissible modulus $n$ in each gcd factor and use $z^r$ in place of $n^{-r}$ in the inclusion-exclusion sum. This defines $H_m(z;n)$. A direct count of all dependent subsets of the same rational rank would introduce too many terms. A naive cancellation among all such subsets risks pairing different Smith factors.

For a rational span $V$ of rank $r$ set $L=V\cap\mathbb Z^{2m}$. If $S$ spans $V$, the finite group $L/\mathbb Z S$ is the torsion subgroup of $\mathbb Z^{2m}/\mathbb Z S$. Indeed an integral vector represents torsion precisely when some positive multiple lies in $\mathbb Z S$, equivalent to belonging to $V$. Therefore the Smith multiplicity is the number of homomorphisms $\alpha:L\to G$ vanishing on $S$, since a map from $\mathbb Z/d_i$ has $\gcd(n,d_i)$ possibilities. Summing first over $(L,\alpha)$ leaves for that pair exactly the signed sum over spanning subsets of the list

$$
 E_{L,\alpha}=\{e\in E\cap L:\alpha(e)=0\}.
$$

Order this list. For each spanning subset, scan in order and retain a row when independent over $\mathbb Q$ of the rows already retained. For a fixed output basis $B$, every producing subset is $B$ together with some of the rows $e\notin B$ lying in the span of $B_{<e}$. Conversely every such choice produces $B$, by induction in scan order. If the number of those optional rows is $j$, the signed contribution is $(-1)^r(1-1)^j$. Thus each basis contributes at most one in modulus in this list. An independent $r$-subset determines its unique saturated lattice and is allowed by at most $2^r$ homomorphisms for that lattice, using the determinant bound for the basis itself. Hence

$$
 |[z^r]H_m(z;n)|\le 2^r\binom{N}{r}.
$$

This includes rank zero. All cancellation now occurs at constant homomorphism weight. The argument never needs rational dependence to imply a modular consequence.

### 3.2. Exact vanishing for the frozen coefficients

Use the second formula for $W_m$ from section 2.1 with $u=z$ and these frozen $H_j(z;n)$. Define the corresponding $C_m(z;n)$ by the logarithm in $t$. This first makes sense over the Laurent polynomial ring in $z$, since each coefficient of the logarithm uses only finitely many terms. For a fixed $m$, choose $M$ divisible by six and by every positive Smith factor encountered on at most $m$ rows. For all sufficiently large $k$, $n'=n+kM$ is admissible and $n'\ge m$. Its actual $W_j,C_j$, $j\le m$, agree with the frozen expressions evaluated at $z=1/n'$. Every gcd appearing in those expressions has been preserved simultaneously.

If the lowest nonzero power of $C_m(z;n)$ were $r<q_m$, then $z^{-r}C_m(z;n)$ would tend to a nonzero limit along those positive $z$. The bound in section 2.3 makes that limit zero. Together with the direct formulas for $C_1,C_2$, this proves that $C_1=0$ and each $C_m(z;n)$ for $m\ge2$ is a polynomial divisible by $z^{q_m}$. Exponentiation in $t$ proves polynomiality of all $W_m(z;n)$ as well.

The size of $M$ plays no quantitative role. The conclusion is an exact polynomial identity for each pair $(m,n)$, also for indices $m>n$. The next bound is independent of $M$ and of the $(m!)^4$ from the connected estimate.

## 4. Uniformity at growing orders and formal summation

Use the weighted coefficient norm $\|f\|_{(m)}=\sum_j |[z^j]f|m^{-j}$ for $m\ge1$. It is submultiplicative. For polynomials, $\|f\|_{(m)}\le\|f\|_{(a)}$ if $m\ge a\ge1$. The greedy estimate gives

$$
 \|H_a\|_{(m)}
 \le(1+2/m)^{4\binom a2}\le e^{4m}\qquad(0\le a\le m).
$$

The product of fourth powers in $W_m$ has norm at most $16^m$. Division by $z^m$ costs exactly $m^m$ on its divisible numerator. The binomial sum contributes at most $2^m$, and $m^m/m!\le e^m$. In particular, with $B=32e^5$,

$$
 \|W_m/m!\|_{(m)}\le B^m,\qquad
 \|C_m/m!\|_{(m)}\le (2B)^m .
$$

For the second inequality each ordered composition $(a_1,\ldots,a_s)$ of $m$ contributes a product of $W_{a_i}/a_i!$ at common norm parameter $m$, multiplied by a signed factor of modulus $1/s$. There are $2^{m-1}$ compositions. Monotonicity of the norm is valid here because the preceding step eliminated all negative powers.

Fix $\rho>0$ with $\rho<1/10$ and $16B\sqrt\rho<1$. For $|z|\le\rho/m$ and $2\le a\le m$, divisibility implies

$$
 |C_a(z;n)/a!|\le (2B)^a(\rho a/m)^{q_a}
 \le (2B)^a\rho^{q_a}.
$$

The sum of these last bounds times $8^a$ is bounded by $\rho^{-1}\sum_{a\ge2}(16B\sqrt\rho)^a$. The exponential of the polynomial $\sum_{a=2}^m C_a(z;n)t^a/a!$ is entire in $t$, with coefficient $W_m(z;n)/m!$ at degree $m$. Cauchy's estimate on $|t|=8$ now yields $|W_m(z;n)/m!|\le K 8^{-m}$ for an absolute $K$. This argument only uses the truncated exponent for the index under consideration.

Define

$$
 b_m(z;n)=\frac{W_m(z;n)}{m!}
       \prod_{\ell=0}^{m-1}(1-\ell z)^{-3},\qquad b_0=1 .
$$

On the given disk these functions are analytic and bounded by $K4^{-m}$, as $(1-\rho)^{-3}<2$. Choose $\delta<\rho/2$ sufficiently small for localization. For $1\le m\le\delta n$, Cauchy's estimate gives

$$
 \left|b_m(1/n;n)-[z^0]b_m-\frac1n[z]b_m\right|
 \le K4^{-m}\sum_{j\ge2}\left(\frac{m}{\rho n}\right)^j
 \le 2K\rho^{-2}4^{-m}m^2 n^{-2}.
$$

These errors sum to $O(n^{-2})$. At **all** positive indices, $|[z^0]b_m|+|[z]b_m|\le K4^{-m}(1+m/\rho)$. Extending just these two coefficients beyond $\delta n$ costs an exponentially small amount. At $m>n$ the factor $(1-nz)^{-3}$ has a pole at $z=1/n$. No value of the rational function at that point is used for those indices.

With $D=t\,d/dt$, one has coefficientwise in $t$

$$
 \sum_{m\ge0} b_m(z;n)t^m\equiv
 \left(1+\frac32 zD(D-1)\right)
 \exp\left(\sum_{a=2}^{4}\frac{C_a(z;n)}{a!}t^a\right)
 \pmod{z^2}.
$$

Indeed the first-order coefficient from the population factor is $3\sum_{\ell<m}\ell=3m(m-1)/2$, and $q_a\ge2$ for $a\ge5$. Evaluating at $t=1$ is justified separately at each of the two powers of $z$ by the preceding absolutely summable majorants. This avoids a common positive radius in $z$ for the infinite series.

## 5. The constant and first correction

The four lines through a cell have union of size $4n-3$. For two mutually nonattacking centers, corresponding parallel lines are disjoint and the twelve pairs of different directions each give one intersection. A duplicate intersection would lie on two different lines through one center, hence equal that center and make it attacked. Thus

$$
 H_2=(1-u)(1-3u),\qquad H_3=H_2(1-8u+18u^2).
$$

For three mutually nonattacking centers the number of possible next cells is $n^2-12n+45-I$, with $I$ the common intersection size of the three crosses. Count triples and a common point together. The common point differs from all three centers, so the directions are unique and distinct. There are $n^2$ choices of point and $4\cdot3\cdot2$ ordered choices of directions. Translation, powers of $(x,y)\mapsto(x-y,x+y)$, and reordering the centers reduce to $(a,0),(0,b),(c,c)$. The map is invertible and cycles the four directions, so in particular it can carry any omitted direction to the desired one.

For $a\ne0$, the allowed $b$ exclude $0,\pm a$. The forbidden $c$ are $0,a,a/2,b,b/2$. Besides the exclusions on $b$, the only collisions occur at $b=2a$ or $b=a/2$. They are distinct and allowed even for $a$ of small additive order, since multiplication by two and three is invertible. At either there are four forbidden values instead of five. The count per fixed point and assignment is $(n-1)((n-3)(n-5)+2)$. Dividing the resulting sum of $I$ by $n^8$ gives

$$
 H_4=H_3(1-12u+45u^2)-24u^3(1-u)(1-8u+17u^2).
$$

These formulas hold at all sufficiently large admissible orders. Applying section 3.2's progression to the difference of two polynomials verifies the same formulas for the frozen $H_j(z;n)$, $j\le4$. As checks on the cancellation, I get

$$
\begin{aligned}
 H_3&=1-12z+53z^2-96z^3+54z^4,\\
 H_4&=1-24z+242z^2-1296z^3+3807z^4-5568z^5+2838z^6,\\
 W_3&=48z-240z^2+352z^3-192z^4+32z^5,\\
 W_4&=27-480z+2400z^2+O(z^3).
\end{aligned}
$$

With $W_1=0$, $C_3=W_3$ and $C_4=W_4-3W_2^2=-408z+O(z^2)$. Write $g(t)=e^{-3t^2/2}$. The constant term of the formal series in section 4 is $g(t)$. Dividing its linear term by $g(t)$ gives

$$
 2t^2+8t^3-17t^4+\frac{3t^2 g''(t)}{2g(t)}
 =-\frac52t^2+8t^3-\frac72t^4 .
$$

At $t=1$ the exponential correction by itself contributes $-7$ and the population factor contributes $9$, giving $2$. It follows that $\mathcal C(P_0)/p^4=e^{-3/2}(1+2/n+O(n^{-2}))$.

## 6. The localization theorem in the cyclic application

I reconstructed this part separately because an exponential loss, even a small fixed base greater than one, could defeat the local calculation. Write $k=4$, $d=kn$, use ordinary Euclidean norms in the blocks, and temporarily assume the stated derivative covering and flat tuple hypotheses. Pairwise invertibility gives $|X(z)|\le\prod_i\|z_i\|$ by pairing slots one and two against three and four in Cauchy–Schwarz.

Write $\langle z,w\rangle=\sum_x z(x)\overline{w(x)}$. For each flat tuple $h$ in the compatible list $\mathcal H$, the localized term is

$$
 A_h=\prod_i\langle z_i,h_i\rangle,\qquad
 B_h=X-A_h,\qquad
 P_h=\sum_{j\le\delta n}\binom nj A_h^{n-j}B_h^j .
$$

For unit blocks $u_i$ use $d_h(u)^2=\sum_i(1-|\langle u_i,h_i\rangle|^2)$ and $M(u)=\sum_i\||u_i|-n^{-1/2}\mathbf 1\|^2$. A derivative representative in slot $i$ is the vector $g$ giving $X=\langle z_i,g\rangle$ with the other inputs fixed in their unit balls.

### 6.1. The projection and the range with a small covering number

Let $E$ consist of the embedded derivative nets at radius $\tau/(2R)$ and signed real and imaginary coordinate vectors. The derivative sets include phase rotations. The centers may be taken in the sets by halving the initial radius and recentering. Thus the vectors have norm at most one. Take $K$ cut out by $(r,s)_{\mathbb R}\le\tau/2$ for $s\in E$, with the real scalar product. Let $r$ be the nearest point to $z$ in $K$ and $y=z-r$. Since $0\in K$, the normal inequality gives $(r,y)_{\mathbb R}\ge0$. Hence $\|r\|^2+\|y\|^2\le\|z\|^2$. If $\|z\|\le R$, the net gives $|\langle r_i,g\rangle|\le\tau$ for every derivative representative $g$, by approximating a rotation attaining the modulus as a real part. Each $h_i$ is such a representative, by equality in Cauchy–Schwarz at $X(h)=1$. Telescoping the inputs bounds the change from $z$ to $y$ in both $X$ and $A_h$ by $k\tau R^{k-1}$.

The residual $y$ lies in the cone of active normals, since a separating direction would allow a small feasible movement from $r$ toward $z$. The cone is closed here also directly from the common positive scalar product of the active normals with $r$. Its representing coefficients have sum $2(r,y)_{\mathbb R}/\tau\le 2R^2/\tau=:B_*$. Thus $y/B_*$ is a mean of vectors drawn from $E\cup\{0\}$. Averaging $a$ independent samples gives mean square error at most $1/a$. For fixed $\beta>0$ take $a>B_*^2/\beta^2$. All these sample averages times $B_*$ form a $\beta$-net for $y$ using at most $(|E|+1)^a=\exp(o(n))$ points. This bypasses counting faces of the polytope.

### 6.2. The deformed Gaussian and both Jacobians

With $\varepsilon\in(0,1)$ set $W=y+\varepsilon r$, $c=\varepsilon^{-1}-1$, $v=z+cy=W/\varepsilon$. For $Q(w)=\prod_j\sqrt n\, w_j$, the deformed pairing is

$$
\mathcal C(P)=\left(\frac n\pi\right)^d\int P(z)Q(\overline W)
  e^{-n\langle z,W\rangle}
  J\,d^{2d}z,\qquad J=\det_{\mathbb C}\frac{\partial\overline W}{\partial\bar z}.
$$

At $W=z$ a single coordinate contributes zero except on degree one, where it contributes $n^{-1/2}$. For the deformation, the entire differential form with polynomial factors $P(z)Q(w)$, exponential $e^{-nz\cdot w}$ and differential $(i/2)^d\bigwedge_j(dz_j\wedge dw_j)$ is closed. On the graph $w=\overline{y+s r}$ only the $d\bar z$ terms of each $dw_j$ survive wedging with all $dz_j$. This gives precisely the determinant above, with $(i/2)dz_j\wedge d\bar z_j$ equal to positive area. For $s\in[\varepsilon,1]$, $\operatorname{Re}\langle z,y+s r\rangle\ge\varepsilon\|z\|^2$. On each cell of the projection, the maps are affine for fixed $s$. Apply Stokes on a ball intersected with each cell, crossed with the interval. Restrictions to common faces agree, so the internal boundary integrals cancel. The exterior integral tends to zero at fixed $n$ by Gaussian decay. The constants needed here can depend on $n$ because this proves an exact identity before estimates begin.

Almost everywhere $H=D_{\mathbb R}y$ is an orthogonal projector. On a full-dimensional projection cell the map $r$ is projection onto the affine span of its face. If $H$ has real blocks $A,B,C,D$, then

$$
 \frac{\partial y}{\partial z}=\tfrac12(A+D+i(C-B))=T^*HT,\qquad
 Ta=(a,-ia)/\sqrt2.
$$

This Hermitian compression has spectrum in $[0,1]$ and rank at most $\operatorname{rank}_{\mathbb R}H$. Thus $0\le J\le1$ and

$$
 J\le \varepsilon^d(1+c)^{\operatorname{rank}_{\mathbb R}H}
   =\varepsilon^d\det_{\mathbb R}(I+cH).
$$

The rightmost determinant is the real Jacobian of $z\mapsto v$. This map is one-to-one and onto because the projection stays $r$ along the outward normal ray, giving inverse $v\mapsto r(v)+\varepsilon y(v)$. Accordingly $J\,d^{2d}z\le\varepsilon^d\,d^{2d}v$ in the change of variables.

For $\|z\|\le R$ take a net point $a$ with $\|y-a\|\le\beta$. Since $r=v-y/\varepsilon$,

$$
 \varepsilon\|v-a/\varepsilon\|^2
 \le\varepsilon\|r\|^2+2R\beta+\beta^2/\varepsilon .
$$

After changing variables, summing over the net, and extending each Gaussian to the full space, one obtains

$$
 \left(\frac n\pi\right)^d\int_{\|z\|\le R}J e^{-n\varepsilon\|r\|^2}\,d^{2d}z
 \le |\mathcal A| e^{n(2R\beta+\beta^2/\varepsilon)}.
$$

Each shifted Gaussian has total mass one with the resulting normalization $(n\varepsilon/\pi)^d$. First take $n\to\infty$ in the upper log rate at fixed $\beta,\varepsilon,R,\tau$, then let $\beta\downarrow0$. This proves the required subexponential upper bound and accounts for the full volume factor.

### 6.3. A strict exponential gain and the parameter order

Set $P=X^n-\sum_hP_h$ and $\eta=\delta^{2/5}$. Choose $\delta$ small as in section 4 and small enough for disjoint angular neighborhoods. For $\|z\|\le R$ write $y_i=\rho_i u_i$ with arbitrary unit direction for zero blocks and $V=\prod_i(\rho_i+\gamma)$. The conditions $\varepsilon R\le\gamma$ and $k\tau R^{k-1}\le\gamma^{k+1}$ imply $|X(z)|/V\le|X(u)|+\gamma$ and the analogous estimate for $A_h$. For $B_h=X-A_h$ the additive error is at most $2\gamma$. The argument also covers zero blocks because $V\ge\gamma^k$.

If $d_h(u)\ge\eta$, then $|A_h(u)|\le e^{-\eta^2/2}$. For small $\gamma$, use $|A_h(z)|/V\le e^{-\eta^2/3}$ and $|B_h(z)|/V\le3$. The binomial entropy bound gives

$$
 \frac{|P_h(z)|}{V^n}
 \le\exp\{n[H(\delta)+\delta\log3-(1-\delta)\eta^2/3]\}
 \le e^{-n\eta^2/5}.
$$

Here $H$ denotes binary entropy with natural logarithms. For $d_h(u)<\eta$, expanding around the projections onto $h_i$ leaves in $B_h(u)$ only terms with at least three perpendicular factors. Thus $|B_h(u)|\le2^k\eta^3$ and

$$
 \frac{|X(z)^n-P_h(z)|}{V^n}
 \le 2^{-\delta n}(1+5\gamma+2^{k+1}\eta^3)^n
 \le e^{-n\delta(\log 2)/2}
$$

by weighting the omitted summands by $2^{j-\delta n}$. Both estimates can hold at once because $\delta\log(1/\delta)=o(\eta^2)$ and $\eta^3=o(\delta)$. At most one tuple is near.

The monomial obeys $|Q(\bar W)|^{1/n}\le\prod_i\|W_i\|\le V$. Also

$$
 e^{-\|y\|^2}V^2
 \le\exp\!\left(-k+2k\gamma-\sum_i(\rho_i-1)^2\right)
$$

by $\log x\le x-1$. Outside all neighborhoods, the remaining $X^n$ gains a fixed factor in the exponent if $|X(u)|<1-\kappa$ or any $\rho_i<1/2$. Otherwise $M(u)>\kappa$. Normalize each $W_i$ to $w_i^*$. Then $\sqrt{M(w^*)}\ge\sqrt{M(u)}-4\gamma$ by the Lipschitz bound on coordinate moduli and $\|w_i^*-u_i\|\le2\|W_i-y_i\|/\rho_i$. For small $\gamma$, $M(w^*)\ge\kappa/2$. Applying $\log x\le x-1$ to $\sqrt n |w_i^*(x)|$ gives $|Q(\bar W)|^{1/n}\le V e^{-M(w^*)/2}$, including zero coordinates by continuity. This supplies the strict gain even near nonflat norm maximizers.

Choose $\gamma$ after $\delta,\eta,\kappa$ so all gains dominate $2k\gamma$ and the comparison errors. The subexponential number of tuples preserves a positive gain. Since $\operatorname{Re}\langle z,W\rangle\ge\|y\|^2+\varepsilon\|r\|^2$, section 6.2 controls the integral on the ball. For $a=\|z\|>R$, use $\|W\|\le a$, $J\le1$, $|P|\le(1+|\mathcal H|)3^n a^{kn}$, $|Q|\le a^{kn}$. Keeping half the Gaussian for integration yields the bound

$$
 (1+|\mathcal H|)\left[(2/\varepsilon)^k
  \sup_{a>R}3a^{2k}e^{-\varepsilon a^2/2}\right]^n .
$$

With $R=\varepsilon^{-3/4}$ the bracket tends to zero and $\varepsilon R\to0$. Fix $\varepsilon$ small enough and finally $\tau$ small enough for the comparison on the ball. All are independent of $n$. This yields $\mathcal C(P)=O(e^{-(4+b)n})$ for some $b>0$.

## 7. Checking the hypotheses and the symmetry factor

### 7.1. Derivative nets

For fixed output label in a derivative, the summands use distinct coordinates in each of the three input blocks because each pair projection is bijective. Independently keep each nonzero input coordinate $f(x)$ with probability $\min(1,M|f(x)|^2)$ and divide retained values by their retention probabilities. Their means are unchanged and the second moments are at most $|f(x)|^2+1/M$. Use independent sampling in each input. Summands at a fixed output coordinate are independent even when some original input vectors coincide, since their samples are separate. Summing variance bounds over the output needs no independence between outputs. The terms using one, two, or three of the $1/M$ errors contribute at most

$$
 3/M+3n/M^2+n^2/M^3 .
$$

The first uses the sum of squared products of the other two input vectors over the bijective pair projection. The second uses $n$ occurrences of each remaining label. For $\alpha\ge n^{-1/2}$, $M=B' n^{2/3}\alpha^{-2/3}$ makes this at most $\alpha^2/100$ for large absolute $B'$. The expected support size and squared norm of each sample vector are at most $M$ and $1+n/M$. Markov's inequality and a union bound give a simultaneous realization with error at most $\alpha/3$, supports at most $20M$, and norms at most $R_0=\sqrt{20(1+n/M)}$. The total upper bound on failure probability is $9/100+6/20<1$.

A net of mesh $\alpha/(10R_0^2)$ inside each support ball adds at most $3\alpha/10$ by multilinearity and the norm bound. Counting supports and using Euclidean ball packing in real dimension at most $40M$ gives log size $O(M\log(2n/\alpha))$. For $\alpha<n^{-1/2}$ use a mesh in the whole unit ball of dimension $2n$, which satisfies the asserted bound as well. The operations of conjugation and phase rotation preserve the input class. This proves the derivative entropy hypothesis for every fixed radius.

### 7.2. Uniform differences and phase classification

Given unit $u_i$ with $1-|X(u)|\le\kappa$ and $M(u)\le\kappa$, put $f_i=\sqrt n u_i$ and let $V_i$ be their unit phases, arbitrary on zeros. The sum of the squared $L^2$ distances $\|f_i-V_i\|_2^2$ is at most $\kappa$ in probability normalization. The two functions $f_1(L_1)f_2(L_2)$ and $\overline{f_3(L_3)f_4(L_4)}$ on $G^2$ have norm one and inner product $X(u)$. Rotating the second makes the distance at most $\sqrt{2\kappa}$. Replacing the factors within each pair by phases costs in total at most $2\sqrt\kappa$ by pairwise independence. Thus $\prod_i V_i(L_i)$ lies within $4\sqrt\kappa$ of a scalar phase.

For a fixed slot $i$, take one multiplicative difference along each of the three other kernels. Each kills its own factor, the differences commute, and the three increments under $L_i$ may be prescribed independently by pair invertibility. Translation preserves the $L^2$ norm and each difference costs at most a factor of two for the distance of unimodular functions. Thus every third difference of $V_i$ lies within $\lambda=32\sqrt\kappa$ of one, uniformly in its three increments. This uniformity is important for turning approximate character relations into exact ones.

For any such $V$ take $f=\Delta_aV$. Orthogonality gives

$$
 \sum_\chi|\widehat f(\chi)|^4
 =\mathbb E_b|\mathbb E_x\Delta_bf(x)|^2
 =\mathbb E_{x,b,c}\Delta_b\Delta_c f(x)\ge1-\lambda^2/2 .
$$

Parseval gives a frequency $\omega(a)$ with squared coefficient at least $1-\lambda^2/2$, so $f$ is within $\lambda$ of a scalar times that character. By $\Delta_{a+b}V(x)=\Delta_a V(x+b)\Delta_bV(x)$, scalar multiples of $\omega(a+b)$ and $\omega(a)\omega(b)$ are within $3\lambda<\sqrt2$ for small $\kappa$. Distinct characters are orthogonal, so the two frequencies coincide. Hence $B(a,b)=\omega(a)(b)$ is a bicharacter. Applying $\Delta_b$ to the approximation for $\Delta_a V$ shows that $\Delta_b\Delta_aV$ is within $2\lambda$ of $B(a,b)$. Commutation implies $|B(a,b)-B(b,a)|\le4\lambda$ for every pair. For fixed $a$ their ratio is a character in $b$ within $4\lambda<\sqrt2$ of one everywhere, forcing symmetry.

Odd order gives $q_B(x)=B(x,x/2)$ with polarization $B$. Since $\Delta_a q_B(x)=q_B(a)B(a,x)$, the squared modulus of the mean of every $\Delta_a(V/q_B)$ is at least $1-\lambda^2/2$. The same fourth moment calculation then approximates $V$ within $\lambda$ by $s q_B\chi$ for some unit scalar $s$ and character $\chi$.

A product of the four normalized quadratic phases $q_{B_i}\chi_i$ pulled back to $G^2$ is within $132\sqrt\kappa$ of a unit scalar. A normalized quadratic phase with nontrivial polarization on $G$ or $G^2$ has squared mean modulus at most $1/5$. Indeed average the first differences and use that the kernel of the polarization map has index at least five. A nontrivial character has mean zero. The pulled-back product must therefore be constant for small enough $\kappa$, and it is one at the origin. Polarizing on opposite axes gives $B_3=B_4=B$, then the two same-axis identities give $B_1=B_2=B^{-2}$. The character part is $((\chi\psi)^{-1},\chi^{-1}\psi,\chi,\psi)$ by restriction to the axes. After restoring block scalars, the tuple is within $(1+64)\sqrt\kappa$ in the combined Euclidean norm, hence also in $d_h$. This yields the required angular implication for any fixed small neighborhood.

Each compatible tuple $h_i=n^{-1/2}q_{B_i}\chi_i$ has $X(h)=1$. A perpendicular replacement divided by $h_i$ has mean zero, and two such replacements have product mean zero by pair independence. Distinct normalized tuples differ in at least one slot by a nontrivial normalized phase, whose inner product bound $1/\sqrt5$ separates their small angular neighborhoods even after block phase rotations.

### 7.3. Multiplicity and transport of the local sum

On the cyclic group $B(x,y)=e_n(txy)$ for one of $n$ distinct $t$. The two character choices give $n^2$ more possibilities. Normalization at zero precludes duplicate tuples modulo block phases. The product of each character over $G$ is one by pairing $x$ with $-x$. If $P_B=\prod_x q_B(x)$, doubling permutes $G$ and $q_B(2x)=q_B(x)^4$, so $P_B=P_B^4$. Also $P_B^n=1$, hence $P_B=1$. Substitution $z_i(x)\mapsto q_{B_i}(x)\chi_i(x)z_i(x)$ preserves the coefficient, fixes $X$, and carries $A_h$ to $A_0$ with the stated inner-product convention.

The localization identity now reads $\mathcal C(X^n)=n^3\mathcal C(P_0)+O(e^{-(4+b)n})$. The elementary bound $p\ge e^{-n}$ shows that division by $n^3p^4$ preserves exponential decay. This proves the analytic claim used in section 1. Combining sections 1 and 5 completes the cyclic asymptotic.

## 8. Independent finite tests and suggested clarifications

I used two contrasting exact counts to look for a hidden arithmetic contribution at degree one. Both are supplementary checks.

* For $m\le5$, I enumerated quadruples of set partitions using restricted growth strings. I identified $x$ and $y$ coordinates within the first two partitions and set the first cell to zero by translation. Within each block of the last two partitions I imposed successive equalities of $x+y$ or $x-y$ and diagonalized the remaining integer matrix by Euclidean row and column operations. I added the rank $2m-|\pi_1|-|\pi_2|$ already imposed by the first two partitions. Each pattern contributes its cycle weight times the power of $z$ given by rank and the product of the gcd factors on the resulting nonzero diagonal. I repeated this computation with undefined-behavior checking. The coefficients through four rows matched section 5.
* Independently, for $n=5,7,11,13,17,19,25$ I fixed one cell at the origin and built the graph on cells avoiding it, joining pairs differing in every label. Counting unordered cliques of size $m-1$ by intersection of forward neighbor sets and multiplying by $n^2(m-1)!$ gave the ordered placement counts $n^{2m}H_m$ through $m=5$. All matched the partition counts. I also checked through $m=4$ at $n=35$.

The five-row test is sensitive to the freezing step. For example, take the four partitions encoded by `00112`, `01021`, `01202`, `01210` in column order. After translation the first two allow the five cells $(0,0),(0,a),(b,0),(b,c),(d,a)$. The other equalities require $b+c=0$, $b=d+a$, $-a=b-c$, and $d=a$. Thus $5a=0$, and the exact probability of this pattern is $\gcd(n,5)n^{-8}$. Treating all rational full-rank constraints as forcing zero would miss this effect.

Among $52^4=7\,311\,616$ five-row patterns I found 240 with a surviving factor of five and no other prime factor coprime to six. The resulting coefficient list in ascending powers of $z$ for $H_5(z;n)$ was

$$
 (1,-40,710,-7280,46911,-192720,484050,-652320,\,
 320448+240\gcd(n,5)).
$$

For example the ordered count at $n=25$ is $16\,433\,289\,780\,000$. Substitution gives $W_5=-1440z+40800z^2+O(z^3)$. In $C_5=W_5-10W_2W_3$ the linear term cancels, leaving $31680z^2+O(z^3)$. The modulus dependence first seen in this particular test enters $W_5$ at degree three. The proof for general $m$ rests on the uniform bounds, independently of these data.

**Editorial suggestions.** No mathematical repair appears necessary. For readers checking the delicate steps, I would explicitly identify $L/\mathbb ZS$ with the torsion subgroup in `greedy.tex`, state that conditioning in the tree argument uses only active equalities, and distinguish the formal frozen functions for $m>n$ from evaluation at the physical value $z=1/n$. In `disks.tex` a constant such as $B=32e^5$ would also avoid reusing the earlier symbol $B_0=X-A_0$. The proof gives an asymptotic error with unspecified constants and no practical threshold for $n$.
