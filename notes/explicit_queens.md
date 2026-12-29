# An explicit bound for cyclic toroidal queens

This note uses the notation and identities in [the elementary proof](../paper/elementary.tex). All logarithms are natural. Put
$$
  S_n=\frac{T(n)}{e^{-3/2} n^3 (n!)^3/n^{2n}},\qquad u=1/n .
$$
For **every** $n\ge 10^{54}$ coprime to six, the bounds below give
$$
 \boxed{\left|S_n-1-2u+\frac{19}{6}u^2\right|\le 10^{30}u^3,\qquad
        |S_n-1-2u|\le (19/6+10^{-24})u^2.}
$$
The coefficient $-19/6$ here uses a finite enumeration on at most six rows. Run the [exact checker](../experiments/explicit_queens.py) from the repository root with `python3 experiments/explicit_queens.py` (Python 3.8 or newer, standard library only). Adding `--quick` skips the orbit enumeration and uses the tabulated totals. **Without the enumeration**, the same proof gives the hand-checkable bound
$$
 |S_n-1-2u|\le 3.22\cdot 10^9 u^2 .
$$
The threshold is a sufficient bound and may be far from optimal. The leading constant $19/6$ in the second bound cannot be decreased by any fixed positive amount for all sufficiently large admissible orders.

Two changes keep the threshold down. A Gaussian average of the support function of the derivative sets gives a contour with a small Jacobian. A sum of squared minors controls all independent sets of attacks together. We give the details because the implicit constants in the asymptotic proof alone do not imply the displayed bounds.

## 1. A contour with explicit costs

Use the paper's derivative sets $\mathcal D_i$, real inner product, $d=4n$, functions $X,A_h,B_h,P_h,P,Q$, and coefficient functional $\mathcal C$. Fix
$$
 \delta=1/3400,\quad M=\lfloor\delta n\rfloor,\quad
 \varepsilon=1/4000,\quad T=145,\quad D=24\,000\,000,\quad
 \tau=2.6\cdot10^{-11}.
$$
We will prove
$$
 |\mathcal C(P)|\le \exp(-(4+10^{-5})n). \tag{1}
$$

### The size of the derivative sets on Gaussian input

Define the convex, even, 1-Lipschitz function
$$
 h_*(r)=\max_i\sup_{g\in\mathcal D_i}|\langle r_i,g\rangle|.
$$
For a vector $G$ with independent real and imaginary parts of law $N(0,1)$ in each coordinate, set $w=\mathbb E h_*(G)$. We claim
$$
 0<w^2\le 6\sqrt{n\log n}. \tag{2}
$$

To prove this, fix one block $g=G_i$ and take its label and one other label as coordinates $x,y$. The last two labels are $s=\alpha x+\beta y,\ t=\gamma x+\lambda y$. Every coefficient and the determinant are units modulo $n$ by pairwise invertibility. Thus $x=a s+b t$ with $a,b$ units. Maximizing over the input of label $y$ reduces the squared multilinear bound to
$$
 \sum_y\left|\sum_x g(x)B(s)C(t)\right|^2,\qquad
 \|B\|,\|C\|\le1 .
$$
Expand at $x,x+j$. The term $j=0$ is at most $\max_x|g(x)|^2$. For $j\ne0$, the matrix with entries
$g(as+bt)\overline{g(as+bt+j)}$
is a convolution matrix up to permutations of its rows and columns. Its Euclidean operator norm is
$$
 \max_k\left|\sum_x g(x)\overline{g(x+j)}e_n(kx)\right|
$$
by Fourier diagonalization. The two vectors paired against the matrix have entries $B(s)\overline{B(s+\alpha j)}$ and $C(t)\overline{C(t+\gamma j)}$. The sum over $j$ of the products of their norms is at most one by Cauchy–Schwarz, since the sums of their squared norms are $\|B\|^4,\|C\|^4$. Consequently $h_*(G)^2$ is bounded by the maximum squared coordinate over the four blocks plus the maximum absolute Fourier sum over all blocks, $j\ne0,k$.

The first maximum has expectation at most $4\log(8n)$ by the exponential moment at $1/4$, which equals 2 for one squared coordinate. Each signed real or imaginary part of a Fourier sum is $g^*Ag$, where $A=(U+U^*)/2$ and $U$ is a phase times a modulated shift by $j$. Here $U$ is unitary and $\operatorname{tr}U=\operatorname{tr}U^2=0$, since $j,2j\ne0$. Thus $\|A\|_{\rm op}\le1$, $\operatorname{tr}A=0$, $\operatorname{tr}A^2=n/2$. Diagonalize and use $-\log(1-x)\le x+x^2$ for $|x|\le1/2$. With $\theta=\sqrt{\log n/n}<1/4$,
$$
 \log\mathbb E e^{\theta g^*Ag}
   =-\sum_{\ell}\log(1-2\theta\lambda_\ell(A))\le 2n\theta^2 .
$$
There are at most $16n^2$ signed parts. Bound the exponential of the maximum by the sum of exponentials and use Jensen's inequality. This proves
$$
 w^2\le\mathbb E h_*(G)^2\le 4\log(8n)+
   \sqrt2\,\frac{\log(16n^2)+2n\theta^2}{\theta}
 \le 6\sqrt{n\log n}.
$$
Indeed $120<\log(10^{54})<125$, $\log n/n$ decreases here, and $\sqrt2(4+3/120)<5.8$. Positivity follows from any one nonzero derivative.

### Smoothing and the Jacobian

Let $\sigma=\tau/w$, $\Psi(r)=\mathbb E h_*(r+\sigma G)$, $y=D\nabla_{\mathbb R}\Psi(r)$, $H=\partial y/\partial r$ in real coordinates, and $s=(r,y)_{\mathbb R}$. The convolution is smooth, convex and even, so $s\ge0$, $H\ge0$, $\|y\|\le D$. By convexity and $\Psi(0)=\tau$,
$$
 h_*(r)\le\Psi(r)\le\tau+s/D .
$$
Differentiating the Gaussian density gives $\sigma\Delta\Psi=\partial_\sigma\Psi$. The difference quotient in $\sigma$ is bounded by $w$ by subadditivity of $h_*$. Hence
$$
 \operatorname{tr}H\le D w^2/\tau.
$$
These uniform bounds justify the same homotopy and Stokes argument as in the paper, with $z=r+y$ and $W=\varepsilon r+y$. In the paper's Jacobian calculation one can take the trace exactly. The real symmetric matrix $H$ contributes half its trace to each diagonal block of $UHU^*$, as is seen by multiplying out the displayed unitary $U$. Thus
$$
 0<J\le\varepsilon^d\exp\left(\frac{1+\varepsilon}{2\varepsilon}\operatorname{tr}H\right)
 \le\varepsilon^d e^{0.000125 n}.
 \tag{3}
$$
For the last inequality the exponent divided by $n$ is at most
$(1+\varepsilon)D\cdot6\sqrt{125/10^{54}}/(2\varepsilon\tau)<0.000125$.

## 2. Quantitative rigidity

We use a weaker conclusion than closeness to the final small neighborhood. For a tuple of unit vectors $v_i$, write $m(v)=\sqrt{M(v)}$ for the paper's distance of their absolute values from flatness. The scalar $M$ without an argument is the truncation index. With $k=1/1400$, we claim
$$
 |X(v)|\ge1-k,\qquad m(v)\le1/12
    \quad\Longrightarrow\quad d_h(v)\le7/12\text{ for some }h\in\mathcal H. \tag{4}
$$

Let $V_i$ be the phases of the $v_i$, and $F=\prod_i V_i(L_i)$. As in the paper, the two products of normalized inputs in the complementary pairs are within $\sqrt{2k}$ in probability $L^2$ after conjugation and a phase. In replacing one pair by its phases, the squared cost is $2-2a_i a_j\le(2-2a_i)+(2-2a_j)$, where $a_i=\mathbb E_x\sqrt n|v_i(x)|$. This uses pair independence. Therefore
$$
 \|F-\xi\|_2\le q:=\sqrt{2k}+\sqrt2/12<4/25
$$
for a unit scalar $\xi$.

For any function $f$ and an independent uniform shift along a subgroup, $\mathbb E_{x,b}\Delta_b f(x)\ge|\mathbb E f|^2$ by averaging the squared coset means. Iterate this inequality and Jensen's inequality for successive independent shifts along arbitrary subgroups. The average after $j$ differences is at least $|\mathbb E f|^{2^j}$.

Fix one slot, writing $V=V_i$. Take differences along the other three kernels as in the paper. Keep the first increment $a$ of the chosen label fixed and average the other two uniformly. After the first difference the function on cells is within $2q$ of 1 in $L^2$. The other two differences give
$$
 \sum_\ell |\widehat{\Delta_a V}(\ell)|^4\ge(1-2q^2)^4 .
$$
The identity on the left follows from the fourth moment in the elementary proof, since the last two increments in the chosen label are independent uniform. If $p$ is the largest squared Fourier modulus, the fourth moment is at most both $p$ and $p^2+(1-p)^2$. The lower bound exceeds $p_0^2+(1-p_0)^2$ for $p_0=(17/18)^2$, so $p>p_0$. Thus $\Delta_a V$ is within $1/3$ of a phase times a character of frequency $\omega(a)$. Since $3/3<\sqrt2$, orthogonality and the derivative identity in the paper imply $\omega(a)=2Q_i a$.

Now average all three increments. The average of the same fourth moments is at least $(1-q^2/2)^8$. For $V'=V e_n(-Q_i x^2)$, the maximum squared Fourier modulus just found is $|\mathbb E_x\Delta_a V'(x)|^2$, so
$$
 \sum_\ell|\widehat{V'}(\ell)|^4\ge(1-q^2/2)^8 .
$$
This time take $p_0=(31/32)^2$, obtaining distance at most $1/4$ from each phase to a scalar times its quadratic character. Choose the phase multipliers so the correlation with each corresponding phase is real and nonnegative. The product of the four quadratic characters is within $q+2\sqrt2/4<1$ of a constant phase by the same pair bound. Any nonconstant such product has distance at least $\sqrt{2-2/\sqrt5}>1$ by the mean estimate in the paper. As the characters take value one at zero, their product is identically one and the tuple has the required parameters. Projection distance is bounded by distance to the chosen scalar multiples, giving $d_h(v)\le1/12+2/4$, as claimed.

## 3. Uniform estimates in the integral

Put $t=\|r\|$, $Y=\|y\|$, $G_t=\max(1,t/T)^4$, $Z=\exp(Y^2/2-2)$. Write $y_i=\rho_i v_i$ with unit $v_i$, chosen arbitrarily at zero. Define
$$
 H_0=\prod_i\rho_i/Z,\qquad
 H_Y=(Y/2)^4/Z,\qquad
 K_Y=(Y+T)^4/(8TZ).
$$
Then
$$
 H_0\le H_Y\le1,\qquad
 H_0\le\exp\left(-\tfrac12\sum_i(\rho_i-1)^2\right)
$$
by the arithmetic–geometric mean bound and $\log x\le x-1$.

For $R=X,A_h$, write $R_*=e^{-s}|R(z)|/(Z G_t)$, and likewise for $B_h$. Each block derivative of $A_h$ uses $h_i\in\mathcal D_i$. Along $y+ar$, the sum of the products of the other three block norms is at most $\|y+ar\|^3/2$, by the elementary symmetric mean inequality. Thus
$$
 \frac{|R(z)-R(y)|}{ZG_t}
 \le\frac{h_*(r)}{2ZG_t}\int_0^1(Y+at)^3\,da
 \le K_Y(\tau+s/D).
 \tag{5}
$$
Indeed $Y+at\le\max(1,t/T)(Y+aT)$. The corresponding estimate for $B_h$ costs twice as much. In particular
$$
 R_*\le e^{-s}\big[H_0|R(v)|+K_Y(\tau+s/D)\big].
$$
For $A_h$ when $s\le10$, replace $K_Y$ in (5) by 100. The vector of the four projected increments $\langle r_i,h_i\rangle$ has norm at most $2(\tau+10/D)<1$, so the integral is bounded using $(Y+1)^3/(2Z)\le100$. The latter function has its maximum where $Y(Y+1)=3$, between 1 and 1.4.

We record all numerical bounds used to combine the errors. The table rounds upwards.

| Range of $Y$ | $H_Y$ | $K_Y$ |
|---|---:|---:|
| $[0,0.8]$ | 0.14 | 2,830,000 |
| $[0.8,1.2]$ | 0.47 | 2,100,000 |
| $[1.2,1.5]$ | 0.76 | 1,420,000 |
| $[1.5,1.95]$ | 0.998 | 960,000 |
| $[1.95,\infty)$ | 1 | 450,000 |

Here $H_Y$ increases to 1 at 2 and then decreases. The logarithmic derivative of $K_Y$ is $4/(T+Y)-Y$, and $K_Y\le e^2T^3\exp(8/T^2)/8$ by completing the square. The remaining entries follow by substitution at the endpoints.

Let $d'=d_h(v)$. The projection expansion in the paper gives
$$
 a=|A_h(v)|\le(1-d'^2/4)^2,\qquad
 b=|B_h(v)|\le d'^3/2+d'^4/16 .
 \tag{6}
$$
The first bound is the arithmetic–geometric mean on four squared projections. For the second use vanishing of the terms with one or two perpendicular vectors, followed by the elementary symmetric mean bounds on their norms. Also $a\le e^{-d'^2/2}, b\le2$. We use these bounds in three ranges.

* **If $d'<1/24$**, then $a+20b\le1$, since $10d'+21d'^2/16<1/2$. When $s\le10$, (5) gives
  $$
   (A_h)_*+20(B_h)_*\le e^{-s}(H_Y+c_Y\tau+c_Y s/D),\qquad c_Y=20K_Y+2100.
  $$
  For each of the first four rows of the table, $x=H_Y+c_Y\tau\le1$ and $c_Y/D\le e-(e-1)x$, by substituting the upper endpoints in the table. Therefore the right side is at most 1, using $e^s\ge x(1+s)+(1-x)e s$. In the last row $c_Y/D<1$ and $c_Y\tau<0.000235$, giving an upper bound of $1+0.000235$. For $s>10$ the crude estimate $e^{-s}(1+41\cdot 2830000(\tau+s/D))<0.01$ suffices. Weight omitted terms by $20^{j-\delta n}\ge1$. Since $\log20>2.99$,
  $$
   \left(\frac{e^{-s}}{ZG_t}\right)^n|X(z)^n-P_h(z)|
       \le e^{-0.00064 n}.
  $$
  The neighborhoods are disjoint by the paper's separation bound, since $2\sqrt2/24<1$.

* **If $1/24\le d'\le7/12$**, then $a+b\le1-0.00075$. Indeed the loss in (6) is at least $d'^2(1/2-d'/2-d'^2/8)$. On $[1/24,1/8]$ use $d'^2\ge1/576$ and the parenthesis at $1/8$, and on $[1/8,7/12]$ use $d'^2\ge1/64$ and the parenthesis at $7/12$. For $s\le10$, (5) now gives
  $$
    (A_h)_*+(B_h)_*\le
      e^{-s}[(1-0.00075)H_Y+(K_Y+200)(\tau+s/D)]
      \le 1-0.00064.
  $$
  In the first four table rows the constant term in brackets is at most $0.998+2830200\tau$, and in the last at most $1-0.00075+450200\tau$. The coefficient of $s$ is below 0.12. For $s>10$ the crude estimate from the first range applies with $a+b\le1$ and factor 3 in place of 41. This bounds the full absolute binomial sum, including the retained terms.

* **If $d'\ge1/4$**, then $(A_h)_*\le0.97$, $(B_h)_*\le3$ by (5), since $e^{-1/32}+2830000\tau<0.97$, $2+2\cdot2830000\tau<3$ and the respective slopes in $s$ are smaller than 0.97 and 3. The normalized retained sum is at most
  $$
    \exp(n[\delta\log(e/\delta)+\delta\log3+(1-\delta)\log0.97])\le e^{-0.02 n}
  $$
  by the binomial entropy bound. One can use $\log(3e/\delta)<11$, $\log0.97\le-0.03$.

For the other polynomial in the pairing, normalize $W_i$ to unit vectors $w_i^*$, ignoring any zero block since then $Q=0$. The geometric mean estimate in the paper and $\log x\le(x^2-1)/2$ give
$$
 |Q(\bar W)|^{1/n}
 \le \exp\left(Y^2/2-2+\varepsilon s+\varepsilon^2 t^2/2-m(w^*)^2/2\right).
 \tag{7}
$$

When no $d_h(v)<1/24$ occurs and $t\le T$, we need in addition
$$
 X_* e^{-m(w^*)^2/2}\le e^{-0.00064}. \tag{8}
$$
If $Y<1.95$, use $H_0\le0.998$ and (5). Otherwise the additive constant in (5) is at most $450000\tau<0.000012$, with slope below 0.12. If $\rho_i<0.95$ for some $i$, use $H_0\le e^{-0.00125}$. If $|X(v)|<1-k$, use this directly. If $m(w^*)^2>2k$, use $(1+0.000012)e^{-k}\le e^{-0.00064}$. In the remaining case all $\|W_i\|\ge0.95-\varepsilon T$, so
$$
 \|W_i-y_i\|^2=(\|W_i\|-\rho_i)^2+\rho_i\|W_i\|\|w_i^*-v_i\|^2,\qquad
 m(v)\le\sqrt{2k}+1.1\varepsilon T<1/12 .
$$
Now (4) gives some $1/24\le d_h(v)\le7/12$. The middle range above bounds $X_*$ by $(A_h)_*+(B_h)_*$, proving (8). For unrestricted $t$, the table and (5) always give $X_*\le1+0.000012$.

### Integration

Use $\operatorname{Re}\langle z,W\rangle=Y^2+(1+\varepsilon)s+\varepsilon t^2$. Inserting (7) and the preceding bounds cancels all $Y^2$ and $s$ terms. The remaining common factors are $(1+n^3)e^{-4n}$, the Jacobian cost $e^{0.000125 n}$, and the normalized Gaussian density $(n\varepsilon/\pi)^d e^{-n\varepsilon t^2}$.

On $t\le T$ the gain is $e^{-0.00064n}$, with Gaussian integral of $e^{n\varepsilon^2 t^2/2}$ at most $(1-\varepsilon/2)^{-4n}\le e^{0.000501 n}$. On $t>T$ use the bound $e^{0.000012n}$ and $G_t^n\le e^{2n(t^2/T^2-1)}$. The remaining Gaussian integral costs at most
$$
 [e^{-2}(1-\varepsilon/2-2/(\varepsilon T^2))^{-4}]^n\le e^{-0.05n}.
$$
Thus (1) follows from $2(1+n^3)\le e^{0.000004 n}$. By the symmetry and coefficient identities of the elementary paper and $p\ge e^{-n}$,
$$
 \left|e^{-3/2}S_n-\sum_{m=0}^M U_m^3 W_m/m!\right|
 \le e^{-10^{-5}n}\le u^3. \tag{9}
$$
The two last elementary comparisons follow immediately from $\log n/n\le125/10^{54}$.

## 4. Summing the determinants of independent attacks

Use $C_m,W_m,U_m$ from the signed collision argument. Apply the connected rank lemma, cancellation at fixed labels and the offset representation exactly as in the elementary proof. Set $q=\lceil3m/2-1\rceil$, $N=2m(m-1)$. For a rank-$j$ independent set of $j$ attacks, its comparison matrix $A_S$ has a nonzero $j$-column minor. The paper bounds its probability with offsets fixed by the absolute determinant of that minor times $n^{-j}$. We may bound the absolute determinant by $\sqrt{\det(A_S A_S^{\mathsf T})}$ by Cauchy–Binet.

For the matrix $A$ of all attacks,
$$
 A^{\mathsf T} A=3(mI_m-\mathbf 1\mathbf 1^{\mathsf T})\otimes I_2 ,
$$
because the four direction vectors have sum of outer products $3I_2$. Thus the sum of $\det(A_S A_S^{\mathsf T})$ over all $j$-subsets is $\binom{2m-2}{j}(3m)^j$, the coefficient of $t^j$ in $\det(I+t A^{\mathsf T}A)$. Cauchy–Schwarz and the total variation factor $2^m$ give
$$
 \frac{|C_m|}{m!}\le\frac{(2n)^m}{m!}\sum_{j=q}^{2m-2} a_j,
 \qquad
 a_j= n^{-j}\sqrt{\binom Nj\binom{2m-2}j(3m)^j}. \tag{10}
$$
For $2\le m\le M$ the successive ratios are at most
$\sqrt{2m^2\cdot 2m\cdot 3m}/((q+1)n)\le4m/n<1/2$. Since $q\ge3(m-1)/2$,
$$
 \binom Nq\le(4em/3)^q,\qquad
 \binom{2m-2}q\le(16/(3\sqrt3))^{m-1}.
$$
For the second bound use binomial entropy at proportion $3/4$, where entropy is decreasing. Using $m!\ge(m/e)^m$, $q\le3m/2$, we obtain
$$
 \frac{|C_m|}{m!}\le2(57.2)^m(m/n)^{\lceil m/2-1\rceil},
 \qquad
 2e\sqrt{16/(3\sqrt3)}(4e)^{3/4}<57.2 . \tag{11}
$$

## 5. Small connected coefficients and a bound without enumeration

For a fixed number of rows, view the integrals as polynomials in $u$ whose coefficients can depend periodically on $n$. To see this, expand the indicator for $H_j$ in the four colors using partitions of the $j$ rows. A partition $\pi$ imposes equality within each block and has weight
$$
 \mu(\pi)=\prod_{B\in\pi}(-1)^{|B|-1}(|B|-1)!.
$$
Indeed these are the signed counts of permutations with those cycle blocks. On an input with repetitions the sum is zero by summing signs in any equality class of size at least two. The absolute weights sum to $j!$.

The probability for a tuple of four partitions is $u^r\prod_{i=1}^r\gcd(n,d_i)$, with $d_i\ne0$ diagonal entries after integer unimodular row and column operations on the comparison matrix of rank $r$. This follows by counting the solutions of the diagonal equations. The product of the absolute entries is the gcd of the nonzero rank minors, since their generated ideal is unchanged by the operations. It is at most $2^r\le4^j$ by the row norms. All coefficients are therefore periodic. For any given $n$ one can keep them fixed along an unbounded progression of admissible orders by adding multiples of six times the product of all the nonzero diagonal entries in absolute value.

Let $\|\cdot\|_1$ in this paragraph denote the sum of absolute coefficients in the variable $u$, allowing Laurent polynomials. The partition formula and the elementary paper's formula for $W_m$ imply
$$
 \|H_j\|_1\le(j!)^4 4^j,\qquad
 \|W_m\|_1\le\sum_{j=0}^m\binom mj(j!)^4 4^j(m!/j!)^4=(m!)^4 5^m .
$$
Inverting the exponential formula gives
$C_m=\sum_\pi(-1)^{|\pi|-1}(|\pi|-1)!\prod_{B\in\pi}W_{|B|}$.
There are at most $m^m$ partitions and $\prod_{B\in\pi}|B|!\le m!$. Consequently
$$
 \|C_m\|_1/m!\le m^m(m!)^4 5^m<10^{21}\qquad (2\le m\le6).
 \tag{12}
$$
By applying (10) along the fixed progression, all powers below $u^{q-m}$ in $C_m$ vanish. This argument also rules out negative powers.

Using $H_2,H_3,H_4$ from the paper gives, with $[\cdot]_{\le2}$ denoting truncation in $u$,
$$
 \begin{aligned}
 [C_2]_{\le2}&=-3+4u-u^2,\\
 [C_3]_{\le2}&=48u-240u^2,\\
 [C_4]_{\le2}&=-408u+2334u^2,\\
 [C_5/5!]_{\le2}&=b_5u^2,\qquad [C_6/6!]_{\le2}=b_6u^2 .
 \end{aligned}
$$
Taking the leading term of (10) on the progression gives, for $m=5,6$,
$$
 |b_m|\le\frac{2^m}{m!}\sqrt{\binom{2m(m-1)}q\binom{2m-2}q(3m)^q},
 \qquad |b_5|<43\,000\,000,\quad |b_6|<3\,170\,000\,000 . \tag{13}
$$
These inequalities suffice for the bound without enumeration.

## 6. Optional finite calculation of the two remaining coefficients

We give the enumeration here to specify and check the stronger bound independently of interpolation. The checker evaluates the four-partition formula of Section 5 for all ranks on five rows and only rank 8 on six rows. The latter is enough since only $[u^8]H_6$ enters $[u^2]W_6$.

The following reductions describe the entire loop.

1. Represent each partition by numbering blocks in order of first appearance. Sort the four partitions by decreasing rank (number of rows minus number of blocks), breaking ties by the lexicographic order of the sorted block sizes. Call the list of block sizes a shape. For a fixed sorted list of shapes, enumerate ordered tuples up to simultaneous permutations of the rows. At each slot use one representative from each orbit under the stabilizer of the already chosen slots. Multiply by $m!$ divided by the final stabilizer size. If the first two ranks are $r_1,r_2$, the total rank is at least $r_1+r_2$, since those labels are coordinates. It is at most the sum of the four ranks. These two tests discard branches that cannot hit a requested rank.
2. Sum over the 24 assignments of colors to the ordered slots, dividing by $\prod_\lambda m_\lambda!$ where $m_\lambda$ is the multiplicity of shape $\lambda$. This division counts each labeled tuple once even if partitions coincide. Take the first two colors as new coordinates $p,q$. Rescaling by units, the last two can be taken as $p+a q,p+b q$ with
   $$
    (a,b)=(1,-1),\ (1,2),\ (2,1)
   $$
   each eight times. For example, if the first two colors are $x,y$, the remaining slopes are opposite. If they are $x,x+y$, the slopes are $-1,-1/2$, which rescale to $2,1$. In general the ratio of the slopes follows by taking the two-by-two determinants of the four directions. The checker verifies all 24 ratios.
3. Identify the first two labels on the blocks of their respective partitions, contributing $u^{r_1+r_2}$. By independent translations fix each label's first block to zero. In each block of the last two colors, equate the label at every other row to that at the first row. Diagonalize this integer matrix by Euclidean operations. One may discard factors of two and three in each nonzero diagonal entry since they are units. Accumulate the signed partition weights times the multiplicities above, grouped by rank and the remaining factors.

The two loops visit 8,722 and 275,199 ordered orbits after the rank tests. For every retained list of shapes the checker also verifies that the sum of the orbit sizes equals the product of the four numbers of available partitions. With $g=\gcd(n,5)$, the resulting sums are
$$
 \begin{aligned}
 H_5={}&1-40u+710u^2-7280u^3+46911u^4-192720u^5+484050u^6\\
       &\hspace{1em}-652320u^7+(320448+240g)u^8,\\
 [u^8]H_6={}&102636798+1440g .
 \end{aligned}
$$
The term with $g$ cancels in $[u^2]W_6$. Substituting into the elementary paper's signed sum and subtracting disconnected terms yields
$$
 \begin{aligned}
 [u^2]W_5&=40800,& [u^2]C_5&=31680,\\
 [u^2]W_6&=-378795,&[u^2]C_6&=-269760,\\
 b_5&=264,& b_6&=-1124/3 .
 \end{aligned}
$$
For clarity the subtractions are $W_5=C_5+10C_3C_2$ and $W_6=C_6+15C_4C_2+10C_3^2+15C_2^3$. This completes the finite calculation.

## 7. Explicit summation error

Give power series in $t$ the norm $\|f\|=\sum_{m\ge0}r^m|[t^m]f|$ with $r=1.01$. The norm is submultiplicative. Since $57.2r\sqrt\delta<0.995$, (11) gives
$$
 \sum_{a=7}^M r^a |C_a|/a!
 \le 2u^3\delta^{-4}\sum_{a\ge7}a^3(57.2r\sqrt\delta)^a
 \le 12u^3\delta^{-4}(0.005)^{-4}.
$$
Here we extracted $(a/n)^3$, bounded the remaining power by $\delta^{a/2-4}$, and used $\sum a^3x^a\le6/(1-x)^4$. Define
$$
 \begin{aligned}
 g_0(t)&=e^{-3t^2/2},\\
 A(t)&=2t^2+8t^3-17t^4,\\
 B(t)&=-t^2/2-40t^3+(389/4)t^4+b_5t^5+b_6t^6 .
 \end{aligned}
$$
Combining the tail with (12) gives
$$
 \sum_{a=2}^M C_a t^a/a! = -3t^2/2+K,\qquad
 \|K-uA-u^2B\|\le10^{25}u^3 ,
$$
since $12\cdot3400^4\cdot200^4+5r^6\cdot10^{21}<10^{25}$. Using only (13),
$$
 \|g_0\|<5,\quad\|A\|<30,\quad\|B\|<4\cdot10^9,\quad\|K\|\le31u .
$$
For $F_M=g_0 e^K$ put $F_0^*=g_0,\ F_1^*=g_0 A,\ F_2^*=g_0(B+A^2/2)$. Then
$$
 \left\|F_M-\sum_{j=0}^2u^j F_j^*\right\|\le10^{26}u^3,
 \qquad \sum_{j=0}^2\|F_j^*\|\le4\cdot10^{10}.
$$
Indeed the first norm divided by 5 is at most
$10^{25}u^3+\tfrac12(5\cdot10^9 u^2)(61u)+2(31u)^3/6$
by the exponential series.

For $m\le M$, set $L(x)=-3\sum_{i<m}\log(1-ix)$, so $U_m^3=e^{L(u)}$. On $[0,u]$,
$$
 0\le L\le\frac{3m^2}{2n(1-\delta)}\le m/2000,\qquad
 L'\le2m^2,\quad L''\le4m^3,\quad L'''\le7m^4.
$$
These follow by bounding $1-ix\ge1-\delta$ termwise. With $(m)_j$ denoting falling factorials, the coefficients through degree two of $e^{L(x)}$ are
$$
 D_0(m)=1,\qquad D_1(m)=\tfrac32(m)_2,\qquad
 D_2(m)=\tfrac98(m)_4+5(m)_3+3(m)_2 .
$$
In particular $D_2=9(m)_2^2/8+m(m-1)(2m-1)/4$.

For $0\le j\le2$, replace $U_m^3$ by $\sum_{\ell=0}^{2-j}u^\ell D_\ell(m)$. The error is bounded by
$$
 10^{17}r^m u^{3-j} \tag{14}
$$
even if one sets the original weight to zero for $m>M$. For $1\le m\le M$, the Taylor remainder is at most $8m^6 e^{m/2000} u^{3-j}$ by the derivative bounds. Use $\log r\ge1/101$ and $8\cdot6!\cdot125^6<10^{17}$. The case $m=0$ is exact. For $m>M$, multiply each term by the upper bound $(3400m u)^{3-j-\ell}\ge1$. Since $D_\ell(m)\le3m^{2\ell}$, the sum is at most $10^{12}m^5 u^{3-j}$, and $r^m\ge m^6/(6!\cdot110^6)>10^{12}m^5$ for $m>10^{50}$.

The elementary exponential formula gives $[t^m]F_M=W_m/m!$ through $M$. Since $U_m^3\le r^m$ there, the norm error for $F_M$ costs at most $10^{26}u^3$ in (9), and (14) costs at most $4\cdot10^{27}u^3$. Acting on a series, a weight $(m)_j$ evaluates its $j$-th derivative at 1. After dividing by $g_0(1)$, the constant and linear terms are $1$ and $(-7+9)u$. For the quadratic term the three contributions from $D_0 F_2^*,D_1 F_1^*,D_2 F_0^*$ are
$$
 325/4+b_5+b_6,\quad 69,\quad -171/4.
$$
For example $g_0^{(i)}(1)/g_0(1)$ for $i=0,\ldots,4$ are $1,-3,6,0,-54$, and $A(1),A'(1),A''(1)$ are $-7,-40,-152$. Including (9) and $e^{3/2}<5$ yields
$$
 \left|S_n-1-2u-(215/2+b_5+b_6)u^2\right|\le10^{30}u^3 .
$$
Now (13) gives the stated hand-checkable estimate, and Section 6 gives the sharper result since $215/2+264-1124/3=-19/6$.
