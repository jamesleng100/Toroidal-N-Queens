# Pointwise control and the finite test set

The inputs to the [coefficient comparison](Comparison.md) are [`pointwise`](ToroidalQueens/Pointwise.lean) and [`pointwise_net`](ToroidalQueens/PointwiseNet.lean). This guide explains how they fit together. Norms on vectors use counting measure unless an average is explicitly indicated.

## A uniform inverse estimate

Write $X$ for the board form and $A_v$ for the twist of the flat form indexed by $v\in(\mathbb Z/n\mathbb Z)^3$. The twists use the compatible quadratic phases in [Phases.lean](ToroidalQueens/Phases.lean). For a block $u_d$ of norm one and phase multipliers $w_{v,d}$ the overlap is

$$
 b_d(v,u)=n^{-1/2}\sum_x w_{v,d}(x)u_d(x).
$$

The precise statement of [`stability_bound`](ToroidalQueens/Stability.lean) works at any odd order. Assume each block has norm one, $|X(u)|\ge1-\kappa$, and

$$
 \sum_x (|u_d(x)|-1/\sqrt n)^2 < \kappa
 \quad\text{for every }d,
 \qquad \kappa\le10^{-6}.
$$

Then there is a single $v$ for which $|b_d(v,u)|^2\ge1-8194\kappa$ in every block.

1. Pair the row and column inputs against the two diagonal inputs by Cauchy–Schwarz. Near equality gives an approximation in mean square. On replacing the four inputs scaled by $\sqrt n$ with unit complex phases, their product on cells has mean square error at most $32\kappa$ from a constant.
2. Fix a block. Take three multiplicative differences, with the shift at each step in the kernel of a different one of the other three labels. Each desired shift in the surviving block can be realized because every pair of labels is a bijection. Each step costs a factor at most four in mean square error. Every third difference of the chosen phase is consequently within squared error $2048\kappa$ of one. This is uniform in the shifts.
3. [StabilityFourier.lean](ToroidalQueens/StabilityFourier.lean) uses normalized Parseval on an autocorrelation. Applied to each first difference it yields a scalar multiple of a character. Comparing the first differences for two shifts and their sum forces equality of the corresponding frequencies by character separation. The frequency is therefore additive in the shift. Divide by two to integrate it to a quadratic. After removing that quadratic, the Fourier argument again gives a linear phase, with total squared error at most $4096\kappa$ per block.
4. The four fitted quadratic phases have exactly compatible exponents after removing constants. To see the rigidity mechanism, a function with constant multiplicative differences and nonzero mean is constant by translation invariance. If a quadratic phase is sufficiently close to a scalar, each first difference has nonzero mean, hence is constant. The same argument applied to the original phase finishes the proof. [StabilityCompatibility.lean](ToroidalQueens/StabilityCompatibility.lean) applies this argument on the cells. [StabilitySeparation.lean](ToroidalQueens/StabilitySeparation.lean) shows that two different parameter triples cannot both satisfy $|b_d(v,u)|^2>1-\eta^2$ in every block for $0<\eta\le 1/10$.

## The weighted residual

Fix $\delta>0$ sufficiently small and $m=\lfloor\delta n\rfloor$. Write $P_v$ for the binomial expansion of $X^n$ around $A_v$, retaining powers of $X-A_v$ through $m$, and $P=X^n-\sum_v P_v$.

Write $y_d=\rho_d u_d$ with $u_d$ of norm one. Zero blocks may use arbitrary unit directions. Set $V=\prod_d(\rho_d+\gamma)$ and $D_d=\sum_x(|u_d(x)|-1/\sqrt n)^2$. If $\|W_d-y_d\|_2\le\gamma$ for every block then [PointwiseGap.lean](ToroidalQueens/PointwiseGap.lean) and [PointwiseWeighted.lean](ToroidalQueens/PointwiseWeighted.lean) use the estimate

$$
 V^n \prod_i(\sqrt n |W_i|)\exp(-n E(y))
 \le \exp\left(n\left[-4+8\gamma-
   \sum_d\big((\rho_d-1)^2+\rho_dD_d/2\big)\right]\right).
$$

Here $E$ is the total squared norm. The elementary inequality $1+x\le e^x$ and a sum of moduli in each block give the estimate, including when a coordinate vanishes.

If $u$ is near $v$ in all four blocks, the error $|X(u)-A_v(u)|$ is at most $4\eta^3$. Decompose the twisted inputs into constants and centered vectors. Pairwise bijectivity cancels the terms with one or two centered inputs. Each of the four remaining grouped terms has at least three small factors. If $u$ is far from $v$ then $|A_v(u)|\le 1-\eta^2/2$.

### Choosing one cutoff for both tails

Write $\delta=t^5$ with $0<t\le 10^{-5}$. Put $\eta=10t^2$, $\kappa=\min(10^{-6},\eta^2/10000)$ and $\gamma=\min(\delta,\kappa)/128$. Call a phase near if all four squared overlaps exceed $1-\eta^2$. The choices in [PointwiseWindow.lean](ToroidalQueens/PointwiseWindow.lean) ensure

$$
 8\eta^3\le \delta/8,\qquad
 -\delta\log\delta+6\delta\le\eta^2/2.
$$

Suppose $|X(z)-X(y)|\le\gamma^5$ and $|A_v(z)-A_v(y)|\le\gamma^5$ for all $v$. Since $V\ge\gamma^4$, each perturbation costs at most $\gamma V$. Write $x=X(z)$, $a=A_v(z)$. For a set $J$ of degrees and any real $q$ with $q(j-\delta n)\ge0$ on $J$, the triangle inequality and the binomial theorem give

$$
 \left|\sum_{j\in J}\binom nj a^{n-j}(x-a)^j\right|
 \le e^{-q\delta n}\left(|a|+e^q|x-a|\right)^n.
$$

For a far phase take $J=\{0,\ldots,m\}$ and $q=\log\delta$. We have $|a|\le (1-\eta^2/2+\gamma)V$ and $|x-a|\le4V$. For a near phase take $J=\{m+1,\ldots,n\}$ and $q=\log 2$. Now $|a|\le (1+\gamma)V$ and $|x-a|\le(4\eta^3+2\gamma)V$. In both cases the two parameter inequalities give $|a|+e^q|x-a|\le (1+q\delta-\delta/4)V$. Consequently [both tails](ToroidalQueens/PointwiseTails.lean) are bounded by $V^n e^{-\delta n/4}$.

If a near phase exists, its omitted tail accounts for $X(z)^n-P_v(z)$ and all other phases are far. Otherwise we still have to bound $X(z)^n$. Denote the sum of deficits in the radial estimate by $D$. If $D\ge32\gamma$, the bound $|X(z)|\le (1+\gamma)V$ suffices. If $D<32\gamma\le\kappa/4$, each $\rho_d>1/2$ and $D_d<\kappa$. Stability then implies $|X(u)|<1-\kappa$, so $|X(z)|\le (1-\kappa+\gamma)V$. These bounds leave a weighted saving of at least $2\gamma n$ in the exponent for each summand. Summing and absorbing the factor $1+n^3$ gives

$$
 |P(z)|\prod_i (\sqrt n |W_i|)\exp(-n E(y))
 \le \exp(-(4+\gamma)n)
$$

for every sufficiently large admissible order, with $\gamma>0$ fixed after $\delta$.

## Why few tests suffice

Let $R,\xi>0$ be fixed. The test-set statement first chooses a threshold $\tau>0$. For **every** exponential rate $\nu>0$, at sufficiently large admissible orders there is a finite set $S$ of at most $e^{\nu n}$ vectors of norm at most one, including zero, with the following property. Suppose $E(y),E(r)\le R^2$ and $[r,s]\le\tau$ for every $s\in S$, where $[r,s]=\operatorname{Re}\sum_i r_i\overline{s_i}$. Then

$$
 |X(y+r)-X(y)|\le\xi,\qquad
 |A_v(y+r)-A_v(y)|\le\xi\quad\text{for every }v.
$$

The order of the two quantifiers matters for [Comparison.md](Comparison.md). The amplitude of the penalty can depend on $\tau$ before the required rate $\nu$ is chosen.

### A finite alphabet

A matrix $M$ with $n$ columns has squared Hilbert–Schmidt norm $H_M=\sum_i\|M e_i\|^2$. For a vector $a$ in the unit ball, approximate $Ma$ by the image of an average of $m$ letters. The alphabet consists of zero and signed real or imaginary coordinate vectors of amplitude $8n/j$ for $1\le j\le n+1$.

To see why it works, for each $i$ consider the amplitude $A_i=8n/(\lfloor n|a_i|\rfloor+1)$. Give the letter matching the sign of the real component mass $|\operatorname{Re}a_i|/A_i$, and likewise for the imaginary part. The total mass is at most one because $|a_i|/A_i\le (|a_i|^2+1/n)/8$. Give zero the unused mass. The mean is $a$, and $A_i|a_i|\le8$ bounds the second moment of the image by $16H_M$. The [one-step argument](ToroidalQueens/PointwiseNetChoice.lean) uses this estimate deterministically. At each step a letter exists that increases the squared error of the unnormalized sum by at most $16H_M$. After dividing by $m$, the squared error is at most $16H_M/m$.

For $H_M\le H$ with $H>0$, append the map $\sqrt{H/n}$ times the identity. The [simultaneous estimate](ToroidalQueens/PointwiseNetStage.lean) then gives a word average $a'$ such that

$$
 E(a')\le 66n/m,\qquad E(Ma'-Ma)\le32 H/m
 \quad(1\le m\le n).
$$

### Approximating the trilinear forms

Fix one of the four directions of $X$. Its contraction with three unit-ball vectors is a vector in that direction. Holding two input vectors fixed, the contraction is a matrix in the remaining input. The squared Hilbert–Schmidt norm equals the product of the squared norms of the two fixed vectors. Indeed the matrix indices specify a cell uniquely, and the other two labels run over all ordered pairs. See [PointwiseNetDesign.lean](ToroidalQueens/PointwiseNetDesign.lean).

Replace the three inputs in succession using $H=1,B,B^2$, with $B=66n/m$. The squared approximation error is bounded by $320 B^2/m$. Choosing $k=\lfloor n^{1/4}\rfloor$ and $m=k^3$ makes this tend to zero. The number of triples of words is at most $(1+4n(n+1))^{3m}$, which has logarithm $o(n)$.

The test set takes the four rotations of the conjugate vectors, including the explicit vectors for the flat forms. Truncation to norm at most two and division by two keep the tests in the unit ball. For sufficiently accurate approximations all required unit-input contractions survive truncation. On the ball of radius $R$ an approximation of norm error $\alpha$ gives a contraction bound $(4\tau+R\alpha)(2R)^3$ by Cauchy–Schwarz and rescaling. Telescope the four blocks and choose $\tau,\alpha$ so that four times this expression is at most $\xi$.
