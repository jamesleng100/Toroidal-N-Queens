# Coefficient extraction by a maximum principle

This is a guide to the `Heat` modules. The proof uses a polynomial satisfying a heat equation in a finite number of real variables. It needs only differentiation on real lines. The same polynomial solves many heat equations, which makes it possible to use a different family of directions at each comparison point.

## The finite inequality

Write $I$ for an index set of size $4n$, $n>0$. For $x,y\in\mathbb C^I$ put

$$
 E(x)=\sum_i |x_i|^2,\qquad
 [x,y]=\operatorname{Re}\sum_i x_i\overline{y_i}.
$$

Let $S$ be a finite subset of the unit ball for $E$, containing $0$. Take $\sigma,\varepsilon,b>0$ and $A,c\ge 0$. Define

$$
 \begin{aligned}
 a(t)&=\frac{n}{1+\sigma-t},\\
 Z(r)&=\sum_{s\in S}\exp(L[r,s]),\\
 B(t,y,r)&=ct+a(t)E(y)+bE(r)+A\log Z(r).
 \end{aligned}
$$

Assume

$$
 4n/\sigma + \varepsilon^{-1}\big(4b|I|+AL^2\big)<4nc.
$$

Let $P$ be **any** complex polynomial in the variables indexed by $I$. If for every $y,r$ we have

$$
 |P(y+r)|\prod_{i\in I}\left(\sqrt n\,|y_i+\varepsilon r_i|\right)
 \exp(-B(0,y,r))\le M,
$$

then

$$
 n^{-2n}\left|[\prod_i z_i]P\right|
 \le M\exp\big(c+A\log|S|\big).
$$

The left-hand side uses the coefficient of the monomial with every exponent equal to one. In Lean the comparison works for arbitrary finite $I$. The two coefficient identities in [HeatFlow.lean](ToroidalQueens/HeatFlow.lean) specialize it to the toroidal labels. The comparison theorem is [`Heat.Params.Valid.compare`](ToroidalQueens/HeatCompare.lean).

## The polynomial

Write $P(z)=\sum_m P_m z^m$ with a vector of natural exponents $m$. Treat $z$ and $w$ as independent complex vectors and put

$$
 F(t,z,w)=n^{2n}\sum_m P_m \prod_i
 \left(z_i^{m_i}w_i+\frac{t}{n}m_i z_i^{m_i-1}\right).
$$

For $m_i=0$ the second term is defined as zero. At $t=0$ this gives $n^{2n}P(z)\prod_i w_i$. At $(1,0,0)$ a coordinate contributes zero unless $m_i=1$, in which case it contributes $1/n$. Thus the scaling at the endpoint is $n^{2n}(1/n)^{4n}=n^{-2n}$. No bound on the degree or the size of the coefficients of $P$ enters the inequality.

For fixed $\varepsilon>0$ let

$$
 f(t,y,r)=F(t,y+r,\overline{y+\varepsilon r}).
$$

The quantity of interest is the modulus of $f$ times $\exp(-B)$. At $(1,0,0)$ the weight is $\exp(-c)|S|^{-A}$.

## Why the diffusion can be chosen at the maximum

At an arbitrary point, choose an orthogonal projection $U$ of complex rank at most one and write $V=1-U$. Let $u_j$ and $v_j$ be the columns of these matrices. Use the real directions

* $(u_j,0)$ and $(\mathrm i u_j,0)$ with weight $1$,
* $(0,v_j)$ and $(0,\mathrm i v_j)$ with weight $1/\varepsilon$.

Let $\mathcal D$ denote the sum of the weighted second directional derivatives with the directions held fixed. The polynomial satisfies

$$
 \mathcal D f=4n\,\partial_t f.
$$

Indeed a pair of directions related by multiplication by $\mathrm i$ cancels the pure $z,z$ and $w,w$ derivatives. The $w$ direction is conjugated, so the mixed terms add. The factor $\varepsilon$ on the residual $w$ direction cancels its weight. The identity

$$
 \sum_j (u_{j,i}\overline{u_{j,k}} + v_{j,i}\overline{v_{j,k}})=\mathbf1_{i=k}
$$

eliminates mixed derivatives across distinct coordinates. On each coordinate, $\partial_{z_i}\partial_{w_i}$ of its factor is $m_i z_i^{m_i-1}$, exactly $n$ times the time derivative. The two orders of differentiation and the two rotations give the factor $4$.

[HeatFrame.lean](ToroidalQueens/HeatFrame.lean) states the covariance conditions, [HeatKernel.lean](ToroidalQueens/HeatKernel.lean) proves the product rule with vanishing cross terms, and [HeatDirections.lean](ToroidalQueens/HeatDirections.lean) realizes the conditions using the two projections. The proofs use first and second derivatives along real lines, called jets in [HeatJets.lean](ToroidalQueens/HeatJets.lean).

## Bounding the second derivatives of the exponential weight

For the $r$ variables take the gradient of $bE(r)+A\log Z(r)$, in the real inner product used above. Explicitly, let

$$
 \rho_s=\frac{\exp(L[r,s])}{Z(r)},\qquad
 g=2br+AL\sum_{s\in S}\rho_s s.
$$

Choose $U$ to be the orthogonal projection onto the complex span of $g$, or zero when $g=0$. Every residual direction is perpendicular to $g$, including the rotated directions. Consequently the term $(D B)^2$ in

$$
 D^2\exp(B)=\exp(B)\big(D^2 B+(D B)^2\big)
$$

vanishes in every residual direction. By [HeatPartition.lean](ToroidalQueens/HeatPartition.lean), for such a direction $v$,

$$
 D_v^2\log Z=L^2\left(\sum_s \rho_s[v,s]^2-
 \left(\sum_s\rho_s[v,s]\right)^2\right).
$$

Discard the negative term and sum over $v_j,\mathrm i v_j$. For each $s$ this gives a bound of $L^2 E(s)\le L^2$ before averaging. The quadratic penalty contributes at most $4b|I|$. Thus the total residual contribution divided by $\exp(B)$ is bounded by $\varepsilon^{-1}(4b|I|+AL^2)$.

For the $y$ directions the quadratic Hessian contributes $4a(t)\sum_j E(u_j)\le 4a(t)$. The squared first derivatives contribute at most $4a(t)^2E(y)$ by orthogonality. Since $a'(t)=a(t)^2/n$, this latter term is exactly covered by the time derivative. The strict parameter inequality gives

$$
 \mathcal D\exp(B)<4n\,\partial_t\exp(B).
$$

See [HeatProjection.lean](ToroidalQueens/HeatProjection.lean) for the trace and contraction bounds, [HeatBarrier.lean](ToroidalQueens/HeatBarrier.lean) for the derivatives and [HeatTrace.lean](ToroidalQueens/HeatTrace.lean) for the final inequality. In particular the dimension enters the residual cost only through $4b|I|$.

## The maximum principle

The polynomial has at most polynomial growth in $2+E(y)+E(r)$, uniformly on $0\le t\le1$. The penalty $B$ grows at least as a positive multiple of $E(y)+E(r)$ since the zero test ensures $Z(r)\ge 1$. Hence $|f|\exp(-B)$ attains its maximum if it is positive anywhere. A closed box large enough to contain every point above a given positive value suffices. See [HeatGrowth.lean](ToroidalQueens/HeatGrowth.lean) and [HeatCompact.lean](ToroidalQueens/HeatCompact.lean).

Suppose a positive maximum $m$ occurs at $(t,y,r)$ with $t>0$. Write $f_*$ for the value there. The real function

$$
 H=\operatorname{Re}(\overline{f_*} f)-|f_*|\,m\exp(B)
$$

has a global maximum of zero at that point. Its time derivative is nonnegative, even at $t=1$ by the left derivative test. Its second derivative along every spatial line is nonpositive. With the directions just selected, the two differential equations give

$$
 0\ge \mathcal D H > 4n\,\partial_t H \ge 0,
$$

a contradiction. Only the directions at this single point are used. This explains why no derivative of a projection is needed, even where the gradient vanishes. The derivative tests and the comparison are in [HeatMax.lean](ToroidalQueens/HeatMax.lean) and [HeatPrinciple.lean](ToroidalQueens/HeatPrinciple.lean).

## Passing the pointwise saving to the coefficient

Fix a small cutoff fraction $\delta$ and set $m=\lfloor\delta n\rfloor$. Apply the finite theorem to the residual after subtracting the degree-$m$ binomial expansions about all compatible phases. The net and pointwise inputs are stated in [PointwiseNetDefs.lean](ToroidalQueens/PointwiseNetDefs.lean) and [PointwiseDefs.lean](ToroidalQueens/PointwiseDefs.lean).

Let $b_0>0$ be the pointwise saving and $\gamma>0$ its tolerance. Set $C=\min(1,b_0/5)$, $c=Cn$ and $b=\beta n$ with $16\beta=C\varepsilon$. Three estimates at $t=0$ suffice.

1. **Large radius.** Put $D=E(y)+E(r)$. For $\varepsilon\le1$ the unweighted product on the left side of the initial inequality is at most $(384D^4)^n$. This follows from $E(y+r),E(y+\varepsilon r)\le2D$ and $1+n^3\le 8^n$. Choose $T>1$ large, $R=T^3$ and $\varepsilon=T^{-4}$. Then $\varepsilon R\le\gamma$. For $D\ge R^2$ we have
   $$
   \exp(\beta D)\ge(\beta D/13)^{13}
   \ge D^4 (C/208)^{13} T^2
   \ge 384 D^4 \exp(4+4C).
   $$
   The last inequality holds by the choice of $T$. For $\sigma\le1$ the penalty is at least $\beta n D$.

2. **Large test value.** In the remaining ball the net gives a tolerance $\tau>0$ independent of the prescribed exponential rate of its cardinality. If some $[r,s]>\tau$, then $A\log Z(r)\ge AL\tau$. Choose $K>0$ large enough that
   $$
   \exp(K\tau)\ge 384(2R^2)^4\exp(4+4C).
   $$
   Require $AL=Kn$. This handles the second region.

3. **Small test values.** All four blocks of $y+\varepsilon r$ differ from those of $y$ by Euclidean distance at most $\gamma$. The net ensures that the board form and every twisted flat form change by at most $\gamma^5$ between $y$ and $y+r$. The pointwise bound therefore applies. Choose $0<\sigma\le1$ with $\sigma R^2\le C$ so that $B(0,y,r)\ge n E(y)-Cn$. This costs at most $Cn$ in the exponent.

In all three regions $M=\exp(-(4+4C)n)$ works. To meet the remaining conditions take $\ell=\varepsilon C/K$, $L=\ell n$, $A=K/\ell$ and require $|S|\le \exp(Cn/A)$. The net is available at this rate for all large admissible $n$. Then $\varepsilon^{-1}4b|I|=Cn^2$ and $\varepsilon^{-1}AL^2=Cn^2$. The strict comparison condition holds for $n>4/(\sigma C)$. The cost $c+A\log |S|$ is at most $2Cn$. This leaves the coefficient bound $\exp(-(4+2C)n)$ in [HeatLocalization.lean](ToroidalQueens/HeatLocalization.lean).

Finally $n!/n^n\ge e^{-n}$ follows by taking the $n$th term in the exponential series for $e^n$. Dividing by $e^{-3/2} n^3 (n!/n^n)^4$ therefore leaves a relative error at most $e^{3/2-2Cn}/n^3$, which tends to zero. The formal estimate [SharpReduction.lean](ToroidalQueens/SharpReduction.lean) can discard the extra factor $n^{-3}$.
