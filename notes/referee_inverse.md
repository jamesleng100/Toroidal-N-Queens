# Referee check of the polynomial correlation theorem

I found no counterexample to either statement in `paper/inverse.tex`. The fixed-cutoff estimate from `paper/cube.tex` supplies the uniform error needed for the theorem. I checked how that estimate enters the proof, the collision and support bounds behind it, both subgroup-counting arguments, and the leading prime coefficient. I suggest two short additions to the text.

* In the proof of `prop:primephase`, explicitly rule out \(d(\pi)>r/2\) for a partition in \(\mathcal P_q\). The bound on the sum over a subgroup gives
  \[
  1\ge\left|\sum_{\xi\in U_\pi}\widehat f_q([\xi])\right|
  =n^{d(\pi)}|b|=n^{d(\pi)-r/2}.
  \]
  This bridges the difference between the stated cutoff on \(|A|\) and the proof's cutoff on \(d(\pi)\).
* The diagonal-square example proves sharpness of the exponent. To exhibit rank \(\lfloor2a\rfloor\) **at the exact threshold** on every large prime, allow a linear twist on those coordinates. A one-line second moment gives this, as detailed below. For untwisted rank two on primes \(p\equiv1\bmod8\) the modulus is \(1/(p+\sqrt p)<1/p\).

## Normalization and the two estimates

Write \(j=\lfloor s/2\rfloor+1\). The fixed-\(s\) cube estimate gives absolute error \(O_s(n^{(5-2j)/8})\) against every quadratic phase by taking an eighth root. The proof needs only the upper bound. In the mixed formula each of the eight supports has size \(>s\). The reverse-order inequality gives cost at least \(2j\) because each size plus twice its parity is at least \(2j\). It also gives cost at least \(m/2\) at union size \(m\). Summing the sparse bounds thus costs \(O_s(n^{-2j})\) before multiplication by \(n^5\). The precise enumeration of the equality cases and the value of \(K_j\) are unnecessary here. The uniform error is taken once before expanding any modulations.

Since \(|G^n|/|V_0|=n\), the factor \(n\) remaining in \(D_0\) after expanding the square constraint cancels on conditioning on \(V_0\). The minus sign in \(f_q\) is a reindexing. Pairing \(V_0\) with the quotient is perfect even though \(\mathbf1\in V_0\). The vectors \(e_i-e_n\) form a free basis and test the coordinate differences of a class. For \(N=M-qI\), squaring the absolute Fourier coefficient gives
\[
 |V_0|^{-1}\sum_{h\in\ker B_q} e_n((\ell-\xi)\cdot h).
\]
The quadratic term is zero there, since \(Nh\) is constant and \(h\) has sum zero. Symmetry gives \(L_q\subseteq(\ker B_q)^\perp\), and the two groups have the same order.

The full-space marginal has Fourier coefficient \(U_{|A|}\sum_{\pi:\xi\in U_\pi}w_\pi n^{-d(\pi)}\) at a frequency supported on \(A\). Centering leaves exactly support \(A\), eliminating singleton blocks. Restriction to \(V_0\) takes these frequencies to classes injectively for each \(A\) because a coordinate outside \(A\) fixes the additive constant. Negation preserves the partition coefficient. Every nonempty affine intersection has size \(|[U_\pi]\cap L_q|\) before imposing full support. For the second bound each forced-zero condition cuts out a subgroup, and for any such subgroup \(W\) one has
\[
 \sum_{\omega\in W}\widehat f_q(\omega)
 =\mathbb E_{x\in W^\perp} f_q(x).
\]
Inclusion-exclusion costs at most \(2^{|A|}\). Neither estimate requires a field.

## Uniqueness and support count

For \(q\ne q'\) let \(t=n/\gcd(n,q-q')\). The image of multiplication by \(q-q'\) on \(V_0\) consists of vectors of sum zero in the subgroup of order \(t\), and has order \(t^{n-1}\). Its constant vectors form a subgroup of order \(t\). Thus \(|\operatorname{im}(B_q-B_{q'})|=t^{n-2}\), which suffices for uniqueness since \(t\ge5\). The discarded modulations cost \(O_s(n^{1+s-K/2})\).

For the sparse union, at each step compare a new coordinate with a coordinate outside all supports chosen so far, including the new one. These differences define homomorphisms on the quotient. The previous generators vanish under this test, and the new generator has order at least five in the image of the test. There is room for the outside coordinate throughout the proposed \(O_D(\log n)\) steps. For large partitions, normalize once at a coordinate outside the resulting union. Every coordinate projection of \(U_\pi\) within its support has fibers of size \(n^{d(\pi)-1}\). The intersection of size at least \(n^{d(\pi)-1/2}\) therefore takes at least \(\sqrt n\) values at each such coordinate. The same growth argument now takes at most \(2K\) steps. The empty partition qualifies separately. This yields the claimed constant upper bound, and the complementary \(n^{-1/2}\) saving absorbs the polylogarithmic count. Finally \(\lfloor a\rfloor+1>a\) suffices to discard the high-\(d\) terms even for integral \(a\).

## Prime formula and a possible refinement

Write \(p=n\) here. For \(b\ne0\), the affine support is \(L_q\). On this space choose \(y\) linearly with \(2B_q y=[\xi]\). Substituting \(x=z+y\) gives the ratio
\[
 \widehat f_q([\xi])/b=e_p\big(\ell\cdot y-y^{\mathsf T}Ny\big).
\]
It equals one at the origin. Its average on \(U_\pi\) is either one, zero or of modulus \(p^{-k/2}\), where \(k>0\) is the rank of the restricted quadratic part. The loss from removing frequencies with a zero coordinate is at most \(|A|/p\) in the normalized average. The large-\(d\) exclusion in the first bullet shows that the constant restrictions have \(|A|\le2d(\pi)\le r\). Over the field the sparse union has size at most \(s(1+r)\). Every coordinate of every constant restriction lies in it by surjectivity. This proves the claimed boundedness and leading coefficient.

If \(b=0\), every affine intersection is empty or has at most \(p^{d(\pi)-1}\) points. Applying this estimate at **all** \(d(\pi)\) gives the stronger \(O_r(p^{-r/2-1})\). In particular, a test meeting the theorem's threshold with maximal prime rank \(r=\lfloor2a\rfloor\) must have \([\ell]\in L_q\) and nonvanishing integer coefficient \(\sum_{\mathcal P_q}w_\pi\).

A second term can also be read off. When \(b\ne0\), let \(R_\pi\) denote the displayed ratio's exponent restricted to \(U_\pi\) whenever \([U_\pi]\subseteq L_q\). Put \(c_\pi=\mathbb E_{\xi\in U_\pi}e_p(R_\pi(\xi))\). Then
\[
 \mathbb E_S e_p(Q)
 =b\left(\sum_{\pi\in\mathcal P_q}w_\pi+
 \sum_{\substack{\pi\text{ without singletons},\ |A|\le r+1\\
 {[U_\pi]}\subseteq L_q,\ \operatorname{rank}(R_{\pi,\mathrm{quad}})=1}}
 w_\pi c_\pi\right)+O_r(p^{-r/2-1}).
\]
Indeed a nonzero rank-one average has modulus \(p^{-1/2}\), so the subgroup estimate gives \(p^{d(\pi)}|b c_\pi|\le1\) and \(2d(\pi)\le r+1\). Higher ranks, proper intersections, \(U_{|A|}-1\) and the full-support correction each cost \(O_r(p^{-r/2-1})\) after summation. This refinement is optional.

## Sharpness at the exact inequalities

Fix \(r=\lfloor2a\rfloor\) and put \(Q_u(x)=\sum_{i=1}^r (x_i^2+u_i x_i)\). Orthogonality in \(u\) forces two independent permutation prefixes to coincide. Hence
\[
 \mathbb E_{u\in\mathbf F_p^r}|\mathbb E_S e_p(Q_u)|^2
   =\frac1{(p)_r}\ge p^{-r}.
\]
Some \(u\) therefore attains at least \(p^{-r/2}\ge p^{-a}\). The rank at \(q=0\) is \(r\) for every \(u\), and for \(q\ne0\) it is at least \(p-2-r\) by the difference rank. This covers every large prime and the exact endpoint \(a=r/2\).

The linear support bound is sharp too. With \(m=\lfloor a\rfloor\), use \(m\) coefficients \(1\) and \(m\) coefficients \(-1\), zero elsewhere. For all large admissible \(n\) the maximal zero-sum block count is \(m\), attained by the \(m!\) opposite-sign pairings. The partition formula gives \((-1)^m m!\, n^{-m}(1+O_m(n^{-1}))\). For \(m=1\) the value is exactly \(-1/(n-1)\), and \(m=0\) is constant. Thus the threshold is attained with minimum support \(2m\) modulo constants.

## Direct checks and cancellation examples

Use \(G(t)=\sum_{x\in\mathbf F_p}e_p(tx^2)\) and let \(\chi\) be the quadratic character. The following values are the **unnormalized sums over ordered distinct coordinates**, so the denominator of the expectation is \((p)_m\) for each row of arity \(m\).

| Test | Exact sum |
|---|---|
| \(x^2+y^2\) | \(\chi(-1)p-\chi(2)G(1)\) |
| \((x-y)z\) | \(0\) |
| \((x-y+1)z\) | \(p(p-2)\) |
| \(x^2+y-z\) | \((2-p)G(1)\) |
| \(x^2-y^2+t z^2,\ t=3/5,\ p>5\) | \(-2p\chi(1-t)+2G(t)\) |
| \(x^2+y^2-z^2-w^2\) | \(p(3-p)-p\chi(2)(G(1)+G(-1))\) |

For the mixed product \((x-y)z\), \(b=1/p\). The empty partition and the pair \(xy\) cancel. Adding \(z\) creates a nonconstant linear phase along that pair and leaves the empty partition alone. The test \(x^2+y-z\) attains order \(p^{-3/2}\) in the stronger \(b=0\) bound.

For the rank-three example the empty partition cancels the pair \(xy\). Excluding the other two pair equalities costs \(p[\chi(1+t)+\chi(1-t)]\), and the triple equality adds \(2G(t)\). Since \((1+t)/(1-t)=4\), the modulus of the expectation is \((2+O(p^{-1/2}))p^{-2}\). The error in the original leading formula can therefore be attained. In the four-square example, the coefficient \(1-4+2=-1\) comes from the empty partition, four mixed pairs and two perfect mixed pairings.

`python3 experiments/inverse_check.py` passed 53 exact tests on primes from 5 to 31. It enumerates distinct tuples and compares integer residue counts modulo \(1+X+\cdots+X^{p-1}\). Each tuple has the same number of extensions to a permutation. `python3 experiments/inverse_check_composite.py` passed 1,850 Fourier checks and 60 distinct-pair checks for \(5(x-y)^2+7(x+y)^2+t(x-y)\) at orders 25 and 35. The image sizes are respectively 125 and 35. These checks use integer sums of complete periods to verify equality of root-of-unity sums. The two runs together used about 2.2 CPU seconds. They test exact identities at small orders. The asymptotic statements rely on the argument above.
