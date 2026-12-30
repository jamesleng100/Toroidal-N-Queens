# A linear range of sparse arcs for four permutation constraints

This note proves a normalized estimate for the sparse part of the exact count. It does **not** bound the dense part. The theorem works for different orthogonal arrays at different positions. Its proof uses the alternating projection formula from Eberhard, Manners and Mrazović, [Transversals in quasirandom Latin squares](https://arxiv.org/pdf/2209.02180), Lemma 4.4. The random exposure and collision estimate below replace their system-of-partitions bounds.

## 1. Statement and normalization

Let each \(L_i\), \(1\le i\le n\), be a set of \(n^2\) four-tuples of symbols from an alphabet of size \(n\). Assume every projection onto two different columns is a bijection. Independently draw \(X_i\) uniformly from \(L_i\), with columns \(X^{(j)}\). Write
\[
p=n!/n^n,\quad F=1_{\mathrm{perm}}/p.
\]
On the product of uniform alphabets let \(P_A\) project onto functions constant outside positions \(A\) and mean zero in each position in \(A\). For \(\mathbf A=(A_1,A_2,A_3,A_4)\) put
\[
m=|\bigcup A_j|,\qquad
b(\mathbf A)=\mathbb E\prod_{j=1}^4(P_{A_j}F)(X^{(j)}).
\]
Thus \(\mathbb E\prod_j F(X^{(j)})=\sum_{\mathbf A} b(\mathbf A)\). At each position of the union let \(J_i=\{j:i\in A_j\}\). The term vanishes unless \(|J_i|\ge3\) at every such position, by pairwise independence and the mean-zero condition. Write \(\sum^*\) to restrict to these admissible terms. For \(|J|\ge3\) define
\[
\theta_{ih,J}=n^{-2}\#\{(u,v)\in L_i\times L_h:u_j=v_j\text{ for all }j\in J\}\in[0,1],\quad
w_{ih}=\theta_{ih,[4]}-\sum_{|J|=3}\theta_{ih,J}.
\]

**Theorem.** There are absolute constants \(c>0, C<\infty\) such that uniformly for \(0\le m\le cn\),
\[
\tag{1}
\sum_{\mathbf A:\,|\cup A_j|=m}^{*}
\mathbb E\prod_j |(P_{A_j}F)(X^{(j)})|
\ \le\ C^m\sum_{2a+r=m}\frac{(m/n)^{\lceil r/12\rceil}}{a!}.
\]
Here the term for \(m=0\) is 1. Moreover, uniformly for \(0\le M\le cn\),
\[
\tag{2}
\sum_{\mathbf A:\,|\cup A_j|\le M}b(\mathbf A)
=\sum_{a=0}^{\lfloor M/2\rfloor}
 \frac1{a!}\left(\frac1{n^2}\sum_{i<h}w_{ih}\right)^a
+O(1/n).
\]
If all arrays coincide, then \(w_{ih}=-3\). In particular the full range \(m\le cn\) contributes \(e^{-3/2}+O(1/n)\). Estimate (1) controls absolute values **after** Fourier summation within a fixed support pattern. The star restriction in (1) is essential.

## 2. Projection weights

Let \(U(z^k)=n^k/(n)_k\) for \(0\le k\le n\), where \((n)_k=n!/(n-k)!\), extended linearly. If a string on \(A\) has fiber partition \(\pi\) by equal symbols, then
\[
\tag{3}
(P_A F)(x)=(-1)^{|A|-|\pi|} U\prod_{B\in\pi}(|B|z-1).
\]
Indeed the conditional mean of \(F\) given positions \(B'\subseteq A\) equals \(U(z^{|B'|})\) times the indicator of injectivity there. Expanding \(P_A\) by inclusion-exclusion gives (3), since each fiber can supply at most one position.

Write \(h_t=U((z-1)^t)\). We have \(h_0=1,h_1=0\), and for \(1\le t<n\)
\[
(n-t)h_{t+1}=t(h_{t-1}+2h_t).
\]
This follows from \(nU((z-1)f)=U(z^2f')\) on polynomials of degree less than \(n\), checked on monomials. For \(t\le m\le n/2\),
\[
0\le h_t\le 6^t(m/n)^{\lceil t/2\rceil}.
\]
Induct using \(t/(n-t)\le 2m/n\) at steps with \(t+1\le m\). Expanding the factors in (3) as \((|B|-1)+|B|(z-1)\), every nonzero term uses at least as many copies of \((z-1)\) as there are singleton fibers. The sum of the coefficients is \(\prod_B(2|B|-1)\le 3^{|A|}\). Thus if \(s\) is the total number of singleton fibers among the four active strings,
\[
\tag{4}
\prod_j |(P_{A_j}F)(X^{(j)})|\le C_0^m (m/n)^{\lceil s/2\rceil}.
\]
If all the fibers are pairs, then writing \(b_j=|A_j|/2\) we have
\[
\tag{5}
\prod_j (P_{A_j}F)(X^{(j)})
=(-1)^{\sum b_j}\left(1+O(C_0^m m/n)\right),
\]
since \(U((2z-1)^{b_j})\) has constant term 1 in the \((z-1)\) expansion and every other term contributes \(O(C_0^m m/n)\) in aggregate. Constants may be enlarged throughout.
