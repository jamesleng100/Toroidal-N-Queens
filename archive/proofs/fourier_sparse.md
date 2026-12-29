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

## 3. Counting collision patterns by random exposure

Fix the union of the supports, the sets \(J_i\), and an assignment \(X_i\) there. Form the simple graph on these \(m\) vertices by joining two that share a symbol in some column active at both. An *isolated full pair* is a two-vertex component where each endpoint has all its active labels repeated in that component. Both endpoints have identical active sets. Remove all \(a\) such pairs, leaving \(r=m-2a\) vertices. The remaining vertices have \(s\) singleton labels in total, since no active labels are shared between components.

For each remaining vertex \(i\), put \(k_i=|J_i|\), and let \(t_i\) count its active labels occurring at some other remaining vertex in the same active column. Expose the \(r\) vertices in a uniformly random order. Let \(R_i\) be the number of its active labels already seen in the appropriate active columns, and put
\[
z_i=(2-R_i)_+,\qquad d_i=1-\mathbb E_{\rm order}z_i+(k_i-t_i)/2.
\]
When \(t_i\le2\), the expectation of \(R_i\) is at least \(t_i/2\), so \(d_i\ge k_i/2-1\ge1/2\). When \(t_i\ge3\) and there is more than one neighbor, choose three repeated labels and one witness neighbor for each so that at least two witnesses are different. This is possible by first selecting two distinct labels with distinct witnesses. The number of these witnesses occurring earlier, counted with multiplicity, is a lower bound on \(R_i\). For three distinct witnesses the expected positive part is \((2+1)/4=3/4\). For multiplicities 2 and 1 it is \(2/3+1/6=5/6\). Hence \(d_i\ge 1/6\).

When \(t_i\ge3\) and there is exactly one neighbor, \(\mathbb E z_i=1\), so \(d_i\ge1/2\) unless \(t_i=k_i\). In this exceptional case \(d_i=0\). Two exceptional vertices cannot be adjacent after removal of the isolated full pairs. Nor can they have the same neighbor, because their two active sets, each of size at least 3 in four columns, overlap. In an overlapping column the two vertices would share the neighbor's label, creating another adjacency. Thus the exceptional vertices inject into nonexceptional ones. In particular
\[
\tag{6}
\mathbb E_{\rm order} Z\le r+s/2-r/12,
\qquad Z=\sum_i z_i.
\]

Fix \(s\) and the support pattern on the remaining vertices. For a specified exposure order and a fixed string of previously seen subsets of columns (at most \(16^r\) possibilities), each new point has at most
\[
n^{z_i}r^{2-z_i}
\]
choices. Indeed when no label is prescribed it has \(n^2\) choices, when one is prescribed there are at most \(r\) old symbols and \(n\) completions per symbol, and when two or more are prescribed two old symbols determine the point. This last fact is exactly the strength-two array property.

For \(r>0\), at least \(1/(48r+24)\) of the orders satisfy \(Z\le B=\min(2r,\lfloor r+s/2-r/12\rfloor)\). To see this, if \(B=2r\) all orders qualify. Otherwise use \(Z\ge0\) and (6) to bound the failure probability by \((r+s/2-r/12)/(B+1)\), noting that the numerator is a multiple of \(1/12\). Averaging over orders, the number of admissible residual assignments is at most
\[
\tag{7}
C_1^r n^{2r}(r/n)^{2r-B}.
\]
For \(r=0\) the count is 1.

## 4. Summation

Choose the active positions and pair decomposition in at most
\[
\frac{n^m}{2^a a!r!}
\]
ways. The active sets have at most \(5^m\) choices. An isolated full pair has at most \(n^2\) choices, by equality on two columns. For the residual vertices use (7), summing over at most \(4r+1\) values of \(s\). Divide by \(n^{2m}\) for probability, and insert (4). For \(r>0\) the total for given \(a,r,s\) is at most
\[
\frac{C_2^m}{a!}\frac{n^r}{r!}(r/n)^{2r-B}(m/n)^{\lceil s/2\rceil}
\le
\frac{C_3^m}{a!}(m/n)^{r-B+\lceil s/2\rceil}.
\]
Here \(r!\ge(r/e)^r\), and \((m/r)^r\le e^{m/e}\) absorbs the replacement of \((r/n)^{r-B}\) by \((m/n)^{r-B}\) if \(B>r\). The last exponent is at least \(\lceil r/12\rceil\). The case \(r=0\) is immediate. This proves (1).

The total bound for \(r>0\), summed over \(m\le cn\), is \(O(1/n)\). Indeed \((m/n)^{\lceil r/12\rceil}\le(m/n)c^{r/12-1}\). Choose \(c\le1/2\) so small that \(C c^{1/12}<1/2\), and sum the geometric and factorial series.

For \(r=0\), first ignore collisions across distinct pairs. Each pair \(\{i,h\}\) with active set \(J\) has \(n^2\theta_{ih,J}\) choices. The number of assignments containing an additional active collision in a specified column between two specific pairs is at most \(n^{2a-1}\), since fixing one point's symbol in a single column costs a factor \(n\), and its partner is determined. By a union bound, the error at a fixed pairing and set of active labels is \(O(a^2 n^{2a-1})\). Applying (5), normalizing, and summing errors over pairings and active sets gives \(O(1/n)\), by factorial convergence. The signed main term is
\[
\sum_{a\le M/2}\sum_{\text{matchings }D,\,|D|=a}
\prod_{\{i,h\}\in D} n^{-2}w_{ih}.
\]
Replace each inner sum by the power sum in (2). The ordered \(a\)-tuples of edges with repeated vertices number at most \(O(a^2 n^{2a-1})\), and \(|w_{ih}|\le 4\), so the total resulting error is again \(O(1/n)\) after division by \(a!\). This proves (2).

## 5. Fourier consequence

Set \(G=\mathbb Z/n\mathbb Z\) with \(n\) odd. For
\[
L_i=\{(x,y,x+y+u_i,x-y+v_i):x,y\in G\},
\]
write \(A(\xi)=\mathbb E_{\sigma\in S} e_n(\xi\cdot\sigma)\), with \(e_n(x)=e^{2\pi i x/n}\). Since \(S=-S\), \(A\) is real and even. The Fourier sum for the normalized count is
\[
\sum_{a,b\in G^n} A(a)A(b)A(a+b)A(a-b)e_n(a\cdot u+b\cdot v).
\]
Indeed \(F=\sum_\xi A(\xi)e_n(\xi\cdot x)\), and \(P_A F\) selects precisely the frequencies with support \(A\). Orthogonality forces the four frequencies to be \((-a-b,-a+b,a,b)\). The terms with \(|\operatorname{supp}(a,b)|\le M\) sum to the left side of (2). A shifted ball about \((\alpha\mathbf1,\beta\mathbf1)\) gives the same times \(e_n(\alpha\sum u+\beta\sum v)\), since \(\sum_{x\in G}x=0\). These balls are disjoint for \(2M<n\). For \(\sum u=\sum v=0\), the union of balls of radius \(\lfloor cn\rfloor\) contributes
\[
n^2\left[\exp\left(n^{-2}\sum_{i<h} w_{ih}\right)+O(1/n)\right].
\]
For this array one has
\[
w_{ih}=1_{(u_i,v_i)=(u_h,v_h)}
-\sum_{f\in(u,v,u+v,u-v)}1_{f_i=f_h},
\]
where the sum indexes four forms with multiplicity. To see this, matching columns 1 and 2 forces \(x=x',y=y'\), so matching also column 3 or 4 requires equality of the corresponding shift. Matching columns 3 and 4 fixes both differences in \(x,y\), of which the first vanishes precisely for equal \(u+v\), the second for equal \(u-v\). Unshifted this yields \(n^2(e^{-3/2}+O(1/n))\). In that case the entire sum equals \(n^{2n}T(n)/(n!)^3\), as there are \(n!T(n)\) ordered pairs of successful permutations out of \(n^{2n}\) pairs of strings. These ordinary sparse arcs alone do not supply the expected extra factor of \(n\) from quadratic structure.

For use with smooth cutoffs, (1) implies that for **any** fixed \(K>0\), one can choose \(c_K>0\) so that the left side of (1) is \(O_K(e^{-K m})\) for every \(m\le c_K n\). In fact multiply (1) by \(e^{Km}\), choose \(Ce^K c_K^{1/12}<1/2\), and sum the geometric and factorial series over \(r,a\).
