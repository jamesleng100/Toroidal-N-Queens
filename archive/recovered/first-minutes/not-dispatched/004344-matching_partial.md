# Sharp enumeration of partial matchings in transversal designs

Working proof by the matching agent. The argument below only uses standard finite-dimensional analysis and the elementary recursion for the matching partition function. Its final theorem concerns partial configurations. It does not give an asymptotic for perfect matchings.

## The results

Let a linear hypergraph mean one in which two distinct edges meet in at most one vertex. All hypergraphs in the first theorem are simple and $k$-uniform with $k\ge2$ fixed. For any nonnegative edge weights $\lambda_e$, write
\[
 Z(H)=\sum_{M\text{ matching}}\prod_{e\in M}\lambda_e .
\]

**Theorem 1.** Suppose $H$ is linear on at most $Cn$ vertices and $0\le\lambda_e\le z/n$ for every $e$. Put $L=1+(C+1)z$. Uniformly when $L^{12}=o(n)$,
\[
 \log Z(H)=F(H)-\tfrac12\log\det A-c_k\sum_e x_e^2+O_{k,C}(L^{12}/n),
 \qquad c_k=\frac{(k-1)(k-2)}4. \tag{1}
\]
Here the positive parameters $s_i$ and the nonnegative $x_e$ solve
\[
 x_e=\lambda_e\prod_{i\in e}s_i,\qquad s_i+\sum_{e\ni i}x_e=1.
\]
The remaining quantities are
\[
 F(H)=\sum_i(-\log s_i+s_i-1)+\sum_e x_e,\qquad
 A_{ii}=1,\quad A_{ij}=\sum_{e\supset\{i,j\}}x_e\quad(i\ne j).
\]

A transversal design $TD(k,n)$ has $k$ disjoint parts of $n$ vertices, each edge meets each part once, and every pair of vertices in different parts is in exactly one edge. Thus it is $n$-regular and linear with $n^2$ edges. Let $M_m$ be the count of its unordered matchings of size $m$.

**Theorem 2.** As $n\to\infty$, uniformly for every sequence of such designs and integers $0\le m<n$ satisfying
\[
  (1-m/n)^{-12k}=o(n),
\]
we have
\[
 M_m=(1+o(1))\exp\!\left[-\frac{(k-1)(k-2)}{4}\frac{m^2}{n^2}\right]
 \frac{(n)_m^k}{m!\,n^{(k-2)m}}. \tag{2}
\]
Here $(n)_m=n!/(n-m)!$. For toroidal queens, vertices are the four sets of lines labelled $x,y,x+y,x-y$, and the edges are board squares. Each pair of line types intersects uniquely for odd $n$ because 2 is invertible. Consequently (2) counts unordered sets of $m$ nonattacking toroidal queens on every odd board with $n-m\gg n^{47/48}$, where $\gg$ here means the quotient tends to infinity. For $k=3$ the result applies to every Latin square.

## 1. Deletion at the variational optimum

Use real variables $y_i=\log s_i$ and minimize
\[
 \Phi_H(y)=\sum_i(e^{y_i}-y_i-1)+\sum_e\lambda_e e^{\sum_{i\in e}y_i}.
\]
The function is coercive and strictly convex. Its stationarity equations are the equations of Theorem 1. At its unique minimum its value is $F(H)$, and its Hessian is
\[
 A=\operatorname{diag}(s_i)+\sum_e x_e {\bf 1}_e{\bf 1}_e^T=I+B.
\]
Here and below ${\bf 1}_D$ is the indicator column of a vertex set $D$. Because each degree is at most $Cn$, we have $1/L\le s_i\le1$. In particular all eigenvalues of $A$ are at least $1/L$.

In all estimates below the implicit constants depend only on $C,k$. The matrix norm $\|\cdot\|_\infty$ is the maximum absolute row sum, and for vectors it is the maximum absolute entry. Write
\[
 J=B A^{-1} B,\qquad W=A^{-1}-I=J-B.
\]
We have $\|B\|_\infty\le k-1$ and $0\le B_{ij}\le L/n$. Each row has squared Euclidean norm $O(L/n)$, so
\[
 \max_{ij}(|W_{ij}|+|J_{ij}|)=O(L^2/n),\qquad
 \|A^{-1}\|_\infty=O(L^2). \tag{3}
\]
The same estimates hold for any principal submatrix with the corresponding principal part of $B$ used in the definitions.

Fix a vertex $v$. Allow deletions $D=\{v\}$, of weight $w_D=s_v$, or $D=e\ni v$ of weight $w_D=x_e$. These weights give a probability measure. Define $t_D=1$ for a singleton and $t_D=\lambda_e$ for an edge. We omit zero-weight choices. Let $R=V\setminus D$, let $H_R$ be the induced subgraph, and split edges into $\mathcal E_-$ meeting $D$ and $\mathcal E_+$ disjoint from $D$. Write $u_D=0$ for a singleton and $u_D=x_e$ when $D=e$.

At the old variables restricted to $R$, the deleted objective obeys the exact identity
\[
 \log t_D+\Phi_{H_R}(y_R)-F(H)=\log w_D+(k-1)u_D. \tag{4}
\]
Indeed each deleted edge except a possible edge $D$ meets $D$ exactly once. Thus $\sum_{i\in D}(1-s_i)=\sum_{f\in\mathcal E_-}x_f+(k-1)u_D$. The gradient of the deleted objective there is $-g$, with
\[
 g=B_{R,D}{\bf 1},\quad \|g\|_\infty=O(L/n),\quad \|g\|_1=O(1).
\]
Its Hessian there is $A_R-\Delta$, where $A_R=A_{R,R}$ and $\Delta=\sum_{f\in\mathcal E_-}x_f{\bf 1}_{f\cap R}{\bf 1}_{f\cap R}^T$ on $R$. In particular $\|\Delta\|_\infty=O(L/n)$.

Let $y'_R=y_R+\delta$ denote the minimizer for $H_R$. We claim
\[
 \|\delta\|_\infty=O(L^3/n),\qquad
 \delta=A_R^{-1}g+O_\infty(L^8/n^2)
       =(A^{-1}B{\bf 1}_D)_R+O_\infty(L^8/n^2). \tag{5}
\]
In the unit ball in the maximum norm about $y_R$, all absolute row sums of the Hessian are bounded by a constant, and its variation in this norm is bounded by a constant times the distance. This follows by differentiating the displayed finite sums and using $\sum_{f\ni i}x_f\le1$. The equation for a zero gradient is therefore
\[
 h=A_R^{-1}(g+\Delta h-\mathcal R(h)),\qquad
 \|\mathcal R(h)\|_\infty=O(\|h\|_\infty^2).
\]
On a ball of radius $K L^3/n$, the remainder has Lipschitz constant $O(K L^3/n)$. By (3), the right side maps this ball into itself for large fixed $K$ and is a contraction. Strict convexity identifies its fixed point as $\delta$. Substitution gives the first approximation of (5). To obtain the second, note that $A^{-1}B=-W$. If $h=A^{-1}B{\bf 1}_D$ then $A_R h_R=g-B_{R,D} h_D$, and $\|h_D\|_\infty=O(L^2/n)$. This proves (5).

Taylor expansion of the minimum gives
\[
 \log t_D+F(H_R)-F(H)=\log w_D+(k-1)u_D
       -\tfrac12 a_D+O(L^9/n^2),\quad a_D=\sum_{i,j\in D}J_{ij}. \tag{6}
\]
For details, the change in the deleted objective from $y_R$ to $y_R+\delta$ is $-g^T\delta/2+O(n\|\delta\|_\infty^3)$ by the stationarity equation and Taylor's theorem. Formula (5) replaces $g^T\delta$ by ${\bf 1}_D^T B A^{-1}B{\bf 1}_D$ up to $O(L^8/n^2)$, as the omitted coordinates in $D$ contribute $O(L^3/n^2)$.

## 2. Determinant change

Let $A'$ be the optimum Hessian on $R$ and put $U=A'-A_R$. Write $\delta(f)=\sum_{i\in f}\delta_i$ for $f\in\mathcal E_+$ and define
\[
 b_D=\sum_{i\in D}J_{ii},\qquad
 \ell(T)=\sum_{i,j\in T,\ i\ne j}W_{ij},\qquad
 X_-=\sum_{f\in\mathcal E_-}x_f^2.
\]
The sum in $\ell$ is ordered. We will use
\[
\begin{split}
 \log\det A'-\log\det A
 &= b_D-\sum_{f\in\mathcal E_-}x_f\ell(f\setminus D)
    +\sum_{f\in\mathcal E_+}x_f\ell(f)\delta(f)\\
 &\hspace{7mm}-\frac{(k-1)(k-2)}{2}X_-+O(L^{12}/n^2). \tag{7}
\end{split}
\]
First, the complementary-minor identity gives $\det A_R/\det A=\det (A^{-1})_{D,D}$. The logarithm is $b_D+O(L^4/n^2)$ by (3). The same block inverse formula gives the entrywise estimate
\[
 \max_{i,j\in R}|(A_R^{-1})_{ij}-(A^{-1})_{ij}|=O(L^4/n^2),
\]
since the difference is a product of the two off-diagonal blocks of $A^{-1}$ with the inverse of its $D,D$ block between them.

Both Hessians have diagonal entries 1. Off the diagonal, $U$ has entries $-x_f$ on pairs lying in $f\setminus D$ for a deleted edge, and $x_f(e^{\delta(f)}-1)$ on pairs in a retained edge. Linearity makes these supports disjoint. We have $\|U\|_\infty=O(L^3/n)$ by (5) and the bound on $g$. The spectral norm of $A_R^{-1/2}UA_R^{-1/2}$ is $O(L^4/n)$, so the logarithmic determinant expansion has cubic remainder $O(n(L^4/n)^3)$. The linear term $\operatorname{tr}(A_R^{-1}U)$ gives the two edge sums in (7). Replacing $A_R^{-1}$ by the restriction of $A^{-1}$ there costs $O(L^7/n^2)$ since $\sum_{ij}|U_{ij}|=O(L^3)$. Linearizing $e^{\delta(f)}-1$ costs $O(L^8/n^2)$ by (3), (5) and $\sum x_f=O(n)$.

The quadratic trace $\operatorname{tr}(A_R^{-1}U A_R^{-1}U)$ equals $\operatorname{tr}(U^2)+O(L^{10}/n^2)$. Indeed a term with one factor $A_R^{-1}-I$ is bounded by $O((L^2/n)n\|U\|_\infty^2)$, and a term with two by $O((L^2/n)^2(n\|U\|_\infty)^2)$. Since $\sum x_f^2=O(L)$, the retained edges contribute $O(L^7/n^2)$ to $\operatorname{tr}(U^2)$. Each deleted edge other than $D$ contributes $(k-1)(k-2)x_f^2$. The possible omission of $D$ itself costs $O(L^2/n^2)$. This proves (7).

Also, if $X(H)=\sum_f x_f^2$ then
\[
 X(H_R)-X(H)=-X_-+2\sum_{f\in\mathcal E_+}x_f^2\delta(f)+O(L^7/n^2). \tag{8}
\]

## 3. The one-step cancellation

Set $P(H)=\exp(F(H)-\tfrac12\log\det A-c_k X(H))$ and write
\[
 \log \frac{t_D P(H_R)}{w_D P(H)}=Q_D+O(L^{12}/n^2).
\]
Combining (6)–(8) gives
\[
\begin{split}
 Q_D={}&(k-1)u_D-\tfrac12(a_D+b_D)\\
 &+\tfrac12\left[\sum_{f\in\mathcal E_-}x_f\ell(f\setminus D)
       -\sum_{f\in\mathcal E_+}x_f\ell(f)\delta(f)\right]\\
 &+2c_k\left[X_- -\sum_{f\in\mathcal E_+}x_f^2\delta(f)\right].
\end{split} \tag{9}
\]
Each term is $O(L^5/n)$. We show $\mathbb E Q_D=O(L^{12}/n^2)$ under the weights $w_D$.

Extend $\delta$ to $D$ by the values of $A^{-1}B{\bf 1}_D$ and use the notation $\delta(f)$ for all edges. Extending the retained-edge sums in (9) to all edges changes $Q_D$ by $O(L^5/n^2)$, since $\sum_{f\in\mathcal E_-}x_f\le k$. The crucial identities are
\[
 \mathbb E{\bf 1}_D=A{\bf e}_v,\qquad
 \mathbb E\delta=B{\bf e}_v+O_\infty(L^8/n^2).
\]
The second follows from (5) and commutation of $A,B$. Write $d_j=A_{jv}$, $U_v=\sum_{f\ni v}x_f^2$ and $D_v=\sum_j d_j J_{jj}$. Then
\[
 \mathbb E u_D=U_v,\qquad \mathbb E(a_D+b_D)=2D_v+\sum_{f\ni v}x_f\sum_{i,j\in f,\ i\ne j}J_{ij}.
\]
In the first bracket in (9) we may compute the deleted sum by adding, for each deleted vertex $j$, the terms
\[
 \sum_{f\ni j}x_f\left(\ell(f)-2\sum_{i\in f\setminus\{j\}}W_{ij}\right).
\]
This is exact except at the possible edge $f=D$, where the error is $O(L^3/n^2)$. Averaging and subtracting the retained sum therefore gives
\[
 \sum_{f\ni v}x_f\ell(f)-2\sum_j d_j(BW)_{jj}+O(L^{10}/n^2)
 =\sum_{f\ni v}x_f\ell(f)+2D_v+O(L^{10}/n^2),
\]
using $A-B=I$ and $BW=-J$. The second bracket in (9) similarly has expectation $U_v+O(L^9/n^2)$, since summing $x_f^2$ over deleted vertices overcounts only the possible edge $D$. Finally $\ell(f)=\sum_{i\ne j\in f}J_{ij}-k(k-1)x_f$ by linearity. The remaining coefficient of $U_v$ is
\[
 (k-1)-\frac{k(k-1)}2+2c_k=0.
\]
Thus the claimed expectation bound holds. Exponentiating (9) costs $O(L^{10}/n^2)$ from the quadratic error. Hence
\[
 \sum_D t_D P(H_R)=P(H)(1+O(L^{12}/n^2)).
\]
The matching recursion is exactly $Z(H)=\sum_D t_D Z(H_R)$. All summands are nonnegative, $P(\varnothing)=Z(\varnothing)=1$, and the estimates apply uniformly to every induced subgraph, retaining the same $n,z,C$. Induction through at most $Cn$ deletions proves (1).

## 4. A local central limit estimate

For a $TD(k,n)$ take all activities equal to $\lambda=z/n$ and define $\rho\in(0,1)$ by $z=\rho/(1-\rho)^k$. Put $p=1-\rho$. Then $s_i=p$, $x_e=\rho/n$ and
\[
 F=n[-k\log p-(k-1)\rho],\quad
 X=\rho^2,\quad \det A=(1+(k-1)\rho)p^{k-1}.
\]
Indeed $B$ is $\rho/n$ times the adjacency matrix of a complete $k$-partite graph with equal parts.

Suppose $m=n\rho$ is integral, $m\to\infty$ and $p^{-12k}=o(n)$. Let $Y$ be the size of a matching sampled with probability proportional to $\lambda^{|M|}$. We have
\[
 \frac{Y-m}{\sigma}\ \Longrightarrow\ N(0,1),\qquad
 \sigma^2=\frac{n\rho p}{1+(k-1)\rho}. \tag{10}
\]
To see this, differentiate $F$ with respect to $\log z$. The first two derivatives are $n\rho$ and $\sigma^2$, and the third is $O_k(\sigma^2)$ because $d\rho/d\log z=\rho p/(1+(k-1)\rho)$. In particular the second derivative changes by at most a bounded factor on any bounded interval about the current value of $\log z$. The correction $-\frac12\log\det A-c_k X$ has bounded first derivative. As $\sigma\to\infty$, applying (1) at $z$ and $ze^{t/\sigma}$ for every fixed real $t$ gives convergence of the centered, scaled moment generating functions to $e^{t^2/2}$, proving (10).

We upgrade to a local limit using a deletion identity. Write $A_0(M)$ for the number of available edges disjoint from $M$ and $D_0=\lambda A_0-Y$. For any function $h$ of the matching, adding one available edge gives
\[
 \mathbb E[D_0 h(M)]
 =\mathbb E\sum_{e\text{ available}}\lambda\,[h(M)-h(M+e)].
\]
Taking $h=D_0$, the right side equals $\mathbb E[\lambda A_0]$ plus $\lambda^2$ times the expected number of ordered pairs of available edges that intersect, including identical pairs.

For each fixed bounded-size set $S$ of vertices the vacancy probability is
\[
 \mathbb P(S\text{ vacant})=Z(H-S)/Z(H)=p^{|S|}(1+o(1)). \tag{11}
\]
In fact (1) and (9) applied to successive singleton deletions give a ratio $s_v(1+O(L^{12}/n))$ at each step. By (5), every remaining $s_i$ changes by a relative $O(L^3/n)$ per step, proving (11) uniformly. There are $n^2$ edges and at most $k n^3$ ordered intersecting pairs of distinct edges, whose unions have size $2k-1$. Consequently
\[
 \mathbb E D_0^2=O(\lambda n^2p^k+\lambda^2 n^2p^k+\lambda^2 n^3p^{2k-1})
 =O(n\rho/p)=O(m^2/\sigma^2). \tag{12}
\]

Let $a_j=\mathbb P(Y=j)$. The same addition identity gives
\[
 (j+1)(a_{j+1}-a_j)=\mathbb E[(D_0-1){\bf 1}_{Y=j}].
\]
For any fixed $0<\eta<1$, take $I=[m,m+\lfloor\eta\sigma\rfloor]$. By (12) and Cauchy–Schwarz,
\[
 \sigma\sum_{j\in I}|a_{j+1}-a_j|
   \le O_k(1)\,\sqrt{\mathbb P(Y\in I)}.
\]
By (10), the limit superior is $O_k(\sqrt\eta)$. Comparing $\sigma a_m$ with its average over $I$, then letting $\eta\downarrow0$, gives
\[
 \mathbb P(Y=m)=(1+o(1))/\sqrt{2\pi\sigma^2}.
\]
Since $M_m=Z(H)\lambda^{-m}\mathbb P(Y=m)$, substituting the displayed values in (1) and applying Stirling's formula to $m!,n!,(n-m)!$ yields (2). For bounded $m$, selecting $m$ independent random edges produces no collision with probability $1-O_k(m^2/n)$ by a union bound. This proves (2) also on bounded subsequences, finishing the proof.

## Scope

This argument provides a correction continuous up to the formal limit $\rho=1$. It does not justify passage to $m=n$. Exact perfect matching counts can vanish from global divisibility conditions even for designs with the same parameters. Part of the unresolved problem is the transition from the range of (2) to the endpoint.
