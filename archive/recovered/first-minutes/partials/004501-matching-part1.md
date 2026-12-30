# Sharp enumeration of partial matchings in transversal designs

This working proof uses finite-dimensional analysis and the elementary recursion for the matching partition function. The final theorem concerns partial configurations. The method alone does not give an asymptotic for perfect matchings.

## The results

A linear hypergraph is one in which two distinct edges meet in at most one vertex. All hypergraphs below are simple and $k$-uniform with $k\ge2$ fixed. For nonnegative edge weights $\lambda_e$, write
\[
 Z(H)=\sum_{M\text{ matching}}\prod_{e\in M}\lambda_e.
\]

**Theorem 1.** Suppose $H$ is linear on at most $Cn$ vertices with $0\le\lambda_e\le z/n$. Put $L=1+(C+1)z$. Uniformly when $L^{12}=o(n)$,
\[
 \log Z(H)=F(H)-\tfrac12\log\det A-c_k\sum_e x_e^2+O_{k,C}(L^{12}/n),
 \qquad c_k=\frac{(k-1)(k-2)}4. \tag{1}
\]
Here the positive $s_i$ and nonnegative $x_e$ solve
\[
 x_e=\lambda_e\prod_{i\in e}s_i,\qquad s_i+\sum_{e\ni i}x_e=1.
\]
The remaining quantities are
\[
 F(H)=\sum_i(-\log s_i+s_i-1)+\sum_e x_e,\qquad
 A_{ii}=1,\quad A_{ij}=\sum_{e\supseteq\{i,j\}}x_e\quad(i\ne j).
\]

A transversal design $TD(k,n)$ has $k$ disjoint parts of $n$ vertices, each edge meets each part once, and every pair of vertices in different parts is in exactly one edge. Thus it is $n$-regular and linear with $n^2$ edges. Write $M_m$ for the number of unordered matchings of size $m$.

**Theorem 2.** As $n\to\infty$, uniformly for every sequence of such designs and integers $0\le m<n$ satisfying
\[
  (1-m/n)^{-12k}=o(n),
\]
we have
\[
 M_m=(1+o(1))\exp\!\left[-\frac{(k-1)(k-2)}{4}\frac{m^2}{n^2}\right]
 \frac{(n)_m^k}{m!\,n^{(k-2)m}}. \tag{2}
\]
Here $(n)_m=n!/(n-m)!$. For toroidal queens, vertices are the four sets of lines labelled $x,y,x+y,x-y$, and the edges are board squares. Each pair of different line types intersects uniquely for odd $n$ because 2 is invertible. Consequently (2) counts sets of $m$ nonattacking toroidal queens on every odd board with $(n-m)/n^{47/48}\to\infty$. For $k=3$ it applies to partial transversals of every Latin square.

## 1. Deletion at the variational optimum

Use real variables $y_i=\log s_i$ and minimize
\[
 \Phi_H(y)=\sum_i(e^{y_i}-y_i-1)+\sum_e\lambda_e e^{\sum_{i\in e}y_i}.
\]
The function is coercive and strictly convex. Its stationarity equations are those in Theorem 1. At its unique minimum its value is $F(H)$, and its Hessian is
\[
 A=\operatorname{diag}(s_i)+\sum_e x_e {\bf 1}_e{\bf 1}_e^T=I+B.
\]
Here ${\bf 1}_D$ is the indicator column of a vertex set $D$. Because each degree is at most $Cn$, we have $1/L\le s_i\le1$. In particular the eigenvalues of $A$ are at least $1/L$.

All constants depend only on $C,k$. The matrix norm $\|\cdot\|_\infty$ is the maximum absolute row sum, and for vectors it is the maximum absolute entry. Write
\[
 J=B A^{-1} B,\qquad W=A^{-1}-I=J-B.
\]
We have $\|B\|_\infty\le k-1$ and $0\le B_{ij}\le L/n$. Each row has squared Euclidean norm $O(L/n)$, so
\[
 \max_{ij}(|W_{ij}|+|J_{ij}|)=O(L^2/n),\qquad
 \|A^{-1}\|_\infty=O(L^2). \tag{3}
\]
These estimates hold also for a principal submatrix with the corresponding principal part of $B$ used in the definitions.

Fix a vertex $v$. Allow deletions $D=\{v\}$ with weight $w_D=s_v$, or $D=e\ni v$ with weight $w_D=x_e$. These weights give a probability measure. Define $t_D=1$ for a singleton and $t_D=\lambda_e$ for an edge. Omit zero-weight choices. Put $R=V\setminus D$, let $H_R$ be the induced subgraph, and split edges into $\mathcal E_-$ meeting $D$ and $\mathcal E_+$ disjoint from $D$. Write $u_D=0$ for a singleton and $u_D=x_e$ when $D=e$.

At the old variables restricted to $R$, the deleted objective obeys the exact identity
\[
 \log t_D+\Phi_{H_R}(y_R)-F(H)=\log w_D+(k-1)u_D. \tag{4}
\]
Indeed each deleted edge except a possible edge $D$ meets $D$ exactly once. Thus $\sum_{i\in D}(1-s_i)=\sum_{f\in\mathcal E_-}x_f+(k-1)u_D$. The gradient of the deleted objective there is $-g$, with
\[
 g=B_{R,D}{\bf 1},\quad \|g\|_\infty=O(L/n),\quad \|g\|_1=O(1).
\]
Its Hessian there is $A_R-\Delta$, where $A_R=A_{R,R}$ and $\Delta=\sum_{f\in\mathcal E_-}x_f{\bf 1}_{f\cap R}{\bf 1}_{f\cap R}^T$ on $R$. Thus $\|\Delta\|_\infty=O(L/n)$.

Let $y'_R=y_R+\delta$ denote the minimizer for $H_R$. We claim
\[
 \|\delta\|_\infty=O(L^3/n),\qquad
 \delta=A_R^{-1}g+O_\infty(L^8/n^2)
       =(A^{-1}B{\bf 1}_D)_R+O_\infty(L^8/n^2). \tag{5}
\]
In the unit ball in the maximum norm about $y_R$, the absolute row sums of the Hessian are bounded by a constant, and its variation in this norm is bounded by a constant times the distance. Differentiate the finite sums and use $\sum_{f\ni i}x_f\le1$. The equation for a zero gradient is therefore
\[
 h=A_R^{-1}(g+\Delta h-\mathcal R(h)),\qquad
 \|\mathcal R(h)\|_\infty=O(\|h\|_\infty^2).
\]
On a ball of radius $K L^3/n$, the remainder has Lipschitz constant $O(K L^3/n)$. By (3), the right side maps this ball into itself for large fixed $K$ and sufficiently large $n$, and is a contraction. Strict convexity identifies its fixed point as $\delta$. Substitution gives the first approximation of (5). For the second, note $A^{-1}B=-W$. If $h=A^{-1}B{\bf 1}_D$ then $A_R h_R=g-B_{R,D} h_D$, and $\|h_D\|_\infty=O(L^2/n)$. This proves (5).

Taylor expansion of the minimum gives
\[
 \log t_D+F(H_R)-F(H)=\log w_D+(k-1)u_D
       -\tfrac12 a_D+O(L^9/n^2),\quad a_D=\sum_{i,j\in D}J_{ij}. \tag{6}
\]
The change in the deleted objective from $y_R$ to $y_R+\delta$ is $-g^T\delta/2+O(n\|\delta\|_\infty^3)$ by stationarity and Taylor's theorem. Formula (5) replaces $g^T\delta$ by ${\bf 1}_D^T B A^{-1}B{\bf 1}_D$ up to $O(L^8/n^2)$, as the omitted coordinates in $D$ contribute $O(L^3/n^2)$.
