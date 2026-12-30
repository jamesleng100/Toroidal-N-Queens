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

Both Hessians have diagonal entries 1. Off the diagonal, $U$ has entries $-x_f$ on pairs lying in $f\setminus D$ for a deleted edge, and $x_f(e^{\delta(f)}-1)$ on pairs in a retained edge. Linearity makes these supports disjoint. We have $\|U\|_\infty=O(L^3/n)$ by (5) and the bound on $g$. The spectral norm of $A_R^{-1/2}UA_R^{-1/2}$ is $O(L^4/n)$, so the logarithmic determinant expansion has cubic remainder $O(n(L^4/n)^3)$. The linear term $\operatorname{tr}(A_R^{-1}U)$ gives the two edge sums in (7). Replacing $A_R^{-1}$ by the restriction of $A^{-1}$ costs $O(L^7/n^2)$ since $\sum_{ij}|U_{ij}|=O(L^3)$. Linearizing $e^{\delta(f)}-1$ costs $O(L^8/n^2)$ by (3), (5) and $\sum x_f=O(n)$.

The quadratic trace $\operatorname{tr}(A_R^{-1}U A_R^{-1}U)$ equals $\operatorname{tr}(U^2)+O(L^{10}/n^2)$. A term with one factor $A_R^{-1}-I$ is bounded by $O((L^2/n)n\|U\|_\infty^2)$, and a term with two by $O((L^2/n)^2(n\|U\|_\infty)^2)$. Since $\sum x_f^2=O(L)$, the retained edges contribute $O(L^7/n^2)$ to $\operatorname{tr}(U^2)$. Each deleted edge other than $D$ contributes $(k-1)(k-2)x_f^2$. Omitting $D$ itself costs $O(L^2/n^2)$. This proves (7).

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

Extend $\delta$ to $D$ by the values of $A^{-1}B\mathbf 1_D$ and use the notation $\delta(f)$ for all edges. Extending the retained-edge sums in (9) to all edges changes $Q_D$ by $O(L^5/n^2)$, since $\sum_{f\in\mathcal E_-}x_f\le k$. The crucial identities are
\[
 \mathbb E\mathbf 1_D=A\mathbf e_v,\qquad
 \mathbb E\delta=B\mathbf e_v+O_\infty(L^8/n^2).
\]
The second follows from (5) and commutation of $A,B$. Write $d_j=A_{jv}$, $U_v=\sum_{f\ni v}x_f^2$ and $D_v=\sum_j d_j J_{jj}$. Then
\[
 \mathbb E u_D=U_v,\qquad \mathbb E(a_D+b_D)=2D_v+\sum_{f\ni v}x_f\sum_{i,j\in f,\ i\ne j}J_{ij}.
\]
In the first bracket in (9) we may compute the deleted sum by adding, for each deleted vertex $j$, the terms
\[
 \sum_{f\ni j}x_f\left(\ell(f)-2\sum_{i\in f\setminus\{j\}}W_{ij}\right).
\]
This is exact except at the possible edge $f=D$, where the error is $O(L^3/n^2)$. Averaging and subtracting the retained sum gives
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
