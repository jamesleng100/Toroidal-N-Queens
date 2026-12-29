# A normalized cubic uniformity estimate for permutation vectors

This is an additional result using the contour and projection lemmas. It is independent of the deduction of the four-permutation enumeration from those lemmas.

For \(n\ge5\), \((n,6)=1\), set \(G=\mathbb Z/n\mathbb Z\), \(H=G^n\) and \(p=n!/n^n\). Define
\[
 F=1_S/p,\quad D(x)=n^2\,1_{\sum_i x_i=0,\,\sum_i x_i^2=0}.
\]
With uniform probability measure on \(H\), write
\[
 \|f\|_{U^3}^8=\mathbb E_{x,h_1,h_2,h_3}\prod_{\omega\in\{0,1\}^3}
      \mathcal C^{|\omega|} f(x+\omega\cdot h),
\]
where \(\mathcal C\) denotes complex conjugation. Then as \(n\) grows through admissible integers,
\[
 \boxed{\quad
 \|F\|_{U^3}^8=n^5(1+6/n+O(n^{-2})),\qquad
 \|F-D\|_{U^3}^8=2 n^3+O(n^2).\quad} \tag{1}
\]
In particular \(\|F-D\|_{U^3}/\|F\|_{U^3}\sim 2^{1/8}n^{-1/4}\). A direct generalized von Neumann bound with three unbounded factors still loses exponentially. The normalized result describes a leading structured component and the precise order of the residual.

## 1. The cube and its phase relations

Write \(V=\{0,1\}^3\), \(v_\omega=(1,\omega)\), and \(M_\omega(u)=v_\omega\cdot u\) on \(G^4\). Two, three or four vertices called independent below have vectors \(v_\omega\) extending to a basis over \(G\). Flipping coordinates and translating one vertex to \(000\) reduces each four-by-four determinant to a three-by-three zero-one determinant, hence it is \(0,\pm1,\pm2\). The latter bound follows by expanding into the six signed products, where a value of \(\pm3\) would force all nine entries to equal one. All triples are independent, as two different nonzero zero-one vectors are linearly independent already modulo 2. Four coplanar vertices have rank three, and any five vertices contain a basis. Indeed a plane with a nonzero coefficient in some coordinate has at most one vertex for each choice of the other two coordinates. A four-vertex plane must therefore be the graph of a zero-one valued affine function on the other two coordinates. The only such real functions are constants, coordinates and their complements, by considering the four values at the corners. The planes are thus the six coordinate faces and the six planes specifying equality or complementarity of two coordinates. Each has a coplanar complement. These observations also show that the complement of any basis is a basis. Ranks control solution counts over \(G\) as well as over fields, since each independent set extends to a basis with determinant a unit.

For \(\omega\in V\) put
\[
 h_\omega(t)=n^{-1/2} e_n(q_\omega t^2+r_\omega t),\qquad
 e_n(a)=\exp(2\pi i a/n).
\]
The product of these phases evaluated on all \(M_\omega\) has phase identically one precisely when
\[
 q_\omega=(-1)^{|\omega|}q,\qquad
 \sum_{\omega\in V} r_\omega v_\omega=0. \tag{2}
\]
Indeed the quadratic terms impose vanishing moments against \(1,\omega_i,\omega_i\omega_j\) for \(i<j\). The matrix evaluating all squarefree monomials on \(V\) is unit triangular after ordering subsets by size, so the first seven moment constraints have exactly the indicated one-parameter solution. Linear constraints leave four free parameters. In total there are \(n^5\) tuples. For a nonconstant quadratic or linear polynomial in any number of variables the normalized phase mean has modulus at most \(1/\sqrt5\), by the Hessian argument in [S2](structure-gradient-stability.md). Different phase tuples are therefore separated by a positive absolute distance up to scalar rotations in each slot.

## 2. Mixed cube localization

For \(I\subseteq V\) write \(L_I\) for the cube average with \(F\) at vertices in \(I\) and \(D\) elsewhere. Both functions are real. Let
\[
  S_I(m)=\sum_{\substack{(A_\omega)_{\omega\in I}\\|\cup A_\omega|=m}}
     \mathbb E_{u_1,\ldots,u_n}\prod_{\omega\in I}
     (P_{A_\omega} F)\big((M_\omega(u_a))_{a=1}^n\big)
\]
using the projections of [the sparse estimate](fourier_sparse.md), with the \(u_a\) independent uniform in \(G^4\). For sufficiently small fixed \(\delta>0\) there is a \(b>0\) such that
\[
  L_I=n^5\sum_{0\le m\le\delta n} S_I(m)+O(e^{-bn}). \tag{3}
\]

To verify this, expand each \(D\) as the sum of the \(n^2\) phases
\(x\mapsto e_n(q\sum_a x_a^2+r\sum_a x_a)\).
Fix their parameters outside \(I\). For \(k=|I|>0\) consider the \(k\)-linear polynomial
\[
 Y(z)=\sum_{u\in G^4}\prod_{\omega\in V}z_\omega(M_\omega(u)),
 \qquad z_\omega=h_\omega\quad(\omega\notin I).
\]
It equals \(\mathbb E_u\prod_{\omega\in V}\sqrt n\,z_\omega(M_\omega(u))\). Thus the mixed count for these fixed parameters is \(p^{-k}\) times \(n^{-kn/2}\) times the coefficient of the squarefree monomial in all \(kn\) variable coordinates in \(Y^n\). For \(k=0\) the count follows immediately from (2) and the nonconstant quadratic bound.

We apply [the coefficient localization argument](contour.md) with \(d=kn\), using the following inputs.

* Splitting into two complementary bases gives \(|Y|\le\prod_{\omega\in I}\|z_\omega\|_{\ell^2}\). The fixed entries have norm one.
* The trilinear entropy lemma [S1](structure-gradient-stability.md) extends to the seven-linear derivative in any one slot \(i\), allowing all other inputs to vary in the unit ball. In its proof take \(K=n^{1/16}\) and split each other input into values above or below \(K/\sqrt n\). Keep the upper parts unchanged, each supported on at most \(n/K^2\) points. For each of the bounded parts in a given term independently retain coordinates with probability \(\rho=n^{-1/16}\) and divide retained values by \(\rho\). For two summands in one output coordinate the covariance vanishes unless an independently sampled slot \(j\) has the same label. The absolute covariance is bounded by \(\rho^{-7}\) times the product of the original absolute weights, by direct multiplication of the Bernoulli variables. Summing over the at most seven choices of \(j\), the total variance in \(\ell^2\) is at most \(7\rho^{-7}K^2/n=o(1)\). Indeed for each \(j\) the sum of absolute products with the two labels at \(i,j\) fixed equal across the two summands is
\[
 \sum_{s,t}|z_j(t)|^2
 \left(\sum_{\substack{u:M_i=s\\ M_j=t}}
          \prod_{\omega\ne i,j}|z_\omega(M_\omega(u))|\right)^2
 \le K^2/n.
\]
Extend \(\{i,j\}\) to a basis by two others. Apply Cauchy–Schwarz inside the square, separating these two others from the complementary basis. The first sum of squares is at most one for each fixed \(s,t\) and the other sums to at most one over \(s,t\). As in S1 the retained supports can simultaneously have size \(O(\rho n)\), and discretizing the input balls of radius \(1/\rho\) to mesh \(c\varepsilon\rho^6\) costs log cardinality \(O_\varepsilon(n^{15/16}\log n)=o(n)\). This is uniform in all fixed entries.
* The proof of [S2](structure-gradient-stability.md) applies to the full eight slots. Pairwise replacement of products there is replaced by telescoping within each complementary basis of four independent labels, with an absolute factor loss. For each vertex \(i\), take one directional difference in the kernel of every label on the opposite face in coordinate \(l\), \(l=1,2,3\). The shift of \(M_\omega\) is \(a_l(\omega_l-(1-i_l))\), freely prescribed at \(i\) by choosing \(a_l\). Three such differences kill all other vertices. The rest of S2 gives closeness to compatible quadratics by the cocycle and fourth moment argument, then (2) follows from the Hessian bound. Fixed normalized phase entries must agree exactly with the phases in (2) by uniform separation. Therefore the candidate centers are precisely the completions of the prescribed parameters to (2). If there are no completions, every point lies outside the neighborhoods. The number of centers is polynomial and distinct completions are separated in a variable entry.
* Each completion gives \(A_h(z)=\prod_{\omega\in I}\langle z_\omega,h_\omega\rangle\). Expanding \(Y\) around the compatible unit lines, orthogonality and independence kill all terms with one, two or three perpendicular factors. In particular the cubic upper bound used in the localization argument holds, even when there are fewer than three variables.

For clarity, the replacements in the proof of localization are \(4n\mapsto kn\), \(4\tau R^3\le\gamma^5\mapsto k\tau R^{k-1}\le\gamma^{k+1}\), \(Q(w)=\prod_{\omega\in I,x}\sqrt n\, w_\omega(x)\), and the optimal exponent \(-4\mapsto-k\). All bounds are uniform since \(1\le k\le8\). The localization error \(e^{-(k+b)n}\) is exponentially small after division by \(p^k\) and summation over at most \(n^{16}\) choices of prescribed parameters. Rotate each variable slot by its completing phase. This preserves the coefficient by S3, and turns \(Y\) into the tensor with all missing entries constant \(n^{-1/2}\), while \(A_h\) becomes the product of uniform means of \(\sqrt n\,z_\omega\). Thus the terms of order \(m\) in \(Y-A_h\) contribute exactly \(S_I(m)\). Indeed \(Y-A_h\) uses the difference between the joint law of \(M_\omega\) and independent uniform labels. Each such position must have at least one active projection, and no position with independent labels may have one, by the mean-zero property. Summing the completions over all prescribed parameters counts each tuple (2) once. This proves (3).

## 3. Sparse bounds

Consider the summands in \(S_I(m)\) for \(m>0\). Each active position must have at least four active slots since any three labels are independent. Any slot with a singleton active position set contributes zero because \(P_{\{a\}}F=0\). We may retain any subcollection of the surviving support patterns.

For fixed active positions and active slots, let \(s\) be the total number of singleton fibers in the active strings. The analogue of (4) in [the sparse estimate](fourier_sparse.md) gives an absolute bound \(C^m(m/n)^{\lceil s/2\rceil}\), since there are at most eight slots. Expose the \(m\) positions in a uniformly random order. At position \(i\) write \(k_i\ge4\) for its number of active slots, \(t_i\) for the number whose labels repeat elsewhere among active positions of that slot, and \(q_i\) for the rank of the already seen active labels at this position. Any three are independent, so
\[
 \mathbb E q_i\ge\min(t_i,3)/2,\qquad
 \mathbb E q_i+(k_i-t_i)/2\ge 3/2.
\]
Indeed choose up to three repeated slots, each with one witness at another position, and count the witnesses preceding \(i\). Thus \(Q_*=\sum_i q_i\) has mean at least \((3m-s)/2\). At least \(1/(8m+2)\) of all orders satisfy \(Q_*\ge\lceil(3m-s)/2\rceil\), since \(Q_*\le4m\) is integer and the threshold before rounding is a half-integer. At each step with the set of repeated slots specified there are at most \(m^{q_i}n^{4-q_i}\) choices by extending an independent subset to a basis. As in the sparse estimate, summing over specifications, orders by averaging, supports, and \(s\), then using \(\binom nm\le(en/m)^m\), bounds the absolute contribution by
\[
 C_1^m (m/n)^{\lceil m/2\rceil}. \tag{4}
\]
In particular \(m\ge5\) summed up to \(\delta n\) costs \(O(n^{-3})\) for \(\delta\) sufficiently small.

For \(m=4\), if at least one vertex has strict inequality in the second expectation bound, some order out of \(24\) has \(Q_*>(3m-s)/2\), giving \(O(n^{-3})\) by the same argument. Equality requires \(t_i=k_i\) and all repeated labels at \(i\) to have a unique common witness. To see the latter, any label with two witnesses has probability at least \(2/3\) of being seen previously, giving strictness by including it among the three selected slots. If two labels have different witnesses, omit one from the three selected slots, choosing the omitted one and a set of three others so that the omitted witness is different from at least one of the chosen witnesses. In an order where that omitted witness alone precedes \(i\), the number seen among the three is then at most two, while the rank is at least that number plus one. Thus the inequality is strict. With a unique common witness, equality further requires rank three, so precisely four coplanar slots are active there. When equality holds everywhere the support consists of two pairs of positions with identical repeated active slots in each pair.

## 4. Evaluation

For \(m=2\), every used slot has both positions active. For a set \(J\) of used slots the exact contribution is
\[
 \binom n2\left(\frac{-1}{n-1}\right)^{|J|}
 \#\{(\xi_\omega)_{\omega\in J}\in(G\setminus\{0\})^J:
                       \textstyle\sum_{\omega\in J}\xi_\omega v_\omega=0\}.
\]
Indeed the normalized permutation coefficient at two nonzero frequencies is \(-1/(n-1)\) when they sum to zero, and zero otherwise, by summing over distinct pairs. The number of solutions is at most \(n^{|J|-\operatorname{rank}(J)}\). For coplanar \(J\) of size four it is exactly \(n-1\), since each three extend to a basis. Thus for \(I=V\) all twelve planes give \(6/n+O(n^{-2})\), and all other \(J\) together give \(O(n^{-2})\). With (3), (4), and \(S_I(0)=1\), this proves the first part of (1).

For the second part expand \(F-D\) and alternate (3) over all \(I\subseteq V\) with signs \((-1)^{8-|I|}\). Every pattern using fewer than all slots cancels exactly. For \(m=2\) only \(J=V\) survives, giving \(1/(2n^2)+O(n^{-3})\), since there are \(n^4+O(n^3)\) solutions with every entry nonzero by deleting zero coordinates.

For \(m=3\), suppose \(a\) slots use all three positions and \(8-a\) use two. The normalized permutation coefficient at three nonzero frequencies summing to zero is \(2/((n-1)(n-2))\), by inclusion–exclusion for distinct values, and zero otherwise. Thus the absolute product is \(O(n^{-8-a})\). Each row of frequencies must be a relation among its vectors \(v_\omega\). Choose a shortest row of active slots \(J\), with \(j=|J|\ge4\), and write \(A\) for the set of slots using all three positions. There are at most \(n^{j-\operatorname{rank}(J)}\) choices in this row. Once chosen, the second row has free coordinates only at \(B=(V\setminus J)\cup A\), since the two-frequency condition determines the rest. It has at most \(n^{8-j+a-\operatorname{rank}(B)}\) choices and the last row is determined. Now
\(\operatorname{rank}(J)+\operatorname{rank}(B)\ge6\). If \(j=4\), each rank is at least three. If \(5\le j\le6\), the first rank is four and \(|B|\ge2\). If \(j\ge7\), then \(16+a\ge3j\), so \(a\ge5\). The total contribution is therefore \(O(n^3 n^{2+a} n^{-8-a})=O(n^{-3})\).

For \(m=4\) the two coplanar sets of used slots must be disjoint and complementary, as all eight slots occur. There are three matchings on four specified positions and twelve choices of assignment of a plane to the first pair, determining its complement. Each required position pair repeats all four active labels with probability \(n^{-3}\). The events are independent, and in each slot \(P_A F=-1\) when the two active values coincide. These terms therefore contribute
\[
 \binom n4 36 n^{-6}=3/(2n^2)+O(n^{-3}).
\]
All other contributions are \(O(n^{-3})\) as proved above. Multiplying by \(n^5\) in (3) proves the second part of (1).
