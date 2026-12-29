# Independent review of the connected expansion

## Findings

I found no gap in the rank bound or the summation in [the connected proof](../proofs/connected.md). The two graphs used there must be kept distinct. The graph obtained from one contributing Fourier assignment has no cut vertex in any component. The full graph of equalities can have cut vertices. Only the latter graph needs to be connected.

An independent calculation in [recurrence.py](../experiments/recurrence.py) agrees with the partition enumeration on **every coefficient of every \(H_m\) through \(m=6\)**, including all arithmetic factors and ranks through ten. The calculation uses line intersections on the board and elimination in at most seven variables. It requires no external packages or input tables. On cyclic boards it gives
\[
 P_1(t)=-\tfrac52 t^2+8t^3-\tfrac72t^4,
 \qquad
 P_2(t)=-\tfrac72t^2+32t^3-\tfrac{475}{8}t^4+28t^5
       +\tfrac{259}{12}t^6-28t^7+\tfrac{49}{8}t^8.
\]
Thus \(P_1(1)=2\) and \(P_2(1)=-19/6\). For a general finite abelian group the second coefficient requires an extra term, derived below. I also obtain a degree bound of \(2q+2\) for the order \(q\) coefficient of the **logarithm** of the normalized sparse series. This allows direct recovery from the small support coefficients.

## Checks of the analytic and combinatorial proof

Let \(u=1/n\). The coefficient of \(t^m\) in the normalized permutation test with per-row law \(P_0+t(P-P_0)\) is the sum \(b_m\) over support unions of size \(m\). In fact, the product law integrates to zero against a term with any centered coordinate at that position. Conversely the signed difference integrates to zero against a term constant at the position. Averaging out the \(n-m\) independent positions in one column gives \((n-m)!/n^{n-m}\) times its injectivity test. Division by \(p=n!/n^n\) gives \(U_m\). Hence
\[
 b_m=\binom nm U_m^4 n^{-m}W_m=U_m^3 W_m/m!.
\]
The same conditioning with \(j\) genuine rows inside the \(m\) rows gives the second identity in (1). The logarithm is a formal exponential formula on labeled rows. Even for \(m>n\), inclusion-exclusion still gives the zero integral because injection is then impossible. This is consistent with the extension \(W_m=0\) in the proof.

### The Fourier graph and its cut vertices

The character transform of \(P-P_0\) is exactly the indicator of a nonzero row satisfying both dual equations. Orthogonality for a block has a positive prefactor and imposes the sum-zero condition within the block. This proves domination by the \(P\)-integral before taking any alternating sum over partitions. In particular one can fix a *single* witnessing assignment, then estimate the probability of the original equalities under independent uniform board points. No union bound over witnesses is needed.

For each block use only the vertices with nonzero frequency in that column, making them a clique. If removal of \(v\) splits a component, let \(D\) be one of the remaining pieces. A nonzero block meeting \(D\) has all its nonzero vertices in \(D\cup\{v\}\), since otherwise two distinct pieces would be adjacent. A block containing \(v\) with zero frequency there can contribute nothing to the sum of the two row equations over \(D\). The other boundary contributions give
\[
 \sum_{j\in J(D)} \alpha_{v,j} L_j=0,
\]
where \(L_j\) here denotes its two-component direction vector, and all \(\alpha_{v,j}\ne0\). The set \(J(D)\) is nonempty by connectivity inside the component, and the sets for different pieces are disjoint since there is just one block through \(v\) in each column. Every pair of these vectors is invertible over the character group. Consequently each set has size at least three, which excludes two pieces. This works over composite moduli and over all the stated finite abelian groups.

### From the graph to a probability bound

A component of size at least three with no cut vertex contains a cycle. At every later stage, a remaining connected piece must attach to at least two distinct already ordered vertices, since removing a unique attachment would separate that piece from the rest of the initial cycle. Inserting a path between two attachments does not change the relative order of earlier vertices. Thus the required ordering exists. A two-vertex component is treated directly.

On exposure of a new independent point with \(a\) distinct prescribed labels the conditional cost is at most \(n^{-\min(2,a)}\) by pair invertibility. Inconsistency only decreases this probability. For an internal vertex, every nonzero column is counted in the forward or reverse order, possibly both, and each order has at least one such column. This proves the sum of the two costs in the exponent is at least three. Endpoints give at least two each. The two orders therefore give a total exponent at least \(3s-2\), also when \(s=2\). One may choose the better order separately in every component.

After conditioning only on the internal equalities from the witness, the component variables are independent. The remaining edges of the original equality graph contain a spanning tree on the components after contraction. Each component admits an independent translation by any element of \(G^2\) without changing its conditioned law. For a leaf, conditional on all the other components, a single crossing equality therefore has probability \(1/n\). This remains true even when several incident edges at a parent use the same label. Integrating out a leaf multiplies the remaining integral by exactly \(1/n\). Ignoring all the other equalities gives the desired upper bound. The total exponent is at least
\[
 \sum_{a=1}^h \left\lceil\frac{3s_a-2}{2}\right\rceil+h-1
 \ \ge\ \lceil3m/2-1\rceil.
\]
The weight sum \((m!)^4\) and factor \(n^m\) then give (3). In particular a component consisting of two vertices is compatible with the claimed estimate. For \(m=2\), direct substitution of \(H_2=(1-u)(1-3u)\) gives \(C_2=u^{-2}(H_2-(1-u)^4)=-3+4u-u^2\).

### Tail, uniformity, and the localization input

The last paragraph of [the sparse lemma](../proofs/fourier_sparse.md) can be used with one fixed \(K>0\), for example \(K=1\). Choose \(\delta\) below its cutoff and the localization cutoff. The sum bound on the starred supports dominates \(|b_m|\) because every omitted signed term vanishes by pairwise independence. Then \(L=\lceil A_q\log n\rceil\) with \(A_q K>q+1\) suffices for the first discard. Eventually \(2q+2\le L<\delta n\).

In the norm \(\sum |a_k|2^k\), the ratio of the majorants at \(k+2\) and \(k\) is \(4((k+1)(k+2))^3/n\), hence at most \(4L^6/n=o(1)\). The first two discarded indices \(2q+3,2q+4\) both have exponent \(q+1\). The two parity sums and the norm estimate for exponentiation give the claimed error with no logarithmic loss. This comparison is only required through \(L\). The factorial bound by itself would be inadequate to control all larger indices.

For \(m\le L\), on the circle of radius \(1/(4(1+m)^2)\) the absolute logarithm of the product defining \(V_j\) is bounded by a constant, since the sum of the moduli of \(ix\) for \(0\le i<m\) is bounded and each modulus is below \(1/4\). The Cauchy remainder in (4) follows. The weighted norm bounds the error after multiplication by a fixed polynomial in \(m\) and evaluation on \(|t|\le1\). In particular, the final extension past \(L\) after differentiation costs at most a constant times
\[
 \sup_{m>L}(1+m)^{2q}2^{-m}=O_q(2^{-L/2}).
\]
Taking \(A_q\log 2>2(q+1)\) as well handles this. There is no requirement that differentiation be bounded in the same weighted norm.

The coefficient identification in [the contour proof](../proofs/contour.md) supplies \(p^4\sum_{m\le\delta n} b_m\) for the trivial phase, and the other phases have the same coefficient. Its absolute exponential error divided by \(p^4\ge e^{-4n}\) is exponentially small at all fixed orders. The multiplicity is \(n^3\) for cyclic groups and \(n^2|\mathcal B(G)|\) for the groups in [the abelian extension](../proofs/structure-gradient-stability.md). The extension uses a subexponential number of phase tuples, which the strict exponential savings accommodate. In passing from probabilities to placements one must divide by \(n!\) for the ordering. This gives the prefactor in the draft.

For cyclic groups the Smith factors argument works residue class by residue class. Formula (1) introduces no extra arithmetic variables, since \(U_m^{-4}U_j^4=\prod_{a=j}^{m-1}(1-au)^4\) for \(j\le m\). Translation bounds the equality rank for \(H_j\) by \(2j-2\), and a maximal minor has absolute value at most \(2^{2j-2}\) by the row norms. The bound on the arguments of the gcd factors follows. This does not bound the full period by the same number. On general abelian groups a factor \(|G[d]|\) can grow like \(n\), so this particular periodic-coefficient deduction is specific to cyclic groups.

## A logarithmic degree bound

Here is a way to use just the low support coefficients directly. Write \(D=t\partial_t\) and, to any given finite order, define
\[
 \Lambda_i(m)=\frac3i\sum_{a=0}^{m-1}a^i,
 \qquad \Lambda=\sum_{i\ge1}u^i\Lambda_i(D).
\]
Then \(\sum u^j V_j(D)=e^\Lambda\) since these operators commute, and \(\deg\Lambda_i\le i+1\). Write \(A\) for the exponent in (4). In the cyclic expansion, \(\deg_t [u^j]A\le 2j+2\) by the connected bound. Define the formal series
\[
 Y(s)=\log\left(e^{s\Lambda}e^A\right).
\]
The logarithm is well-defined in formal \(t\) since the constant term is one. Its derivative in \(s\) is
\[
 \partial_s Y=\sum_{i\ge1}u^i\Lambda_i(D+DY)1,
\]
where \(DY\) acts by multiplication. In applying \((D+DY)^k\) to one, every resulting term is a product of at most \(k\) derivatives of \(Y\), counting iterated Euler derivatives. At order \(q\) on the right the indices of these factors sum to \(q-i\), and there are at most \(i+1\) factors. By induction in \(q\), their total degree in \(t\) is at most
\[
 2(q-i)+2(i+1)=2q+2.
\]
The same bound holds at \(s=0\), hence at \(s=1\). In particular
\[
 \deg_t (P_2-P_1^2/2)\le6.
\]
This proves that the \(t^7,t^8\) terms of \(P_2\) are already determined by \(P_1\). More generally the logarithm at order \(q\) can be obtained by keeping the normalized support series only through \(t^{2q+2}\). This is a statement about formal coefficients, with the uniform error estimate supplied separately by (4).

## Independent evaluation by line intersections

For a finite abelian group of order coprime to six, let \(g_p=|G[p]|\), where \(G[p]=\{x:px=0\}\). Thus \(g_p=\gcd(n,p)\) on a cyclic board. Let \(F_{r,\ell}\), for \(\ell=3,4\), denote the probability of no old attacks among \(r\) independent points, of which the first \(\ell\) are independently uniform on the lines
\[
 x=0,\quad y=0,\quad x+y=0,\quad x-y=0
\]
in that order, using just the first three when \(\ell=3\). The other points are uniform on the board. With \((r)_\ell\) a falling factorial, the recurrence is
\[
 \boxed{H_{r+1}=(1-4ru+(6r^2-3r)u^2)H_r
       -4(r)_3 u^3 F_{r,3}+(r)_4 u^4 F_{r,4}.} \tag{R}
\]
Terms with \(r<\ell\) are omitted.

Indeed, with the old points nonattacking, the new point must avoid \(r\) distinct lines in each direction. The first two inclusion-exclusion terms use \(4rn\) line incidences and \(6r^2\) pair intersections. Three or four concurrent lines drawn from the old points either all come from one old point or have pairwise distinct owners. If one point supplies two directions, the intersection equals that point, and every other owner would attack it. Single-owner contributions from triples and quadruples thus give \((-4r+r)u^2H_r\). For distinct owners, fix the new point and translate it to zero. Each of the \(\ell\) prescribed old points lands on its line with probability \(u\), and the conditional success probability is \(F_{r,\ell}\). All choices of three directions give the same answer. Swapping coordinates, negating one coordinate, and \((x,y)\mapsto(x+y,x-y)\) permute the four line directions transitively, and the old points are exchangeable. This proves (R).

### A finite calculation in at most seven variables

For a pinned system, take old positions \((0,a),(b,0),(c,-c)\), and \((d,d)\) when \(\ell=4\). Append independent pairs for the remaining old points. These give \(2r-\ell\) uniform scalar variables. For each pair of points, use the four linear forms in their coordinate differences. The target is that all these forms be nonzero.

The function `avoid` in the independent script orders the forms and subtracts the disjoint cases according to the first vanishing form. If \(w_i\) is a signed product of powers of two and three, the equation \(w=0\) costs \(u\). The other coordinates remain free and uniform. Each earlier form \(v\) must still be nonzero, so replace it by the vector with entries
\[
 w_i v_j-v_i w_j\qquad(j\ne i).
\]
Normalize signs, divide out powers of two and three common to all entries, remove duplicates, and recurse on these earlier forms. An identically zero form makes avoidance impossible. Every recursive call has lower dimension.

Forms lacking any such pivot come first. The code checks that the list of these forms in every nontrivial call is empty, is a singleton of content \(p=5\) or 7, or is exactly \((5),(7)\) in one variable. For a singleton \(pv\), the primitive form \(v\) maps onto \(G\) by Bézout's identity. Consequently its forbidden probability is \(g_p u\). For the two-form case the forbidden probability is \((g_5+g_7-1)u\), since the kernels intersect only at zero. These rules work for arbitrary finite abelian groups under the stated order restriction. The calculation checks all of these cases with assertions enabled. There were 2,658 distinct cached calls to `avoid` in the complete calculation.

The resulting polynomials are given below in ascending powers of \(u\). Each is exact, including the last two rows.

| \((r,\ell)\) | Coefficients of \(F_{r,\ell}\) |
|---|---|
| \((3,3)\) | \(1,-9,25,-17\) |
| \((4,3)\) | \(1,-21,177,-730,1394,-819-2g_5\) |
| \((4,4)\) | \(1,-16,94,-224,143+2g_5\) |
| \((5,3)\) | \(1,-37,596,-5390,29275,-93595-4g_5,155028+76g_5,-84926-956g_5-68g_7\) |
| \((5,4)\) | \(1,-32,431,-3092,12170+2g_5,-23464-48g_5,13630+374g_5+28g_7\) |

In particular, the complete arithmetic parts of \(H_m\) for \(m\le6\) are
\[
 \begin{split}
 H_m^{\rm ar}&=0\quad(m\le4),\\
 H_5^{\rm ar}&=240g_5u^8,\\
 H_6^{\rm ar}&=g_5(1440u^8-28800u^9+306720u^{10})+19680g_7u^{10}.
 \end{split} \tag{A}
\]
Here the arithmetic part consists of terms carrying \(g_5\) or \(g_7\). The constant-coefficient part is computed by the same recurrence. Starting at \(H_0=1\), all polynomials for \(m\le6\) have degree at most ten. The script uses exact integer and rational arithmetic throughout.

### Extraction of the second coefficient

For \(f_m=\prod_{a=0}^{m-1}(1-au)\), identity (1) gives directly
\[
 b_m=\frac{f_m}{m!u^m}\sum_{j=0}^m(-1)^{m-j}\binom mj H_j/f_j^4.
\]
The independent code uses triangular division by \(f_j^4\), followed by this finite difference. On cyclic boards \(g_5,g_7\) are bounded, and the \(u^8 g_5\) terms for \(m=6\) cancel because \(1440=6\cdot240\). The coefficients through order two are

| \(m\) | \([u^0]b_m\) | \([u^1]b_m\) | \([u^2]b_m\) |
|---|---:|---:|---:|
| 0 | 1 | 0 | 0 |
| 1 | 0 | 0 | 0 |
| 2 | \(-3/2\) | \(-5/2\) | \(-7/2\) |
| 3 | 0 | 8 | 32 |
| 4 | \(9/8\) | \(1/4\) | \(-433/8\) |
| 5 | 0 | \(-12\) | \(-20\) |
| 6 | \(-9/16\) | \(39/16\) | \(2561/24\) |

Divide each column's generating polynomial by \(\exp(-3t^2/2)\) through \(t^6\). The logarithmic degree bound supplies the remaining two coefficients of \(P_2\) from \(P_1^2/2\). This gives the two polynomials in the findings. The calculation uses neither the connected recurrence of the SymPy script nor its Newton basis implementation.

### Consequence for noncyclic groups

On general abelian boards \(g_5,g_7\le n\). Keeping the exact arithmetic parts (A) in (1) gives
\[
 W_5^{\rm ar}=240g_5u^3,\qquad
 W_6^{\rm ar}=g_5(90720u^4+720000u^5-900000u^6)+19680g_7u^4 .
\]
Indeed, for \(W_6\) subtract \(6(1-5u)^4H_5^{\rm ar}\) from \(H_6^{\rm ar}\) before dividing by \(u^6\). The \(u^8\) and \(u^9\) terms cancel. The arithmetic parts of \(C_5,C_6\) coincide with those of \(W_5,W_6\), since a disconnected term of total size at most six containing a component of size five would require a singleton and \(C_1=0\). Consequently (4) at order two gives, uniformly for these groups,
\[
 \sum_{m\le\delta n} b_mt^m=e^{-3t^2/2}
 \left(1+uP_1(t)+u^2\left[P_2(t)+2\frac{g_5}{n}t^5\right]+O(u^3)\right).
\]
The extra term comes from \(C_5^{\rm ar}t^5/5!\). Its products with positive-order terms or the operator correction cost \(O(u^3)\), uniformly for \(|t|\le1\). In particular
\[
 T(G)= n^2|\mathcal B(G)|\frac{(n!)^3}{n^{2n}}e^{-3/2}
 \left(1+\frac2n+\frac{-19/6+2|G[5]|/n}{n^2}+O(n^{-3})\right).
\]
For \(G=(\mathbb Z/5\mathbb Z)^r\), the coefficient at order two is \(-7/6\). For cyclic boards the additional term is of order at most \(n^{-3}\). This distinction matters only if the numerical second correction is extended beyond the cyclic statement.

## Audit of the original computer calculation

The original [C++ program](../experiments/partial_polynomials.cpp) enumerates pairs of partitions up to row permutations and interchange of the coordinates. Interchange preserves the sum and negates the difference, which preserves all the required equalities. Two equalities on the same pair in different directions force coincident board points. Discarding such an assignment among the first three columns is valid because the difference column still has its full injectivity test. The final-column recursion is the exact identity obtained by adding the last label and subtracting each possible collision with one of the distinct earlier labels.

In `impose`, the pivot and previous pivot are units on the allowed groups. Multiplication by their ratio preserves equality and zero constraints, and the code checks exact divisibility. A deferred equation can be resolved in a later step. The final diagonalization only needs independent diagonal equations. A divisibility chain is unnecessary. The rank cutoff is valid for cyclic boards because all nonzero remaining rational constraints cost at least one further power with bounded arithmetic factors. For checking general groups above I used the *full* polynomials. The integer operations in the C++ code use fixed-width types, so the recommended overflow checks and assertions are useful. The independent calculation uses Python integers.

The [SymPy program](../experiments/asymptotic_coefficients.py) takes \(H_m\) through degree \(3q+2\) for \(m\le2q+2\), sufficient after division by \(u^m\). Its recurrence is the identity for the connected component through a fixed vertex. The Newton formula uses \((D)_k=t^k\partial_t^k\) and conjugates the ordinary derivative by the Gaussian. I obtained
\[
 \begin{array}{c|rrr}
 & [u^0]C_m&[u^1]C_m&[u^2]C_m\\ \hline
 2&-3&4&-1\\
 3&0&48&-240\\
 4&0&-408&2334\\
 5&0&0&31680\\
 6&0&0&-269760
 \end{array}
\]
and the same \(P_1,P_2\) as above. I compared the separate coefficients of \(1,g_5,g_7\) from (R) against the preliminary C++ CSV for all \(0\le m\le6\) and all ranks through ten. All entries agreed. This review does not certify the higher-order numerical coefficients requiring \(m>6\).

Run the independent check from the repository root with

```sh
python3 experiments/recurrence.py
```

For comparison the original programs can be run with

```sh
g++ -O3 -std=c++17 -Wall -Wextra -ftrapv experiments/partial_polynomials.cpp -o /tmp/tq-partial-check
/tmp/tq-partial-check 6 10 > /tmp/tq-six-check.csv
python3 experiments/asymptotic_coefficients.py /tmp/tq-six-check.csv 2
```
