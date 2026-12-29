# A hand calculation of the second correction

The leading theorem and the term $2/n$ in [the short proof](../paper/elementary.tex) need only four rows. Here we derive a stronger formula by hand for $(n,6)=1$,
\[
 \frac{T(n)}{e^{-3/2}n^3(n!)^3/n^{2n}}
   =1+\frac2n-\frac{19}{6n^2}+O(n^{-3}).
\]
This gives an alternative to the finite clique counts on boards of orders 11 and 13, and to computer enumeration of equality systems. It uses the [five-point arithmetic calculation](../paper/wheel.tex) and the [tree of pieces theorem](even.md). We give the small graph counts and the arithmetic below. The proof in this note only needs the first part of the latter theorem through the formula for individual block weights.

## Reduction to two numbers

Use $u=1/n$, $H_m$ for the probability that $m$ independent uniform cells do not attack one another, and $C_m$ for the connected coefficients. The short proof gives the formal identities
\[
 \begin{aligned}
 W_m&=u^{-m}\sum_{i=0}^m(-1)^{m-i}\binom mi H_i
                    \prod_{a=i}^{m-1}(1-au)^4,\\
 \sum_{m\ge0}W_m t^m/m!&=\exp\left(\sum_{m\ge2} C_m t^m/m!\right).
 \end{aligned}
\]
The [arithmetic filtration](../paper/expansion.tex) shows that $C_m$ starts at degree $\lceil m/2-1\rceil$ for $m\ge2$ and has no arithmetic dependence through degree two on cyclic boards. In particular the desired answer follows from the table
\[
\begin{array}{c|rrr}
 m &[u^0]C_m &[u^1]C_m &[u^2]C_m\\\hline
 2&-3&4&-1\\
 3&0&48&-240\\
 4&0&-408&2334\\
 5&0&0&31680\\
 6&0&0&-269760
\end{array}
\]
The first three rows follow by substitution of the short proof's $H_2,H_3,H_4$. It remains to calculate the last two entries.

## Five rows

Let $Q(x)=x^8 H_5^*(1/x)$ where the star sets each Smith factor count to one. This is a polynomial since the rank is at most eight by translation. The only discarded difference at admissible $n$ is
\[
 n^8 H_5-Q(n)=240\big(\gcd(5,n)-1\big)
\]
by the wheel calculation. Since $W_5=10C_2 C_3+C_5=-1440u+O(u^2)$, the formula above gives
\[
 Q(x)=P(x)+b x+c,\quad
 P(x)=x^8-40x^7+710x^6-7280x^5+46911x^4-192720x^3+484050x^2 .
\]
We have $Q(1)=0$. At order five, fixing $f(0)=0$ leaves $f(x)=\pm 2x$ at every nonzero $x$. Bijectivity forces the same sign at $x,-x$. If the signs at 1 and 2 differ, negate $f$ if needed to get $f(1)=2,f(2)=1$, contradicting the sum diagonal. Thus the two signs constant on all nonzero inputs are the only possibilities. There are $T(5)=10$ boards by vertical translation. It follows that
\[
 Q(5)=5!\cdot 10/5^2-240\cdot4=-912 .
\]
As $P(1)=331632$ and $P(5)=2940000$, we get $b=-652320$, $c=320688$. Substitution gives $[u^2]W_5=40800$. Subtracting $10[u^2]C_2 C_3=9120$ proves the fifth row.

## Six rows

For $[u^2]C_6$ it suffices to take the characteristic-zero leading coefficient in the [tree of pieces formula](even.md). The edges of a simple piece carry colors from the four directions
\[
 (1,0),\ (0,1),\ (1,1),\ (1,-1).
\]
A proper coloring counts if we can give every edge a nonzero vector along its direction, with opposite signs at its ends and sum zero at each vertex. Call these signed vectors currents. The currents, if they exist, are unique up to simultaneous scaling by propagation from one edge. The directions are projective, so a change of basis or rescaling individual direction vectors is harmless. Their symmetries act transitively. After making a chosen color vertical, the others can be taken to have slopes $0,1,-1$.

### Four vertices

The only simple cubic graph is $K_4$. With three colors only, the same three directions meet at every vertex. Each vertex would have to receive the same triple of vectors up to a common scalar, with that scalar negated across every edge. This fails on a triangle. With four colors the counts must be $2,2,1,1$. The repeated directions, say $C,D$, each give a perfect matching. Use them as coordinate axes. The remaining matching uses opposite edges of colors $A,B$ with slopes $t_A,t_B$.

Number the cycle $0,1,2,3$, with $01,23$ of color $C$ along the first axis. The first components of the other matching's currents in this order are $a,b,-a,-b$. Summing at the ends of $01$ gives $a+b=0$ and at the ends of $12$ gives $bt_B-at_A=0$ in the second component. Thus $t_A=-t_B$, which also suffices by filling in the currents on the axes. The repeated directions must therefore be the two original axes or the two original diagonals. Indeed in the mixed case symmetry permits $C=(1,0),D=(1,1)$, for which the remaining slopes are $-1,-1/2$. The count on the four labelled vertices is
\[
 D_4=2\cdot(3\cdot2)\cdot2=24,
\]
choosing the repeated colors, assigning their two matchings and ordering the two single colors. Given any ordered triple of distinct colors at a specified vertex of $K_4$, exactly one such coloring extends it. The symmetry on colors is transitive on the omitted color, and the other three vertices can be permuted arbitrarily. There are $4\cdot3!=24$ ordered triples.

### Six vertices

The complement of a simple cubic graph here is a union of cycles of lengths at least three, hence either a six-cycle or two triangles. The two graphs are a triangular prism and $K_{3,3}$, with respectively 60 and 10 labellings. Both remain connected after deleting two edges. Indeed a cut with at most three vertices on one side has size at least $3,4,3$ for side sizes $1,2,3$.

**Prism.** Sum currents over one end triangle. The three edges to the other end have either three distinct colors or just one, by independence of two directions and nonvanishing of all currents. In the first case either end can be completed by collapsing the other triangle to a single vertex, giving $K_4$. Conversely, the currents on three distinct directions adding to zero agree up to scale. We can therefore join the two unique colorings for each choice of the three colors, giving 24 possibilities.

For a common vertical color, the three edges of either triangle have distinct slopes $0,1,-1$. In cyclic orientation their first components must coincide. Taking them equal to one, the vertical currents are differences of the three slopes in cyclic order. Up to a common scalar these are $1,1,-2$. The exceptional position must agree on both ends, and this suffices for gluing. There are four choices of common color, six orders on the first triangle and two orders with the required exceptional position on the second. This gives $24+4\cdot6\cdot2=72$ colorings per prism.

**Complete bipartite graph.** Put the colors in a $3$ by $3$ array indexed by left and right vertices. Each row and each column omits one color. The multisets of omitted colors coincide. Orient the edges from left to right, so we need zero vector sums on each row and column.

* When all omit the same color the array is a Latin square on the other three. This gives $4\cdot 3!\cdot 2=48$ choices. Use the same relation among the three directions on all rows and columns.
* When exactly two colors are omitted, the other two appear as perfect matchings. The remaining matching uses both omitted colors. Take the two common directions as axes. The first component of the current along a remaining edge must be the same on edges paired by the first common matching, by summing at each vertex. The union of two disjoint perfect matchings in this simple graph is a six-cycle, so all three first components coincide. The same holds for the second components. The remaining currents would have to be identical despite using two distinct directions.
* When three colors are omitted once each, make the common color vertical, denoted by $V$. Index each side by the omitted color $i\in\{0,1,2\}$, with finite slopes $t_i$. The vertical matching defines a permutation $\sigma$ of the indices. At an off-diagonal nonvertical entry $(i,j)$ the color must be the third index. For a three-cycle, say $\sigma=(012)$, this forces the entry at $(0,0)$ to be 2 by its row and 1 by its column. For the identity, put $V$ on the diagonal. The off-diagonal colors are symmetric while the first components of their currents must alternate on the six-cycle, hence are skew-symmetric. The finite-slope contributions to the second components on row $i$ and column $i$ are then opposite and nonzero. The common vertical edge cannot cancel both.
  
  For a transposition, rename indices so that $\sigma=(12)$, and permute the columns to put the vertical edges on the diagonal. The forced array is
  \[
   \begin{pmatrix}V&1&2\\2&V&0\\1&0&V\end{pmatrix}.
  \]
  Scale the first components to $+1$ on the cycle of positions $01,12,20$ and $-1$ on the reverse positions. The row and corresponding column second components from finite slopes agree precisely when $2t_0=t_1+t_2$. All are nonzero since the slopes differ, so this also suffices. Exactly one of $0,1,-1$ is the midpoint of the other two. Thus for each assignment of omitted colors precisely one transposition works. This gives $4(3!)^2=144$ possibilities.

We conclude that
\[
 D_6=60\cdot72+10\cdot(48+144)=6240 .
\]

### Summing the joins

By the individual block formula in [the proof of the tree theorem](even.md), a block of $k$ pairs and $s$ singletons carries weight
\[
 w(k,s)=(-1)^{s-1}\frac{2^k(2k+s-1)!}{(k+1)!},\qquad k+s>0 ,
\]
with an additional factor $-3$ for each two-vertex piece after summing the bridge choices. In particular an unjoined pair has weight $-1$, and a singleton has weight one. Merging two pairs, a pair with a singleton, or three pairs changes their product by a factor of $-4,-2,40$ respectively.

* A single simple piece has nine pairs, contributing $-6240$.
* For two pieces of sizes four and two, choose the small piece in $\binom62=15$ ways. The larger one has 24 colorings, six pair blocks and four singletons. Any one block can join the small piece in its own color. The total is $15\cdot24\cdot(-3)(6(-4)+4(-2))=34560$.
* For three pieces of size two there are 15 pairings. Either a single block joins all three in one of four colors, or there are two joins. In the latter case choose the middle piece in three ways and distinct colors for the two joins in $4\cdot3$ ways. The total is $15(-3)^3(4\cdot40+3\cdot4\cdot3\cdot16)=-298080$.

Their sum is $-269760$, proving the sixth row.

## Evaluation

Write $g(t)=e^{-3t^2/2}$, $D=t\,d/dt$, $A=2t^2+8t^3-17t^4$ and
\[
 B=-t^2/2-40t^3+389t^4/4+264t^5-1124t^6/3.
\]
The table gives $g(t)\big(1+u A+u^2(B+A^2/2)\big)$ for the expansion of the exponential in the generating series, with $g$ multiplying the parenthesis. The factor $U_m^3$ in the short proof acts by $1+uV_1(D)+u^2V_2(D)$, where
\[
 V_1(m)=\frac32m(m-1),\quad
 V_2(m)=\frac{m(m-1)(2m-1)}4+\frac12 V_1(m)^2 .
\]
The [summation estimate](../paper/expansion.tex) justifies truncation here with error $O(u^3)$. Dividing by $g$ and taking degree two in $u$ gives
\[
 B+A^2/2+g^{-1}\big(V_1(D)(g A)+V_2(D)g\big)
 =-\tfrac72t^2+32t^3-\tfrac{475}{8}t^4+28t^5+
   \tfrac{259}{12}t^6-28t^7+\tfrac{49}{8}t^8 .
\]
Evaluation at $t=1$ gives $-19/6$ as claimed.
