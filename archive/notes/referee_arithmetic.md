# Review of the filtration and a proof of the first arithmetic term

The [filtration argument](../proofs/abelian-filtration.md) works. The dependence
\(2\gcd(n,5)\) in the third relative coefficient for cyclic boards can also be proved
without a computer. The calculation below establishes the arithmetic terms
needed from [the line-intersection calculation](referee_connected.md), by classifying
the small systems of equalities whose rank can drop in characteristic \(p>3\).

## Filtration audit

For a fixed finite list of \((r,A)\), one new prime \(\ell>3\) suffices to separate
all the \(r\)'s by varying the order of a cyclic summand. It may divide the order
of the fixed base group, since \(h_A\) is multiplicative on direct sums of targets.
At fixed \(r\), the successive differences of the exponents of the grid variables
recover each primary partition of \(A\). The grid is infinite independently in
each coordinate. This proves linear independence, including the trivial group
as a source. On appending \((\mathbb Z/p)^k\), successive comparison of the
smallest exponents below \(b\) gives a zero coefficient function on **all**
base groups. Independence then applies. Uniformity on all groups, including
products of different primary groups, is important in this step.

The matrix expansion in [the connected proof](../proofs/connected.md) gives
exactly this finite list at every fixed support size. In its formula (1), the
ratio \(U_m^{-4}U_j^4\) should always be read as the cancelled polynomial
\(\prod_{a=j}^{m-1}(1-au)^4\). It suffices to use \(n\ge m\) since the separation
test sends \(n\) to infinity. Subadditivity of \(w\) means that dropping a term
of effective order \(>q\) before multiplying by other factors of nonnegative
effective order is safe. At the end one can drop further products whose
effective order has increased. The constant-in-\(u\) Gaussian is kept exactly.
The bound guarantees independence of \(G\) for the coefficient *at*
\(u^{\lceil m/2-1\rceil}\), even if that coefficient vanishes. It need not
guarantee this for the first nonzero coefficient at a later degree. I found
no issue with the use of the uniform estimate or its cyclic consequence.

## Which systems have an arithmetic factor?

Write \(X=x,Y=y,S=x+y,D=x-y\), and call the four labels colors. The first
two colors are axes, the other two diagonals. For each system of four
partitions as in the connected proof, impose the equalities of each color
within each of its blocks. A block of size \(b\) can use any spanning tree
of \(b-1\) equality rows. The contribution to \(H_m\) is the product of
the partition weights and the probability of these equations on uniform
independent points. When the rational rank is \(r\), this probability is
\(u^r h_A(G)\) by Smith reduction, with the factors at two and three discarded.
Thus \(A\ne0\) if and only if the rank drops over some \(\mathbb F_p\) with
\(p>3\). Write \(g_5=|G[5]|\).

**Claim.** For each \(m\), the part of \(H_m\) of ordinary degree at most nine
with nontrivial \(A\) vanishes if \(m<5\). For \(m\ge5\) it equals
\[
 240\binom m5 g_5
 \left[u^8-\left(20(m-5)+4\binom{m-5}{2}\right)u^9\right]. \tag{1}
\]
In fact these are also exactly the arithmetic terms of *effective* order
at most eight, where the effective order of \(u^r h_A(G)\) is \(r-w(A)\).
This stronger assertion matters on groups of unbounded generator rank.

### Reduction to at most six vertices

Suppose the rank drops at \(p>3\) and \(r\le9\). Select \(r\) attack equations
forming a rational basis. In each color they form a forest. A nontrivial
linear dependence modulo \(p\) gives, in each tree of color \(j\), coefficients
\(\alpha_{vj}\) at its vertices by adding the signed edge coefficients incident
there. Their sum on the tree is zero. At every vertex
\[
  \sum_j \alpha_{vj} L_j=0,\qquad
  (L_X,L_Y,L_S,L_D)=((1,0),(0,1),(1,1),(1,-1)).
\]
Some \(\alpha_{vj}\) is nonzero by leaf elimination in the forests. In each tree
retain just the vertices with nonzero coefficient for that color, as a single
block, omitting empty blocks. Every retained block has at least two vertices.
This is still a rationally independent system of block equations with a
nontrivial dependence modulo \(p\). Indeed, the span of a tree in one color
consists of all zero-sum coefficient vectors on that tree multiplied by its
direction. Restricting to a subset takes a subspace of this span, and the
original tree spans were in direct sum over \(\mathbb Q\). The coefficients
\(\alpha_{vj}\) give the dependence on the restricted blocks modulo \(p\).

If \(v\) is the number of remaining vertices and \(e\) the sum of \(|B|-1\)
over retained blocks, pairwise invertibility of the directions gives at least
three active colors at every vertex. Hence
\[
  \tfrac32 v\le \tfrac12\sum_B|B|\le e\le\min(9,2v-2).
\]
The last bound uses translation invariance. Consequently \(4\le v\le6\).
When \(v=4,6\), all blocks are pairs and every vertex has precisely three
colors. When \(v=5\), \(e=8\) and there is either one vertex with four
colors and all blocks are pairs, or one triple block and all vertices have
three colors.

We may exclude any pair of vertices sharing two colors in this restricted
system. The two equalities identify the points over both fields, so collapsing
the pair decreases both ranks by two. For \(v=4\) it leaves fewer than four
vertices. For \(v=5\) it leaves four. For \(v=6\) it leaves at most five
with rational rank seven. Thus, treating \(v=4,5,6\) in this order, each case
is excluded by the preceding bounds and the four-vertex case proved next.
The same reduction works for the collapsed equations, since one can discard
loops and repeat the rational basis selection.

### The cubic graphs

In a graph of pair blocks with three distinct incident colors at each vertex,
the dependence is an equilibrium of nonzero edge coefficients. At each vertex
the signed incident coefficients are a multiple \(z_v\) of a fixed triple
\((\lambda_{v,f})_{f\ni v}\) giving the unique relation on the three colors.
Take the primitive integral triple. All absolute values are one except that
at a vertex using both diagonals the lone axis has absolute value two. Across
an edge \(f=vw\),
\[
 z_w/z_v=-\lambda_{v,f}/\lambda_{w,f}.
\]
Over either field, consistency is equivalent to the product of these ratios
being one on the fundamental cycles of a spanning tree, by propagating a
single nonzero value. A product on a cycle of length \(l\) is \(\pm 2^k\) with
\(|k|\le\lfloor l/2\rfloor\). Indeed each positive unit of exponent comes at
a transition from diagonal to axis, and each negative unit at the reverse
transition. The numbers of transitions of the two kinds agree.
On triangles, consistency modulo \(p>3\) therefore implies rational
consistency. This already excludes \(v=4\), since the graph is \(K_4\) and
a star has triangular fundamental cycles.

For \(v=6\) the complement is a union of cycles, so the graph is either
\(K_{3,3}\) or the triangular prism.

* In \(K_{3,3}\), the first row and column of the \(3\times3\) color array
  give a spanning tree with square fundamental cycles. A square with
  \(|k|=2\) must alternate axes and diagonals, and the unused incident edges
  at one opposite pair of vertices must both be diagonals, those at the
  other pair both axes. Thus the two edges outside the square in the
  remaining column use both diagonals, and the two in the remaining row
  both axes, or conversely. No color remains for the last entry. Hence
  \(|k|\le1\) on every square and consistency lifts to \(\mathbb Q\).

* In the prism, each triangle separately admits rational multipliers by
  the triangle test. They yield three nonzero coefficients on its outgoing
  matching edges, whose weighted direction vectors sum to zero by adding
  the vertex relations. Thus these three colors are all distinct or all
  the same. If distinct, the relation is unique up to scale. Rescale one
  triangle to give opposite coefficients on the matching edges, obtaining
  a rational dependence. If all the same, the outgoing triple on each
  triangle is proportional to a permutation of \((-2,1,1)\). To see this,
  take the common color to be \(X\) using coordinate interchange, negation
  of one coordinate and \((x,y)\mapsto(x+y,x-y)\). These maps permute
  the colors up to unit multiples, with one common rescaling on the three
  outgoing edges. The internal edges use \(Y,S,D\) once each. Matching
  their coefficients makes the three vertex multipliers equal in absolute
  value, and the outgoing magnitudes are \(2,1,1\) with sum zero after
  signs. For \(p>3\), two such triples are proportional modulo \(p\) only
  when the exceptional entries align, since the equal pair is unique.
  Therefore they are proportional over \(\mathbb Q\) too. Here the rational
  multipliers on each triangle can be chosen as signed powers of two,
  so reduction modulo \(p\) recovers its unique equilibrium up to scale.

In every case a rational dependence contradicts the choice of the restricted
system. This excludes both cubic cases.

### The five-vertex case

Now \(e=8=2v-2\), so the only rational solutions are translations. A rank
drop modulo \(p\) gives a nonconstant solution. All five points in such a
solution must be distinct. Indeed, if two coincide, imposing this coincidence
and collapsing the pair leaves a rationally rigid system on four points
with a nonconstant solution modulo \(p\), contrary to the four-vertex result.

If there is a triple block, each vertex in it must be connected by a pair
block to each vertex outside it, as no pair can share two colors. This uses
all six pair blocks. Normalize the triple line to \(X=0\). A point \((a,b)\)
off that line attacks the three points at heights \(b,b+a,b-a\). Both
outside points are off the line because their three attack colors are the
other three, and their heights \(b\) coincide by averaging. Their first
coordinates are opposite. The whole pattern then lifts to rational points
with the same assigned equalities by replacing \(a\) by \(1\) and \(b\) by
\(0\), which contradicts rational rigidity.

With only pair blocks, the graph has degrees \(4,3,3,3,3\), hence is a wheel.
Translate its center to zero and write its rim points, indexed by spoke
colors, as
\[
 X:(0,a),\quad Y:(b,0),\quad S:(c,-c),\quad D:(d,d).
\]
A rim edge uses neither of the two spoke colors at its ends. The possibilities
for its equation are
\[
 \begin{array}{c|cc}
 XY & a=b & a=-b\\
 SD & c=d & c=-d\\
 XS & a=-c & a=-2c\\
 YS & b=c & b=2c\\
 YD & b=d & b=2d\\
 XD & a=d & a=2d .
 \end{array}
\]
If the rim has the edges \(XY,SD\), the two remaining equations require
a comparison of signed powers \(2^i,2^j\) with \(i,j\in\{0,1\}\).
Equality modulo \(p>3\) implies rational equality, again impossible.
The only remaining rim alternates the two classes of colors. Its equations
are
\[
 a=-2^i c,\qquad b=2^j c,\qquad b=2^k d,\qquad a=2^\ell d,
 \qquad i,j,k,\ell\in\{0,1\}.
\]
The closing equation is \((2^{i+k}+2^{j+\ell})c=0\). Thus \(p=5\) and
\(\{i+k,j+\ell\}=\{0,2\}\). There are exactly two assignments. For either
one the solutions over any admissible group consist of a free center and
\(c\in G[5]\), since multiplication by two is invertible. The probability
is exactly \(u^8g_5\). Modulo five, setting \(c=1\) gives
\((a,b,d)=(-2,1,-2)\) or \((-1,2,2)\). In both cases all points are
distinct and neither \(XY\) nor \(SD\) is an attack. No additional equality
on these five vertices holds in a nonconstant solution.

### Returning to the original partitions

Each restricted block was a subset of an original block in that color, so
the original equations contain the wheel equalities. In the rational
solution space of the wheel, identify the five vertices to a common point.
Every further equation involving an outside vertex now compares two
different free points. Two such equations are independent unless they
compare the same pair in the same color. Since the available extra rank
is at most one, there is either no such comparison or exactly one up to
this equivalence. If the original blocks required any extra equality among
the five wheel vertices, they would also identify all five points modulo
five. The possible one further comparison would then have the same rank
over both fields, contrary to the assumed rank drop. Consequently the
restriction of the original blocks to the five vertices is exactly the wheel.

There are \(\binom m5\) choices of the vertices, then \(5!\) ways of choosing
the center and assigning the four spoke colors, and two rim assignments.
The eight pair blocks have weight \(+1\) in total. An outside vertex may
join one block of any one color on the wheel, singleton blocks included.
For a block of size \(b\) this multiplies the weight by \(-b\), summing to
\(-20\) per outside vertex across the four colors. Alternatively two outside
vertices may form a pair in any of four colors, giving weight \(-4\) per
pair after summing colors. In each extension the probability acquires
exactly one factor \(u\). These configurations have a unique wheel, since
each outside vertex has at most one active color. This proves (1) for
the ordinary degree cut.

### Uniform version of the rank bound

The separation lemma alone allows terms of ordinary degree ten with
\(w(A)=2\) in \(H_6\). A general observation excludes them. For every
system of rational rank \(r\ge10\), its rank modulo any \(p>3\) is at
least nine. Indeed, if the rank modulo \(p\) were at most eight, any
nine rows of a rational basis would have a rank drop and would contain
a wheel in the sense proved above. That wheel has rank seven modulo
\(p=5\), with only one free scalar besides translation. Over the rationals
its five vertices coincide. After identifying them, the remaining equations
have rational rank \(r-8\ge2\), so there are two comparisons of free points
using different pairs or different colors. These comparisons stay independent
modulo \(p\), by pairwise invertibility. Their restrictions to the subspace
where the wheel vertices coincide therefore give at least two more ranks
beyond the seven of the wheel. This contradicts the assumption.

By Smith reduction, \(r-w(A)\) is exactly the minimum of the ranks modulo
\(p>3\). Hence all ordinary degrees at least ten have effective order at
least nine, as claimed. This argument applies to any number of vertices.

## Passage to the third relative coefficient

In particular the arithmetic parts of \(H_5,H_6\) through ordinary degree
nine are respectively \(240g_5u^8\) and
\(g_5(1440u^8-28800u^9)\). By the connected proof's formula (1), the
arithmetic part of \(W_5\) is \(240g_5u^3\), and in \(u^6 W_6\) one must
subtract
\[
 6(1-5u)^4\,240g_5u^8
\]
from the arithmetic part of \(H_6\). Both degrees eight and nine cancel.
The same conclusions hold for \(C_5,C_6\), since \(C_1=0\) and all
smaller components are arithmetic-free. For \(m=7,8\), the filtration
already excludes arithmetic at ordinary degree three. Higher components
are within the error by the connected estimate.

On cyclic groups the \(h_A\)'s are bounded for fixed \(A\). In the normalized
sparse series the only arithmetic term through order three after extracting
the Gaussian is therefore
\[
 \frac{240}{5!}\,g_5 t^5 u^3=2\gcd(n,5)t^5u^3 .
\]
All operator corrections and products with other positive-order terms
raise its order. At \(t=1\) the third relative coefficient is
\(c+2\gcd(n,5)\) for a rational constant \(c\), with two values differing
by eight on \(n=5^k\) and \(n=7^k\). This proof does not evaluate \(c\).

On general abelian groups \(g_5\le n\). By the uniform rank bound above,
all terms of ordinary degree at least ten in \(H_6\) are \(O(u^9)\),
hence \(O(u^3)\) after division by \(u^6\). Components beyond size six
already cost \(O(u^3)\) by the connected estimate. This recovers
\(2|G[5]|t^5u^3\) as the only extra term in the uniform second-order
expansion independently of the numerical recurrence.
