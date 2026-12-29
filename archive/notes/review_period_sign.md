# Referee report on the first divisors in the cyclic full-board count

## Verdict and exact periods

I find the first-occurrence claim in [period_sign.md](period_sign.md) correct through
\(k(d)=12\), conditional only on the expansion for the cyclic count and the finite
enumerations detailed below. In particular, for each such prime power
\(d=p^a\) with \(p>3\), the coefficient of \([d\mid n]\) in
\(a_{k(d)-1}(n)\) is **strictly positive**. The sign holds for the actual
full-board coefficient at density one. Positivity of the lowest power of the
density polynomial alone would not establish it.

I give a shorter sign proof below. It uses weights on unordered pairs and ordinary
connected components. It avoids the global correspondence with forests of
directed adjacencies, and handles all the exceptional cases by the same inequality.
There is also a small direct certificate for strictness at 25.

Use the normalization
\[
 T(n)=e^{-3/2}\frac{n^3(n!)^3}{n^{2n}}
 \left(1+\sum_{j=1}^J a_j(n)n^{-j}+O_J(n^{-J-1})\right),
 \qquad (n,6)=1 .
\]
Write \(L_J\) for the **least common period** of \(a_0=1,a_1,\ldots,a_J\),
using their extension by indicators of divisors coprime to six. Here is the
complete list through degree ten. The middle column gives the new prime powers
at that degree. Its entries are combined by least common multiple with the
preceding rows.

| \(J\) | New prime powers | \(L_J\) |
|---:|---|---:|
| 0, 1, 2 | none | 1 |
| 3 | 5 | 5 |
| 4 | 7 | 35 |
| 5 | 11, 13 | 5005 |
| 6 | 17, 19 | 1616615 |
| 7 | 23, 25, 29, 31, 37 | 6183948445675 |
| 8 | 41, 43, 47, 49, 53 | 190103424450275260925 |
| 9 | 59, 61, 67, 71, 73, 79, 83, 89, 109 | 15112958389093046031671966824863658775 |
| 10 | 97, 101, 103, 107, 113, 121, 125, 127, 131, 137, 139, 149, 151 | 72290017476545836059685617456801600433344823245422724562821125 |

In degree eleven the proof gives \(L_{11}=\Lambda_{11}\), the corresponding
polynomial period. The following new prime powers are certified there,
\[
 157,163,167,169,173,179,181,191,199 .
\]
This last list exhausts the possible **unbalanced** minima there. The enumeration
does not exhaust the balanced minima at \(k=12\). In particular, equality of
the two periods through degree eleven does not supply their exact numerical
value at degree eleven. No unrestricted survival statement follows here.
The periods refer to the coefficient vector. Whether every older prime power
still occurs in an individual later coefficient is a different question.

## From the expansion to a signed sum

I take the connected expansion in [connected.tex](../paper/connected.tex) and
[expansion.tex](../paper/expansion.tex) as input. The four colors are
\(X=x,Y=y,S=x+y,D=x-y\). A comparison equates a color on two points. A pattern
is a partition of the points in each color. For each nonsingleton block one
can use any tree of comparisons, since all such trees span the same integral
lattice. Write \(r\) for the rational rank, \(v\) for the number of vertices,
and \(h\) for the number of connected components including isolates. The
index group is the saturation of the comparison lattice modulo that lattice.
Say that a system carries \(d\) if the exponent of this group is divisible by
\(d\). Equivalently, it has a character of exact order \(d\).

Let \(k=k(d)\) be the minimum number of points besides a root for a full
rational rank system carrying \(d\). Full rank on \(k+1\) points means rank
\(2k\) after deleting the root's two coordinate columns. Put \(q=k+1\).
Every system carrying \(d\) has
\[
 r-v+h\ge k .
\]
Indeed, in any flexible connected component add a second comparison on
an edge whose endpoints differ in some rational solution, choosing the
second form with determinant a unit against the first. The new row is
rationally independent, so the old index group injects into the enlarged
one. Identifying the endpoints eliminates two unit pivots. The rank and
vertex count of the resulting system both drop by one from their original
values. Repeat to full rank and identify roots of different components.
Their relative variables are disjoint and their indices add directly.
The excess \(r-v+h\) is nonnegative already by spanning forests.

Write \(B_d(t)\) for the coefficient of \([d\mid n]\) at ordinary degree
\(k-1\) in the density polynomials of [periods.tex](../paper/periods.tex).
At this degree the coefficient is the same in both density polynomials and
the connected exponent. Indeed the degree-zero Gaussian has been removed.
Every other multiplier of positive degree would require a term carrying
\(d\) at a lower degree, since a prime power dividing a least common multiple
divides one factor. Smith reduction on cyclic boards counts characters
of exact order \(e\) as the coefficient of \([e\mid n]\). The same reasoning
excludes any multiple of \(d\) before degree \(k-1\).

For clarity, the connected expansion uses a centered row law, the difference
between the genuine four labels and four independent labels. Discard patterns
with a row active in fewer than three colors by pairwise independence.
Splitting \(s\) of the remaining rows into independent axis and diagonal
points gives \(v=m+s\), \(h\le s+1\), and ordinary degree \(r-m\).
At degree \(k-1\), equality \(h=s+1\) is forced and the split pairs join the
components in a tree. One component must carry \(d\) and all others have
zero excess. If \(s>0\), take a leaf component away from the one carrying
\(d\). Its sole split endpoint is active in at least one color. A spanning
tree there therefore has an ordinary leaf distinct from the split endpoint.
The tree rows span the whole rational row space by zero excess. At this
leaf they see just one direction, contradicting the three active colors.
Thus only the unsplit term remains.

It follows that \(B_d(t)\) is a sum over connected labelled patterns on
\(m\) points of rank \(r=m+k-1\), with three or more active colors at every
point, carrying \(d\). Each contributes
\[
 \frac{t^m}{m!}\,h_d\,(-1)^{\sum_F(|F|-1)}
 w,\qquad
 w=\prod_F (|F|-1)! ,
\]
where \(F\) runs over the color blocks and \(h_d\) is the number of
characters of exact order \(d\). The motion space consists of rational
solutions modulo translations and has dimension \(f=m-q\ge0\).
In the finite ranges here \(h_d=\varphi(d)\) for every system carrying
\(d\). The admissible index bound \((27/8)^{(k-1)/2}\) from
[index.tex](../paper/index.tex) is smaller than \(pd\) in each range of
the table, also at \(k=12\) for \(d\ge157\). For example the smallest
possible \(pd\) there is 2197. Thus the entire primary group at \(p\) is
cyclic of order \(d\).

### Signs and bases

Any rational comparison basis of a contributing pattern remains connected,
carries \(d\) by the quotient map to the original index group, and has
two-dimensional projection at each vertex. A cut vertex separates systems
with additive excesses and direct-sum indices upon rooting at the cut. All
but one would have zero excess, hence would be trees with a leaf away from
the cut, a contradiction. A vertex using just two colors can be eliminated
by one pivot in each and differencing the other incident comparisons.
The pivots are invertible away from two and the rest stays connected by
the absence of a cut. The excess drops by one, impossible. Two colors on
the same pair also allow identification with loss of one excess. This
last exclusion applies to the entire pattern by extending that pair of
comparisons to a basis.

Consequently every such basis uses at least three colors at every vertex.
Contracting along a movable basis edge as above preserves independence
of the remaining rows and the excess, and the merged vertex sees at least
two colors. The preceding argument therefore restores the three-color
condition. Full rank bases at the minimum themselves satisfy the projection
and connectivity hypotheses.

In particular, writing
\[
 B_d(t)=t^q\sum_{f\ge0}(-1)^f D_f t^f ,
\]
one has \(D_f\ge0\)
and \(D_0>0\). To see the signs even for dependent block equations,
expand the partition weights into signed comparison subsets. Group by
rational row space and character of exact order \(d\) on its saturation.
All spanning subsets of comparisons in this space killed by that character
qualify whenever one does, by the basis argument. Their alternating sum
has sign \((-1)^r=(-1)^f\) and positive magnitude. Indeed scan in a fixed
order and retain the elements increasing the rank. For a given resulting
basis, optional elements cancel in pairs. The basis obtained by a reverse
greedy scan has no such optional element in forward order, since each
omitted nonzero row lies in the span of strictly later basis rows.
This proves the sign claim. The argument below keeps dependent stationary
patterns explicitly, since positivity of each \(D_f\) alone cannot rule
out cancellation at one.

Finally, the period of a finite sum of divisor indicators is the least common
multiple of the supported divisors. Each divisibility-maximal supported
\(e\) has Fourier coefficient at frequency \(1/e\) equal to the indicator
coefficient divided by \(e\). It forces every period to be divisible by \(e\).
All the residues of an admissible common period occur along orders coprime
to six. More generally, if a second periodic extension has period divisible by two or
three, compare all admissible orders with their shifts by six times that period.
The first period then divides this difference, hence divides the proposed
period as well. This justifies the interpretation on admissible orders.

## A local proof of the sign at density one

Call the two classes of forms the axes \(X,Y\) and the diagonals \(S,D\).
A stationary basis has \(f=0\). It is balanced if its two class counts are
\(k,k\). Call a pattern exceptional if some basis can be reduced by
contractions of movable edges to an unbalanced stationary basis. The finite
calculations below establish two facts in the required ranges.

1. Exceptional patterns have \(f\le1\). Those with \(f=1\) have independent
   block equations. At \(f=0\) an unbalanced basis has at most one extra
   comparison between different blocks that can be added while retaining
   \(d\).
2. For independent block equations with the motion decomposition and class
   counts described next, deleting any one color leaves at most two connected
   components. This assertion applies even to patterns obtained by splitting
   or contracting vertices, provided they obey the same conditions.

### Motion decomposition

For a nonexceptional pattern, choose a comparison basis \(A\). On its motion
space the scalar displacements along edges of \(A\) span the dual by
connectivity. Each scalar measures displacement in the kernel direction of
the edge's color. Any basis of these scalars can be contracted in any order.
After each contraction the surviving scalars restrict to the kernel of the
one just contracted.

If a comparison outside \(A\) involves a basis row from the other class
in its unique expression, exchange the two. The common rows stay connected
since the original graph has no bridge. They therefore give the same
possible set of \(f\) contractions for the two bases. Their stationary
class counts differ, impossible. Within a class, the forms are independent
and a comparison follows precisely from connectivity in its own color.
Thus any choice of block trees gives independent equations.

In \(A\), the numbers from each class in any basis of the scalar
displacements are fixed by balance after contraction. Taking a maximal
independent subset from the axes first and then trying the diagonals first
shows that the two spans are complementary. Dually, motions are sums of
motions in one class at a time. For such a motion project the displacement
vectors onto the two kernel directions in that class separately. This
keeps all the other class's edges stationary and separates the two colors.
Hence the motion space is the direct sum of the four spaces supported on
one color each. For a color \(c\) let \(s_c\) be the number of ordinary
components after dropping that color. A motion supported on \(c\) translates
these components independently in the kernel of \(c\), up to global
translation. Its dimension is \(f_c=s_c-1\). The two class counts are
\[
 k+f_X+f_Y,\qquad k+f_S+f_D,\qquad f=\sum_c f_c .
\]

### A bound on inverse operations without cyclic orders

Consider independent block patterns with this motion decomposition and
these counts. In the graph with color \(c\) deleted, take a vertex \(v\)
in one component. Remove \(v\) and **all blocks through it**, including
their incidences between other points. Call the resulting pieces in its
old component \(P_i\), keeping isolated points.

If there are at least two pieces, partition them into two nonempty groups.
Replace \(v\) by one copy in each group, in the same \(c\)-block. For each
other color, attach each group's share of the old block to its copy.
This operation adds one rank and one point, preserves the index group,
and adds just one motion supported on \(c\). Indeed a relative translation
of the two groups in the kernel of \(c\) makes the copies coincide. In
coordinates adapted integrally to that primitive form, there is one unit
pivot and one free translation. The other old motions lift by copying
\(v\), and the formal number of tree comparisons increases by exactly
one. The two new vertices each see \(c\) and at least one other color,
so the projection and cut argument forces at least three colors at each.
In particular each individual piece meets at least **two** of the three
other colors at \(v\). This operation preserves the displayed class counts.
The reverse operation identifies two points in the same \(c\)-block in
different components after deleting \(c\). It preserves the other motion
spaces and erases one \(c\)-motion.

By fact 2, when \(s_c=2\) no further split is possible. When \(s_c=1\)
there can be at most two pieces at any vertex, since three or more could
be split apart successively. There is also at most **one** splittable
vertex for this color. To verify this last point, suppose both \(v,w\)
were splittable. Split \(w\) first. In the old graph with \(v\) and its
incident blocks removed, every piece at \(w\) away from \(v\) was connected
to \(w\). Each such piece was internally connected without using any
block through \(w\), and at least one of its two attaching colors at \(w\)
avoided \(v\), since a pair shares at most one color. When testing the
split at \(v\) in the new graph, project both copies of \(w\) back to
\(w\). Every remaining block projects inside an old component. The only
case requiring a check is a restriction of a block formerly containing
both \(v,w\) that now avoids \(v\). This restriction is on the side
away from \(v\), already connected to \(w\) as just proved. The projection
is onto all old vertices other than \(v\), so the component containing
\(v\) before removal can still be split at \(v\). That would create
three components, contradicting fact 2.

For a pattern with two components after deleting \(c\), count all unordered
pairs from opposite components in a common \(c\)-block of size \(b\),
with weight \(2/(b-1)\) per pair. A crossing block with side sizes
\(x,y\ge1\) contributes
\[
 \frac{2xy}{x+y-1}\ge2 .
\]
There must be at least two crossing blocks. With only one, the crossing
comparison is a unit pivot in the relative translation. The index splits
as a direct sum and the excesses add. Both sides have positive excess
by minimum degree at least two in their independent internal trees. Neither
could then carry \(d\).

In the reverse count, the contracted \(c\)-block has size \(b-1\).
For a possible split let \(x_j,y_j\) be the two tail sizes in each other
color \(j\), excluding the split vertex. Multiplying the weight ratio
of the expanded to the contracted pattern by the pair weight gives
\[
 \frac{2}{b-1}\,(b-1)
    \prod_{j\ne c}\binom{x_j+y_j}{x_j}^{-1}\le1 .
\]
The two pieces have an attaching color in common, giving at least one
binomial coefficient of size two or more. There is no hidden factor
of two here. With \(m\) points after contraction and a specified split
vertex, the reverse operation on labelled objects has
\(\binom{m+1}{2}2(m-1)!=(m+1)!\) choices of expanded labels. A forward
operation has \(m!\) choices of the contracted labels. These factors
cancel exactly with the exponential generating function normalization.

Consequently, when all patterns are nonexceptional,
\[
 4(f+1)D_{f+1}\le(4-f)D_f,\qquad 0\le f\le3 ,
 \qquad D_f=0\quad(f>4).
\]
In particular \(D_2-D_3\ge0\), \(D_4\ge0\). For strictness it suffices
that one stationary pattern lacks an inverse in one color, or that
every first lift has at least three crossing blocks. The latter replaces
4 by 6 in the estimate for \(D_1\). The same inequalities give positivity
on \(0<t\le1\) once strictness at one is known by either argument.

### Strictness for balanced minima

If a one-motion pattern has exactly two crossing blocks, the crossing
color may be taken to be \(Y\). Color interchange by the sum and
difference change of variables preserves the admissible part of the index.
Write the two side sizes as \(a+1,b+1\), so \(a+b=k\). The two internal
ranks sum to \(2k-1\). One side is rigid and the other has one motion.
After the first crossing eliminates relative \(Y\)-translation, the last
row equates the two gaps of the crossing labels. The square matrix after
discarding unused translations is block triangular. Its diagonal blocks
are the rigid comparison system and the other system completed by setting
its gap to zero, also a full-rank comparison system. If either block is
invertible at \(p\), the other alone carries \(d\), contrary to minimality.
Both determinants must therefore be divisible by \(p\). This already
excludes prime \(d\), since either block would carry it.

For 49 both costs \(a,b\) must be at least 5, and for 121 both at least 6.
For 125 one determinant is divisible by 25 and the other by 5, requiring
at least 8 and 4 respectively by the seven-edge bound below. These sums
are too large. For balanced minima at \(k=12\) the remaining composite
powers exceed 256. Both costs must be at least 4 and the product of
the two admissible determinants is at most
\(\max(5\cdot45,8\cdot24,16^2)=256\) by the tree bounds below.
The case 169 is treated with the exceptional list.

For 25, here is a stationary pattern on vertices numbered from zero.
Take exactly the nonsingleton blocks
\[
\begin{array}{c|l}
 X&08,14,257,36\\
 Y&05,123\\
 S&016,24,37,58\\
 D&45,678 .
\end{array}
\]
With vertex zero at the origin, the axis equations leave the sequence
\[
 (0,0),(a,u),(b,u),(c,u),(a,v),(b,0),(c,w),(b,z),(0,t).
\]
The sum equations give \(u=-a,w=-c,v=b-2a,z=c-a-b,t=b\).
The difference equations then give \(3a-2b=b+2c=a+3b-c=0\).
The determinant is \(-25\) and a two-by-two minor is \(-1\).
Deleting color \(D\) and then any vertex and all its incident blocks
leaves the other eight vertices connected. This can be checked directly
in the three short lists above. Thus this stationary pattern has no
inverse in \(D\), proving strictness without any ten-row enumeration.

### One inequality for all unbalanced cases

Use the following weight sums after removing the character count. Let \(I_{\rm bal}\)
be the sum of \(w/q!\) on labelled balanced independent stationary patterns,
and \(I_{\rm exc}\) the corresponding sum on unbalanced independent stationary
patterns **without extra comparisons**. At full rank the primitive modular
solutions, after rooting, differ only by units modulo \(d\), because the
primary group is cyclic of order \(d\). Thus every pattern has a unique
closure, obtained by adding all comparisons satisfied by this modular
solution. Each independent full-rank refinement of a given closure has that
same closure.

Every dependent closure contains an unbalanced basis by the exchange argument.
By fact 1, relative to such a basis the closure has just one extra comparison
between separate blocks. Those two blocks must be singletons. Otherwise
enforcing agreement would give at least two extra pairs in this color.
Hence the dependent closure has sign minus and exactly the same absolute
weight as this unbalanced refinement. Different labelled closures cannot
use the same refinement. Pair them off. Every other full-rank pattern is
independent, giving
\[
 \frac{D_0}{\varphi(d)}\ \ge\ I_{\rm bal}+I_{\rm exc}.
\]
This avoids estimating the weights of arbitrary splits of a dependent block.

The same inverse estimate bounds the nonexceptional part of
\(D_1/\varphi(d)\) by \(I_{\rm bal}\), since every such contraction is
balanced. Let \(E\) bound the exceptional part. All higher motion dimensions
are nonexceptional. In particular \(12D_3\le 2D_2\), and \(D_f=0\) for
\(f>4\). Thus
\[
 \frac{B_d(t)}{\varphi(d)t^q}\ge I_{\rm exc}-E
 \qquad(0<t\le1).
\]
The finite data give a strict positive margin in every case, including 169.

## Finite arithmetic checks

### Minimum ranks and class balance

For a full-rank basis, interchange the two classes if necessary so there
are \(b\le k\) diagonal comparisons. Contract the two axis forests
separately. The resulting two connected graphs have the same \(b\) edge
indices and ranks summing to \(b\). The reduced determinant is that of
the two reduced incidence matrices concatenated, with arbitrary relative
signs on the rows. Expanding over the first set of columns shows that
every nonzero summand has magnitude one, for a tree in the first graph
whose complement is a tree in the second. In particular the absolute
determinant is bounded by the smaller tree count. The possible factor of
two from interchanging the direction classes is harmless for divisibility
by \(d\).

Use \(T(b)\) for the largest tree count of a multigraph with \(b\) edges,
and the upper bound \((2b/r)^r/(r+1)\) at positive rank \(r\), obtained
by arithmetic-geometric mean on nonzero Laplacian eigenvalues. The bounds
needed for \(b=2,\ldots,8\) are
\[
 2,3,5,8,16,24,45.
\]
For ranks not immediate from that bound or \(\binom br\), these follow
from the small-graph arguments of [periods_review.md](periods_review.md)
and [period_sign.md](period_sign.md). At seven edges the only possible
admissible part above 19 of a two-graph determinant is 23. The smaller
graph rank is three and the graph must be \(K_4\) with an edge doubled.
An odd determinant of 23 would require exactly one of its 24 trees to
fail complementation. For either omission of a doubled copy, at least 15
of 16 trees of the resulting \(K_4\) must be bases of the binary dual
representation of the other graph. Its six columns would then be nonzero
and distinct in \(\mathbb F_2^3\), since every pair extends to at least
three trees. Their dependent triples and the triangles of \(K_4\) both
have four members, each edge appearing twice. They cannot differ by only
one replacement. This forces all 24 successes, excluding 23.

These bounds give the minimum costs and balance up to seven once existence
is checked. The following short witnesses use four digits per point in
the order \(X,Y,S,D\), with identical digits in a column imposing equality.
Using a star in each block and rooting the first point gives a square
matrix of determinant of absolute value \(d\) in each row.

| \(d\) | Pattern |
|---:|---|
| 5 | `0100 2201 1111 0012 1222` |
| 7 | `0300 1311 2322 1103 2213 0023` |
| 11 | `0200 1211 3302 2222 0013 1123 2333` |
| 13 | `0100 2201 3311 1212 0022 1123 2333` |
| 17 | `1200 2411 2302 0012 3403 0223 1124 0334` |
| 19 | `0200 3401 1102 3312 2413 0023 2224 1334` |

For larger \(b\), I checked the graph enumeration, the signs of the
determinants and the endpoint restriction in
[period_sign_pairs.cpp](../experiments/period_sign_pairs.cpp) and
[period_sign_ten.cpp](../experiments/period_sign_ten.cpp). The results
needed here are as follows. The middle column counts graph classes at
each eligible rank in increasing order of rank.

| \(b\) and cutoff | Graph classes | Determinant and minimum-point tests |
|---|---|---|
| 8 at 41 | 1 | Only 45 reaches the cutoff |
| 9 at 59 | 10, 11 | Absolute values 59, 60, 61, 63, 64, 65, 66, 69, 75. Both 59 and 61 require at least 11 points |
| 10 at 89 | 22, 74, 20 | 89 and 109 require 11 points. 97, 101, 103 require 12. 107 and 121 require 13. No 113, 125, 127, 131 |
| 11 at 157 | 3, 114, 110, 4 | The nine values listed above at degree eleven require 13 points. No 193, 197, 211, 223 |

For the last two lines only admissible prime powers in the tested ranges
are listed. The graph maxima bound the determinant by 135 and 225
respectively, so a multiple of a target in range must equal that target
in absolute value. In the last line the seven-vertex maximum 231
pairs with the six-vertex maximum 225. The other rank pair has smaller
maximum. The small-rank and loop exclusions follow from the Laplacian or
binomial bounds, using the preceding graph list when needed. A leaf
at eleven edges likewise reduces to a smaller list, justifying the
minimum-degree restriction there.

The graph generators enumerate nondecreasing degree sequences or lexicographic
multisets of pairs with that degree ordering. Their isomorphism checks use
all remaining degree-preserving permutations. The incidence minor routine
drops the last column and computes each signed minor by fraction-free
elimination. The signs in the pairing step consist of the permutation
moving the chosen first-tree rows to the front and the permutation sorting
the remaining rows by their matched edge indices. A Walsh transform tests
all relative signs. The profile pruning compares counts for each bit
pattern of membership on already matched edges with counts of complementary
memberships in the partner. Only the minimum of each pair of counts can
survive. The symmetry pruning for ten and eleven edges uses automorphisms
fixing **each** previously selected image, including arbitrary permutations
of parallel edges. Relabelling can reverse signs but all signs are tested.
Profile counts fit in a byte by the graph maxima. The signed sums and
integer minors remain well within their declared types.

Each match of edges needs two pairs of endpoint labels, one of two possible
matchings. Their union is a lower bound on the number of points of any
realization. Testing every matching is valid since its sign can be adjusted
by choosing \(S\) or \(D\). In the exceptional cases the minimum number
of distinct pairs already equals the full number of points, so there are
no unrecorded points or repeated labels to supply. The shortcuts after
finding \(b+1\) points affect only targets for which full lists of
exceptional patterns are unnecessary.

At \(k=8\), [period_nine.cpp](../experiments/period_nine.cpp) enumerates
all configurations above 19 by joining two bipartite graphs. A graph has
a vertex for each block of its two colors and an edge per board point.
Balance gives ten vertices. A rank of at most two in the contracted graph
gives at most \(64/3<23\) trees, so the part sizes can only be 4 and 6
or 5 and 5. The program tests 163 graph types and 9,496,006 compatible
bijections with the unordered graph-pair convention. It distinguishes
cyclic 25 from two elementary factors of five by rank modulo five.
This gives precisely the five new values claimed at degree seven.
At \(k=9,10,11\), and for the nine exhibited targets at \(k=12\),
[period_sign_witness.py](../experiments/period_sign_witness.py) supplies
full determinants. Its nonvanishing proper cofactor checks for
49, 121, 125 and 169 are essential. The graph tests exclude all smaller
costs and all omitted prime powers through \(k=11\).

### Exceptional patterns and the weight margins

The only unbalanced minima in range have \(b=k-1\). Normalize the minority
class to the diagonals and use the graph ordering in the enumeration.
There are at most four choices to restore, from class and axis interchange.
Both diagonal colors are already covered by the independent sign choices.
Let \(N_0,N_1\) be the numbers of resulting stationary row orbits with zero
or one extra comparison. Let \(W_0\) be the weight sum in the first group,
and \(N'\) the first-lift orbit count. Every listed orbit has trivial
automorphism group with colors fixed. Thus \(I_{\rm exc}\ge W_0\) already
before restoring the missing symmetries. For the upper bound \(E\) use
four times the first-lift weight sum.

| \(d\) | \(N_0\) | \(N_1\) | \(W_0\) | \(N'\) | \(E\) |
|---:|---:|---:|---:|---:|---:|
| 59 | 44 | 24 | 168 | 4 | 32 |
| 61 | 48 | 12 | 176 | 4 | 32 |
| 97 | 52 | 32 | 246 | 0 | 0 |
| 101 | 54 | 12 | 200 | 4 | 32 |
| 103 | 12 | 16 | 48 | 4 | 32 |
| 157 | 338 | 128 | 1872 | 16 | 256 |
| 163 | 60 | 28 | 272 | 0 | 0 |
| 167 | 30 | 20 | 92 | 0 | 0 |
| 169 | 32 | 8 | 128 | 0 | 0 |
| 173 | 12 | 4 | 48 | 0 | 0 |
| 179 | 16 | 12 | 56 | 0 | 0 |
| 181 | 12 | 8 | 48 | 0 | 0 |
| 191 | 4 | 0 | 8 | 0 | 0 |
| 199 | 8 | 0 | 16 | 0 | 0 |

The inventory in
[period_sign_unbalanced.py](../experiments/period_sign_unbalanced.py)
reverses **arbitrary** movable edge contractions here. It splits one point
into two agreeing in the edge color and allocates every other incident
block tail freely between the two copies. Each copy must see two more
colors. This includes every possible predecessor, since the contracted
endpoints cannot have shared another block. The new block equations are
independent, as identifying the endpoints with one more comparison
recovers the old system by two unit pivots.

The modular stress filter is necessary. A left relation modulo \(p\)
on the new equations projects to the old one by adding the two copies'
block labels. This is injective, since zero projection forces all untouched
labels zero, then all nonshared labels on the copies zero by block sums,
and finally the shared labels zero by the two point equations. Equilibrium
against the kernel of the shared color is exactly the scalar test in
the program. The rank test after filtering also checks the last row
modulo 169, which a test modulo thirteen alone could not replace.

An extra comparison preserving \(d\) at the same rational rank must be
in the original row lattice localized at \(p\). Otherwise its image
would quotient the cyclic primary group of order \(d\) by a nonzero
subgroup. Hence membership in the modular row span is necessary. At
full rank it is sufficient by the unique primitive kernel up to units.
Counting only comparisons between distinct blocks is correct because
all the other comparisons are already generated integrally. The first
lifts have no extras, and the second lifts are empty. This proves fact 1,
including the exclusion of every larger exceptional basis by successive
contraction.

I independently repeated the split tests without the stress filter or
initial row-orbit reduction. The emitted lists have 2,472 raw records,
including 764 with an extra comparison. For each lift candidate I formed
rows joining successive occurrences in each block and performed elimination
by arbitrary unit pivots with both row and column interchanges. In the
only nonprime case, I retained a one-row deficit only if the residual
row vanished modulo 169. Reduction against the same pivots tests extra
comparisons. Of 65,336 first candidates, 160 succeeded counting duplicate
records. They give the 32 first-lift row orbits in the table and have
no extra pairs. None of 2,448 second candidates succeeded. This checks
the pruning independently of the stress calculation. The direct test
can be reproduced by enumerating the same allocations, fixing the first
tail incidence on the first copy to quotient the pair interchange,
and replacing the stress filter by the modular elimination just described.

### Why one color cannot have three components

For a system with the decomposition and counts above, take the deleted
color to be \(Y\). Contract all other motion dimensions first. This keeps
the number of components after deletion of \(Y\) unchanged. The
remaining motions are relative first-coordinate translations and there
are \(k\) diagonal comparisons. Each side of the cut has at least three
points by the two remaining active colors per point and the prohibition
on double comparisons. Each point sees a diagonal, so each side has at
least two diagonal comparisons.

Use a tree of \(Y\)-identifications between sides to obtain a full basis.
The graph on the diagonal edges after contracting the \(X\)-forest glues
the side graphs at single vertices along this tree. Its tree count is
their product. Thus, with \(b_i\ge2\) diagonal rows on the sides,
\[
 d\le\prod_i T(b_i),\qquad \sum_i b_i=k .
\]
For two or more sides the bounds for \(k=4,5,6,7\) are respectively
4, 6, 10 and 16, so no motion occurs there. For three or more sides
at \(k=8,9,10,11,12\), the bounds are 20, 32, 64, 96 and 180.
One may combine sides to reduce to three factors by gluing graphs at
one vertex. The only cases needing an extra test at the relevant lower
cutoffs are the following.

* At \(k=10\), \(d=59,61\), the partition must be \(2+2+6\).
  The two pairs must be parallel and the core must be \(K_4\), the only
  six-edge graph with at least 15 trees. The four choices of one edge
  in each pair give four groups of 16 complementary-tree tests. A group
  cannot have just one failure. A four-vertex quotient other than \(K_4\)
  has at most 13 trees, and two families of 16 trees of \(K_4\) or
  their complements cannot differ by one replacement since each edge
  appears eight times. Thus one group is perfect. Fix that group, and
  reverse the two contractions of its paired edges on the partner graph.
  They are disjoint or form a two-edge path. Labellings of the two cores
  may be fixed using the opposite-edge bijection of \(K_4\), because the
  four triangles determine the vertices up to permutation. Trying all
  lifts of the six edges and both other pair edges gives 20,475 cases
  in [period_sign_triples.cpp](../experiments/period_sign_triples.cpp).
  None has odd overlap at least 59. Parity is necessary since the
  determinant is a signed sum and is a nonzero multiple of the target
  of absolute value at most 64.
* At \(k=12\) and \(d\ge157\), the partition \(2+4+6\) would require
  the factors 2, 5, 16. Fix any tree in the four-edge factor. Contract
  its two complementary edges in the partner graph. One of the two
  choices in the parallel pair must now give a perfect group of 16,
  since the total deficit is at most three and a single loss is
  impossible. On five vertices the remaining six edges therefore form
  \(K_4\) plus an isolate or a split \(K_4\) with new vertices \(u,v\)
  of degrees one and two. In the former case a different successful
  contraction merely joins the isolate. In the latter label the three
  other vertices \(A,B,C\), with \(u\) adjacent only to \(A\).
  Identifying neighbors gives a loop and at most eight successes.
  Identifying \(v\) with \(A\) gives a leaf and a triangle of multiplicities
  \(2,2,1\), again only eight. Identifying \(u\) with \(B\) or \(C\)
  replaces one edge of \(K_4\) by a parallel copy of another. Eight of
  the old trees omit the replaced edge and four using it still work.
  Thus any imperfect choice loses at least four. All ten groups would
  have to be perfect, forcing even determinant, impossible at most 160.
* The remaining case \(2+2+8\) has a core with at least 40 trees. One of
  the four pair choices has at least 40 successes. Both this core and
  the contracted partner core then have five vertices. The lists of
  loopless eight-edge graphs reaching 40 trees have three classes on
  five vertices, with 40, 40 and 45 trees, and none on six vertices.
  The other ranks are excluded by the elementary bounds.
  [period_sign_large_triples.cpp](../experiments/period_sign_large_triples.cpp)
  tests the two cores under every edge bijection and records the possible
  signed minors for each complementary family. It lifts the two contracted
  edges as disjoint edges or a path, trying all ways of distributing
  the incidences of the core. For each lifted four-edge forest a partner
  completion requires two distinct pairs of its three components, so
  the program's use of the sums of component labels is injective on
  the three possible pairs. The sign on the two selected pair indices
  \(i,j\in\{0,1\}\) is \((-1)^{i+j}\) up to a common sign, since the
  two copies in each parallel pair may be oriented equally. The core
  sign includes both the row permutation and the sum of the chosen row
  indices. The enumeration gives 12,099 lifts, 5,335,659 tests, 592 surviving odd overlaps
  and 4,736 sign checks. The only odd absolute determinants at least 157
  are 159, 165 and 171. None carries a target in range.

This proves fact 2. In particular the inverse bound is valid even when the
stationary pattern being split belongs to a closure with extra comparisons.
It was derived for its own block equations and did not assume that its
closure was independent.

## Additional balanced witnesses at degree eleven

A small check of one-point extensions of the 12-point certificates also
gave the following further **balanced** first appearances in degree eleven.
These provide a lower bound only. The complete lists through degree ten
above are unchanged.

| \(d\) | Pattern, with digits in the order \(X,Y,S,D\) |
|---:|---|
| 193 | `0000 0111 1222 1333 2404 2530 3645 3552 4165 4324 5461 3710 5246` |
| 197 | `0000 0111 1222 1333 2404 3530 4245 4552 5165 5324 6461 4610 2370` |
| 211 | `0000 0111 1222 1333 2404 2530 3245 4552 5165 5324 6461 3610 4046` |
| 223 | `0000 1111 2222 2333 3404 3530 4245 4552 5165 5324 6461 4610 0671` |
| 227 | `0000 0111 1222 1333 2404 2530 3245 3552 4165 4324 5461 3616 0756` |
| 229 | `0000 0111 1222 2333 3404 3530 4245 4512 5155 5324 6451 1066 2626` |
| 233 | `0000 0111 1222 1333 2404 3530 4245 4512 5155 5324 6451 2066 3665` |
| 251 | `0000 0111 1222 1333 2404 2535 3246 3552 4166 4324 5461 3610 6045` |
| 271 | `0000 0111 1222 2333 3404 3530 4245 4512 5155 5324 6451 1663 2566` |
| 283 | `0000 0111 1222 1333 2404 2535 3246 3552 4166 4324 5461 3610 6055` |

In each case I checked a determinant of absolute value \(d\) by integer
elimination on the generating comparisons. Equivalently, use a star
on each block and remove the first point's columns. Each \(d\) is prime,
and the eleven-edge test excludes smaller costs and any unbalanced minimum.

## Scope of the computation review

I reviewed the source and existing outputs for the finite tests. Fresh
runs covered the witness file, the eight-, nine- and ten-edge pairing
tests, the small triple test, the nine-point and cut enumerations, and
the separate direct check on all emitted unbalanced records described
above. I used the previous successful run for the larger triple and
eleven-edge tests. I stopped a redundant repeat when the investigation
was closed. For reproduction use the assertions in
[period_sign_check.sh](../experiments/period_sign_check.sh) and the
commands at the end of [periods_review.md](periods_review.md).
The local proof of strictness at 25 is independent of the ten-point sum.

I recommend retaining the distinction between the partial-density theorem,
the proven range of full-board survival, and the numerical list of joint
periods. The two-term first polynomials at 23 and 25 in the preceding
review illustrate why specialization requires a sign argument.
