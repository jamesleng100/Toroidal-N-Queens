# Divisibility at the first possible order

This is an independent review of [the period theorem](../paper/periods.tex).
I found no defect in the stated polynomial-period result. Below I give
a stronger restriction on the powers of \(t\) that could interfere at
\(t=1\). The first appearance survives at \(t=1\) through order seven.
The conjectured single monomial fails at 23 and 25. My two-term answer
at 23 is \(492096t^9-8800t^{10}\), and at 25 it is
\(201960t^9-10240t^{10}\). The final section also computes two
coefficients for the elementary abelian group of order 25. The question
at arbitrary order remains open here.

## Checks of the stated results

For the partial count, mark \(l\) genuine cells and fill the remaining
\(n-l\) positions by independent labels. Conditional on no attack among
the genuine cells, each column has completion probability
\((n-l)!/n^{n-l}\). Division by \(p^4\), with \(p=n!/n^n\), gives
\(U_l^4H_l\). The genuine cells are ordered, yielding the factor \(l!\).
In the subtraction only \(\binom lm\) terms are marked, so dividing by
\(\binom nm\) gives the falling-factorial quotient also when \(m>l\).
The near-constant estimate uses the same binomial majorant as for \(n\)
positions, and away from the constant tuple the \(\eta n\) uniform
factors give a fixed exponential saving after choosing \(\gamma\).
The radial and volume estimates are unchanged. On the analytic disks
the extra cost per marked position is at most \(11/9<4/3\), so the
exponential summability used for the factorial remainder persists.
The apparent \(t^{-k}\) pole cancels because the falling-factorial
numerator has zero coefficient there for each \(m<k\). Each Euler
derivative raises the polynomial degree after Gaussian division by at
most two. The operator conversion is triangular with diagonal one, and
\(J_m(1,z)=1\).

For the arithmetic construction, each binary digit sends \(x\) to
\(2x+ba\), with unit pivots at both new points. Thus the last comparison
leaves exactly \(da=0\). In the opposite direction the contraction
argument preserves the order of a torsion element by injection when a
rationally independent comparison is added. Eliminating two unit pivots
and identifying the translation roots preserve the index group. The
greedy-basis sign argument at \(m=k+1\) also checks out. Each omitted
nonzero element in the reverse scan lies in the span of strictly later
basis elements. It consequently cannot be in the span of the disjoint
earlier part of the same independent basis. Finally a maximal supported
divisor \(e\) has Fourier coefficient exactly its indicator coefficient
divided by \(e\) at \(1/e\). An arbitrary period must be divisible by
all these maximal divisors. The binary lower estimate for the logarithm
of the period uses a valid valuation bound on each binomial coefficient.

## Removing split rows at first appearance

Write \(d=p^a\), \(p>3\), \(k=k(d)\), and \(m\ge k+1\). Consider the
coefficient of \(\mathbf1_{d\mid n}\) in \([u^{k-1}]C_m\), working in
the algebra of divisor indicators. The same exclusion of
split rows applies to every indicator for a multiple of \(d\).

In the connected four-partition formula, discard patterns having any
row present in at most two nonsingleton colors. Their centered integral
is identically zero by pairwise independence. For the remaining patterns
**only the unsplit term** in the expansion of the centered measures can
contribute. Indeed, with \(l\) split rows let \(h\) be the number of
components, \(v=m+l\) and \(r=m+k-1\). The exponent bound gives
\[
 k\le r-v+h=k-1-l+h,\qquad h\le l+1.
\]
Thus \(h=l+1\), and the split pairs form a tree joining the components.
Each component has nonnegative excess \(r_i-v_i+1\) by taking a
spanning tree. A single component must carry \(d\) because this is a
prime power. Its excess is at least \(k\), forcing all other excesses
to vanish.

If \(l>0\), choose a leaf component away from this distinguished one.
It has one split endpoint. Each of the two copies at a split row uses
at least one nonsingleton color because the original row uses at least
three. Thus this leaf component has at least two vertices. The
comparisons of a spanning tree are independent and give the whole
rational rank there. Some leaf of that spanning tree is an unsplit
vertex. In the columns of this vertex every comparison in the rational
span has direction proportional to the sole tree row using it. This
contradicts the three-color requirement, proving the assertion.

In particular the signs at successive possible powers alternate. To
see that discarding the patterns did not disturb the greedy-basis
argument, use individual comparison subsets, group by their rational
saturation and character as in the paper, then perform the greedy scan.
Whether a row sees at least three colors could in principle vary inside
a rational span. At this minimal excess, however, a connected system
with \(d\)-torsion and with all rows seeing at least three colors has
**every** comparison basis seeing at least three colors at each row.
The proof follows below. More explicitly, within a fixed saturation
and character, every spanning subset is connected whenever one is,
as the rational span detects connected components by their independent
translations. Every such subset still carries \(d\), since the character
of order \(d\) vanishes on it. The argument below only requires the
projection of the common rational span onto each row's two columns
to have dimension two. Thus whenever a single spanning subset passes
the three-color condition, all of them do. Consequently each saturation
and character contributes with just one sign or zero. Thus at first occurrence
\[
 [\mathbf1_{d\mid n}]P_{k-1,n}(t)
  =\sum_{m=k+1}^{2k-2}(-1)^{m-k-1} B_m(d)t^m,
 \qquad B_m(d)\ge0,\quad B_{k+1}(d)>0. \tag{1}
\]
The upper limit follows from the connected filtration since each such
term has width at least one. The same polynomial occurs in \(Q\).
An existing connected comparison basis of rank \(m+k-1\) with all rows
seeing at least three colors and with exponent divisible by \(d\)
already gives \(B_m(d)>0\) by the reverse greedy argument.

## The basis and contraction test

Choose any basis of the nonzero pattern above. Its index group maps
onto that of the original system, so its exponent is still divisible
by \(d\). The basis graph is connected since components could translate
independently otherwise. No vertex sees a single color, for then in
its two columns the entire rational span sees only this one direction.
Nor can a vertex see exactly two colors. In each of these two colors,
eliminate the vertex by keeping one comparison as a pivot and
differencing the others against it. All remaining rows are comparisons
on the other vertices. The two pivots together are invertible away from
two. The new system has rank \(r-2\) on \(m-1\) vertices. If it remains
connected this gives excess \(k-1\), impossible. If it disconnects, the
old graph had a cut vertex.

In fact there is no cut vertex in the basis graph. A cut separates
comparison systems sharing only the cut vertex. Their root-relative
variables are disjoint, so the ranks and excesses add and the index
group is the direct sum. One subsystem must carry \(d\). Every other
subsystem has excess zero and hence is a tree, by independence of the
basis. A leaf away from the cut vertex then sees a single color, which
was excluded. This proves the claim about two colors. There also cannot
be two comparisons on the same pair, as they would identify the pair
by two pivots invertible away from two and reduce excess by one.

The dimension of the rational solution space after translation is
\[
 f=2m-2-r=m-k-1.
\]
Call a basis edge movable if some rational solution gives its endpoints
distinct positions. When \(f>0\), some edge is movable by connectivity.
Contract any such edge by adding an independent comparison of determinant
one with its color and identifying its endpoints as in the paper.
The remaining \(r-1\) rows on \(m-1\) vertices are again an independent
connected basis of excess \(k\) carrying \(d\). Every untouched vertex
still sees at least three colors, and the merged vertex sees at least
two since the contracted comparison was the sole edge between its
endpoints. The same cut and pivot arguments exclude two colors. Thus
the contraction can be iterated. If any coefficient in (1) beyond
\(m=k+1\) is nonzero, one necessarily obtains a system on **exactly
\(k+2\) vertices** of rank \(2k+1\) with these properties and \(f=1\).
Conversely, such a basis forces the negative \(t^{k+2}\) term of (1).

## A quantitative obstruction to higher powers

Let \(T(b)\) be the maximum number of spanning trees in a connected
multigraph on any number of vertices with \(b\) edges. Consider a
one-dimensional system from the preceding paragraph, with the two
direction classes interchanged if needed so that \(b\le k\) rows are
diagonals. The exchange is invertible away from two.

If a diagonal is movable, contract it. The full determinant has only
\(b-1\le k-1\) diagonal rows, so the spanning-tree argument on either
axis gives \(d\le T(k-1)\). One can sharpen this further by requiring
the smaller contracted rank to be at most \((k-1)/2\).

Otherwise every diagonal has coincident endpoints throughout the
rational motion. Suppose the first coordinate varies, exchanging axes
if necessary. Deleting all \(Y\)-comparisons leaves exactly two connected
components. There are at least two as the first coordinate is constant
on each. There are at most two since independent translations of each
component in the first coordinate satisfy every comparison, and there
is only one dimension modulo global translations. Each vertex still
sees at least two colors, with no repeated neighbor. Thus each component
has at least three vertices. Each vertex also sees a diagonal, so the
two components have \(b_1,b_2\ge2\) diagonal edges.

Contract a crossing \(Y\)-edge. It is movable as the two first
coordinates differ. Now contract the \(X\)-forest for the determinant
bound. The graph of diagonal rows is the union of two graphs sharing
just one vertex, because no \(X\)-edge or diagonal crossed the cut.
Its tree count factors. In particular
\[
 d\ \le\
 \max\left(T(k-1),\ \max_{2\le b\le k-2} T(b)T(k-b)\right) \tag{2}
\]
is necessary for any higher power in (1). Here \(T\) is nondecreasing
by adjoining a leaf. If a side collapses to a single vertex the tree
count on it is one.

We have \(T(2),\ldots,T(6)=2,3,5,8,16\). For \(b\le4\) and \(b=6\)
the inequalities follow by the Laplacian bound
\((2b/r)^r/(r+1)\) with \(1\le r\le b\), taking integer parts.
For \(b=5\) the only remaining case is rank three, hence four vertices
with at least one missing pair. The weighted four-cycle and diagonal
calculation in [the index review](referee_index.md) gives
\(4a^2(5-3a)\le2000/243<9\). The examples are two parallel edges,
a triangle, a triangle with a doubled edge, \(K_4\) minus an edge,
and \(K_4\).

Consequently the right side of (2) for \(k=4,5,6,7\) is at most
\(4,6,10,16\), respectively. The full-rank counts in
[partial.csv](../experiments/partial.csv) and the smaller-degree index
bounds give \(k(5)=4,\ k(7)=5,\ k(11)=k(13)=6,\ k(17)=k(19)=7\).
For 17 and 19 the exclusion at \(k=6\) uses the six-edge tree bound.
The monomial assertion therefore holds at every one of these first
appearances, without any calculation on larger supports. The values
are as follows, using the coefficient of the **divisibility indicator**.

| \(d\) | \(k(d)-1\) | \([\mathbf1_{d\mid n}]P_{k(d)-1,n}(t)\) |
|---:|---:|---:|
| 5 | 3 | \(8t^5\) |
| 7 | 4 | \(164t^6\) |
| 11 | 5 | \(880t^7\) |
| 13 | 5 | \(48t^7\) |
| 17 | 6 | \(9312t^8\) |
| 19 | 6 | \(576t^8\) |

## The monomial assertion fails at 23

Here is a counterexample to the proposed monomial strengthening.
The ten rows below are comparison labels. Each column specifies
blocks by equality of its entries within that column. The column
order is \(X,S,D,Y\).

| Row | X | S | D | Y |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 2 |
| 1 | 1 | 0 | 1 | 0 |
| 2 | 1 | 2 | 0 | 1 |
| 3 | 3 | 3 | 3 | 0 |
| 4 | 4 | 3 | 4 | 3 |
| 5 | 5 | 5 | 3 | 3 |
| 6 | 4 | 5 | 6 | 1 |
| 7 | 5 | 7 | 7 | 4 |
| 8 | 8 | 7 | 6 | 0 |
| 9 | 8 | 9 | 7 | 2 |

Write \(y_i\) for the value of \(Y\)-block \(i\) and set \(y_0=0\)
by translation. The two parts on rows \(0,1,2\) and \(3,\ldots,9\)
each have a free first-coordinate translation. Eliminating the remaining
first coordinates leaves
\[
 y_1=2y_2,\quad y_1=3y_3,\quad y_4=-y_1-2y_3,\quad y_2=2y_4.
\]
Substitution gives \(23y_3=0\). Every row uses at least three
colors. Thus this is a connected comparison basis on ten vertices of
rank 17 and index 23. Contraction gives \(k(23)\le8\), with equality
by the seven-edge exclusion in [the index review](referee_index.md).
Equation (1) shows that the coefficient of \(\mathbf1_{23\mid n}\)
in \(P_{7,n}(t)\) has a strictly positive \(t^9\) coefficient and a
strictly negative \(t^{10}\) coefficient.

## A finite reduction for \(k=8\)

The following checks are for \(d>19\) and \(k(d)=8\). Every full
basis at this minimum has exactly eight axis and eight diagonal rows.
Otherwise the minority count is at most seven, and the two-graph
argument in the paper bounds the admissible part by 19. The proof of
that bound uses just the number of minority rows and works irrespective
of the total rank. Moreover, each color has between three and five
comparisons. Six axis rows of one color would leave at most two
diagonal rows to complete its tree. The Laplacian bound with eight
edges and rank at most two is at most \(64/3<23\). Apply the exchange
of classes to get the same conclusion for the other two colors.
Finally the smaller contracted rank is at most four, so every full
basis determinant has magnitude at most \(4^4/5=51.2\). The same
upper bound applies to the order of the admissible part before any
contraction. Thus a cyclic factor divisible by \(d>19\) contributes
exactly \(\varphi(d)\) characters of order \(d\), since an extra
nontrivial admissible factor would cost at least five.

For a basis with one motion, the minority class has exactly eight
rows, all immovable, by contracting a movable edge and applying the
preceding balance condition. Thus we are in the second case of (2).
After a color symmetry the sole motion is a relative first-coordinate
translation of the two components of the graph on \(X,S,D\), with
crossing comparisons in \(Y\). Its moving color is unique. Here
\(S=x+y,D=x-y\).

At nine or ten vertices the contributing patterns have **exactly**
the blocks generated by their basis. To see this first consider nine.
Any additional comparison outside the span of basis rows of its own
class would allow a basis exchange dropping a row in the other class.
This contradicts balance since the enlarged system still carries \(d\).
Within each class its two directions are independent. Thus an extra
comparison already follows from rows of its own color, so its endpoints
already belong to the same block. At ten vertices contract a movable
\(Y\)-edge, retaining all additional comparisons. The additional ones
must already be implied in each color after contraction. In \(Y\) this
merely identifies two vertices in the same block. In the other colors
the contraction joins just one vertex from each side, so it creates no
new block memberships within a side. An additional comparison of another
color across the sides would kill the rational motion. This proves the
assertion also at ten vertices. In particular all relevant four-partition
weights here have magnitude
\[
                         w^+=\prod_B (|B|-1)! .
\]
This argument applies to a pattern expanded from any individual basis
with three or more colors at every vertex.

### Enumerating all one-dimensional motions

[period_cut.cpp](../experiments/period_cut.cpp) separates the two sides
after deleting the moving color \(Y\). Each side has size \(s\ge3\),
with at least two colors of \(X,S,D\) at each vertex. There is no pair
in two common blocks, since the two comparisons are integral linear
combinations of basis comparisons and would allow identification with
loss of one excess. Let \(e\) count the independent \(X,S,D\) comparisons
on this side. Then \(e\ge s\) by counting incidences. Across the two
sides there are eight diagonal comparisons and at most five \(X\)
comparisons, so \(e\le s+3\). Each side has at least two diagonals,
leaving at most six for the other.

For each side the first three partitions are generated by discovery
in color order. At the first occurrence of a block its other vertices
may be any eligible later vertices already seen, plus fresh vertices
with consecutive names. This covers every connected pattern up to
labelling. All internal \(Y\)-partitions compatible with these blocks
are then generated by choosing the part of the least unused element.
A crossing \(Y\)-block identifies one of these parts in each side.
All choices of the \(b\) common parts and their orders are tried,
requiring every \(Y\)-singleton on a row with only two other colors
to participate.

For the determinant test take all \(Y\)-parts as separate variables,
identifying the common labels. A spanning tree on \(X,S,D\) solves the
first coordinates up to one translation per side by unit pivots.
The other \(r=e-s+1\) comparisons give a matrix on the \(h\) local
\(Y\)-labels. Discarding a common root column globally leaves a square
matrix precisely when
\[
       (h_1-r_1-1)+(h_2-r_2-1)=b-1 .
\]
Nonzero determinant requires \(0\le h_i-r_i-1<b\) on both sides.
Compute the vector of all maximal minors retaining the private columns
and a subset of the \(b-1\) common columns. After choosing complementary
subsets for the two sides, combine the vectors by signed Laplace
expansion. Each vector is normalized up to global sign, which preserves
the absolute result. The search for a larger side uses the possible
parameters on the smaller one to discard impossible combinations.
In a second pass all side patterns are recorded for the successful
vectors so that equality of vectors never discards multiplicities.

The only admissible orders above 19 in this search are 23 and 25.
Distributing the sides as \(3+7,4+6,5+5\), the maximal absolute
determinants found are respectively 24, 24, 25. At 25 one must also
rule out two factors of order five. This is done in the next check.

### Summing the ten-row terms and testing larger motions

[period_23.py](../experiments/period_23.py) joins the recorded side
patterns. It identifies isomorphic rows without any quotient by colors.
At each step select a remaining row with minimal ordered profile of
four block sizes and references to the first occurrence of these blocks
among earlier rows, branching at every tie. The least full history
determines the partitions completely. Each isomorphism onto that array
gives one minimizing history by invariance of the choices, so counting
the minimizing paths gives the row automorphism order \(a\).

To check exponent divisibility the program eliminates unit pivots
modulo \(d\). It requires a rank deficit of exactly one modulo the
underlying prime and all remaining entries zero modulo \(d\). At 25
a rank deficit of two modulo five would already cost a factor of 25
with exponent five, and order 125 is excluded by the determinant bound.

For every retained ten-row pattern try all possible inverse contractions.
Replace a vertex by two in a common block of the contraction color.
For every other color, divide the rest of its old block arbitrarily
between the two new vertices, giving two blocks each containing its
own new endpoint. They could not have had a second common block.
The two new vertices are interchangeable, so one binary choice can
be fixed. Each vertex must see at least three colors. Each inverse
system has one extra comparison and is rationally independent.
Indeed imposing the second identification coordinate and eliminating
the two coordinate differences recovers the original independent
system. Every possible eleven-row *basis* arises this way by contracting
a movable edge, since no extra links outside the basis blocks are
needed. The exponent test finds no successes. Iterated contraction
therefore excludes every larger support.

A ten-row orbit contributes \(-\varphi(d)w^+/a\). The answer for fixed
moving color \(Y\) is multiplied by four, by transitivity on colors and
uniqueness of that color. To obtain a lower bound for the nine-row sum
independently, contract all crossing pairs in these representatives
and take all eight color symmetries. Keep each resulting row orbit
once, again weighted by \(\varphi(d)w^+/a\), now with positive sign.

| \(d\) | Ten-row orbits for \(Y\) | \(t^{10}\) coefficient | Distinct nine-row orbits exhibited | Lower bound at \(t^9\) |
|---:|---:|---:|---:|---:|
| 23 | 52 | \(-8800\) | 688 | \(80608\) |
| 25 | 48 | \(-10240\) | 464 | \(58240\) |

In particular both divisors have \(k=8\) by contraction and the
seven-edge exclusion. Both first polynomials have two nonzero terms,
and both are strictly positive at \(t=1\). All other prime powers with \(k=8\) have only the lowest monomial, by the absence of
higher-motion witnesses in the same computation.

### Exact nine-row numbers

[period_nine.cpp](../experiments/period_nine.cpp) uses a different
enumeration on nine vertices. The two axis partitions give a bipartite
graph with an edge for each row, joining its \(X\)-block to its
\(Y\)-block. There are nine edges and ten vertices by balance. There
are no isolated vertices, no multiple edges and no component consisting
of a single edge. The last assertion follows from the requirement of at
least three active colors per row. The same holds for the two diagonal
partitions. The two parts of each graph have sizes \(4,6\) or \(5,5\)
after a possible interchange, by the three-to-five comparison bounds.

Generate the graph by sorted nonempty neighborhoods on the smaller
side, one for each vertex on the other side, using all nine edges.
Take the least such list under permutations of the smaller side.
The automorphism count preserving sides is the stabilizer of this
list under those permutations times the product of the factorials of
multiplicities of equal neighborhoods. Write \(M\) for \(9!\) divided
by that order, with a further factor of two for part sizes \(4,6\)
to include their exchange. Equal part sizes already have all choices
of which side is which. Write \(w\) for the product of
\((\deg v-1)!\) over the vertices.

For an axis graph and a diagonal graph try every bijection between
their edge sets. Disallow any row singleton in a color of each graph
and any pair of rows sharing a vertex in both graphs. The weight
contributed to the labelled total is
\[
                       \frac{M_1 M_2 w_1 w_2}{9!}
\]
per valid bijection. Indeed labelling both graphs independently assigns
one common row labelling per bijection in \(9!\) ways, before dividing
out the two automorphism orders. Interchanging the two graphs preserves
the admissible Smith group since the change of coordinates has
determinant two. This permits combining unordered pairs with multiplicity
two when distinct.

Use an \(X\)- and a \(Y\)-block as translation origins. Each remaining
diagonal comparison is a signed sum of two coordinate differences,
so the rank and torsion are read from an eight-by-eight determinant.
The code uses integer fraction-free elimination. Intermediate entries
are minors bounded by \(2^8\) by row norms. The individual graph weights
are at most \(5!3!\) and multiplicities at most \(2\cdot9!\), fitting
the signed 64-bit product in the program. The final accumulation uses
128 bits. At admissible order 25 the additional rank modulo five
distinguishes the two group types. The same test is included for 49.
The search visits 163 axis types and 9,496,006 compatible bijections
with the unordered graph-pair convention.

Combining all three programs gives the following **complete** list of
prime powers with \(k(d)=8\). Every prime power \(5\le d\le19\)
coprime to six was accounted for at smaller orders. The labelled
column here sums \(w^+\) before counting the characters.

| \(d\) | Labelled nine-row sum | \([\mathbf1_{d\mid n}]P_{7,n}(t)\) | At \(t=1\) |
|---:|---:|---:|---:|
| 23 | 8116899840 | \(492096t^9-8800t^{10}\) | 483296 |
| 25 | 3664362240 | \(201960t^9-10240t^{10}\) | 191720 |
| 29 | 137894400 | \(10640t^9\) | 10640 |
| 31 | 42577920 | \(3520t^9\) | 3520 |
| 37 | 1451520 | \(144t^9\) | 144 |

Thus through order seven the specialization \(t=1\) preserves the
joint period, namely \(6183948445675\) at order seven. The argument
does not establish this indefinitely. The two-term examples rule
out the general monomial conjecture and a termwise positivity proof.

## The separate elementary group of order 25

The same computations give
\[
 [u^7 h_{(\mathbb Z/5)^2}]C_9=307480320,\qquad
 [u^7 h_{(\mathbb Z/5)^2}]C_{10}=-958003200. \tag{3}
\]
The distinction from cyclic order 25 matters in the abelian
filtration. I give the split-row check separately, since the argument
for prime-power **exponent** does not directly apply to two elementary
factors.

Again discard at the outset any four-partition pattern with fewer than
three colors at a row. For each term in the expansion of its measures
to have this index group at rank \(m+7\), splitting \(l\) rows must
leave exactly \(l+1\) components. Indeed the bound at excess at most
seven is 19, whereas the required index is 25. The split pairs thus
join the components in a tree. Identifying any of the pairs along that
tree preserves the rank and index group by taking separate translation
origins at the identified vertices.

Suppose some split was used. Restore all but one, leaving two components
with the two copies of a single row \(v\). Each copy sees one or two
colors and at least one copy sees two. Every other row still sees at
least three. The component excesses add to eight. If one component
carries both elementary factors, the other has zero excess. It has at
least two vertices since its copy of \(v\) is active. A spanning tree
then gives the entire rank, contradicting the existence of three
colors at a leaf away from \(v\).

The remaining case has one factor of order five in each component.
Each must have excess at least four and hence exactly four. In the
component with a two-color copy of \(v\), deleting this copy leaves
a connected graph. Otherwise the branches at the copy have additive
excess and direct-sum index, so there would be a zero-excess branch
with a leaf away from the copy, again impossible. But now eliminating
the two colors of this copy by unit pivots away from two preserves the
factor of order five and reduces excess to three, a contradiction.
Thus the elementary group also comes exclusively from unsplit systems.

For the unsplit terms at both sizes choose a basis. Its index group
maps onto the pattern's index group. A contraction to full rank if
needed preserves the basis group by injection, and the resulting
determinant has magnitude at most 51. Thus the admissible part must
itself be elementary of order 25. The balance and common-block proofs
above apply verbatim using order at least 25 in place of a prime-power
exponent above 19. These proofs only need the original pattern to have
three active colors at each row. In particular a one-dimensional basis
has all the same color blocks as the original pattern before enumerating
its two sides. The row counts and minimum colors used by the programs
are therefore valid here as well. No cut-vertex exclusion for
a prime-power exponent is being invoked in this elementary case.

The nine-row code records this case separately under the key \(-25\),
giving the first number of (3). On ten rows the local rank test at
five in [period_23.py](../experiments/period_23.py) gives 21 orbits
for moving color \(Y\), with normalized total \(-264\) over all
colors. All of them have just one common \(Y\)-block between the sides.
This also gives a short check of the latter number. Splitting this
block apart removes one free comparison, so the two sides have
direct-sum index. Each must be a five-row wheel by the minimum
excess and vertex count, using the wheel classification in the paper.
Each wheel has labelled weight \(240\). In any prescribed color it
has two pairs and one singleton. Joining two blocks multiplies their
weights by \(-6,-2,-1\) for pair-pair, pair-singleton, and
singleton-singleton, respectively. The magnitude of the sum in one
color is \(4\cdot6+4\cdot2+1=33\). The two wheels are unordered, so
after division by \(10!\) the result is
\[
                   -\frac{1}{2}(240/5!)^2\cdot4\cdot33=-264,
\]
in agreement with (3). The decomposition into two wheels is unique since
deleting the joining block separates the wheels, and removing any
one of their internal pair comparisons leaves each connected.

## Reproduction

Run with assertions enabled from the project root.

~~~sh
g++ -std=c++17 -O2 -Wall -Wextra experiments/period_cut.cpp -o /tmp/tq-period-cut
/tmp/tq-period-cut > /tmp/tq-cut.out
python3 experiments/period_23.py /tmp/tq-cut.out
g++ -std=c++17 -O2 -Wall -Wextra experiments/period_nine.cpp -o /tmp/tq-period-nine
/tmp/tq-period-nine
~~~
