# Leading terms at order six

The [odd and even leading identities](lead12.md) reduce the calculation
to the weights of irreducible closed systems, called atoms in that note.
This note gives a smaller search for the odd atoms. It also checks the
possible rational rank increase of the characteristic-five closures
on eleven rows, which matters for isolating the arithmetic term.
The [structural proof](#a-rank-bound-without-testing-the-odd-closures-individually)
uses only the even scalar test through six rows. The [short formula](#a-formula-replacing-the-attachment-search-through-thirteen-rows)
allows an independent evaluation without generating any attachments.

## Eleven and twelve rows in small characteristic

Put \(g_p=|G[p]|\) and write \(C_m^*\) for the generic coefficient
obtained by setting every arithmetic factor equal to one. I obtain
\[
\begin{aligned}
 \frac{[u^6]\bigl(C_{11}-C_{11}^*\bigr)}{11!}
    &=20648(g_5-1)+3040(g_7-1),\\
 \frac{[u^6]\bigl(C_{12}-C_{12}^*\bigr)}{12!}
    &=16232(g_5-1)+\frac{32}{3}(g_7-1).
\end{aligned}
\]
Here the degree is ordinary, and the second line agrees with the
[separate even calculation](referee_index.md). The generic leading
values at **degree five** are \(757415372313600\) and
\(-6651794788531200\), respectively. These are distinct from the
generic coefficients at degree six in the displayed differences.

For \(L_m(p)\) take the leading term on elementary abelian groups of
exponent \(p\), with \(L_m(0)\) denoting the characteristic-zero value.

| \(p\) | \(L_{11}(p)-L_{11}(0)\) | \(L_{12}(p)-L_{12}(0)\) |
|---:|---:|---:|
| 5 | 824202086400 | 7775153971200 |
| 7 | 121347072000 | 5109350400 |
| 11 | 0 | 0 |
| 13 | 0 | 0 |
| 17 | 0 | 0 |
| 19 | 0 | 0 |

### Excluding a contribution from two rank losses

For clarity, an elementary-group difference alone would also see an
ordinary degree-seven term with two \(p\)-torsion factors. The
[first-layer filtration](referee_index.md) identifies every term of
\(C_m\) with \(i-w_p(A)=\lceil m/2-1\rceil\) from the unsplit connected
systems of rank \(r_m=\lceil(3m-2)/2\rceil\) over \(\mathbb F_p\)
admitting row coverage. Here \(w_p(A)=\dim A[p]\).
For such a system its rational rank increase is \(w_p(A)\).

One way to see why the unsplit systems suffice is to append arbitrarily
many elementary \(p\)-summands to an arbitrary fixed base group. If a
connected system admits row coverage over some admissible group but
has \(t>0\) rows invisible to its characteristic-\(p\) stresses, delete
those rows. The stress dimension in characteristic \(p\) is unchanged.
For \(h\) components of the remaining rows, the remaining rank is at
least \(3(m-t)/2-h\). The deleted comparisons number at least
\((3t+2h)/2\). Indeed each deleted row uses at least three incidences
in a covering stress. A block crossing to the remaining rows with
\(k\) deleted incidences costs \(k\) comparisons, leaving at least
\(k\) units in the doubled count after charging nonzero incidences.
A component meeting just one deleted incidence forces its current
to vanish by summing the row relations, leaving two units. Thus the
original rank is at least \(3m/2>r_m\). At rank \(r_m\) with coverage
in characteristic \(p\), the appended elementary summands cover all
rows with probability tending to one. Every stress on the base group
then contributes. Smith reduction and independence on all base groups
give precisely the unsplit first-layer rule.

Adding the comparisons of the characteristic-\(p\) closure can only
increase rational rank. For a tree of atoms its rank over either
field is the sum of the ranks on the atoms plus one per join, since
translation makes each join independent. It therefore suffices to
bound the total increase for the atoms in the closure.

* A closed circuit has one-dimensional stress space. Its rank can
  increase by at most one. This applies also to simple cubic atoms.
  Through six rows the simple cubic counts over the listed fields
  agree with the generic counts. Every generic cubic stress reduces
  to a valid one, by the signed-power-of-two test. Hence an exceptional
  even atom needs at least eight rows. The collapsed pair is unchanged.
* For the odd atoms with a smaller circuit, the search below recomputes
  the rank of **every candidate closure** over the rationals using a
  second prime. For \(p=5\) the eleven-row search has 2339 such orbits.
  The rational ranks are 16 for 2180 orbits and 17 for 159 orbits.
  None has rank at least 18. Through nine rows the respective counts
  of orbits with a rank increase at sizes \(3,5,7,9\) are
  \(0,0,0,4\), each increasing by one. For the other listed primes no
  smaller-circuit candidate through eleven rows increases by two.
  There is no exceptional three-row atom, since this is a collapsed
  triple over both fields.

At most one odd atom occurs, and any exceptional odd atom needs at
least five rows. Two exceptional atoms would therefore use at least
\(5+8=13\) rows, or \(8+8=16\) with even atoms alone.
Consequently every first-layer contribution at eleven or twelve rows
has \(w_p(A)\le1\). At connected ordinary degree six the
[index bound](referee_index.md) gives \(|A|\le19\), allowing exactly
the six displayed primes as nontrivial possibilities. This proves
that the differences in the table extract the ordinary degree-six
arithmetic terms without contamination from higher powers.

## Generic coefficients on thirteen and fourteen rows

The two ordinary leading terms at degree six are
\[
 \boxed{[u^6]C_{13}^*=5508198974909030400,\qquad
        [u^6]C_{14}^*=-48634230651342336000.}
\]
After division by the respective factorials the contributions are
\(884564088\) and \(-3905096210/7\), with sum \(2286852406/7\).
They enter the order-six relative coefficient linearly. The connected
filtration excludes any arithmetic dependence in these two entries.

Write \(b_m\) for the sum of the signed weights of diagrams whose
closure is an atom. The new generic inputs are as follows.

| Rows | Closed circuits | Atoms with a smaller circuit | \(b_m\) |
|---:|---:|---:|---:|
| 11 | -2578625280000 | 3235256640000 | 656631360000 |
| 12 | 10472092646400 | 0 | 10472092646400 |
| 13 | 11459810550988800 | -10889938515456000 | 569872035532800 |
| 14 | -40757544885657600 | 0 | -40757544885657600 |

For each field, put
\[
 B(z)=\sum_{s\text{ even}} b_s z^s/s!,\qquad
 A(z)=\sum_{s\text{ odd}} b_s z^s/s!,\qquad
 f(z)=1-zB'(z),
\]
starting at two rows. By the [tree identity](lead12.md), \(T=f(xT^4)\)
has constant term one and
\[
 \begin{aligned}
 L_m&=m!\,[x^m]A(xT^4)
    =(m-1)!\,[z^{m-1}]A'(z)f(z)^{4m} && (m\text{ odd}),\\
 L_m&=-(m-1)!\,[x^m]T
    =-\frac{(m-1)!}{4m+1}[z^m]f(z)^{4m+1} && (m\text{ even}).
 \end{aligned}
\]
The [series code](../experiments/lead14.py) evaluates both sides
independently with rational arithmetic. It checks all earlier entries
in [the eleven- and twelve-row calculation](../experiments/lead12.out)
and [the even calculation](../experiments/lagrange.out).

## Separating the two kinds of odd atoms

Here is the reduction used by [the search](../experiments/lead14.cpp).
A circuit means a minimal nonempty incidence support of a stress. In a
rank-minimizing atom no nontrivial block incidence can be identically
zero on its stress space. In fact no proper nonempty subset of a
nontrivial block can have identically zero current sum. Splitting
there would retain all stresses, lowering rank by one and preserving
coverage. By the connected rank bound the result must be disconnected.
Reversing the split would be a single join, contradicting atomhood.

**One stress dimension.** Thus the atom itself is a circuit. No
strict refinement can preserve rank and coverage together, since
losing a comparison at fixed rank would leave no stress. For odd
\(m\) the identity
\[
 1=2r_m-3m+2
   =\#\{\text{quartic rows}\}+\sum_{B:\,|B|\ge2}(|B|-2)
\]
leaves just two cases, one triple among cubic rows, or one quartic
row with all pairs. A circuit with no extra forced comparison of
either type is an atom. Indeed deleting a pair edge cannot disconnect
by summing the equilibrium equations on a component. Deleting the
triple cannot disconnect either, since each resulting component must
meet at least two of its three incidences. The search counts these
closed circuits directly, with no need to store all their closures.

**Two or more stress dimensions.** There is a circuit using a proper
subset of rows. To see this, take a circuit. If it uses all rows,
its rank equals \(r_m\) by coverage, connectivity and containment.
The identity above applies to it, so for \(m\ge5\) there are at
least four cubic rows. Take an additional comparison of the atom
outside the circuit's blocks. It is already implied by the circuit
and gives an independent second stress when added. Choose a cubic
row away from its two endpoints. Its local relation is unique up to
scale, so subtracting a multiple of the first stress kills this
row and leaves a nonzero stress. Minimizing that support gives the
desired smaller circuit. At \(m=3\) the rank is four and translations
already account for the solution space, so the closure is a collapsed
triple containing a collapsed pair.

The [circuit extension argument](lead12.md) now applies starting
with this smaller circuit. The last step must attach new cubic rows
with three pins to an even atom. The pins have either three different
colors or one common color. Restore a cubic vertex with opposite
currents in the first case, and restore a triple in the second. These
are ordinary circuits. Conversely every accepted attachment contains
a stress supported on the old rows and hence cannot have only one
stress dimension if covered. This proves disjointness and
exhaustiveness, allowing the attachment list to be deduplicated
separately. The generic list on thirteen rows has 44618 candidates
up to row and color symmetries, before summing refinements.

### Structure and weights when there is more than one stress dimension

There is also a structural proof of the rank-increase bound. The
following description gives a closed formula for the refinement sum
of each odd atom. Write \(d\) for its stress dimension, and assume
\(d\ge2\). Call two rows coincident when their points agree in
all solutions. Equivalently, they share at least two colors and hence
all four. An atom without coincidences will be called simple.

**Coincidences.** If a coincident pair occurs, begin the circuit
construction at that pair. Its closure is a collapsed pair. This
must be the entire old system at the three-pin step. Indeed any
intervening two-pin extension would have split the old system along
a single join. The three pins have distinct colors, since each
old color has just one label. Restoring the cubic vertex therefore
shows that the atom is obtained by duplicating one vertex of a
simple cubic piece of size \(m-1\), or is a collapsed triple when
\(m=3\). Duplicating a vertex increases the rank by exactly two
over either field. Hence the rank increase between fields is at
most one.

For \(m\ge5\) the duplicated closure has three triple blocks and
a pair in the missing color. The scalar of the cubic stress must
be nonzero for coverage. The two duplicated rows split its local
current vector into two vectors satisfying the row equations, so
\(d=3\). Write \(w\) for the unsplit weight. The only possible
single splits are the missing-color pair and isolating one duplicate
in a triple. These have relative weights \(-1\) and \(-1/2\)
respectively. Splitting off any other row would kill the cubic
stress. For two splits one must isolate different duplicates in
different triples. Two zero coordinates at the same duplicate
would kill that row, and the missing-color pair split would set
that coordinate to zero at both duplicates. The six possible double
splits work, since specifying the two indicated independent
coordinates uniquely divides the local vector, with neither new
row zero. Thus the total is
\[
 w(1-1-6/2+6/4)=-3w/2=-12(-1)^{3(m-1)/2}.
\]
Each labelled cubic piece on the set after identification gives one
such atom for each choice of the duplicated pair of labels, with no
ambiguity since there is just one coincidence. The total contribution
from this class is \(-12\binom m2 b_{m-1}\).

**Simple atoms have \(d=2\).** For a row \(v\), let \(c\) be
the dimension of its image under stress evaluation. Thus \(1\le
c\le2\), with \(c=1\) at every cubic row. Suppose \(d>c\), set
the current at \(v\) to zero, and let \(R\) consist of all rows
identically zero on that kernel. Put \(t=|R|\), let \(a_R\) count
the quartic rows there, and let \(J\) be the nonempty complement.
The restriction to \(J\) has \(h\ge1\) components, stress dimension
\(d-c\), and admits row coverage.

Each component on \(J\) has at least three crossing incidences
on the \(R\) side, counted with multiplicity. A single crossing
block would contradict atomhood. If two blocks each had just one
outside incidence, summing the equilibrium equations on the
component would give the same color and opposite nonzero currents
in a stress nonzero on every nontrivial incidence. Summing the dot
products with the points would force equality of the two labels,
contrary to closure. For the number \(e'\) of comparisons removed,
the incidence count and the rank bound therefore give
\[
 2e'\ge3t+a_R+3h,\qquad
 2r_m+2c=2r(J)+2e'\ge3m+a_R+h.
\]
In particular \(a_R+h\le2c-1\).

At \(c=1\) this forces \(a_R=0, h=1\) and equality throughout.
The restriction to \(J\) is a closed even system of minimum rank.
The rows of \(R\) are cubic, all internal blocks are pairs, and
there are exactly three pins. Their internal pair graph is connected
since every component would require at least two pins by summing
the equilibrium equations. Thus their projected stress space is
one-dimensional, so this is the three-pin step already proved above.
In particular \(J\) is an even atom. Simplicity makes it a simple
cubic piece, hence \(d-c=1\), proving \(d=2\). This also shows that
a quartic row always has \(c=2\).

The case of all rows quartic is impossible. Here \(d\ge(m+1)/2\)
from \(2d-1=\#\{\text{quartic rows}\}+\sum_B(|B|-2)\) over
nontrivial blocks. Simplicity requires \(m\ge5\) in this case, so
\(d>2\). The bound \(t+h\le3\) leaves \(t=h=1\). Indeed
\(t=2,h=1\) would force \(2e'=11\), and \(t=1,h=2\) would force
\(e'=5\) at one row. Thus deleting one row removes four comparisons
and leaves a connected closed even system of minimum rank, with
stress dimension \(d-2\). It is a tree of simple cubic pieces,
each with at least four rows and stress dimension one. This requires
\((m-3)/2\le d-2\le(m-1)/4\), or \(m\le5\). At \(m=5\) equality
in the bound on \(d\) forces pairs only. Four matchings on five
vertices supply at most eight pairs, whereas ten are required.

**A short list of shapes.** Group the cubic rows by equality of the
kernels of their stress evaluations. There are \(g\) groups, each
equal to the set \(R\) for one cubic row in the preceding argument,
so each has odd size. Removing any one group leaves a simple cubic
piece. Its three crossing pins occur in distinct blocks. Indeed if
two were in one block, the third would have the same color by the
row equations and the same label by the dot product identity.
This would be a single join. Thus every non-pair nontrivial block
is a triple. Write \(a\) for the number of quartic rows. There are
\(3-a\) triples, since \(2d-1=3\).

Each triple contains one member of each cubic group, since after
its deletion only pairs remain. Each quartic row has one pair to
each group, since it loses exactly one incidence on deleting it.
Consequently if \(k\) pairs have two quartic endpoints and \(l\)
triple incidences are at quartic rows, then
\[
 l=(3-a)(3-g),\qquad 2k+l=a(4-g).
\]
The conditions \(0\le k\le\binom a2\), \(g\equiv m-a\pmod2\),
and the existence of a cubic row give
\[
 (a,g)\in\{(0,3),(1,2),(2,3),(3,2),(3,4)\}.
\]

A strict refinement may lose just one comparison, since \(d=2\).
For a pair it sets the current on that pair to zero. For a triple
it sets the isolated member's current to zero. This kills coverage
precisely when the chosen incidence is at a cubic row, or for a
pair when either endpoint is cubic. To see sufficiency, setting a
quartic incidence to zero cannot kill a quartic row, since its
evaluation has dimension two. If a cubic group vanished, the stress
would be the cubic stress on its complement. This is nonzero on
all remaining pairs, including the pairs left from triples.
The total refinement weight of a simple atom of this type is therefore
\[
 \boxed{w(1-k-l/2)=w\bigl(1-a(4-g)/2\bigr).}
\]
In particular the classes with one and two quartic rows cancel.

### A rank bound without testing the odd closures individually

For \(m\le11\), suppose a simple odd atom had rank increase at least
two. By the dimension bound just proved, it would have no rational
stress at all. Removing any cubic group must leave an exceptional
simple cubic piece, since a rational stress there extends by zero.
Every such piece has at least eight rows. Thus each group has size
at most \(m-8\). The list of shapes leaves only \(m=11\), with
either two quartic rows and groups of sizes \(3,3,3\), or three
quartic rows and groups of sizes \(3,3,1,1\).

A group of three rows has three internal pairs, hence forms a
triangle. It has a rational stress with nonzero currents at its
three pins. For distinct pin colors, restore one vertex to get
\(K_4\), whose valid scalar assignments in these characteristics
also work over the rationals. For equal colors restore a triple,
giving five comparisons on three rows and thus a nonzero rational
stress. Cubic propagation makes all the indicated currents nonzero.

* With two quartic rows there is one pair between them and one
  triple containing one row of each triangle. Use as free variables
  the three triangle scales and the pair current. The two equations
  at the first quartic row and the triple sum give only three
  scalar constraints. The other quartic equation follows by summing
  all row equations. This gives a nonzero rational stress.
* With three quartic rows all contacts are pairs, one from each
  group to each quartic row. At most one triangle uses a common
  color at all its pins. Otherwise a singleton group could use only
  two colors. Delete one triangle leaving a triangle with distinct
  pin colors. Contract the latter triangle to one cubic vertex,
  obtaining \(K_{3,3}\). Its stress over the original field follows
  by summing the triangle row equations. On six vertices every
  valid simple cubic piece here also has a rational stress. Expand
  the triangle again using its rational three-pin solution. This
  matches the prescribed currents after rescaling, by uniqueness
  of the relation on three different directions. Extending by zero
  on the deleted triangle gives a rational stress on the atom.

Both cases give contradictions. Together with the coincidence case
this proves the required bound using only the even scalar test
through six rows. In particular a covered characteristic-five
closure on eleven rows of rank sixteen cannot have rational rank
eighteen, even before summing the refinements.

### A formula replacing the attachment search through thirteen rows

The structural argument permits a second evaluation with very few
inputs. Let \(G(x)\) be the labelled exponential series of odd atoms
of stress dimension at least two, weighted by all their refinements.
With \(B\) as above, put
\[
 R(x)=(x-B'(x))/4.
\]
This counts cubic groups with three specified, distinct pin colors,
with sign \((-1)^{(t-1)/2}\) on \(t\) rows from their internal pairs.
Indeed restoring a vertex gives a simple cubic piece with specified
missing color, so the unsigned labelled count is \(D_{t+1}/4\)
for \(t\ge3\). The singleton group accounts for the first \(x\).

For groups with three ordered pins of one specified color let
\(S_\lambda(x)\) be the corresponding signed series, with \(\lambda\)
the ratio of the second pin current to the first. The third ratio is
\(-1-\lambda\). In both series use the three-edge-connected graphs
justified below, with an artificial vertex for equal colors.
Through the required sizes I obtain
\[
 \boxed{G(x)=\tfrac{16}{3}(R^3-x^3)+8x^2R+
               \tfrac89\sum_\lambda S_\lambda^3+x^3R^4.}
 \tag{1}
\]
The [short calculation](../experiments/lead14_short.py) uses only the
even inputs and matches every attachment weight. It generates the
small \(S_\lambda\) by placing the three ordered pins on fixed rows,
choosing each row's missing color, matching the remaining incidences
in each color, and testing all cuts and the scalar equations. It
restores the \(t(t-1)(t-2)\) placements of the ordered pins. Terms
through \(t=7\) suffice for thirteen rows since the other two groups
have at least three rows each. For eleven rows \(t=5\) suffices.
In characteristic zero the only ratios are \(-2,-1/2,1\), each
giving \(S_\lambda=-2x^3+6x^5-104x^7+O(x^9)\). For each tested
prime the three reduced ratios give the same first two coefficients.

Here are the details for (1). Connecting two groups by pairing their
three pins gives a three-edge-connected graph. A cut confined to one
group is excluded by the same property after restoring the artificial
vertex. A cut splitting both groups would need two internal edges
on each side. Indeed a split by one internal edge would require at
least two outgoing pins on both parts of a group. The result is
simple unless both groups are singletons. The same argument permits
replacing one cubic vertex of a simple three-edge-connected graph by
a group of distinct pin colors.

* For \((a,g)=(0,3)\), one member from each group forms each of the
  three triples. The group scales satisfy the three triple sums.
  Two free scales remain precisely when the three vectors of pin
  currents are proportional. For three distinct triple colors this
  is automatic. Choose the missing color in four ways and divide
  by \(3!\) for the groups. At most one singleton group is allowed
  to avoid coincidences. Including the triple weights \(2^3\)
  gives \(16(R^3-3x^2R+2x^3)/3\). Otherwise all triple colors
  must agree, and the three ratios \(\lambda\) must coincide.
  Now divide also by \(3!\) for the ordering of the triples. This
  gives \(8\sum_\lambda S_\lambda^3/9\).
* The shape \((3,2)\) cannot occur. The three quartic rows form
  a triangle. Each receives a pin in the color missing from the
  triangle and another in the color of the opposite edge. One of
  the two groups would have to use the missing color at least twice,
  hence at all three pins. Removing this group leaves the triangle
  receiving the opposite colors. At each of its three vertices the
  local relation on the same three colors would have to be scaled
  by opposite factors at adjacent vertices. This is impossible
  around the triangle in odd characteristic.
* At \((3,4)\) make a three-by-four array of pin colors, with one
  row per quartic vertex and one column per group. Each row is a
  permutation. Each column is constant or has three different colors.
  Two constant columns would force all four columns constant,
  requiring at least fifteen rows. Exactly one constant column is
  impossible. To see this, use color symmetry to take it to be \(X\).
  Normalize the relation on \(Y,S,D\) in the other columns to
  \((-2,1,-1)\), where \(S,D\) stand for the sum and difference
  directions. The second-coordinate equations at the three quartic
  rows each equate twice one scale to the sum of the other two,
  with a different doubled column in each row. All three scales
  are then equal, forcing zero current in the constant column.
  For four columns with distinct colors within each column, the
  equilibrium equations on the four group scales must have rank two.
  The short calculation tests the two remaining row permutations
  after fixing the first. It expresses each of the last two columns
  in the basis given by the first two at the first vertex, then
  checks these coefficients at the other vertices. Of the 24 pairs passing
  the distinct-color tests, the gcd of the discrepancies after
  clearing the first determinant is \(0,2,3,4\) respectively
  \(6,4,12,2\) times. The first determinant is a signed power of
  two. Thus in every characteristic above three, as over the
  rationals, there are six successes, giving \(24\cdot6=144\) arrays. After
  dividing by \(3!4!\) this gives \(x^3R^4\). The twelve pin
  pairs give positive sign.

The successful constructions are closed atoms. For three groups
their scale equations have rank one and use all three scales.
For four groups any two columns of the equilibrium matrix are
independent already on the first quartic row. In either case each
pin current is nonzero for some choice of the scales. Removing any
cubic group leaves a simple cubic piece. For the three-triple construction this joins the two
remaining groups. For the four-group construction this replaces the
three vertices on one side of \(K_{3,3}\) by the remaining groups.
The scale equations still admit a nonzero stress on all these
edges by proportionality in the first case and rank two in the second.
The projection onto this cubic piece is surjective. Its rank
difference from the full system is \((3t+1)/2\), already accounted
for by the \((3t-3)/2\) internal pairs and three pins of the deleted
group with one stress. Any two rows avoid at least one group,
so an extra equality would contradict closure of the corresponding
cubic piece. These two rows also stay connected after deleting the
comparisons of any one block, by the same cubic piece. Thus the
constructions need no additional closure or separating-block filter.
Their groups are recovered uniquely from the stress kernels. The
three proportional columns in the first case give distinct kernels
on the two-dimensional scale space, as do the four columns in the
second case since any two are independent.

The other two simple classes have weight zero. Finally the collapsed
triple gives \(8x^3\), and the duplicates contribute
\(-6x^2(B'(x)+3x)=24x^2(R-x)\). Collecting terms proves (1).

**Extension to all sizes.** The only use of the bound of thirteen
rows in this formula was to discard the four constant columns.
At larger sizes the full series is obtained by adding
\[
           \frac{x^3}{6}\sum_\lambda S_\lambda(x)^4
\]
to the right side of (1). Indeed the four columns must use distinct
colors. Normalize each column's first current to one. In the first
two quartic rows the equilibrium matrices now have columns
\(d_c\) and \(\lambda_c d_c\), respectively. To have total rank
two the second matrix must be the first multiplied on the left
by a single two-by-two matrix. This would have the four directions
as eigenvectors. Since any three of them give distinct lines, the
matrix is scalar, so all \(\lambda_c\) agree. Conversely, equality
of the ratios makes both remaining rows proportional to the first.
Deleting any group again gives a simple cubic piece by replacing
vertices of \(K_{3,3}\), now using the three surviving colors at
each of the three quartic rows. The preceding argument proves closure
and atomhood. The four colors distinguish the groups. Only ordering
the three quartic rows needs a factorial denominator. This term
starts on fifteen rows. The sum over ratios is finite in each
characteristic, since cubic propagation gives signed powers of two
and in characteristic zero three such currents summing to zero
require two equal currents and a third equal to minus their sum.

### Reducing the graph search

For an ordinary triple circuit introduce an artificial vertex \(b\)
whose three incident edges represent the triple, all of the same
color. The rows are the other vertices. For an attachment use the
same convention for three equal pin colors. For three distinct
colors use the restored cubic vertex as \(b\). In each case the
ordinary edges away from \(b\) form a connected pair graph, by
minimality of projected support or by the preceding triple argument.

The resulting cubic graph cannot have a bridge. On the side away
from \(b\), summing the equilibrium equations would leave just one
nonzero current. Suppose there is a cut of two edges. Let \(W\) be
the side away from \(b\). The crossing edges have the same color
and opposite currents, again by summing the equations on \(W\).
At most one of them meets \(b\), since deleting \(b\) leaves a
connected graph. Take the scalar product of each row equation on
\(W\) with its point and sum. The internal terms cancel, proving
equality of the two crossing labels for every solution. Thus all
the labels on the two crossing edges agree. Impose their equalities
inside each side, and then join by a single comparison of that
color. This is equivalent to the original constraints. In an
attachment the old rows remain on the opposite side, and an edge
meeting \(b\) uses its original old label. This single join contradicts
atomhood. The same reasoning applies to an artificial triple vertex
using the common triple label on the opposite side.

Consequently, except for the two-vertex cubic graph with three
parallel edges, these graphs are simple. Two parallel edges would
give a two-edge cut around their endpoints. On simple cubic graphs
three-edge connectivity is equivalent to remaining connected after
any two vertex deletions, as explained in [the earlier count](lead12.md).
The two-vertex case gives the collapsed pair and the one-row
attachment with three distinct pins. Ordinary even atoms are
exactly these collapsed pairs and the simple cubic pieces of the
[even classification](../proofs/even.md).

For a closed circuit with a quartic row \(b\), the graph is simple
because any pair of rows sharing two colors coincides and must share
all four in the closure. All but one row are cubic. The pair graph
after deleting \(b\) is connected, since each component would require
at least three different edges to \(b\) by summing the equilibrium
equations. In characteristic zero the quartic case cannot occur.
Each incoming current is a signed power of two up to a common factor
by propagation on this connected pair graph. The row equations at
\(b\) would require both the sum and difference of two such numbers
to be nonzero signed powers of two. For unequal exponents the sum
of their absolute values fails this test, and for equal exponents
one of the two required values vanishes. The small-characteristic
search includes quartic rows.

### Testing whether an ordinary odd circuit is closed

In a triple circuit a pair edge between two members of the triple
would force coincidence and further equalities, so the direct count
rejects it. This rejection is omitted for attachment sources. In the
direct count, after that rejection each pair of rows shares at most
one color.

For a prospective additional equality between rows \(i,j\), suppose
the pair graph after deleting \(b,i,j\) is connected, with \(b\)
the artificial vertex or the quartic row. A stress using this new
comparison with nonzero coefficient is proportional to the original
stress on all remaining cubic rows. The proportionality factor is
common by propagation along their connected graph. Subtract this
multiple of the original stress. If a quartic row was untouched,
at most two incident edges can now carry current there, so both
currents vanish. This leaves the new comparison and at most one
shared original color between \(i,j\). These directions are
independent, a contradiction. In the triple case, any remaining
triple currents must also sum to zero, hence need both endpoints
to be members of the triple to be nonzero.

It suffices to test the closure by linear algebra on graphs admitting
such a separator. The version compiled with `-DLEAD_TEST_ALL` instead
tests all remaining circuits by linear algebra. Both give identical
entries for every applicable field and size.

### Enumeration and multiplicities

For the simple uncolored graphs, assign consecutive names to new
neighbors in a breadth-first traversal. Each processed vertex takes
an arbitrary subset of eligible discovered neighbors and the
required number of new ones. This generates at least one traversal
of every connected graph of the specified degrees. For each first
representative found, enumerate every eligible root and all orders
of each set of newly discovered neighbors, storing the full adjacency
arrays. In the quartic case the root is the quartic vertex. Returning
the initial array is equivalent to an automorphism, since every
automorphism prescribes one such traversal. The accumulated maps
therefore give both the order \(a\) of the automorphism group and
its vertex orbits. The counts of uncolored cubic graphs passing the
cut test at \(4,6,8,10,12,14\) vertices are
\(1,2,4,14,57,341\).

Process the ordinary cubic vertices in a fixed connected order.
Assign their incident colors injectively, respecting all already
specified colors. At a cubic row of colors \(i,j,k\) the local
relation has coefficients
\(\det(d_j,d_k),\det(d_k,d_i),\det(d_i,d_j)\) up to scale. They
are all in \(\{1,-1,2,-2\}\). Set the first scale to \(2^{14}\)
and propagate the scale along the first backward edge at each
new row so as to give opposite endpoint currents. All other backward
edges are cycle tests, performed by comparing signed powers of two
over the integers and modulo each prime. Summing the cubic equations
then supplies the omitted triple sum or quartic equation automatically.

The eight permutations preserving the partition into the two axis
and two diagonal directions act by linear changes and rescalings.
They are transitive on the four colors. For labelled counts the
multipliers for a successful assignment are

| Type | Choice held fixed during enumeration | Multiplier |
|---|---|---:|
| Even cubic | Missing color at the first row | \(4m!/a\) |
| Triple | Triple color, artificial vertex representing an orbit of size \(d\) | \(4m!d/a\) |
| Quartic | One representative per color orbit at the exceptional row | \(8m!/a\) |

Indeed the orbit of the artificial vertex gives a stabilizer of
order \(a/d\). At the quartic row its four edges have distinct
colors, leaving three arrangements modulo the free action of the
eight permutations. Once the color choices have been restored,
all row labellings divided by the indicated graph automorphisms
count each labelled diagram once. The respective Möbius weights are
\((-1)^{3m/2}\), \(2(-1)^{(3m-3)/2}\), and \((-1)^{(3m+1)/2}\).

For attachments, take a representative of every even atom as the
old system. Allow every vertex deletion from a cubic circuit or
remove the triple equality from a triple circuit. Try every relative
color orientation and every assignment of the pins to old blocks
of their colors. For distinct colors the three chosen old labels
must satisfy the same relation as their three directions. For one
color the differences of the three labels must be proportional.
Indeed the pin currents give a relation on the old labels by summing
the scalar products on the new rows. The projection onto the old
solution space is surjective by the rank bound in the extension
argument. In the one-color case two equal labels would force all
three equal, since all three pin currents are nonzero. The attachment
would then be a single join to the restored triple circuit. The
search therefore uses three distinct old blocks in this case.

Compute the rank of each candidate and retain only \(r_m\). Add all
forced comparisons, test for separating blocks, and identify duplicate
closures under all row permutations and the eight color symmetries.
The code uses the [vertex profiles](referee_fourth.md) consisting
of the sizes of the four incident blocks and references to their
first previously encountered members. The number of minimizing
labellings gives the stabilizer order, hence the number of labelled
closures. For each such closure the refinement search is exactly
the one in [the earlier calculation](lead12.md). Each successive
split must impose an independent zero-sum equation on the stress
space and preserve row coverage. The signed factorial for each
resulting part is included once. The number of comparisons lost
equals the drop in stress dimension, so precisely the refinements
of the required rank and coverage survive.

### Exact arithmetic

The prime \(100000007\), checked by trial division, exceeds
\(2^{26}\). Every comparison minor through fourteen rows is bounded
by this number by translation invariance and the row norm bound
of two. This controls ranks of all comparison systems including
closures and refinements. Tests of stress restrictions follow from
these same ranks by the stress dimension formula. A row-zero
condition amounts to deleting that row from every block. In the
contact filter a vanishing relation on the old labels from a
genuine rational attachment always vanishes after reduction, since
the normalized nonzero contact coefficients have only powers of
two in their denominators.

The initial scale \(2^{14}\) permits exact division by two at every
tree step. Currents have magnitude at most \(2^{28}\), with at
most thirteen steps and one final factor of two. The code checks
the exponent difference on each fundamental cycle against fourteen.
Block sums contain at most fourteen residues and fit signed 32-bit
integers. Field products use signed 64-bit integers. Direct labelled
totals use signed 128-bit integers. Even the coarse bound from at
most 341 graphs per type and size, fourteen possible roots,
\(4^{21}\) colorings, a multiplier at most \(8\cdot14\cdot14!\),
and a factor of two for the triple weight fits. The refinement sums
use checked signed 128-bit additions and products. The final series
calculation uses arbitrary-precision integers and rationals, necessary
in particular for the leading fourteen-row term.

## Contribution to the sixth relative coefficient

As an assembly check the [direct series calculation](../experiments/lead14_sixth.py)
combines [the partial table](../experiments/partial.csv), the two
[generic subleading entries](sub10.md) on nine and ten rows and all
the leading data above. Put \(x_p=g_p-1\). Let
\(E_m=[u^6]C_m\) and \(E_m^*=[u^6]C_m^*\). The formula with four
inputs left explicit is
\[
\begin{aligned}
 a_6(G)={}&\frac{8117749617347}{32400}
     +\frac{E_9}{9!}+\frac{E_{10}}{10!}
     +\frac{E_{11}^*}{11!}+\frac{E_{12}^*}{12!}\\
 &+\frac{44018}{15}x_5+\frac{23515}{9}x_7+26792x_{11}
   +9900x_{13}+582x_{17}+32x_{19}+2x_5^2 .
\end{aligned}
\]
In this formula \(E_9,E_{10}\) still include all their arithmetic
dependence. At eleven and twelve rows that dependence is already
incorporated in the displayed multipliers.

For this check the signed binomial transform gives the connected
coefficients on at most eight rows. The partial table has only single
prime factors above one, first occurring at five rows, so two such
factors never enter that connected transform on eight or fewer rows.
Exponentiating the connected coefficients, applying \(U_m^3\) at
each row size and multiplying by \(\exp(3t^2/2)\) gives the relative
series. Terms through \(t^{28}\) are kept to check four extra powers
after the degree bound of 24. Among known inputs, arithmetic starts
with \(2x_5t^5 u^3\) in the connected exponent. Thus the sole
nonlinear term at degree six is \(2x_5^2\) at \(t=1\). The script
also checks the result on the product of all six primes and on
groups with two elementary summands at each of those primes.
A separate [operator calculation](../experiments/lead14_operator.py)
uses the Newton expansion of the differential operators and keeps
the four free inputs symbolic. Its [output](../experiments/lead14_operator.out)
gives the whole polynomial in \(t\) with those inputs and agrees
with the preceding formula at \(t=1\).

## Checking the two-rank increases at nine and ten rows

The same rank comparison gives a check on extracting the subleading
arithmetic from [the nine- and ten-row calculation](six.md).
For \(m=9,10\) write \(U_p(m)\) for the coefficient at **effective**
degree five on elementary \(p\)-groups. Write \(U_0(m)=[u^5]C_m^*\)
and \(A_p(m)=[u^5g_p]C_m\). Then
\[
 [u^6 g_p]C_m=U_p(m)-U_0(m)+A_p(m)
         -\mathbf1_{p=5}D_m,\qquad
 D_m=[u^7g_5^2]C_m.
 \tag{2}
\]
The last correction matters here. I get
\[
 D_9=307480320,\qquad D_{10}=-958003200.
\]

**Which terms can intervene.** An order \(i\) with \(i-w_p=5\)
must have \(|A|\ge p^{i-5}\). The [index argument](referee_index.md)
excludes \(i\ge9\), since \((27/8)^{9/2}<5^4\) and
\(\sqrt{27/8}<5\). For \(i=8\) the contracted graphs have at most
nine edges and the smaller rank \(r\) is at most four, so the
Laplacian bound \((18/r)^r/(r+1)\) is below 125 for each
\(1\le r\le4\). Rank zero allows only one tree.

At \(i=7\) use at most eight edges. With rank at most three,
\((16/r)^r/(r+1)<49\). For rank four, take eight nonloop edges
for an upper bound. The four positive Laplacian eigenvalues sum to
16. If the graph has a parallel pair or has unbalanced degrees,
their squares sum to at least 70, since
\(\operatorname{tr}(L^2)=\sum_v d_v^2+2\sum_e m_e^2\) with
\(m_e\) the edge multiplicities over distinct pairs. The mean of
the six pairwise products is at most \((256-70)/12\). By the
arithmetic-geometric mean inequality the product of all four
eigenvalues is at most \((186/12)^2<5\cdot49\). The remaining
simple balanced case is \(K_5\) minus two disjoint edges, with
positive eigenvalues \(3,3,5,5\) and 45 spanning trees. Thus the
only possible arithmetic group at \(i=7,w_p=2\) is
\((\mathbb Z/5)^2\). This proves (2), since substituting
\(g_p=|G|\) removes the ordinary \(u^5 g_p\) term from degree five,
while \(g_q=1\) for \(q\ne p\) on these groups.

**Excluding row-zero constraints.** Start with a contributing
connected diagram \(\pi\) admitting a stress covering the rows over
some admissible group. In the inclusion-exclusion for that coverage,
force some set of rows to zero. The remaining stress space is the
stress space of the restriction to the other rows. From these
remaining rows keep just the ones visible to some characteristic-five
stress, with set \(J\), and let \(R\) be the complement of \(J\)
among all original rows. If \(e'\) comparisons were removed in
passing from \(\pi\) to \(\pi|_J\), the effective exponent plus
\(m\) is
\[
 r_5(\pi|_J)+e'.
\]
Indeed removing additional invisible rows preserves the dimension
of the characteristic-five stress space. The rational rank increase
of the restriction before removing those additional rows is at most
\(r_{\mathbb Q}(\pi|_J)-r_5(\pi|_J)\), since reinstating them
costs the full number of added comparisons over \(\mathbb F_5\)
and at most that number over \(\mathbb Q\).

Suppose \(R\ne\varnothing\). For \(h\) components on \(J\) the
count of crossing incidences above gives
\(2e'\ge3|R|+2h\). This count uses only the original covering
stress and connectivity of \(\pi\), so it still applies when the
zero rows were prescribed. Each component on \(J\) admits row
coverage over the algebraic closure. At effective degree five the
inequality
\[
 m+5=r_5(\pi|_J)+e'\ge3m/2
\]
has slack at most \(1/2\). Thus every component on \(J\) is at
its minimum rank, and at most one has odd size. The same atom bounds
used above give a total rank increase at most one. When \(J\) is
empty this conclusion is immediate. Hence the only contributors
to \(D_m\) come from unsplit systems covered in characteristic five
at rank \(m+5\).

**Finite sum.** The [rank check](../experiments/lead14_double.cpp)
reads the covered closures from [six_gen.cpp](../experiments/six_gen.cpp),
checks their ranks independently, and groups them by the rational
rank increase.

| Rows | Rank over \(\mathbb F_5\) | Increase 0 | Increase 1 | Increase 2 |
|---:|---:|---:|---:|---:|
| 9 | 13 | 657 | 325 | 0 |
| 9 | 14 | 5108 | 13475 | 33 |
| 10 | 14 | 1012 | 32 | 0 |
| 10 | 15 | 17222 | 23259 | 12 |

Every one of the 45 closures in the last column has exactly \(m+7\)
comparisons, all independent over the rationals. A strict refinement
therefore cannot still have rational rank \(m+7\). The full closure
contributes its labelled weight once. For these closures the check
also recomputes the color and row stabilizer, closure and coverage.
With \(U_5(9)=-6319557014400\), \(U_5(10)=33659599921920\)
from [the subleading evaluator](../experiments/sub10_eval.cpp),
formula (2) yields
\[
 \frac{[u^6g_5]C_9}{9!}=-475880,\qquad
 \frac{[u^6g_5]C_{10}}{10!}=263217.
\]
The full shift in \(a_6\) on cyclic multiples of five is then
\(-12583228/15\), including the quadratic term.

For an additional check, \(U_7(9)=-6135201636480\) and
\(U_7(10)=32824696504320\) give the respective normalized
\(g_7\) coefficients \(95600/3\) and \(32604\), hence the cyclic
shift \(1207502/3\) at multiples of seven.

## Verification and reproduction

The [field table](../experiments/lead14.csv) contains the signed
contributions before the joins. The rows `double`, `maximum_lift`,
`lift0` and `lift1` are diagnostics. The last three are included
only for nonzero characteristics. The [leading output](../experiments/lead14.out)
records the conversion by the two series methods. To reproduce the
leading values by the short formula use a C++17 compiler supporting
128-bit integers and the standard Python library. Run these commands
at the repository root, retaining the assertions.

```sh
g++ -std=c++17 -O2 -Wall -Wextra experiments/lead14.cpp -o /tmp/tq14
{
    printf 'p,m,kind,weight\n'
    for n in 4 6 8 10 12 14
    do
        /tmp/tq14 direct "$n"
    done
} > /tmp/tq14-direct.csv
python3 experiments/lead14_short.py /tmp/tq14-direct.csv > /tmp/tq14-short.out
cmp /tmp/tq14-short.out experiments/lead14_short.out
```

The following second method enumerates the attachments, checks the
individual rational ranks and sums all refinements. To disable the
separator shortcut for the direct circuits in the first command
block, compile also with `-DLEAD_TEST_ALL`. For splitting a large
direct search, two extra arguments to `direct` specify a zero-based
part and the number of parts. Sum corresponding weights over parts.

```sh
{
    cat /tmp/tq14-direct.csv
    /tmp/tq14 graft 13 0
    for p in 5 7 11 13 17 19
    do
        /tmp/tq14 graft 11 "$p"
    done
} > /tmp/tq14.csv
cmp /tmp/tq14.csv experiments/lead14.csv
python3 experiments/lead14.py > /tmp/tq14.out
cmp /tmp/tq14.out experiments/lead14.out
python3 experiments/lead14_short.py
python3 experiments/lead14_sixth.py
python3 experiments/lead14_operator.py
```

Only the last command requires SymPy. The [direct assembly script](../experiments/lead14_sixth.py)
accepts four optional integer arguments in order
\(E_9,E_{10},E_{11}^*,E_{12}^*\). They enter before the listed
explicit shifts.

### Additional comparisons

The [union check](../experiments/lead14_union.cpp) generates ordinary
triple circuits over all simple connected cubic graphs without a cut
vertex, including two-edge cuts. It admits pair edges between members
of the triple, takes the closure of each result, and combines these
closures with the attachments before deduplicating. It uses the
colored stabilizer orders instead of the uncolored multipliers.
On thirteen rows this gives 115452 orbits of stress dimension one
and 44618 of higher dimension, with the two weights in the generic
table. It independently obtains \(D_{14}=40757544885657600\)
by counting colored orbits. On eleven rows the corresponding orbit
counts are 4098 and 2180.

The [full older search](../experiments/lead14_verify.cpp) uses the
circuit traversal of [lead12.cpp](../experiments/lead12.cpp) and an
additional Gaussian elimination modulo 6700417. This avoids the new
partition into closed circuits and attachments. The prime exceeds
\(2^{22}\), enough through twelve rows. On eleven rows the check
finds the following counts including the closed circuits.

| Field | All candidate atom orbits | Rank increase 1 | Rank increase at least 2 | \(b_{11}\) |
|---:|---:|---:|---:|---:|
| 5 | 10810 | 4532 | 0 | -1240853644800 |
| 7 | 6362 | 84 | 0 | 617033894400 |

The [individual formula check](../experiments/lead14_atoms.cpp)
compares the closed refinement formula with enumeration for every
attachment candidate in [these three runs](../experiments/lead14_atoms.csv). In particular, the thirteen-row generic
contribution splits as follows.

| Class | Orbits | Signed weight |
|---|---:|---:|
| Duplicate | 33046 | -9801878717030400 |
| \((0,3)\) | 2902 | -1083003457536000 |
| \((1,2)\) | 7803 | 0 |
| \((2,3)\) | 755 | 0 |
| \((3,4)\) | 112 | -5056340889600 |

```sh
for name in union verify atoms double
do
    g++ -std=c++17 -O2 -Wall -Wextra "experiments/lead14_${name}.cpp" -o "/tmp/tq14-$name"
done
/tmp/tq14-union 12
/tmp/tq14-union 14
/tmp/tq14-verify 5
/tmp/tq14-verify 7
{
    printf 'p,m,shape,orbits,weight\n'
    /tmp/tq14-atoms 13 0
    /tmp/tq14-atoms 11 5
    /tmp/tq14-atoms 11 7
} > /tmp/tq14-atoms.csv
cmp /tmp/tq14-atoms.csv experiments/lead14_atoms.csv
```

For the nine- and ten-row checks use the generation and evaluation
programs in [the corresponding note](six.md). The subleading totals
appear on standard error. The final rank table can also be compared
to [the separate torsion calculation](../experiments/torsion2.cpp).

```sh
for p in 5 7
do
    g++ -std=c++17 -O3 -DTQ_FIELD="$p" experiments/six_gen.cpp -o /tmp/tq14-gen
    g++ -std=c++17 -O2 -DTQ_FIELD="$p" experiments/sub10_eval.cpp -o /tmp/tq14-eval
    /tmp/tq14-gen 9 3 > "/tmp/tq14-p$p-m9.txt"
    /tmp/tq14-gen 10 2 > "/tmp/tq14-p$p-m10.txt"
    for m in 9 10
    do
        /tmp/tq14-eval < "/tmp/tq14-p$p-m$m.txt" > "/tmp/tq14-p$p-m$m.eval"
    done
done
cat /tmp/tq14-p5-m9.txt /tmp/tq14-p5-m10.txt | /tmp/tq14-double > /tmp/tq14-double.out
cmp /tmp/tq14-double.out experiments/lead14_double.out
```
