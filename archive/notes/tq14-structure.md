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

