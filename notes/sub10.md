# Subleading connected terms on nine and ten rows

For the generic polynomial obtained by setting every arithmetic factor to
one, the new entries are
\[
 [u^5]C_9^*=-6146751864960,\qquad
 [u^5]C_{10}^*=32706383109120.
\]
The calculation sums refinements of 8,816 closed systems on nine rows
and 18,261 on ten, up to row and color symmetries. The compact
[table](../experiments/sub10.csv) includes every size from two through
ten.

| Rows | Leading rank | Weight at leading rank | Weight times hyperplane count | Weight at next rank |
|---:|---:|---:|---:|---:|
| 8 | 11 | −439387200 | −3223825920 | 4559511600 |
| 9 | 13 | 154115619840 | 1881481996800 | −4265269868160 |
| 10 | 14 | −1343579892480 | −12610524165120 | 20095858944000 |

The last column minus the preceding column gives the subleading term.
In particular the eight-row result is \(7783337520\), in agreement with
the [active-support calculation](fast.md). The fifth cyclic correction
from these inputs, the partial counts and the leading terms is
\[
 a_5(n)=\frac{370481}{210}
       -\frac{76}3\mathbf 1_{5\mid n}
       +12324\mathbf 1_{7\mid n}
       +880\mathbf 1_{11\mid n}
       +48\mathbf 1_{13\mid n}.
\]

## The two required ranks

Use the connected partition formula in [the paper](../paper/expansion.tex).
Call the four directions colors. Each block of one color imposes equality
of its labels. Let \(e=\sum_B(|B|-1)\), and write \(r\) for the rank of
these comparisons. A stress assigns one frequency to each incidence of
a row in a color, with frequencies summing to zero in each block, and
\[
  \alpha_{iX}+\alpha_{iS}+\alpha_{iD}
  =\alpha_{iY}+\alpha_{iS}-\alpha_{iD}=0
\]
in each row. The stress dimension is \(e-r\). This follows by using a
spanning tree in each block, since its signed incidence vectors are a
basis of the zero-sum subspace on that block. Work over growing prime
fields for the generic calculation. A system is **covered** if some
stress is nonzero in at least one color at each row. Equivalently, no
row is identically zero on the stress space, since finitely many proper
linear subspaces cannot cover the space over sufficiently large fields.

The connected contribution from a covered system on \(m\) rows is
\[
 w\,u^{r-m}(1-hu+O_m(u^2)),\qquad
 w=\prod_B(-1)^{|B|-1}(|B|-1)! .
\]
Here \(h\) counts the distinct hyperplanes among the row-zero subspaces
of the stress space. Indeed the Fourier formula counts stresses with
all rows nonzero and multiplies by \(w n^{m-e}\). Only codimension one
matters in the first correction, and two distinct hyperplanes meet in
codimension two. A row-zero subspace can have codimension two even when
individual frequency-coordinate kernels are hyperplanes.

Write \(d=2r-3m+2\) for the excess. The connected bound gives
\(r\ge r_m=\lceil(3m-2)/2\rceil\) and \(d\equiv m\pmod 2\).
Thus through the first subleading term we need the leading rank
\(r_m\) and the rank \(r_m+1\), with excess at most
\(D=2+(m\bmod 2)\). At the first rank sum both \(w\) and \(wh\).
At the second sum only \(w\).

## Enumerating closed systems

The [generator](../experiments/sub10.cpp) extends the closure strategy
of [the independent fourth-order audit](referee_fourth.md) to excess
two and three. Close a system by merging all same-color blocks whose
labels are identically equal on the solution space. The rank and
solution space are unchanged. Stress coverage is preserved because
summing the original block equations gives the merged equation.
Closure is unique. Once we have all the required closures, we can
recover all systems by rank-preserving refinements. Every such refinement
of a connected closure is connected. Otherwise two of its components
could be translated independently, precluding comparisons across them
in its closure.

### Support components

Take a stress of a covered closed system that is nonzero on every
incidence not identically zero. Put a clique on the nonzero rows of
each block, forming the support graph. Every row is incident with
three or four colors. No component has a cut vertex. Summing the row
relations over a part after deletion of the vertex gives a relation in
the colors of the deleted vertex meeting the part. Those nonempty sets
are disjoint for different parts. Each requires at least three colors.

If the support graph is connected, for every nonempty row set \(S\)
the rank \(b\) of any comparisons on \(S\) in the closure satisfies
\[
 b+\left\lceil\frac{3(m-|S|)}2\right\rceil\le r. \tag{1}
\]
For the proof see [the subset argument](fast.md). It uses a
two-sided ordering outside \(S\), with the entire set \(S\) available
first in either order. The resulting triangular pivots involve outside
coordinates, so all the internal comparisons can be added.

If there are several support components, close the systems of internal
nonzero comparisons separately. Each is covered. Connect them by any
spanning tree of comparisons available in the original system. Each
join adds one rank by independent translation, so the excesses add.
Two closed systems joined by one comparison remain closed after merging
the two selected blocks. Neither side loses any solution by the join.
Relative translation perpendicular to the comparison direction rules
out all other colors across the join. In its color the two sides'
label differences from their joined blocks can vary independently, so
a forced crossing must relate members of those blocks. At most one
further independent comparison is possible within the budget since a
rank increase adds two to the excess. We allow an arbitrary one-step
increase from every minimum-rank closure by merging two blocks and
closing again.

### Ordinary circuits and pruning at the final size

A minimal nonempty incidence support of a stress gives a circuit.
On this support the stress space has dimension one, since otherwise
one could cancel a nonzero incidence. Conversely a one-dimensional
stress space nonzero at every indicated incidence gives a circuit.
Restrict the blocks and rows to that support. The resulting system
is connected, since distinct components could support separate stresses.
If the circuit uses \(s\) rows and \(e\) comparisons, its rank is
\(e-1\) and
\[
 2e-3s=a+\sum_{B}(|B|-2),
\]
where \(a\) is the number of quartic rows and the sum is over nonsingleton
blocks. By (1) this quantity is at most \(D\).

At the final size the generator can restrict the ordinary circuits
further. If the closed target has a nonzero stress missing a row, its
support contains a proper circuit, so start with that smaller circuit.
Otherwise the restriction of the stress space to any one row is injective.
Its dimension is then at most two. In dimension two every row must have
all four colors, giving \(e\ge2m\). This contradicts
\(e=r+2<2m\) for the final ranks on nine or ten rows, and the same
pruning is used only when the inequality holds. Thus in these cases the
stress dimension is one. If a circuit using every row already attains
the rank budget, any extra forced comparison would raise the stress
dimension, so only closed such circuits are needed. Also, when \(m>2\),
if a pair shares two colors the closure ties it in all four and contains
a circuit on the two rows. Thus the largest ordinary circuits need no
repeated pair in different colors. All smaller sizes retain unrestricted
circuit catalogues for the projection operations.

### Extending a smaller circuit

Suppose a connected closed subsystem on rows \(S\) has already been
chosen inside the target. A block crossing \(S\) in the support graph
has an outside nonzero incidence. Project the remaining rows by setting
the old variables to zero. Every outside incidence in a block meeting
\(S\) is a separate pin in its color. Its frequency is free of the
block-sum equation. Restriction of the original stress provides a
witness. Minimize a projected stress support containing a specified
nonzero pin. It is a circuit, because a stress on a proper subset missing
the pin could be subtracted to cancel another coordinate. Say it uses
\(t\) rows, \(p\) pins and \(e'\) comparisons including one per pin.
Its projected rank is \(e'-1\). Attaching each pin to an old block of
that color costs at least this many ranks. Thus the increase in excess
is at least
\[
 2e'-3t-2=(p-2)+a+\sum_B(|B|-2).
\]
Here the sum is over internal nonsingleton blocks. The pin forces sum to
zero by summing the row relations, so \(p\ge2\). By (1), the running
excess is at most \(D\), hence \(p\le5\). Old blocks used as attachments
include singletons, and the same old block can be used repeatedly.

For two pins the colors agree and the currents are opposite. Dotting
the row relations with the new points and summing shows that both pin
labels coincide in every solution. Restore their pair to obtain an
ordinary circuit. This extension is a single join with the ordinary
circuit and, if needed, an equality between the two old attachment
labels. Both operations have already been included.

For three to five pins the complete list follows from grouping pin
frequencies by color.

* If all color sums vanish, restore each represented color as one
  ordinary block. There are one or two groups. If there are two, they
  have distinct colors and sizes \((2,2)\) or \((2,3)\).
* If some color sum is nonzero, at least three color sums are nonzero.
  Add one new vertex with their negatives and put each such color
  group in a block with the vertex. If any represented color has zero
  sum, there are necessarily five pins, three singletons and a pair of
  the fourth color. Restore that pair separately.

In either case a stress on the restored system restricts injectively
to a projected stress. The witnessing stress extends, so the restored
system is an ordinary circuit. If \(b\) groups were restored without a
new vertex, its excess is \(2e'-3t-2b\). If a vertex was added, the
excess is \(2e'-3t-3\), reduced by two in the case of the separate pair.
All are within the budget. In particular the five-pin case involving
a separate pair is obtained by deleting a cubic vertex and a pair
in its omitted color from an excess-zero circuit. These reverse
operations are implemented in `project`. The initial circuit has at
least two rows, so a restored circuit with a new vertex has at most
\(m-1\) rows.

When attaching a projected circuit, its sole dependency tests
compatibility on the old solution space by the linear combination of
the chosen labels with the pin frequencies as coefficients. If that
combination is nonzero on the old space, the cost rises by one rank.
The program tests this after applying the appropriate color rescalings.
Each accepted attachment is also checked by direct elimination.

Each step uses comparisons inside the target closure. The relative
rank inequality prevents premature exclusion. Once all rows are
present, the selected system either has the target rank already or is
one comparison short, covered by the final rank increase. This proves
completeness.

### How the ordinary catalogue is made

Seed the quartic vertices and all blocks of size greater than two.
The excess formula enumerates their possible numbers and sizes.
Each new block can use any subset of the already named vertices and
consecutive fresh names. Remove equivalent seeds by a signature
recording quartic status and membership in each seeded block, sorted
over vertices, in color orientations preserving the axis/diagonal
bipartition. Every permitted reordering of block names in this signature
is an actual isomorphism. When a color has three triples the code tests
only the identity and transposition of its first two block slots,
which may leave redundant seeds. Full diagrams are deduplicated later.

Process vertices in discovery order. Choose a missing color at each
cubic vertex, requiring their indices to be nondecreasing for consecutive
identical seed profiles. These vertices can be interchanged before any
pairs are assigned. Each still needed color must be paired with an
available later named vertex or the next fresh name. This enumerates
at least one labelling of every possible connected circuit. At a cubic
vertex the relation among its directions is unique up to scale, with
entries signed powers of two. The code propagates the required ratios
along the pair edges between cubic vertices, rejecting discrepancies
on cycles. Encode the sign and exponent as \(64s+j\) modulo 128
for \((-1)^s2^j\). On a cycle the exponent has magnitude at most the
number of vertices, so testing for zero in this encoding is exact.
The final test checks the entire nullspace for dimension one and
nonvanishing on the prescribed incidences.

The canonical labelling in `Canonical` successively maximizes the
ordered profile of a row, consisting of its four block sizes and the
first earlier references in those blocks. It branches over tied choices
and all eight color orientations. Exactly equal rows, sharing all four
blocks, can be taken once with their multiplicity. The code determines
the complete system. Every isomorphism onto the winning array gives
one of the maximizing paths. Thus the multiplicity of the winning array
is the stabilizer order, and dividing \(8m!\) by that number gives the
number of labelled systems.

## Summing refinements

The [evaluator](../experiments/sub10_eval.cpp) uses the stress space
\(V\) of a given closure. For a split of a color block into \(b\) parts,
impose the sums of the frequencies over the first \(b-1\) parts as zero.
The last follows from the sum over the original block. Splitting
deletes \(b-1\) comparisons. Thus, by rank equals comparisons minus
stress dimension, a refinement has full rank exactly when the imposed
linear forms in \(V^*\) are jointly independent. Let \(H\) be their
span. Its row condition is that the span of the two frequency
coordinates \(S,D\) of every row has nonzero image in \(V^*/H\).
Both tests can reject partial choices, since failure persists.

First split each block separately. Choose the part containing the least
remaining vertex and recurse on what remains, multiplying by the signed
factorial for each part. Group the resulting permissible options by
the reduced row-echelon form of the restrictions, adding the weights.
This preserves the later tests since the rank cost of an option is
the dimension of its restriction space.

### Compressing the states

A dynamic program processes these tables in an order chosen to keep the
intersection of past and future spans small. Let \(U\) be the span of
all still available restrictions. Choose a basis by taking the tables
in reverse order, extending the basis whenever necessary. In these
coordinates every future span \(U\) is an initial segment. In
rightmost-pivot echelon form the intersection \(H\cap U\) consists
exactly of the rows with pivot inside this segment.

For subsequent independence tests it suffices to know \(H\cap U\).
Reduce the row spaces modulo \(H\). A row space with some coordinate
outside \(U\) is permanently covered, since the remaining restrictions
lie in \(U\). Keep the row spaces contained in \(U\), after reduction
and removal of duplicates. Two states with the same intersection and
retained row spaces admit precisely the same future choices. This
allows weights to be added. These statements use the identification
\((U+H)/H\simeq U/(U\cap H)\).

### The hyperplane sum

At the lower rank we also need the number of distinct one-dimensional
row spaces in the final quotient. This is the hyperplane count above.
Process the rows leaving \(U\) in a transition. A row with two independent
outside coordinates will never have dimension one. Otherwise its space
can be written
\[
 \langle \ell+a_i,\ b_i\rangle,
 \qquad a_i,b_i\in U,
\]
where \(\ell\) is its normalized outside part and \(b_i\) may be zero.
Such a row can never yield the same line as one still contained in
\(U\). Two rows leaving at the same step can yield the same line only
if their normalized outside parts agree.

For a group with identical \(\ell\), count distinct lines by
inclusion-exclusion on nonempty subsets \(T\) of rows. For all rows in
\(T\) to yield a common line, the additional condition is precisely
that the final restriction span contains
\[
 \big\langle b_i,\ a_i-a_{i_0}: i\in T\big\rangle
 \quad (i_0\in T).
\]
Send the corresponding weight times \((-1)^{|T|+1}\) to an auxiliary
state carrying this requirement. Reduce its forms at every step,
rejecting any with a remaining outside coordinate. Such a coordinate
can never be removed. At the end the only surviving requirements are
zero. The auxiliary states are linear in the hyperplane count, so
they generate no new auxiliary contributions. This is implemented by
the two entries of `Moment`, with the second tracking the signed
hyperplane sum. It also explains why a single outstanding requirement
space suffices.

## Exact arithmetic, reproduction and checks

The field prime is 524287, checked by trial division, and exceeds
\(2^{18}\). Ordinary comparison matrices have rank at most 18 by
translation. Projected circuits in this calculation have at most nine
board points. Matrix row norms are at most two in either case, so all
nonzero maximal minors have absolute value at most \(2^{18}\).
Consequently all ranks, closures and coverage conditions agree with
characteristic zero. To check the hyperplane number, imposing zero
frequencies on one or two whole rows just restricts every partition to
the remaining rows. The resulting stress dimensions decide whether
an individual row has codimension-one kernel and whether two such
kernels coincide. This also gives the required agreement in
characteristic zero for the hyperplane sum. Auxiliary state operations
are identities over the chosen field.

The signed weights and totals use 128-bit integers. The sum of absolute
weights of all labelled four-partition systems is \((m!)^4\). The
inclusion-exclusion step for the auxiliary contribution introduces at
most \(2^m\) terms per path through the choices, since each row leaves
only once and contributions are additive. These bounds, even with an
additional factor \(8m!\), fit for \(m\le10\). Field multiplication uses
64-bit intermediates. A pin sum combines at most five such products.
All keys used for deduplication or grouping are compared in full.

Run the following commands from the repository root with assertions
enabled. The individual closure rows and their weighted contributions
are temporary files. Each evaluator line contains a zero-based index
in order of increasing stress dimension, excess, labelled weight,
and labelled weight times the hyperplane number where needed.

```sh
g++ -O2 -std=c++17 -Wall -Wextra experiments/sub10.cpp -o /tmp/sub10-gen
g++ -O2 -std=c++17 -Wall -Wextra experiments/sub10_eval.cpp -o /tmp/sub10-eval
for m in 2 3 4 5 6 7 8 9 10
do
    /tmp/sub10-gen "$m" "$((2 + m % 2))" > "/tmp/sub10-$m.txt"
    /tmp/sub10-eval < "/tmp/sub10-$m.txt" > "/tmp/sub10-$m.eval"
done
python3 experiments/sub10_check.py --collect /tmp/sub10- > /tmp/sub10.csv
cmp /tmp/sub10.csv experiments/sub10.csv
python3 experiments/sub10_check.py
python3 experiments/lead12_fifth.py -6146751864960 32706383109120
```

The evaluator accepts optional start and exclusive end indices to
process a segment of the ordered closures. The reference mode
`-DSUB10_REFERENCE` directly recurses over block choices and counts
projective lines at the end, bypassing the compressed states. It checks
every lower-rank closure and every upper-rank closure of stress dimension
at most seven. I ran this mode on eight, nine and ten rows and verified
the complete output tables. The generator option
`-DSUB10_ALL_CIRCUITS` disables the final-size pruning, for a slower
test. This produced identical canonical keys and multiplicities in all
8,816 nine-row orbits and all 18,261 ten-row orbits. Both leading and
subleading generic coefficients through eight
rows agree with the partial counts, and the leading coefficients on
nine and ten rows agree with the separate calculation in
[lead12.out](../experiments/lead12.out).
