# Subleading connected terms on eleven and twelve rows

This calculation extends [the two-rank method](sub10.md). It uses
characteristic zero and gives the generic connected coefficients,
before arithmetic corrections for exceptional divisors.

\[
 [u^6]C_{11}^*=-42143354154316800,\qquad
 [u^6]C_{12}^*=205168585690252800.
\]

After dividing by the respective factorials these terms are
\(-1055779876\) and \(856650941/2\), with sum \(-1254908811/2\).

| Rows | Leading rank | Leading orbits | Upper orbits | Leading weight | Hyperplane sum | Upper weight |
|---:|---:|---:|---:|---:|---:|---:|
| 11 | 16 | 17,113 | 526,647 | 757415372313600 | 10901923933824000 | −31241430220492800 |
| 12 | 17 | 16,868 | 673,073 | −6651794788531200 | −76111661767680000 | 129056923922572800 |

The [full table](../experiments/sub12.csv) separates the orbit
counts and weighted sums by stress dimension. The column
`nonzero` counts orbits with a nonzero weight or hyperplane sum,
and `labels` counts labelled closures before testing refinements.

## Ranks and weights

For a connected system on \(m\) rows write \(r\) for the rank of the
comparison constraints, \(e\) for the number of comparisons in block
spanning trees, and \(d=2r-3m+2\) for the excess. As in the
[two-rank method](sub10.md), the covered systems contribute
\[
  w u^{r-m}(1-hu+O_m(u^2)),\qquad
  w=\prod_B(-1)^{|B|-1}(|B|-1)!.
\]
Coverage means that every row is nonzero on some stress. The number
\(h\) counts distinct hyperplanes of the stress space obtained by
setting an entire row to zero. Only systems of rank
\(r_m=\lceil(3m-2)/2\rceil\) and \(r_m+1\) contribute through degree six
at these sizes. Thus the generic answer is the weight sum at the
second rank minus the sum of \(wh\) at the first rank. At either rank
we group systems by their closures. The excess budget is
\(D=2+(m\bmod 2)\).

## Generating the largest circuits

The [shared code](../experiments/sub12_common.hpp) uses the same
ordinary circuit generation, propagation and final linear tests as
[sub10.cpp](../experiments/sub10.cpp). The changes below reduce the
work at the largest sizes. The [atom generator](../experiments/sub12_atoms.cpp)
handles one class at a time, specified by the size, excess and number
of quartic vertices. An atom here is a closed ordinary circuit with
no repeated pair of vertices across colors.

### Gluing at a single row

The [combination program](../experiments/sub12_combine.cpp) includes
the joins, projected circuits and single rank increases proved
sufficient in [the two-rank method](sub10.md). It also glues two closed
systems at a common row. For this operation translate the selected row
of each system to the origin. The other variables on the two sides are
independent. Thus the ranks add, the excess is \(d_1+d_2+1\), and
each pair of equally colored blocks containing the selected rows
becomes one block. No other cross equality can hold identically. The
calculation tries every relative color orientation, except that any
orientation is equivalent if one side has identical partitions in all
four colors.

A projected circuit has at least two pins. Two pins are already
handled by a join and possibly a rank increase. Suppose the old
attachment blocks of three or more pins share an old row \(v\).
Restore the projected circuit as in [the two-rank method](sub10.md).

* If all pin frequency sums by color vanish, restorations give one
  or two ordinary blocks. Join the first block to \(v\) in its color.
  For a second block add its analogous comparison.
* Otherwise the restoration has a dummy row. Glue this row to \(v\).
  In the five-pin case with a separate pair, add the corresponding
  comparison to \(v\) as well.

In each case these operations impose precisely the required
comparisons up to closure. At most one added comparison is needed,
which appears in the rank increase step whenever it is independent.
This permits skipping all projected attachments with a common old row.
For an old system on two or three rows the minimum rank is already
\(2s-2\) on \(s\) rows, forcing every point to coincide. Hence only
old systems of size at least four require projected attachments.
The projected circuits have at most \(m-4\) rows. Their ordinary
restorations have at most \(m-3\) rows.

Consequently ordinary circuits on the last three sizes can use the
pruning from the final-size argument in [sub10](sub10.md). Indeed
any closed target on such a size \(s\) with a proper stress support
can be built by starting with a smaller circuit. This also covers a
repeated pair, which forces coincidence. If every nonzero stress
meets all rows, projection of the stress space to any row is
injective. Dimension two would require every row to be quartic,
giving \(e\ge 2s\), whereas \(r+2<2s\) since \(s>d+2\).
Thus the dimension must be one. Any further forced comparison in a
circuit would raise that dimension. These prunings are applied only
for \(s\ge 6\). All smaller sources of projected circuits retain the
ordinary catalogue without this pruning.

### A single quartic vertex

Consider an ordinary circuit with one quartic vertex \(v\), and at
most one block \(B\) of size at least three. If \(B\) exists, suppose
that it misses \(v\). Remove \(v\) and \(B\) and take a component
\(T\) of the remaining graph of cubic pair edges. In any board
solution, sum the row force equations dotted with the locations
relative to \(v\) over \(T\). Internal pairs cancel, and pairs
meeting \(v\) have zero contribution. The only remaining term is
\[
  \left(\sum_{i\in T\cap B}\alpha_{ic}\right)
       (L_B-L_c(v))
\]
when \(B\) is present in color \(c\). In a closed system the second
factor is not identically zero. Thus the frequency sum is zero.
The stress on \(T\) now extends by the incident pair frequencies at
\(v\), with zero elsewhere. Summing the row forces on \(T\) verifies
the two row equations at \(v\). The same conclusion holds without
\(B\). A circuit therefore requires a single component.

All cubic frequencies in this component are one common scalar times
signed powers of two, by propagation. Hence all four nonzero
frequencies at \(v\) would also be such multiples. This is
impossible because both the sum and the difference of the \(S,D\)
frequencies would have to be nonzero signed powers of two times the
same scalar. Equal magnitudes make one expression zero, and unequal
magnitudes have a sum of magnitudes with two nonzero binary digits.
Therefore a closed circuit with one quartic vertex and at most one
larger block requires that block to contain the quartic vertex.

### Cubic circuits by signed frequencies

There is a faster independent search for ordinary closed cubic
circuits of excess two in
[sub12_balance.cpp](../experiments/sub12_balance.cpp). It also works
at excess zero. There are at most two blocks larger than pairs.
Remove these blocks. The remaining pair graph must be connected.
Indeed take any component and sum the row forces in it. The totals at
the larger blocks vanish separately if the colors differ or only one
larger block is present. For two blocks of the same color the totals
are opposite. Dotting the row forces with the corresponding point
locations and summing then gives the first total times the difference
of the two block labels, identically zero on the solution space.
Closure rules out identically equal labels, so again each total
vanishes. A proper component would therefore support its own stress.

Propagate through the connected pair graph and normalize the common
scalar. Each row now has sign \(\pm1\), a height \(h\ge0\), and an
omitted color. The minimum height is zero. Its four frequencies are
its sign times \(2^h\) times the corresponding row of
\[
 \begin{array}{c|rrrr}
  \text{omission}&X&Y&S&D\\\hline
  X&0&-2&1&-1\\
  Y&-2&0&1&1\\
  S&-1&1&0&1\\
  D&-1&-1&1&0
 \end{array}
\]
A pair connects equal heights or adjacent heights. Every boundary
between levels up to the maximum needs an axis omission just below
and a diagonal omission just above. These witnesses for distinct
boundaries are disjoint. Thus the maximum height is at most
\(\lfloor m/2\rfloor\).

The exceptional blocks have simple frequency patterns. Three signed
powers of two summing to zero have the form \((a,a,-2a)\). Four
such powers either form two opposite pairs or have the form
\((a,a,2a,-4a)\). For the latter assertion, a sum of two powers of
two determines the unordered pair by binary expansion. Three
positive powers summing to one power must first combine their two
equal smallest terms. Try all possible magnitudes and signs, fixing
one overall sign. The first exceptional color can be \(X\) and the
other can be \(X,Y\) or \(S\) by color symmetry.

At height \(h\) let \(a_h,b_h,c_h,d_h\) be the positive minus
negative row counts for the four omissions in the order shown.
Let \(X_h,Y_h,S_h,D_h\) be the signed imbalances at magnitude
\(2^h\) in the exceptional blocks of the respective colors. Since
the other incidences pair off, the table gives
\[
 \begin{aligned}
 X_h&=-b_{h-1}-c_h-d_h, & Y_h&=-a_{h-1}+c_h-d_h,\\
 S_h&=a_h+b_h+d_h, & D_h&=-a_h+b_h+c_h .
 \end{aligned}
\]
This determines first \(c_h,d_h\) and then \(a_h,b_h\) from the
preceding level, starting with zeros below level zero. Discard
nonintegral counts. Add arbitrary opposite-sign pairs of the same
height and omission to obtain all multisets of the required size.
Place the specified exceptional blocks and match each remaining
incidence to an opposite frequency in the same color. For a first
use of indistinguishable vertices one representative suffices. A
search following incidences from already touched vertices reaches
every vertex by connectivity. The code checks the circuit condition
and closure again by elimination.

The signed-frequency search and the ordinary search gave identical
canonical keys and multiplicities at excess two for all 2,131
ten-row cubic atoms and all 92,206 twelve-row cubic atoms. They also
agreed on the 231 and 3,277 cubic atoms at excess zero on the same
sizes.

### Reducing repeated searches

When the only larger block is one triple, or there are no larger
blocks, the program first assigns all pair edges touching quartic
vertices. It compares the resulting adjacency profiles under
permutations of the quartic vertices and color symmetries preserving
the triple color and membership among quartic vertices. Each cubic
profile gives triple membership and all colored adjacencies to the
quartic vertices. Sorting the cubic profiles allows arbitrary
relabelling of cubic vertices with the same seed data. The quartic
profiles retain the ordered adjacencies within that set. A minimal
profile has an admissible continuation for each completion up to
isomorphism. Unseeded vertices can always be named in discovery
order.

At excess three the program can choose the first available vertex
among identical seeded cubic vertices when giving it its first pair
edge. The still untouched vertices in this class can be permuted
freely while keeping all earlier choices fixed. Within a consecutive
group still untouched when processed, order the omitted colors. These
vertices already share an exceptional block, so simplicity prevents a
pair edge between them. The ordering and the earlier choice of first
representatives therefore impose compatible conventions. At smaller
excesses only the original ordering of omitted colors is used. All
four nine-row excess-three classes gave exactly the same canonical
keys and multiplicities when the search tried all possible endpoints.

As an additional test, propagation assigns one scalar variable to
each component of the cubic pair graph. Every cubic incidence is
then a known signed power of two times its component variable. Retain
two variables per quartic vertex. The remaining block sums give a
small linear system on exactly these variables. Nullity one is
necessary for a full-support circuit. The code tests this before
the ordinary linear test and the calculation of the closure.

The projected catalogue marks pinned singleton incidences in the
canonical profile with a separate size code. Equal profiles in a
fixed color orientation identify contacts up to row renaming. The
one-dimensional pinned frequency space then agrees up to a scalar.
This permits skipping equivalent orientations. For ordinary closures
a canonical profile is stored using only four first back references
per row. These determine the four partitions and hence all block
sizes. This encoding is lossless. Hashes are used solely to index
tables that compare complete keys.

## Evaluating refinements

The [evaluator](../experiments/sub12_eval.cpp) uses the block splitting
and future-span method of [sub10](sub10.md). The restriction space
\(H\) of chosen splits must have independent generating forms and no
row may vanish identically modulo \(H\). For stress dimensions up to
five it enumerates the options directly. At dimension one no splitting
is possible. At higher dimensions it uses the compressed states.
The final table at the upper rank can be summed directly after the
independence and row tests, because no future data are then needed.

### Merging symmetric states

At the upper rank the evaluator can further combine states using
swaps of coincident rows. Such a swap acts on the full stress space
and fixes every original block setwise. It permutes the choices in
each future table with their weights unchanged. Therefore the span
\(U\) of all future restrictions is invariant under the dual action.
The state consists of \(H\cap U\) and the remaining nonzero row
spaces in \(U/(H\cap U)\). Applying the dual action to both pieces
preserves the weighted sum over all continuations.

For two coincident rows \(i,j\), let \(t_S,t_D\) be stresses
supported on that pair with opposite unit entries in the indicated
coordinate and zero entries in the other coordinate. In dual
coordinates the action takes a form \(x\) to
\[
 x+x(t_S)(S_j-S_i)+x(t_D)(D_j-D_i).
\]
The code checks this action on every original row form. To encode
the transformed state it reduces the new row forms modulo the new
selected space, normalizes them and discards duplicates. It adds the
weight to any matching smaller key found in the table. This needs
only the equivalence of the two states, so it is safe to leave
unmerged pairs or incomplete orbits. Hyperplane tracking at the
lower rank uses the separate method proved in [sub10](sub10.md).

### Direct hyperplane check

The evaluator compiled with `-DSUB12_REFERENCE` also counts distinct
lines after computing the full restriction space, without the
future-span compression. At large stress dimensions the direct
calculation can group some choices at a pair of coincident rows
forming their own block in three colors. Call the fourth color
\(c\). The three private block equations force opposite row
frequencies in every color. The stress space thus has an independent
local two-dimensional factor, with the other rows unaffected.
Splitting two private blocks would force the whole pair to zero.
Leaving all three unsplit has weight \(-1\). Splitting exactly one
has three choices of weight \(1\). All three are equivalent for
subsequent tests, since the \(c\) frequency is a coordinate on the
remaining local line. Every later restriction involving the pair
depends only on that coordinate. The two row spaces also agree
under these identifications. For \(b\) such pairs at the same
\(c\) block, permuting the pairs preserves all remaining blocks.
It suffices to split one private block at each of the first \(k\)
pairs with total weight \(\binom bk 3^k(-1)^{b-k}\), for
\(0\le k\le b\).

The direct check has one further simplification for a tree of
coincident groups, all of size two except possibly one larger group.
With \(b\) groups this case is detected by
\(e-4(m-b)=b-1\). The left side counts the intergroup comparisons.
By connectivity the bipartite incidence graph between the groups
and blocks meeting several groups is then a tree. Each join adds
one rank, so the stress space is the direct sum of the local
stress spaces. The code also checks the support of these factors
in the chosen free coordinates.

At a pair with two private colors, splitting either one leaves a
local line on which both remaining colors are nonzero. The options
are equivalent. Indeed, selecting a different line changes the two
incident frequencies by fixed nonzero ratios. Allow a common
additional scalar \(s_i\) at each group \(i\) and a common
multiplier \(t_B\) on each external block equation. For any
prescribed ratios \(r_{iB}\ne0\) on incidences the equations
\(s_i r_{iB}=t_B\) have a nonzero solution by traversing the tree
from any root. Thus the resulting restrictions are related by
invertible maps preserving row coverage and all line coincidences.
The same argument with signs shows that sign changes of the
constituent groups in an external block can be chosen independently
of those in the other blocks. This permits summing the weights of
options related by such signs. A sign change on a group simply
changes the signs of its columns in an echelon matrix for the
option, followed by renormalizing the pivots.

## Arithmetic and reproducibility

The field prime is \(4194319>2^{22}\), tested by trial division.
The comparison matrix on at most twelve rows has rank at most
twenty-two by translation. For projected calculations there are at
most eight rows. Each comparison has Euclidean norm at most two, so
Hadamard's bound preserves all ranks in this field. Restricting a
stress incidence to zero is equivalent to separating that incidence
as a singleton. Restricting a whole row to zero amounts to removing
the row. Thus the coverage, circuit and hyperplane tests agree with
characteristic zero as well.

Signed 128-bit integers suffice. For each fixed closure the sum of
absolute weights over all refinements is the product of factorials
of its block sizes, by counting permutations by cycle partition. At
twelve rows the ranks are below \(2m-2\), so at least one color has
more than one block. This gives an upper bound of \((12!)^4/12\)
on that product. The additive inclusion-exclusion for the hyperplane
count introduces at most \(2^{12}\) terms per path, still within the
signed range. For all smaller sizes \(2^m(m!)^4\) already suffices.
When multiplying final weights by orbit sizes and summing, each
labelled system belongs to exactly one closure. The bound for these
totals is \(m(m!)^4\), since the hyperplane count is at most \(m\).

The [independent audit](../experiments/sub12_audit.cpp) decodes the
stored systems without using the generation code. It forms chains
inside blocks, applies fraction-free Bareiss elimination over the
integers and constructs a null basis scaled by the final nonzero
pivot. It checks the exact rank and every pairwise comparison in
each color. All intermediate Bareiss entries are minors, and the
scaled null vectors are given by Cramer's rule. The bounds above
therefore give signed 64-bit arithmetic ample room even for the sums
of products before exact division. A second check counts the
automorphisms directly by extending partial bijections in each
color orientation. At each step it can choose a row with the fewest
possible images, intersecting the remaining candidate sets with
the appropriate blocks or their complements. It checks each
computed orbit size against the stored multiplicity.

Run the following commands with assertions enabled. Use a fresh
working directory for a new version of the code. The generation
and evaluation programs use atomic checkpoint replacement.
Repeating the build command in the same directory resumes interrupted
stages and reuses finished ranks.

```sh
python3 experiments/sub12.py --build /tmp/sub12
python3 experiments/sub12.py --collect /tmp/sub12 > /tmp/sub12.csv
cmp experiments/sub12.csv /tmp/sub12.csv
python3 experiments/sub12.py
```

On eleven and twelve rows the upper-rank file has an intermediate
checkpoint after all extensions and before adding its atoms. These
atoms all have stress dimension one. Thus dimensions two and above
can be evaluated from this checkpoint while the top-size atom
generation runs. This is the purpose of the optional
`--extensions` argument of the combination program. The final file
combines the two sources by exact keys before evaluating dimension
one.

| Rows | Extensions | Atoms with 0 quartics | 1 quartic | 2 quartics | 3 quartics |
|---:|---:|---:|---:|---:|---:|
| 11 | 492,588 | 28,920 | 12,567 | 4,839 | 91 |
| 12 | 584,271 | 92,206 | 10,787 | 3,610 | 0 |

The extension count includes single rank increases. This can
produce an atom already in the ordinary catalogue, so the
upper-rank orbit count uses the union of these lists.

The collector checks sorted canonical keys, orbit divisibility,
stress dimensions and the matching of evaluation totals to every
rank file. The final command checks the compact table against
[sub10.csv](../experiments/sub10.csv) on eight through ten rows and
the independently computed leading terms in
[lead12.out](../experiments/lead12.out). I also compared each
canonical key and orbit size on eight through ten rows with the
original generator and found complete agreement on 561, 8,816 and
18,261 systems respectively.

For a separate check, build the reference evaluator and give it
copies of the sorted closure files in a fresh directory. The
following run checks both weight and hyperplane sums at the leading
rank. At the upper rank it checks the two smallest stress dimensions
using the compressed method, six and seven. Dimensions one through
five already use direct accumulation in the main calculation.
The checks agreed for all 33,981 leading orbits and all 94,655
upper-rank orbits in dimensions six and seven. The integer rank,
closure and automorphism audit passed on all 1,233,701 orbits in
the two ranks on eleven and twelve rows.

```sh
mkdir -p /tmp/sub12-ref
g++ -std=c++17 -O2 -DSUB12_REFERENCE experiments/sub12_eval.cpp -o /tmp/sub12-ref/eval
for n in 11 12
do
    d=$((n % 2))
    cp "/tmp/sub12/c-$n-$d" /tmp/sub12-ref
    /tmp/sub12-ref/eval "$n" "$d" /tmp/sub12-ref
    cmp "/tmp/sub12/e-$n-$d-1-24" "/tmp/sub12-ref/e-$n-$d-1-24"
    d=$((d + 2))
    cp "/tmp/sub12/c-$n-$d" /tmp/sub12-ref
    /tmp/sub12-ref/eval "$n" "$d" /tmp/sub12-ref 6 7
    sed -n '6,7p' "/tmp/sub12/e-$n-$d-2-24" > "/tmp/sub12-ref/expected-$n"
    sed -n '2,3p' "/tmp/sub12-ref/e-$n-$d-6-7" | cmp - "/tmp/sub12-ref/expected-$n"
done
```
