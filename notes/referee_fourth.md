# Audit of the fourth correction

The nine-row value in [fast.md](fast.md) passes a separate enumeration.
I get
\[
 [u^4] C_9^*=154115619840,\qquad
 \frac{[u^4]C_9^*}{9!}=\frac{1274104}{3}.
\]
I found no missing family of diagrams or numerical defect in the proposed
cyclic answer
\[
 a_4(n)=-\frac{286201}{360}
       +576\mathbf 1_{5\mid n}+164\mathbf 1_{7\mid n}.
\]
The verification below distinguishes the new enumeration from checks of
the supplied computations. The new program counts the leading coefficient
on two through nine rows directly from the connected partition formula.
It also checks the leading terms through eight rows in characteristics
five and seven. The **subleading** eight-row coefficient still uses the
active diagram calculation of [fast.cpp](../experiments/fast.cpp).
The ten-row value has the separate [even calculation](../proofs/even.md).
I used the existing generic partial counts through seven rows.

## A check by closing systems and summing their refinements

[The independent program](../experiments/audit_fourth.cpp) has no data
inputs. It uses the no-cut-vertex argument and the relative rank bound,
then groups ordinary connected four-partition systems by their entire
solution space. This bypasses the active-count tables, the omitted-label
factors, their connected logarithm, and the hyperplane correction.

Let \(r_s=\lceil(3s-2)/2\rceil\). For characteristic zero take a growing
prime board. In characteristic \(p\) use growing elementary abelian
\(p\)-groups, or equivalently the additive groups of growing field extensions.
A stress **covers** the rows if each row is nonzero in some color. Existence
over an infinite extension is equivalent to every row being nonzero
somewhere on the stress space. This follows from the finite union of
proper subspaces argument. For a system with \(e\) comparisons and rank
\(r\) there are then \(n^{e-r}(1+O(1/n))\) covering stresses, by the union
bound on the excluded subspaces. If a row vanishes identically there
are none. Thus the leading coefficient at \(u^{r_m-m}\) is precisely
the sum of the signed partition weights over connected, row-covered
systems of rank \(r_m\), by [the connected formula](../paper/expansion.tex).

Close a system by including every equality between two labels of the
same color that holds identically on its solution space. Closure is
unique and preserves rank. For the generation step we may overcount
candidates, since equal closures are identified and every refinement
is tested for rank and coverage.

### Why the candidate list suffices

Choose a covering stress. In each color block join only the rows with
nonzero frequencies there. In this graph every row sees at least three
colors. If a vertex separated a component into two parts, summing the
row relations on each part would give two relations on disjoint nonempty
subsets of its colors. Each needs at least three colors. Thus there is
no such vertex.

Inside a connected component on \(m\) rows, any nonempty set \(S\)
satisfies the relative rank bound
\[
 r\ \ge\ b(S)+\left\lceil 3(m-|S|)/2\right\rceil,
\]
where \(b(S)\) is the rank of any internal comparisons implied by the
system on \(S\). Indeed, after contracting \(S\), each outside component
with the root restored has no cut vertex. Deleting an outside vertex
leaves paths to the root, by the original no-cut property. For more than
one outside vertex, open a cycle at the root and insert paths through
remaining components between two distinct attachments, which must exist
by the same property. This orders the vertices between two copies of the
root. A single outside vertex may be placed directly between the copies.
Expose first in this order and then independently in reverse order, with
the root fixed both times. At each vertex both orders see at least one
earlier color, and between them at least three. Picking at most two
different earlier colors in each order yields triangular pivots on the
outside variables, contributing at least three across both orders.
These pivots are independent modulo the internal equations. This proves
the bound, including the use of comparisons in the closure.

If the support graph has several components of sizes \(s_i\), their
comparisons and a spanning tree of the original comparisons between
components cost at least
\(\sum_i r_{s_i}+h-1\) ranks, by independent translation of each
component. At rank \(r_m\), at most one component is odd, each is at
its minimum rank, and the selected comparisons already span the full
system. Two closed systems joined by just one comparison remain closed
after merging the two chosen blocks. Relative translation perpendicular
to that color rules out any further color across the join. In the joined
color all label differences from the chosen blocks can vary independently
on the two sides, so only the chosen blocks merge. Each side still has
its full solution space as a projection. The program implements these
joins in `join`.

Consider now a connected support graph. A minimal nonempty incidence
support of a stress gives a circuit with one-dimensional stress space,
by cancelling a coordinate of two independent stresses. Blocks restricted
to it have size at least two. If it uses \(s\) vertices, \(e\) comparisons,
\(a\) quartic vertices and \(b=\sum_B(|B|-2)\) over nontrivial blocks, then
\[
 2(e-1)-3s+2=a+b.
\]
The relative bound makes this at most one. Hence the circuit consists
of cubic vertices and pairs, with at most one exception, either a
quartic vertex or a triple block.

To extend a selected system on \(S\), choose a crossing incidence outside
\(S\). Treat all outside occurrences of blocks meeting \(S\) as individual
pins, each without a block-sum constraint. Minimize a stress support
containing the chosen pin in this projected system. The restriction of
the original stress supplies a witness. Any independent second stress
could be made zero at the chosen pin and used to cancel another incidence,
so the projected stress dimension is one. If the support uses \(t\)
vertices, \(p\) pins and \(e'\) equations including one per pin, its
projected rank is \(e'-1\). The increase in rank on attaching the pins to
old vertices is at least that much, by projection onto the new variables.
The increase in \(2r-3|S|+2\) is at least
\[
 2e'-3t-2=(p-2)+a+b,
\]
with \(b\) now for internal blocks. The pin forces sum to zero by
summing all row relations, so \(p\ge2\). The relative bound caps the
cumulative excess at one. Parity therefore fixes the selected rank at
the minimum for its size at every stage. In particular an increase by
two from an extra independent old constraint is impossible.

* With two pins, they have the same color and opposite values. Summing
  the scalar products of the row relations with the corresponding new
  points shows that the two pinned labels agree in every solution.
  Pair the new vertices in that color. This gives an ordinary circuit,
  since imposing the new zero-sum condition preserves the witnessing
  stress in a one-dimensional space. The attached system is generated
  by a single comparison of this circuit with the old system. Indeed
  they now have equal labels at both pins, so the two old attachment
  labels must agree. Such a comparison on the old system is already
  forced, since the single join attains the full allowed rank.
* With three pins, all new vertices are cubic and all internal blocks
  are pairs. The old size is even and the increment is odd. Either
  all three colors agree or all are distinct. In the former case restore
  the triple, giving an ordinary circuit. In the latter add one vertex
  with three pair edges and opposite currents, giving a cubic circuit.
  In either case restriction to the original projected system is
  injective on stresses and the witness extends. The program reverses
  these operations in `prepare` and tries every attachment in `graft`,
  **including three different old blocks of the same color**. It checks
  the rank of the result and closes it.

All choices can be made inside the target closure. On using all vertices
the selected rank equals the target rank, so the resulting closure equals
the target. Conversely a candidate of the correct rank contributes only
through refinements passing the tests below.

### Circuit test, symmetries and refinement weights

The program seeds the exceptional vertex or triple first. Otherwise any
first vertex may omit color zero after a color symmetry. At each vertex
it chooses its omitted color, then supplies each missing pair by an
available later vertex or the next undiscovered vertex. Any connected
candidate can be labelled by this discovery order. Remove the quartic
vertex, if present, or the triple block, if present. The remaining graph
of pair edges between cubic vertices must be connected. For a quartic
vertex this follows from the no-cut property. After removing a triple
each remaining component must contain at least two of its members by
summing row relations, so there is only one.

At each cubic vertex the signed two-by-two determinants of the other
two directions give the unique relation up to scale. Propagate the
scale along the remaining pair edges, requiring opposite currents.
The missing quartic relation or triple sum follows by summing the cubic
relations. This is a necessary and sufficient test. Starting at \(2^9\)
makes every tree division exact, since a step divides by at most two.
There are at most eight tree steps and one further edge to test.
All values have magnitude at most \(2^{18}\). The generic test compares
integers directly, while in small characteristic it checks discrepancies
modulo the given prime.

For each of the eight allowed color permutations, order vertices greedily
by the four block sizes and four references to earlier vertices. A reference
specifies the first earlier member of that block, or zero for a new block.
Branch at every tie. The least code determines the complete diagram, and
every isomorphism to this representative induces one of the tied paths
by invariance of the choices. Thus the number of minimizing paths is the
stabilizer order, and \(8m!\) divided by it counts labelled systems.

For a fixed closure, let \(V\) be its stress space. Splitting a block into
\(k\) parts loses \(k-1\) comparisons. It restricts \(V\) by the sums of
currents over the first \(k-1\) parts, since the full sum is already zero.
The rank of the refinement is unchanged exactly when **all** these new
linear forms, together for all blocks, are independent. The test follows
from \(r=e-\dim V\). Also each row must still have at least one nonzero
coordinate form on the restricted space. Testing the two diagonal
coordinates suffices, by the row relations. Both failures persist upon
further refinement. A rank-preserving refinement has exactly the same
closure and is connected, since disconnected parts could translate
independently. Thus it is counted in exactly one closure.

The code splits each block by choosing the part containing the least
remaining vertex, multiplying by its signed factorial. It groups options
having identical restrictions by reduced row-echelon form. Subsequent
independence and coverage depend only on that space. The running weights
and sums use signed 128-bit integers. Absolute sums for any fixed collection
of blocks are at most the product of their size factorials by the cycle
interpretation of the weights, hence at most \((9!)^4\). Even a crude
extra factor of \(8\cdot9!\) fits. For the generic linear algebra, the
prime 65537 exceeds \(2^{16}\), a bound for the nonzero maximal minors
on nine rows by translation invariance and Hadamard. This applies to
adding any comparison or deleting incidences in a row as well. Therefore
closure, rank and coverage agree with characteristic zero.

### Results and reproduction

| Rows | Circuit orbits | Candidate closure orbits | Generic leading coefficient | Characteristic 5 | Characteristic 7 |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | -3 | -3 | -3 |
| 3 | 1 | 1 | 48 | 48 | 48 |
| 4 | 5 | 2 | -408 | -408 | -408 |
| 5 | 12 | 2 | 31680 | 31920 | 31680 |
| 6 | 30 | 11 | -269760 | -269760 | -269760 |
| 7 | 237 | 34 | 50888880 | 51090480 | 50888880 |
| 8 | 298 | 87 | -439387200 | -439225920 | -439387200 |
| 9 | 5286 | 657 | 154115619840 | | |

The orbit columns use characteristic zero and only the minimum rank.
Run from the repository root with assertions enabled.

```sh
for p in 65537 5 7
do
    g++ -O2 -std=c++17 -Wall -Wextra -DAUDIT_FIELD=$p \
        experiments/audit_fourth.cpp -o /tmp/tq-audit-fourth-$p
    /tmp/tq-audit-fourth-$p
done
python3 experiments/fast_check.py
```

## Checks specific to the active diagram method

**Support and order.** Restriction to nonzero frequencies leaves every
surviving block with at least two entries. Inserting an omitted entry
in a block of size \(b\) multiplies its weight by \(-bu\), and creating
a singleton multiplies by one. With the order of insertion fixed there
is a unique history for each final partition, giving the stated factor
\(R\). A monomial of order \(k\) in \(\log R\) touches at most \(k+1\)
components because each power sum has degree \(k+1\). In the logarithm
of the labelled series, links on disjoint sets of components factor,
so \(h\) components require links costing at least \(h-1\). Consequently
an omitted term of excess \(d\) in any one factor can affect the answer
only when the sum of component excesses is at most \(10-m\). For
\(m=8,9,10\) these budgets are \(2,1,0\). The component excess has its
size's parity. This gives exactly the truncation in the note, including
the single extra hyperplane term for even sizes up to eight. Lower
members of the truncated moment sequence may be inaccurate beyond their
declared precision. Their cancellations occur before extracting the
needed connected coefficients.

**Generation through excess two.** The pin argument above admits one
more unit of excess in the eight-row calculation. Thus at most four
pins are needed. If every represented color sums to zero, their ordinary
blocks consist of one block or two pairs of distinct colors. For two
pairs the source circuit has excess zero, explaining the guard in
`Search::base`. Otherwise at least three color sums are nonzero and a
further zero group would require five pins. Adding one vertex to absorb
these sums gives an ordinary circuit of excess at most one. The two
inverse operations in `base` and the one-vertex deletion cover all these
cases. The projected supports have connected internal graph, since
different components of that graph would support separate stresses.
All color orientations of a projected circuit are retained, and the
anchors may use old singletons or repeated old blocks. It is safe to
delay coarsening old blocks until all vertices have been used. Each
required pin can be attached to any old member of its target block,
so every intermediate comparison is available in the target. The
relative bound then prevents premature pruning. Coarsening is monotone
in rank, and `complete` also continues from candidates failing activity.

**Implementation and numerical range.** In `Canon::walk` every newly
discovered set starts sorted by vertex number. Its order is permuted
exhaustively and restored on return. When a prefix first improves the
best code the first continuation sets a new best with the same prefix,
so the subsequent equality comparison is valid. Every minimizing
traversal determines a unique row and color isomorphism. The contribution
per color orientation after division by eight is \(m!/a\) times the
weight, where \(a\) is the combined stabilizer order. Repeated active-count
vectors correctly accumulate. The final integer divisions are checked.
The bound \(8(1+4m)(m!)^4\) is less than \(2^{96}\) at ten rows.
The factorials and \(8m!\) fit signed 32 bits. Field products use 64 bits,
masks have room for the two sentinels, and pivots use at most 20 bits.
In both elimination routines only the initialized tails of pivot rows
are read. The unsigned hash wraps by definition and full keys are compared.
For generic rank tests \(524287>2^{18}\) covers both ten ordinary rows
and nine projected rows. Deleting one or two incidences reduces testing
zero or proportional stress forms to dimensions of systems with the
same minor bound. I found no overflow or rank ambiguity in this range.

**Conversion and arithmetic.** I ran [fast_check.py](../experiments/fast_check.py).
Its direct partition cumulants agree with the archived values including
\([u^4]C_8^*=7783337520\). The support series through \(t^{20}\) is
sufficient because after dividing by the Gaussian the order-four
polynomial has degree at most 16. The calculation uses supplied
lower-order values for coefficients beyond the active tables. I checked
the reconstruction in [fast.py](../experiments/fast.py) against the
formula for \(W_m\). At \(u=1\) all arithmetic factors specialize to one
on the trivial group and \(H_7=0\), supplying its last coefficient.

The contraction bound in the paper gives \(|A|\le\binom{i+1}{\lfloor(i+1)/2\rfloor}\)
at connected ordinary degree \(i\). For \(i=4\) this allows only the
trivial source and orders five and seven. From \(i=5\) onward this bound
is strictly smaller than \(5^{i-3}\), starting at \(20<25\) and growing
at most twofold per step. Hence \(i-w(A)\ge4\). The connected filtration
excludes nonconstant factors at ordinary degree four on nine or ten
rows. At degree three the [wheel calculation](../paper/wheel.tex) and
the cancellation in [corrections.tex](../paper/corrections.tex) leave
only \(240(g_5-1)\) relative to the generic value in \(C_5\).
On elementary groups of exponent \(p\), \(g_p=n\), so the leading
differences on rows seven and eight in the new table give the degree-four
shifts directly. For six rows the separate
[line-intersection calculation](referee_connected.md) gives the shifts
\(306720-6\cdot240\cdot150=90720\) and \(19680\).
The five-row term has no further arithmetic correction at degree four
by \(\deg H_5\le8\) and absence of arithmetic on smaller sizes.

Dividing the degree-four shifts by the corresponding factorials gives
\(126+40+4\) for \(g_5-1\) and \(82/3\) for \(g_7-1\).
The lower-order wheel contributes \(2t^5\) times \(g_5-1\).
Its product with the order-one exponent at one contributes \(-14\).
Writing \(g(t)=\exp(-3t^2/2)\), the other contribution is
\(\frac32(2t^5g)''(1)/g(1)=-12\).
This leaves \(144(g_5-1)+(82/3)(g_7-1)\). The independently recomputed
final series using the supplied tables gave
\(1,2,-19/6,-1411/15,-286201/360\), with changes of eight and 576 at
orders three and four on multiples of five and 164 at order four on
multiples of seven. These are additive even on multiples of 35.
