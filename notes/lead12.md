# The leading connected coefficients on eleven and twelve rows

Write \(r_m=\lceil(3m-2)/2\rceil\) and
\(L_m=[u^{r_m-m}]C_m^*\) in the notation of
[the connected expansion](../paper/expansion.tex). I obtain
\[
 \boxed{[u^5]C_{11}^*=757415372313600,\qquad
        [u^5]C_{12}^*=-6651794788531200.}
\]
The two contributions to the fifth relative coefficient are
\(18974852\) and \(-41660371/3\), giving \(15264185/3\) together.
They enter linearly, since both start at degree five.
The connected filtration makes these two ordinary leading coefficients
the same on all admissible groups. This calculation supplies only the
eleven- and twelve-row terms in the generic fifth coefficient.

The enumeration uses [a C++ program](../experiments/lead12.cpp)
for the irreducible closed systems and
[a Python program](../experiments/lead12.py) for the joins.
The Python calculation checks the joins both by direct summation over
partitions of endpoints and by a shorter recurrence. The latter extends
[the even formula](../proofs/even.md) to odd sizes.

## Result of the finite sums

Call a connected closed system an **atom** if deleting all comparisons of
any one block leaves its rows connected. Define \(b_m\) as the contribution
to \(L_m\) from systems whose closure is an atom. These symbols are local
to this note. In particular \(b_m\) here is a signed integer.

| \(m\) | \(b_m\) | \(L_m\) |
|---:|---:|---:|
| 2 | -3 | -3 |
| 3 | 48 | 48 |
| 4 | 24 | -408 |
| 5 | -2880 | 31680 |
| 6 | -6240 | -269760 |
| 7 | 1295280 | 50888880 |
| 8 | 3286080 | -439387200 |
| 9 | -710760960 | 154115619840 |
| 10 | -4395202560 | -1343579892480 |
| 11 | 656631360000 | 757415372313600 |
| 12 | 10472092646400 | -6651794788531200 |

For the short conversion put
\[
 B(z)=\sum_{s\ge2,\ s\text{ even}} b_s z^s/s!,\quad
 A(z)=\sum_{s\ge3,\ s\text{ odd}} b_s z^s/s!,\qquad f(z)=1-zB'(z).
\]
Let \(T=f(xT^4)\) with constant term one. The identities are
\[
 \sum_{m\text{ even},\ m\ge2}L_m\frac{x^m}{(m-1)!}=1-T,
 \qquad
 \sum_{m\text{ odd},\ m\ge3}L_m\frac{x^m}{m!}=A(xT^4).
 \tag{1}
\]
Consequently the odd-size analogue of the even extraction is
\[
 \boxed{L_m=(m-1)!\,[z^{m-1}]A'(z)f(z)^{4m}\qquad(m\text{ odd}).}
 \tag{2}
\]
Indeed \(w=xT^4\) satisfies \(w=xf(w)^4\), so (2) follows by
Lagrange inversion. For example, the coefficients of \(T\) at even
powers from zero through ten are \(1,3,68,2248,87180,3702546\).
These suffice to check both new entries directly in (1).

## Why the closures have one odd piece at most

Work over the rationals or an infinite extension of a fixed prime field
of characteristic greater than three. Closure includes every equality
of two labels in the same color holding identically on the solution
space. As in [the earlier audit](referee_fourth.md), the leading
coefficient is the sum of the signed weights of all connected systems
of rank \(r_m\) admitting a stress nonzero at every row. A stress assigns
a scalar to each incidence, with zero sum on each block and zero
direction-weighted sum at each row. For \(e\) comparisons its dimension
is \(e-r\), and coverage of every row can be checked by testing each row
separately on the whole stress space.

If deleting the comparisons of one block disconnects the closure into
\(h\) systems, intersect its blocks with each new vertex set. Every
stress restricts to a stress on each part, since summing the row
relations on that part gives the missing block sum. These parts still
admit row coverage. Each has its full solution space as a projection,
as the others can be translated to match the one shared label. Thus
they are closed and the rank is the sum of their ranks plus \(h-1\).
For sizes \(s_i\) the lower bound \(\sum r_{s_i}+h-1\) can attain
\(r_m\) only with at most one odd part, each at its minimum rank.

Conversely a single comparison joining two closed systems merges exactly
the two selected blocks in the new closure. Translation parallel to
the line of that comparison excludes any other color across the join.
For its own color, label differences from the common block vary
independently on both sides, so an equality requires both differences
to vanish identically. Repeating the decomposition gives a bipartite
tree of atoms and final blocks. Each edge represents a block of one
atom, called a leg. This description is unique. Two rows of the same
atom remain connected after deleting any final block. For two different
atoms the block on their joining path separates them. Hence the atoms,
their induced blocks and the incidence tree all follow from the closure.

Every even atom is a collapsed pair with four pair legs, or a simple
cubic piece of the [even classification](../proofs/even.md). In
particular, all its legs have size one or two. A cubic piece of size
\(s\) has \(3s/2\) pairs and \(s\) singletons. Its only full-rank
row-covered refinement retains all its pairs. A collapsed pair may
split zero or one leg. These give \(b_2=1-4=-3\) and
\(b_s=(-1)^{3s/2}D_s\) for even \(s\ge4\), where \(D_s\) counts
labelled simple pieces.

## Generating the odd atoms

The relative rank bound and circuit argument are proved in
[the earlier audit](referee_fourth.md). Here are the details needed to
prune that construction to atoms. In any covering stress the graph
joining just nonzero frequencies within a block must be connected for
an atom. Otherwise the internal comparisons and a spanning tree between
components already attain the minimum rank, exhibiting a decomposition
by single joins.

Begin with a minimal nonempty stress support. It is a circuit, with
one-dimensional stress space. The excess \(2r-3s+2\) of the selected
comparisons on \(s\) vertices is at most one by the relative bound, and
on a circuit it equals the number of quartic vertices plus the sum
of \(|B|-2\) over nontrivial blocks. Thus the initial possibilities
are cubic pairs, cubic with one triple, and pairs with one quartic vertex.

If more rows are needed, take a minimal support on new vertices with a
specified nonzero incidence into an old block. Treat each such incidence
as an individual pin with no block-sum constraint. As in the audit, the
increase in excess is at least
\[
 (p-2)+\#\{\text{new quartic vertices}\}
       +\sum_{B\text{ internal}}(|B|-2)
\]
for \(p\ge2\) pins. The excess stays between zero and one, so every
stage is at its minimum rank by parity. Two pins correspond to one
join with an ordinary circuit. If the last extension has two pins
the final closure splits, contrary to atomhood. A last extension with
three pins has an even old system, cubic new vertices and internal
pairs only. If their colors coincide, replacing the pins by a triple
gives an ordinary circuit. If distinct, adding a single vertex with
the opposite currents gives a cubic circuit. These are the only color
possibilities by the direction relations.

**The old system in the three-pin step is an even atom.** All previous
steps have excess zero, so the old closure is a tree of even atoms.
Write \(L_i\) for the three selected old labels and \(a_i\ne0\) for
the pin currents. Then \(\sum_i a_iL_i=0\) identically on the old
solution space. Indeed the relation follows on attached solutions by
summing the scalar products of the new row relations with their points.
The projection onto the old system is surjective. The rank gain on
the new variables alone already attains the full permitted increase,
and an extra constraint on the old variables would exceed it.

Suppose a single join divided the old system into two sides along a
block of color \(c\). If all attachments use one side, the join
persists in the new closure. Otherwise exactly one chosen label lies on
one side. Vary that side freely with the joined label fixed at zero and
the other side zero. The displayed relation forces the lone chosen
label to vanish. Relative translation perpendicular to the joining
direction forces its color to be \(c\). Translating back shows that it
is in the joining block. Its attachment can therefore be made on the
opposite side instead, again preserving the join. Either conclusion
contradicts atomhood.

Accordingly the program closes each ordinary odd circuit, then also
tries the two three-pin constructions on each even atom. It allows
three different old blocks of the same color. For three distinct colors
it filters by the necessary relation on the old label forms, with
coefficients given by the signed two-by-two determinants. Every result
is checked for rank and for a separating block. Repeated closures are
identified before summing.

### Numerical checks on generation

The exceptional vertex or ordered triple is discovered first. In the
triple case its color is fixed. In the ordinary cubic case fix the
omitted color at the initial vertex. The remaining pair members can
be available already discovered vertices or the next new name.
This gives every connected candidate in at least one labelling.
Removing the exceptional vertex or triple leaves a connected pair graph
on cubic vertices, by the no-cut argument for a vertex and by summing
row relations for a triple. In the latter case each remaining component
would need at least two of its three incidences.

A cubic vertex has a unique relation up to scale with coefficients
\(\pm1,\pm2\). Along processed pair edges, `Scales` stores the relative
signs and exponents of two in each component. Adding an edge either
sets the relative scale of two components or tests a cycle. The missing
quartic or triple equation then follows by summing all cubic relations.
As a check in characteristic zero there are no quartic successes.
The four incoming scalars would all be signed powers of two up to one
common factor. The sum and difference of two such numbers cannot both
be nonzero signed powers of two.

| Odd size | Circuit orbits | Atoms from full circuits | Candidate atoms after three-pin steps |
|---:|---:|---:|---:|
| 3 | 1 | 1 | 1 |
| 5 | 12 | 1 | 1 |
| 7 | 237 | 17 | 19 |
| 9 | 5286 | 274 | 287 |
| 11 | 133446 | 6108 | 6278 |

The canonical codes and stabilizer counts use the vertex profiles of
[the earlier audit](referee_fourth.md). There is an additional check
by counting labellings of all the circuit traversals. A cubic traversal
contributes \(4(m-1)!\) after specifying the initial vertex and omitted
color. A triple traversal contributes \(4m!/3!\) since there are four
possible colors and six orders of its members. A quartic traversal
contributes \(m!\) since its root is unique. Their sums agree with the
orbit counts weighted by \(8m!/|\operatorname{Aut}|\).

For twelve vertices only the simple cubic count is required. The
program tests connectivity after deleting any two vertices. This is
equivalent to three-edge connectivity for simple cubic graphs, as
shown in the even proof for one direction. For the other, a cut of
at most two edges has more than two vertices on each side by cubicity
and simplicity. Deleting the endpoints on just one side disconnects it.
The enumeration gives 65587 successful simple traversals, hence
\(D_{12}=4\cdot11!\cdot65587=10472092646400\).
All 21 common simple-piece totals agree with the independently
generated [cubic table](../experiments/cubic.csv), including the
twelve-row generic count and the smaller finite-characteristic counts.
The six generic even results agree with
[the separate Lagrange calculation](../experiments/lagrange.out).

Rank and closure tests use the prime 6700417, checked by trial division.
It exceeds \(2^{22}\), a bound on every nonzero maximal minor on at
most twelve rows by translation and the row norm bound. The test covers
adding or deleting comparisons, including splits of blocks. The sign
and exponent data use paths on at most twelve vertices. Field products
use 64-bit arithmetic. The labelled traversal counts and stabilizers use
64 bits, and sums of signed refinement weights use signed 128 bits.
The absolute weight bound \((12!)^4<2^{127}\) follows by the cycle
interpretation of the four partition weights.

## Summing refinements

For a fixed odd atom, refine each block in every way. Splitting a block
into \(k\) parts removes \(k-1\) comparisons and restricts the stress
space by the sums over the first \(k-1\) parts. By the stress dimension
formula the rank is unchanged exactly when all these added restrictions
are independent, including those from other blocks. At each step the
program rejects dependence or loss of row coverage. Both failures
persist. A surviving refinement has the same solution space and hence
exactly the given closure. Its weight is the product of
\(w_a=(-1)^{a-1}(a-1)!\) for its parts of size \(a\).

A useful consequence is that **no nonempty proper subset of a part
can have current sum identically zero**. Otherwise splitting at this
subset preserves the stress space and reduces the rank by one. Coverage
persists, so the result must disconnect by the minimum-rank bound.
Reversing the split then joins two systems by a single comparison,
and the closure could not be an atom. The program records subset tests
for the odd sizes that can receive children in the requested range.
For the eleven-row atom only its total weight is needed.

### From local to global refinements

Root the incidence tree at its unique odd atom when the size is odd.
At even size distinguish a row and use its atom as root. In either
case all children are even atoms. Consider a final block with parent
leg \(U\). A global refinement partitions its vertices into parts.
Make a graph on these parts with one edge for each child pair leg,
allowing loops. A singleton child contributes no edge.

Each graph component must meet \(U\), or its pieces are disconnected
from the root. Its intersection with \(U\) defines a part of the local
refinement of the parent. For each child keep the incoming leg unsplit
in its own local system. Every global stress restricts to stresses
on the local refinements. The current sum on each leg vanishes by
cutting the incidence tree and summing on one side. Summing on a
graph component now gives the required parent-part sum. Each induced
local refinement is connected. Any excursion from the atom into a
child subtree can only return via the same block, where its endpoints
are connected in this graph. An excursion through the parent can only
use the incoming leg. Thus collapsing excursions preserves local
connectivity. Coverage restricts too, so each local refinement has
full rank by the minimum-rank bound.

Conversely choose such local refinements. On each graph component the
parent currents are the prescribed divergences, of total zero. Hence
the child pair currents can be assigned by solving on a spanning tree
with free values on the remaining edges. A bridge carries the sum of
the parent currents on one side, up to sign. It is forced to zero
exactly when that side contains none or all of this component's
parent incidences, by the proper-subset observation. A nonbridge can
carry a generic nonzero value by circulation. These statements hold
simultaneously by avoiding finitely many proper subspaces.

An incoming pair of a simple cubic child requires nonzero current
for coverage. For a collapsed pair child, a zero incoming current
requires all other legs unsplit. A nonzero incoming current allows
at most one other split. In every allowed case, all other unsplit
pair currents can be made nonzero simultaneously by the three- or
four-color row relations. In particular, forcing a zero at an incoming
leg introduces no further zero among unsplit outgoing pairs. Thus
these rules are sufficient by descent from the root.

For completeness, the global rank is preserved. Suppose each block
\(B\) has \(k_B\) parts, \(c_B\) graph components and \(t_B\) child
pair legs. The circulation freedom is \(t_B-k_B+c_B\). At a child
pair the scalar agreement removes one dimension of the local stress
space since evaluation on the unsplit incoming leg is surjective.
At a singleton it removes none. With local stress dimensions \(d_A\)
the total dimension is therefore
\[
 \sum_A d_A-\sum_B(k_B-c_B).
\]
Relative to the closure, the local dimensions have already decreased
by \(\sum_B(c_B-1)\) in total, by the local rank test. The overall
decrease is exactly \(\sum_B(k_B-1)\), the number of lost comparisons.

### The cancellation giving (1)

Use exponential series in labelled rows. For a specified incoming
color let \(S,P_1,P_0\) be the child series with a singleton leg,
a pair receiving nonzero current, and a pair receiving zero current.
Let \(K_a\) be the summed weight for a connected graph component on
one specified part of \(a\) parent incidences with all its children.
The terminal part contributes \(w_a\).

Expand the weight of a zero bridge as \(P_1+(P_0-P_1)\), marking it
when the second term is used. Removing marked edges leaves a tree
of connected components. All parent incidences lie in one component,
since no marked bridge separates them. Within any component the
unmarked pairs have unrestricted weight \(P_1\). For fixed labelled
pair and singleton objects the sum over all partitions of their
individual endpoints is zero whenever there are at least two symbols,
by the cycle formula. The bivariate exponential series is therefore
\(1+y\), with \(y\) marking singleton objects. Its logarithm counts
connected graphs. Consequently the connected sum vanishes if there
is any unmarked pair. This also applies with fixed parent incidences
or marked-edge endpoints counted among the singleton objects.

Only a tree of marked edges, one part at each vertex, remains.
At its root each added singleton child supplies \(S\). A marked
edge supplies \(2(P_0-P_1)K_1\) by the choice of its endpoint at the
root. Adding \(j\) such objects to the \(a\) original symbols changes
the weight from \(w_a\) to \(w_{a+j}\), with the exponential factor
\(1/j!\). Thus, writing \(T=K_1\),
\[
 K_a=w_a(1+S+2(P_0-P_1)T)^{-a}=w_a T^a.
\]
In particular each local refinement of an \(s\)-row root contributes
its ordinary weight times \(T^{4s}\). Summing over odd roots gives
the odd identity in (1). For even roots the marked row gives the
extra factor \(s\).

To close the equation, the collapsed pair contributes
\(x^2 K_2^3/2\) to \(P_0\) and
\(x^2(K_2^3+3K_2^2T^2)/2\) to \(P_1\).
A simple cubic piece contributes nothing to \(P_0\). Its factors for
\(S\) and \(P_1\) are obtained from \(D_s x^s K_2^{3s/2}T^s/s!\)
by multiplying by \(s/(4T)\) or \(3s/(8K_2)\), respectively. These
are the mean numbers of legs of the specified color, with the chosen
leg left open. The color symmetry is transitive. Substituting
\(K_2=-T^2\) yields
\[
 1-T=ST+2(P_0-P_1)T^2
     =\sum_{s\text{ even}} s b_s x^s T^{4s}/s!.
\]
This proves the even identity and the defining equation for \(T\).

The independent implementation of the joins in `lead12.py` keeps the
bridge conditions explicitly. It partitions the endpoints of \(k\)
labelled pairs, tests graph connectivity and finds the bridge cuts by
edge deletion. It inserts each parent incidence into one of these
parts. With no pair there is just one part. Extra singleton children
must enter existing parts, so summing their insertions gives
\((1+S)^{-(a+2k)}\). A contribution with \(j\) forced zeros is weighted
by \(P_0^jP_1^{k-j}/k!\) besides this factor and the partition weights.
As each child has at least two rows, five pairs suffice. The code uses
exact rational series through five powers of \(x^2\), then compares
each final coefficient to (1).

## Small characteristics and the fifth coefficient

The same construction through ten rows works over growing extensions
of \(\mathbb F_p\). In the circuit generator, a discrepancy of signed
powers of two is tested modulo \(p\). This permits quartic successes.
The linear algebra, including the tests of which subset sums vanish,
uses the same field characteristic. The [field table](../experiments/lead12-fields.csv)
gives the following differences from the generic leading terms.

| \(p\) | \(L_9(\mathbb F_p)-L_9\) | \(L_{10}(\mathbb F_p)-L_{10}\) |
|---:|---:|---:|
| 5 | 425295360 | 987033600 |
| 7 | 13547520 | 0 |
| 11 | 0 | 0 |
| 13 | 0 | 0 |

These are exactly the coefficients of \(g_p-1\) at ordinary degree five
on nine and ten rows. Indeed, at ordinary degree four arithmetic is
excluded by the connected filtration. The [index bounds](referee_index.md)
limit degree five to the four displayed primes and give
\(|A|<5^{i-4}\) at connected degree \(i\ge6\). Since
\(5^{w(A)}\le|A|\), no such terms have effective order four. The
extraction is made before exponentiating. On the elementary groups
\(g_p=n\), so shifting down one power of \(u\) gives exactly the
displayed differences.

For a further check, [lead12_fifth.py](../experiments/lead12_fifth.py)
uses the [partial table](../experiments/partial.csv) through eight
rows, the values above, and the two leading coefficients of this note.
Write \(c_9=[u^5]C_9^*\) and \(c_{10}=[u^5]C_{10}^*\).
It yields the following cyclic formula with these two inputs left
explicit.
\[
 \boxed{\begin{aligned}
 a_5(n)={}&\frac{554929349}{70}+\frac{c_9}{9!}+\frac{c_{10}}{10!}\\
 &-\frac{76}{3}\mathbf1_{5\mid n}
   +12324\mathbf1_{7\mid n}
   +880\mathbf1_{11\mid n}
   +48\mathbf1_{13\mid n}.
 \end{aligned}}
\]
No other inputs from sizes nine and ten are needed. The script evaluates
the signed transform, exponentiates connected coefficients, multiplies
each coefficient of \(t^m/m!\) by \(U_m^3\) and divides out the Gaussian.
It uses rational series through \(t^{24}\), checking the four extra
powers after the degree bound of 20. The changes are additive since
two nonconstant arithmetic factors would cost at least six ordinary
degrees. The script also tests the product of all four primes.
I checked the same formula by the Newton operator method of
[asymptotic_coefficients.py](../experiments/asymptotic_coefficients.py).
The subleading inputs \(c_9,c_{10}\) require separate computations.

## Reproduction

Run the following commands at the repository root. The standard Python
library suffices. The C++ program requires a compiler supporting signed
128-bit integers. Retain the assertions.

```sh
g++ -std=c++17 -O3 -Wall -Wextra experiments/lead12.cpp -o /tmp/tq12
/tmp/tq12 > /tmp/tq12.csv
cmp /tmp/tq12.csv experiments/lead12.csv

g++ -std=c++17 -O2 -Wall -Wextra -DLEAD_SMALL experiments/lead12.cpp -o /tmp/tq12-small
{
    printf 'p,m,pattern,coefficient\n'
    for p in 5 7 11 13
    do
        /tmp/tq12-small "$p" | sed -e '1d' -e "s/^/$p,/"
    done
} > /tmp/tq12-fields.csv
cmp /tmp/tq12-fields.csv experiments/lead12-fields.csv

python3 experiments/lead12.py --fields
python3 experiments/lead12_fifth.py
```

The [generic data](../experiments/lead12.csv) record labelled simple
counts on even sizes, with the special value one for the collapsed
two-row system. On odd sizes through nine a slash separates the parts
of each local refinement. The bit string of a part records the vanishing
of its subset sums, with subsets indexed by their binary masks.
These entries are labelled multiplicities before multiplying by the
part weights. The `total` entry at eleven is already weighted.
The [recorded output](../experiments/lead12.out) includes both methods
of summing the joins. The final script accepts optional integer
arguments \(c_9,c_{10}\), in that order.
