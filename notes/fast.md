# Computing the fourth correction from stresses

This calculation uses the definitions of \(H_m,W_m,C_m\) in
[the connected expansion](../paper/expansion.tex). Here **generic** means
evaluating every arithmetic factor \(h_A(G)\) at one. Equivalently, we can
use the polynomial valid on sufficiently large prime boards.

## Keeping the nonzero frequencies

A diagram on \(m\) rows is a partition in each color \(X,Y,S,D\). A
singleton is an omitted incidence. All other incidences are active.
We consider only diagrams with at least one active incidence per row,
as required by the nonzero-row condition in the signed Fourier transform.
The size of the active set in color \(j\) is \(a_j\). Write \(e\) for
\(\sum_B(|B|-1)\), and write \(r\) for the rank of the equality
equations on the \(2m\) board coordinates. A stress assigns frequencies
\(\alpha_{ij}\) to the active incidences, extended by zero at omissions.
They satisfy
\[
 \alpha_{iX}+\alpha_{iS}+\alpha_{iD}
 =\alpha_{iY}+\alpha_{iS}-\alpha_{iD}=0,
 \qquad \sum_{i\in B}\alpha_{ij}=0
\]
for each row and block of color \(j\). The stress space has dimension
\(e-r\). Indeed, every zero-sum vector on one block has a unique
expression as a linear combination of the edges of a spanning tree,
oriented with arbitrary signs. The row relations then say that these edge
coefficients give a dependency of the equality equations.
We call the diagram **active** if a stress exists that is nonzero at
every active incidence.
Over the rationals the condition is equivalent to every active coordinate
being nonzero somewhere on the stress space. Each row then has degree
three or four by pairwise invertibility of the directions.

For a diagram \(D\) let \(F_D(n)\) count the stresses with all active
coordinates nonzero over a sufficiently large prime field. It is a
polynomial by inclusion-exclusion on linear subspaces. It vanishes
identically for diagrams that fail the activity condition. Otherwise
\[
 n^{m-e} F_D(n)
   =u^{r-m}(1-H_Du+O(u^2)),\qquad u=1/n,
\]
where \(H_D\) counts distinct hyperplanes obtained by setting one active
coordinate equal to zero in the stress space. This follows by taking the
union of these hyperplanes, since distinct ones meet in codimension two.

Expand \(W_m\) by Fourier inversion on each equality block, as in
the paper. Group each term by the support of its frequencies and the
restrictions of the four partitions to these supports. This gives
\[
 W_m=\sum_D w(D)n^{m-e} F_D(n)\,R(m,\mathbf a),
 \quad R(m,\mathbf a)=
 \prod_{j=1}^4\prod_{i=a_j}^{m-1}(1-iu).
\]
Indeed, for an omitted incidence inserted into a partition on \(i\)
elements, a new singleton has factor one. Insertion into a block of size
\(b\) multiplies the signed partition weight by \(-b\) and the Fourier
prefactor by \(u\). The sum over options is \(1-iu\).
Here \(w(D)=\prod_B(-1)^{|B|-1}(|B|-1)!\).

Before multiplying by \(R\), the weights multiply across connected
components with \(m\) and \(\mathbf a\) added. In the logarithm defining
\(C_m\), a collection of \(h\) connected components needs at least
\(h-1\) additional powers of \(u\). To see this, expand
\[
 [u^k]\log R=-\frac1k\sum_{j=1}^4
 \bigl(S_k(m)-S_k(a_j)\bigr),
 \qquad S_k(x)=\sum_{i=0}^{x-1}i^k.
\]
This is a polynomial of degree at most \(k+1\) with zero constant term
in the totals. Substituting the component sums, each monomial involves
between one and \(k+1\) components. Regard it as a hyperedge on the
components it involves. Exponentiating allows multisets of these
hyperedges, with weights factoring over disjoint connected parts.
The labelled exponential formula gives just the connected structures in
the logarithm. A hyperedge at order \(k\) joins at most \(k+1\) components,
proving the assertion.

For one active connected diagram on \(s\) rows define
\(d=2r-3s+2\). The connected bound gives \(d\ge0\).
For a collection of sizes summing to \(m\) and individual excesses \(d_i\),
the lowest possible contribution to \(C_m\) has degree at least
\[
 \sum_i (r_i-s_i)+h-1 = \frac{m-2+\sum_i d_i}{2}.
\]
An additional power in any component weight increases its effective
excess by two. To obtain \(C_8,C_9,C_{10}\) through degree four it
therefore suffices to compute each connected weight through excess
\(D_s=\min(2-(s\bmod 2),10-s)\). Only even \(s\le 8\) at \(d=0\)
require the second term involving \(H_D\).

## Rank bounds on every subset

Let the active connected diagram have \(m\) rows and rank \(r\).
For *every* nonempty subset \(S\) of rows the rank of the internal
equations satisfies
\[
 r(S)\le r-\left\lceil\frac{3(m-|S|)}2\right\rceil. \tag{1}
\]
Here all equalities forced by being in a common block are available.

As in the connected proof in the paper, put a clique on each active block.
The graph has no cut vertex. Indeed, the sum of the two stress equations
over each part left by deleting one vertex gives a nonempty relation on
a disjoint set of the colors at that vertex. Each part requires at least
three colors.

Fix the coordinates of \(S\). Contract \(S\) to a root. Each connected
component of the remaining vertices, with the root restored, forms a
graph with no cut vertex. Deleting any vertex other than the root leaves
every remaining vertex connected to the root by the original no-cut
property. Deleting the root leaves the chosen component. Order the
component with the root available at both ends, so each vertex has an
earlier and a later neighbor. For a single vertex this is immediate.
Otherwise start with a cycle through the root, opened at the root. Each
remaining connected piece has two distinct attachments to the ordered
set and a path between them can be inserted, using the root as an
endpoint when necessary. This gives the required order by iteration.

Expose the coordinates outside \(S\) in this order or its reverse, keeping
\(S\) fixed both times. If a row shares \(a\) distinct labels with earlier
rows in one order and \(b\) in the other, then \(a,b\ge1\) and
\(a+b\ge3\). Thus the two pivot counts sum to at least three by
\(\min(2,a)+\min(2,b)\ge3\). In either order the chosen equations
are independent on the outside variables, by triangular elimination in
reverse exposure order. Their span meets the span of the internal
equations only in zero. Adding the internal rank gives (1).

## Generating a sufficient family

Call an inclusion-minimal nonempty support of a stress a circuit.
The stress space restricted to that support has dimension one,
since otherwise a linear combination could remove a coordinate.
Conversely an all-active one-dimensional stress space has minimal
support. Restrict the blocks to the support. A surviving block has
size at least two by its zero-sum constraint. The resulting diagram
is connected, since stresses on disconnected components separate.

Start with any circuit of the target active diagram. On its \(s\) rows
the degree-three condition gives
\[
 2e-3s=\#\{\text{degree-four vertices}\}+\sum_B(|B|-2),
\]
where the sum is over active blocks. Its rank is \(e-1\), so (1)
bounds the right side by the target excess, at most two.

Suppose a connected subdiagram has already been selected on rows \(S\).
If there are other rows, at least one block of the target crosses the cut.
In the projected problem on the remaining rows, turn every incidence
in a block meeting \(S\) into a separate pin to the origin in that color.
The other active blocks retain their zero-sum stress conditions. A pin
is one equation on a single row's label and its frequency has no block
equation. Restricting an all-active stress gives a stress of this
projected problem. Choose a minimal stress support containing a specified
pin. It is a circuit, since a stress on a proper subset omitting that pin
could be subtracted to cancel another coordinate while keeping the pin.
The rows \(T\) of the circuit are connected by its internal blocks,
with a single row allowed. Otherwise the stress splits into nonzero
stresses with smaller supports.

Write \(t=|T|\), \(p\) for the number of pins in this circuit, and
\(e'=p+\sum_B (|B|-1)\) for the equation count with internal blocks.
Its projected rank is \(e'-1\). Adding the selected equations costs at
least this much rank, since restriction to the new variables gives
exactly the projected equations. Summing the row stress equations shows
that the pins give a nonempty relation among directions, so \(p\ge2\).
The increase in excess is at least
\[
 2e'-3t-2=(p-2)+\#\{\text{degree-four vertices in }T\}
                   +\sum_B(|B|-2)\ge0.
\]
Applying (1) to \(S\cup T\), this increase is at most the remaining
excess budget. In particular \(p\le4\). Attach the pins to old rows of
the appropriate color in the target block, then continue. Even if old
members of the same target block have yet to be joined, it suffices to
choose any one of them as the attachment. At the end coarsen by merging
blocks within colors, including singletons, to recover the target.
Every step gives a subdiagram of the target, which ensures (1) throughout.

All needed projected circuits can be obtained from ordinary circuits
of excess at most two.

* If the pin frequencies sum to zero separately in every color, replace
  each color group of pins by one block. The result is a circuit since
  its stress space is a subspace of the one-dimensional projected space
  and contains the all-active stress. There are either one block or two
  pair blocks of different colors. With \(b\) blocks the excess is
  \(2e'-3t-2b\), at most two.
* Otherwise the nonzero color sums form a relation involving at least
  three colors. No remaining color has a nonempty zero-sum group, since
  this would require at least five pins in all. Introduce one extra row
  and place it in a block with the pins of each represented color,
  assigning it the negatives of their sums. This gives an all-active
  stress, and restriction to the original rows injects the stress space
  into the one-dimensional projected space. The ordinary circuit now
  has excess \(2e'-3t-3\), at most one.

For the reverse construction it is enough to delete one block, two
pairs of different colors, or one row of each ordinary circuit in the
catalogue. In the last case all other members of the blocks through that
row become separate pins. Keep just the resulting projected circuits.
The size bounds suffice since the initial ordinary circuit has at least
two rows and the extension uses at most \(m-2\) new rows.

## Checks on the implementation

[fast.cpp](../experiments/fast.cpp) enumerates ordinary circuits by
breadth-first discovery in color order. In the catalogue a block is
recorded when its first vertex is processed. Its remaining members
may be any available later discovered vertices and any number of new
vertices. New names are consecutive, which is sufficient up to
relabelling. The branch spends one unit of excess per quartic vertex
and \(b-2\) per active block of size \(b\). A circuit in this range has
a degree-three vertex. Otherwise it has at most two vertices and the
only possible two-vertex diagram has all four colors tied, giving
stress dimension two. Thus the initial vertex may omit the first color.

The symmetry group used on colors has order eight. Interchanging
coordinates, changing one sign and passing to sum and difference
generate the permutations preserving the unordered bipartition
\(\{\{X,Y\},\{S,D\}\}\). They are invertible changes of variables
and rescalings of labels in every field being used.
For projected circuits all eight orientations are retained as
needed for attachment to an old diagram.

The canonical form is an array in discovery order. Each incidence
records omission, a pin, or the first index in its block. For each
eligible root and color permutation, branch over every ordering of
newly discovered members of each block. It suffices to use roots with
lexicographically smallest ordered list of block sizes, with omissions
counted as zero and pins as one. That condition is invariant under
isomorphisms. Take the smallest array over the resulting traversals.
The array determines the diagram and the number of traversals attaining
it is the stabilizer order \(a\), since each isomorphism onto the chosen
representative prescribes one root, one color permutation and the order
of each newly discovered set. The hash tables compare full arrays.

For the orbit of an ordinary diagram on \(s\) rows, let
\(z^{\mathbf a}\) mark the active counts. Its enumerator is
\[
 \frac{s!}{a}\sum_{\sigma\in D_8} z^{\sigma\mathbf a}.
\]
The code multiplies by eight during summation and divides exactly before
writing. The bound \(8(1+4s)(s!)^4\) on any absolute intermediate sum
comes from the four partition weights and the number of incidence
hyperplanes. It fits signed 128-bit integers for \(s\le10\).
The final traversal computes ranks both from the stress equations
and from a basis of the primal solution space. A merger costs zero if
both labels agree on that basis, and one otherwise. The two methods
must agree on the rank. Activity is tested on the entire stress space
by checking that each indicated coordinate is a nonzero linear form.
Counting projective classes of these forms gives \(H_D\).

All rank tests for the generic calculation use the prime 524287.
Its primality is checked by trial division. An ordinary equality matrix
has rank at most 18, and every row has norm at most two.
The same bound holds for the projected matrices since these have
at most nine rows of board points and pin equations have norm at most
\(\sqrt 2\). Every relevant nonzero maximal minor has absolute value at
most \(2^{18}\). Thus all ranks agree with those in characteristic zero.
This also verifies activity and the count of hyperplanes. Setting any
one or two frequencies to zero simply deletes these incidences, leaving
a stress system of the same kind. The resulting dimensions determine
whether a form vanishes identically and whether two nonzero forms have
the same kernel.

[fast.py](../experiments/fast.py) reads the diagram weights with their
active counts. It adjoins the component containing a distinguished
row and distributes labels with binomial factors to exponentiate the
series, multiplies by \(R\), then takes the connected logarithm. The
result is checked against [generic.csv](../experiments/generic.csv)
through the available degrees on two to seven rows and the known
leading coefficient on eight rows. To recover the coefficient of
\(u^{12}\) in \(H_8^*\), use \(H_7^*(1)=0\) to supply the only
missing coefficient of \(H_7^*\). This identity holds since all
arithmetic factors are one at the one-element board.

[fast_check.py](../experiments/fast_check.py) separately evaluates the
connected interaction of \(h\) given components as a sum over ordinary
set partitions \(\rho\) of those components. Its summand is
\[
 (-1)^{|\rho|-1} (|\rho|-1)!
 \prod_{B\in\rho} R\left(\sum_{i\in B}s_i,\sum_{i\in B}\mathbf a_i\right).
\]
This provides a check of both the logarithm and the degree truncation.
It then computes the normalized support series to degree 20 in \(t\)
by direct multiplication with \(U_m^3\) and \(\exp(3t^2/2)\).
All terms beyond degree \(4j\) tested at order \(j\le4\) vanish.

## Recovering the arithmetic terms

Use the bound \(|A|\le\binom{i+1}{\lfloor(i+1)/2\rfloor}\)
for each summand \(u^i h_A\) of a connected coefficient in the paper.
At ordinary degree four this is 10. Only \(g_5\) and \(g_7\) can occur
besides the constant. For every \(i\ge5\) it is strictly less than
\(5^{i-3}\), starting with \(20<25\) and growing by a factor of at
most two per step. Hence no higher degree can contribute at effective
order at most three.

Run the calculation to effective order three with ranks taken over
\(\mathbb F_p\) for \(p=5,7\). This computes the polynomial in \(u\)
on the additive groups of \(\mathbb F_{p^k}\) for large \(k\).
The frequency equations are linear over these fields and the
coefficient matrices are defined over \(\mathbb F_p\). Extension of
scalars preserves the ranks. In particular, activity is correctly tested
by checking the individual coordinate forms even if the union of their
kernels covers the base-field stress space.

Write the contribution at degree \(i\) as the generic value plus
\(\sum_p b_{m,i,p}(g_p-1)\). On the above elementary groups the
difference from the generic value at degree \(j\le3\) is
\(b_{m,j+1,p}-b_{m,j,p}\). At degree three the wheel gives
\(b_{5,3,5}=240\) and all other entries vanish. In \(C_5\)
there is no arithmetic term of degree four since \(H_5\)
has degree at most eight and smaller sizes have no arithmetic terms.
For \(m=6,7,8\), the differences at degree three therefore give
\(b_{m,4,p}\) directly. Sizes nine and ten have leading degree four,
whose coefficient is independent of the group by the connected
filtration.

| \(m\) | \(b_{m,4,5}\) | \(b_{m,4,7}\) |
|---|---:|---:|
| 6 | 90720 | 19680 |
| 7 | 201600 | 0 |
| 8 | 161280 | 0 |

The six-row result agrees with direct Smith elimination. Dividing
these shifts by \(m!\) and adding the lower-order wheel contribution
gives a change to the fourth correction of
\[
 144(g_5-1)+\frac{82}{3}(g_7-1).
\]
In detail, the first column contributes \(126+40+4\) at degree
four in the connected exponent. The lower-order shift in that
exponent is \(2t^5(g_5-1)u^3\). It contributes another \(-14\)
on multiplying by the order-one exponent at \(t=1\), and \(-12\)
under the first operator \(V_1(D)\) applied to the Gaussian times
\(2t^5\). This gives 144. On cyclic boards these shifts amount to
576 on multiples of five and 164 on multiples of seven.

## Reproduction

From the repository root, run the following commands. The expansion
script uses SymPy. The separate check uses only the Python standard library.

```sh
g++ -O2 -std=c++17 -Wall -Wextra experiments/fast.cpp -o /tmp/tq-fast
/tmp/tq-fast > experiments/fast.csv
for p in 5 7
do
    g++ -O2 -std=c++17 -Wall -Wextra -DFAST_PRIME=$p experiments/fast.cpp -o /tmp/tq-fast-$p
    /tmp/tq-fast-$p > experiments/fast-char$p.csv
done
python3 experiments/fast.py
python3 experiments/fast_check.py
```

The C++ executable accepts a last row count followed by an optional
first output row count. For example, the two runs with arguments
`8` and `10 9` give the same generic table on concatenation after
discarding the second header. In the second run only excess up to one
is needed at every stage. The elementary-group calculations stop at
eight rows.

The separate check also recomputes the raw entries on two to four rows
by enumerating the Cartesian product of the four partition sets. It
uses a prime of 101 and computes dimensions by deletion of incidences
in a primal matrix. This checks every active-count entry, including
the subleading term and the symmetry factors.

For the generic runs the following orbit counts include both row and
color symmetry. The ordinary circuits column includes all permitted
excesses at the indicated size. The active column counts the retained
diagrams, including those with zero net contribution after summing
with other diagrams.

| Rows | Ordinary circuits | Active diagrams |
|---:|---:|---:|
| 2 | 1 | 2 |
| 3 | 1 | 6 |
| 4 | 13 | 78 |
| 5 | 12 | 117 |
| 6 | 245 | 3643 |
| 7 | 237 | 5006 |
| 8 | 6511 | 228659 |
| 9 | 5286 | 242886 |
| 10 | 3898 | 209952 |

## Values

The [complete output](../experiments/fast.out) gives
\[
 \begin{array}{c|r}
 m &[u^4]C_m^* \\ \hline
 2 & 0\\
 3 & -192\\
 4 & -31614\\
 5 & 2662080\\
 6 & 2154720\\
 7 & -1322596800\\
 8 & 7783337520\\
 9 & 154115619840\\
 10 & -1343579892480
 \end{array}
 \qquad
 [u^{12}]H_8^*=16330624564572.
\]
The generic ten-row entry and the eight-row leading terms in
characteristics zero, five and seven agree with the separate
[even calculation](../experiments/even.out).

Before adding the term from ten rows, the generic fourth coefficient
is \(26601091/72\). Adding \(-1343579892480/10!=-1851273/5\)
gives \(-286201/360\). Together with the arithmetic terms this yields
the cyclic coefficients
\[
 \begin{aligned}
 a_3(n)&=-\frac{1411}{15}+8\mathbf 1_{5\mid n},\\
 a_4(n)&=-\frac{286201}{360}
              +576\mathbf 1_{5\mid n}+164\mathbf 1_{7\mid n}.
 \end{aligned}
\]
The same calculation yields a uniform formula through effective
order three for all admissible abelian groups. In the notation of the
paper, with \(g_p=|G[p]|\),
\[
 \frac{R(G)}{n^2|\mathcal B(G)|}=e^{-3/2}\left[
 1+2u+\left(-\frac{19}{6}+\frac{2g_5}{n}\right)u^2+
 \left(-\frac{1441}{15}+\frac{144g_5+(82/3)g_7}{n}\right)u^3+
 O(u^4)\right].
\]
This follows by collecting effective degrees as above. The constant
part of the ordinary fourth coefficient is absorbed into the error.
