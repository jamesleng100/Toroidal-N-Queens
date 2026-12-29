# Audit of the finite calculation at degree six

I reviewed [the generation and evaluation argument](six.md), its implementations and the arithmetic extraction in [the leading calculation](lead14.md) and [the subleading calculation](sub12.md). The checks below agree with the reported coefficients. This review concerns the finite sums that enter the expansion. It uses the analytic reduction in the paper.

## Reproduction and scope

Use the completed output directory of [six_resume.py](../experiments/six_resume.py). The audit only reads those files. It uses no source headers or Python imports from the production calculation. The Python command without a directory checks the algebra from the small CSV tables alone.

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -Wconversion \
  -fsanitize=signed-integer-overflow,integer-divide-by-zero \
  -fno-sanitize-recover=all experiments/six_audit.cpp -o /tmp/six-audit
/tmp/six-audit /tmp/queens-six 6 2500
g++ -std=c++17 -O2 -Wall -Wextra experiments/six_audit_clusters.cpp -o /tmp/six-cluster-audit
/tmp/six-cluster-audit /tmp/queens-six
g++ -std=c++17 -O2 -Wall -Wextra experiments/six_audit_paths.cpp -o /tmp/six-path-audit
/tmp/six-path-audit /tmp/queens-six
python3 experiments/six_audit.py /tmp/queens-six
~~~

The first program checks rank, closure, connectedness, row coverage, distinctness and orbit multiplicity for **all 343,988 records** on nine and ten rows. It independently sums the required weights on **318,813 records**, including all 277,428 of stress dimension at most four. It also checks the rational lifts of every characteristic-five record. The next two programs check all **25 generic records of stress dimension fourteen** and the constant terms of seven further collinear records. The last command checks aggregation of all the raw records and reconstructs the final polynomial.

| Field | Nine rows | Nine weights checked directly | Ten rows | Ten weights checked directly |
|---|---:|---:|---:|---:|
| Generic | 15,263 | 13,855 | 136,686 | 127,215 |
| 5 | 19,598 | 18,799 | 41,537 | 39,627 |
| 7 | 11,348 | 10,701 | 21,811 | 20,139 |
| 11 | 6,435 | 5,788 | 18,285 | 16,615 |
| 13 | 6,122 | 5,475 | 18,261 | 16,591 |
| 17 | 6,060 | 5,413 | 18,261 | 16,591 |
| 19 | 6,060 | 5,413 | 18,261 | 16,591 |

The direct weight check allows up to 2,500 attempts at a nontrivial block split per record after forming the local lists. The stress dimension cutoff is six. Counts of completed checks near the budget can depend on the order of ties in a sort. No partial value from a cutoff is used. The remaining weights use the derivations and programs in [six.md](six.md). I did not regenerate the larger input catalogues for eleven through fourteen rows, or independently enumerate the entire set of closures by another generation algorithm. Completeness of generation rests on the construction proof.

## Checks on generation

I checked the following steps in [six_gen.cpp](../experiments/six_gen.cpp) and [its shared code](../experiments/sub10.cpp).

* **Closure and duplication.** The covered property is monotone on adding comparisons. It also passes to an isolated component whenever the stress values in each restricted block sum to zero. On identifying coincident points, the map adding their two frequencies in each color preserves the row and block relations. If the merged row is invisible, deleting the pair leaves zero block sums on the other rows. Closing the components, putting back the isolated pair and joining along original comparisons therefore stays inside the target. Translation in the kernel of a joining direction rules out every additional cross comparison in any other color. In the joining color the two sets of differences from the joined labels vary independently. Thus a join needs no further closure operation. Its excess is the sum of the two old excesses, while duplicating a point raises excess by one.
* **Simple targets.** The no-cut-vertex argument applies to the graph of nonzero incidences, including when a block has inactive incidences. On deleting a cut vertex, summing row relations on either side would require at least three distinct colors at that vertex on each side. The color sets are disjoint. For a fixed nonempty set of old rows, order each component of the rest by starting with a path between distinct vertices attached to the old set. A remaining component can be inserted between its two attachments, using the old set at either end. A singleton with all its neighbors old already has both directions available. The two directed pivot counts at one new vertex sum to at least three. Consequently the excess of a partial construction cannot exceed that of the target. This point is needed for early budget pruning.
* **Smallest circuit.** In a simple target the restriction to the circuit rows has a solution besides translations. Thus on \(s\) rows a circuit has excess at most \(s-4\), and hence at least four trivalent rows. Any extra forced comparison yields a second stress while turning at most two trivalent rows into quartic ones. At a remaining trivalent row a linear combination can make the row zero. This contradicts minimal row count. This validates using closed seeds even at the top allowed excess.
* **Catalogue pruning.** The larger blocks are exposed in nonincreasing size. Equal partial signatures preserve every chosen block and every valence type up to relabelling. The remaining size cap is determined by the smallest present large block. The block identifier swaps need only be injective on the identifiers in each signature. Even three large blocks of one color fit this representation at these sizes. During the pair search the skipped endpoints have identical present incidence lists apart from free singleton labels, with the same valence type. The propagation test uses signed powers of two. The simple cycle length is at most ten, so its exponent lies in \([-10,10]\), and a sign encoded by adding 64 modulo 128 is distinguishable. Clearing denominators handles negative exponents in finite characteristic.
* **Projection.** Minimality with one specified active pin forces a one-dimensional stress space. A smaller stress missing that pin could be subtracted to cancel a different nonzero incidence. For \(p\) pins on \(t\) new vertices the excess increment is at least \(p-2\) plus the quartic count and the excess sizes of internal blocks. Thus \(p\le7\). Two pins have the same color and opposite frequencies. Dotting the row equations with the new point coordinates gives equality of their labels under the internal comparisons. This recovers an ordinary join, possibly with another comparison among the old rows. With at least three pins, the projected circuit has at most six vertices, since the simple seed has at least four. Three coincident markers identify the pins unambiguously. A different three-row coincident class would require at least nine pins by internal simplicity. A genuine row attached to all four markers' blocks would have four pins and hence support a two-dimensional stress on its own. The code tries all relative orientations. For the determinant notation in [six.md](six.md), substitution of the four scales \(bD,aD,ab,c'b\) gives \(L_{q[c]}T=s_cL_c\) by \(c'b=-ad\). The only possible extra old constraint is the scalar compatibility test against the one projected stress.

## Independent per-record checks

[The first audit](../experiments/six_audit.cpp) forms a chain of comparisons along the increasing vertex order in each block. Row operations on \([M\mid I]\) give a basis of \(\ker M\) by back substitution and of the left nullspace from the transformed zero rows. The computed label equalities on the first basis must be exactly the four input partitions. Taking the signed incidence sums of the second basis gives the stress on each row. Checking its first two frequencies suffices since the two other directions have determinant of absolute value two.

For rational ranks I used \(1000003\), different from the production modulus \(524287\). The audit checks the inverse table in the field. A full-rank minor of any comparison system on ten or fewer rows has absolute value at most \(2^{18}\) by translation and Hadamard's inequality. The same comparison bound handles refinements and deleted rows. The corresponding stress dimensions are determined by these ranks.

To detect duplicates the audit refines ordered cells of vertices by their vectors of color-neighbor counts in every cell. If any cell is still nonsingleton, it individualizes each possible member of the first such cell, and repeats. Swaps of coincident members are counted by their multiplicity. The leaf code lists the four adjacency bits of every unordered pair. It reconstructs the partitions. The minimum over all leaves and all eight color orientations is invariant under every isomorphism because each refinement step commutes with relabelling. Two identical codes give an actual isomorphism. An automorphism fixing a complete labelled leaf and its color orientation is the identity, and any two leaves with that code give an automorphism by matching their orders. The number of leaves attaining the minimum is therefore the stabilizer order. This gives an independent multiplicity check using \(8m!\).

For weights the audit uses restricted growth strings for each partition of a block. Inserting into an existing part of size \(j\) multiplies the weight by \(-j\). Starting a new part has multiplier one. It successively parametrizes the kernel of each required part sum, dropping one free coordinate per successful cut and expressing all incidence values in the smaller basis. Every cut must lower the dimension. A row that becomes identically zero cannot be repaired later. In dimension one only the unsplit choices survive and the row-avoidance polynomial is \(1-u\). Otherwise the audit applies inclusion-exclusion directly to subsets of zero rows by imposing both row-coordinate equations and recording their total codimension. If a still available row vanishes identically, all terms in that branch cancel in pairs.

I also checked the two compression arguments. For the two-space method, the dimension difference charged outside the future span \(R\) equals the difference of the image dimensions in \(V^*/R\). Both images are unchanged by any future restriction, and the retained intersections determine all further independent additions. For the leading coefficient solver, a forbidden row space survives compression precisely when its image modulo the chosen restrictions lies in the image of \(R\). A rightmost pivot convention tests that condition by ordinary reduction. Each allowed swap fixes every future block setwise, preserving the entire weighted sum of continuations. Greedy descent among equivalent states can leave some equivalent states distinct without affecting that sum.


## A different evaluation of the collinear closures

[The cluster audit](../experiments/six_audit_clusters.cpp) uses projected stress spaces and inclusion-exclusion over actual zero-row subsets. Take the common direction to be \(X\). On each row write the frequencies as
\[
    (X,Y,S,D)=(l-r,l+r,-l,r).
\]
The two variables \(l,r\) both sum to zero on each coincidence class. For fixed refinements of the \(S,D\) blocks, parametrize \(l,r\) separately by free values on all but one row of each new part. The refinement of \(Y\) then gives additional part sums of \(l+r\), all but one required to be independent. The \(S,D\) partitions are enumerated as an ordered pair up to simultaneous vertex permutations. To obtain the orbit weight, first fix an \(S\) representative. Enumerate \(D\) under its stabilizer and count the common stabilizer directly. All possible \(Y\) partitions are still included.

Let \(V\) be this private stress space, and \(X\) now the map to the vector of common-color currents in this class. For a set \(Z\) of rows prescribed to vanish put
\[
   V_Z=\{v\in V:l_i(v)=r_i(v)=0\text{ for }i\in Z\},\qquad
   K=X(V),\quad J=X(V_Z).
\]
A prescribed vanishing contributes to the constant term only when it is automatic after imposing the common block constraints. Since all these constraints annihilate \(\ker X\), a necessary condition is
\[
     \dim V-\dim V_Z=\dim K-\dim J .
\]
Indeed this is exactly \(\ker X\subseteq V_Z\) by rank-nullity. Combine the surviving pairs \((K,J)\) with weight given by the private partition weights times \((-1)^{|Z|}\). For each subspace with basis rows \(A\), the code forms
\(A^\top(AA^\top)^{-1}A\). The Gram matrix is checked for invertibility in the actual field. The projector determines its image, is unchanged on basis replacement, and conjugates under coordinate permutations. Canonical simultaneous permutations of the two projectors therefore give valid identifications of pairs. The result has 2, 5, 23, 122, 1,011 and 10,968 states at class sizes two through seven, respectively, before removing any final zero weights.

Take direct sums over the classes. If the common partition has \(b\) parts, let \(L\) take their current sums, omitting the last. The exact two tests are
\[
 \operatorname{rank}(L|_K)=b-1,\qquad
 \operatorname{rank}(L|_K)-\operatorname{rank}(L|_J)=\dim K-\dim J.
\]
The first is independence. The second is equivalent to equality of dimensions of the remaining stresses before and after imposing \(Z\), by the preceding condition. The smaller space is contained in the larger one, hence equality of dimensions suffices. Summing over the common partition gives the following weights for **one fixed labelling**.

| Sizes | Weight | Sizes | Weight |
|---|---:|---|---:|
| 2,2,2,2,2 | −3,919,104 | 3,2,2,2 | 1,741,824 |
| 3,3,2,2 | −52,767,936 | 3,3,3 | 22,629,888 |
| 4,2,2,2 | 117,013,248 | 4,3,2 | −54,347,328 |
| 4,3,3 | 1,720,237,824 | 4,4,2 | −3,181,814,784 |
| 5,2,2 | −379,468,800 | 5,3,2 | 11,247,716,160 |
| 5,4 | 11,417,005,440 | 6,2,2 | −3,315,245,760 |
| 6,3 | 2,934,040,320 | 7,2 | 227,672,121,600 |

## Extending the projection check to a path

The [path calculation](../experiments/six_audit_paths.cpp) checks the 18 noncollinear closures of dimension fourteen on ten rows. The program reads the actual shapes from the highest-dimensional part of the catalogue. Each consists of three coincidence classes. One central class shares two colors with its neighbors, one with each. There are two cases for the shared colors, according as both belong to the same direction pair (two axes or two diagonals) or to different pairs.

Permute colors so that \(X\) is shared with the right leaf. If \(Y\) is shared with the left leaf, the private frequencies can be parametrized as above, giving shared frequencies \(l-r,l+r\). If \(S\) is shared with the left leaf, take \(Y=l\) and \(D=r/2\). The row equations give \(X=l-r\) and \(-2S=2l-r\). A common nonzero scaling of either leaf's stress variables makes the shared frequency on that leaf agree with the chosen normalization. The aggregate over all private partitions at a leaf is invariant under the color changes. At the center the two private colors are still an ordered pair of partitions in \(l,r\).

Process the left leaf first. For its state \(J\subseteq K\), adjoin the coordinates of \(K\) to the center's free variables. Impose the first shared block's part sums except one, checking their independence. Then require the left currents to lie in \(J\) and optionally kill center rows by inclusion-exclusion. This imposes exactly the left zero-row event because \(\ker X\subseteq V_Z\) on that leaf. The center and left leaf are now one system with a single boundary. Project onto \(l-r\) at the center with and without the extra conditions. Discard any term failing the same dimension-difference test. The resulting pair can be combined with the right leaf by the previous common-block calculation.

The following weights per labelling agree with all eighteen records. In particular \(2,4,4\) rules out forgetting the relative color orientation in a general aggregation over trees.

| Left, center, right | Shared colors from one pair | Mixed shared colors |
|---|---:|---:|
| 2,2,6 | 219,153,600 | 219,153,600 |
| 3,2,5 | 2,041,666,560 | 2,041,666,560 |
| 4,2,4 | −318,022,848 | −318,022,848 |
| 2,3,5 | 3,408,160,320 | 3,408,160,320 |
| 3,3,4 | 411,647,616 | 411,647,616 |
| 2,4,4 | −1,235,893,248 | −1,236,079,872 |
| 3,4,3 | 820,596,096 | 820,257,408 |
| 2,5,3 | 6,345,120,960 | 6,344,611,200 |
| 2,6,2 | −2,377,226,880 | −2,377,874,880 |

All weighted sums in these audits use signed 128-bit integers. A bound allowing every labelled diagram, every row subset and a separate orbit factor is \(2^{10}(10!)^4\cdot 8(10!)<2^{127}-1\). The absolute weights count permutations by their cycle partitions. This bound also covers incomplete choices by extending the remaining blocks before tests. Products in field elimination use signed 64-bit integers before reduction.

## Arithmetic and reconstruction

The only multiple loss affecting this calculation on nine and ten rows occurs at **effective degree five**. For ordinary degree \(i\), the bound on the arithmetic group in [the index argument](referee_index.md) gives \(|A|\le19\) for \(i\le6\). For \(i\ge9\), \((27/8)^{i/2}<5^{i-5}\). At \(i=8\) the smaller contracted rank is at most four, giving at most \((18/r)^r/(r+1)<125\) trees for positive rank. At \(i=7\) the same estimate with 16 in the numerator excludes 49 except possibly at rank four. At that rank a five-vertex eight-edge graph has squared Laplacian trace at least 70 unless simple with degrees \(4,3,3,3,3\). In the exceptional case it has 45 trees. Otherwise AM–GM on the six products of pairs of positive eigenvalues bounds their fourfold product by \(((16^2-70)/12)^2\), less than \(5\cdot49\). Thus only \((\mathbb Z/5)^2\) can yield a loss of two at degree seven.

For the row-zero exclusion, each removed row of an originally covering stress uses at least three colors. In a block with \(k\) removed incidences crossing to the retained rows one loses \(k\) comparisons. Doubling this cost leaves at least \(k\) units after charging the nonzero removed incidences. A retained component with just one crossing incidence forces its current to vanish by summing row relations, leaving two units. Blocks wholly removed cover their own charges. Hence \(2e'\ge3t+2h\) for \(t>0\) removed rows, \(h\) retained components and \(e'\) lost comparisons. Removing rows invisible over the field does not change its stress dimension and cannot decrease the rational rank gap. At effective degree five and \(m=9,10\), the remaining slack above \(3m/2\) is at most \(1/2\). Every retained component is at minimum rank, with at most one odd component. Two exceptional even atoms need at least sixteen rows, and one exceptional odd atom together with an exceptional even one needs at least thirteen. A single atom at these sizes has rank gap at most one by [the odd-atom bound](lead14.md#a-rank-bound-without-testing-the-odd-closures-individually). Thus the double loss can only come from a term with no rows prescribed zero.

The independent rank check over characteristic five gave the following counts at rank \(m+5\).

| Rows | Gap 0 | Gap 1 | Gap 2 | Weighted gap 2 |
|---:|---:|---:|---:|---:|
| 9 | 5,108 | 13,475 | 33 | 307,480,320 |
| 10 | 17,222 | 23,259 | 12 | −958,003,200 |

Every gap-two closure has \(m+7\) comparisons. Consequently no proper refinement has the required rational rank. The gap at the lower rank was always at most one. For eleven and twelve rows the leading terms are sufficient for the arithmetic correction. The rank bound in [lead14.md](lead14.md) applies because the lowest possible effective degree there is already five. I checked the reduction to the exceptional odd shapes on eleven rows. A rank increase of two would remove every rational stress on a simple odd atom. Deleting each cubic group would therefore have to leave an exceptional cubic piece of size at least eight, bounding each group by three. The shape list leaves the two cases with triangle groups in the cited proof. In the first, three group scales and a pair variable obey at most three independent scalar equations. In the other, a triangle with three distinct pin colors can be contracted to a cubic vertex and expanded after lifting the six-row cubic stress. Both give rational stresses.

[The arithmetic audit](../experiments/six_audit.py) reads the same small input tables and evaluates the logarithm through eight rows by integer partitions with their exact Bell multiplicities. For the larger leading weights it expands the Lagrange coefficients by multinomial counts of integer partitions. Its arithmetic variables are \(x_p=|G[p]|-1\). Substitution of \(x_p=u^{-1}-1\) into the effective elementary terms recovers
\[
 [u^6 x_p]C_m=U_p(m)-U_0(m)+[u^5x_p]C_m
                   -[p=5][u^7g_5^2]C_m
\]
at \(m=9,10\). Dropping either of the two last terms would give an incorrect coefficient.

For an independent normalization, define \(S_r(y)=\sum_{i=0}^{y-1}i^r\) as a polynomial by telescoping successive powers. Write \(V_0=1\) and
\[
   j V_j(y)=3\sum_{r=1}^j S_r(y)V_{j-r}(y).
\]
This follows by differentiating \(\prod_{i<y}(1-iu)^{-3}\) in \(u\). Expand the exponential of the positive-degree part of the connected series directly through degree seven. To act on a monomial \(t^m\) with the Gaussian included, replace \(y^r\) in \(V_j(y)\) by \(M_r(m)\), where
\[
 M_0(m)=1,\qquad M_r(m)=m M_{r-1}(m)-3M_{r-1}(m+2).
\]
Indeed these are the moments of \(m+2X\) at formal Poisson parameter \(-3/2\), obtained by shifting the absolutely convergent exponential series. This evaluates the Euler operators at \(t=1\) and removes the common factor \(e^{-3/2}\).

The full symbolic result is
\[
 a_6(G)=\frac{10759085147}{32400}-\frac{3145927}{15}x_5+\frac{603751}{9}x_7
       +27208x_{11}+9164x_{13}+582x_{17}+32x_{19}+2x_5^2 .
\]
At ordinary degree seven the only retained term of effective degree five has multiplier \(3052/3\) on \(g_5^2\). The difference between \(x_5^2\) and \(g_5^2\) there is of effective order at least six. In the cyclic specialization \(x_p=(p-1)[p\mid n]\), including for higher powers of \(p\) dividing \(n\). In particular the sixth shift at five is \(-12583228/15\), incorporating \(2\cdot4^2\).

