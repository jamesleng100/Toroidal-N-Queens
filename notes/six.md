# Connected terms on nine and ten rows at degree six

This is a continuation of the exact calculations in [sub10.md](sub10.md). Use the cell-comparison matrix on $m$ labelled points. The colors correspond to the four forms $x,y,x+y,x-y$. A diagram is a tuple of partitions, one per color. The comparisons in one block of size $s$ are the $s-1$ equalities along any tree on it. Write $e$ for the total number of comparisons and $r$ for their rank. All ranks, stresses and closures in the generation step are taken over one field $K$ at a time. A closure adds all the comparisons forced by the ones present. We need connected diagrams only.

## What the computation extracts

Take $K=\mathbb Q$ for the ordinary coefficients with all arithmetic factors set equal to one. Take $K=\mathbb F_p$ to evaluate on $G=(\mathbb Z/p)^a$ as $a\to\infty$. In each case $u=1/|G|$, using cyclic groups of growing prime order for $\mathbb Q$. The stress space is the space of dependencies on comparisons, of dimension $e-r$. It can be represented by values on all row-color incidences. They must sum to zero in each block and the vector sum at each row must be zero with the four respective directions as multipliers. This representation follows by expanding the differences in the equations. Thus each row has only two free coordinates, and the stress on a singleton vanishes.

For a connected diagram $\pi$ its contribution to $C_m$ is
\[
   w(\pi)u^{r-m}\sum_{Z\subseteq[m]}(-1)^{|Z|}u^{\dim\sum_{v\in Z}U_v}.
   \tag{1}
\]
Here $w$ is the product of the block weights $(-1)^{s-1}(s-1)!$, and $U_v$ is the span of the two row functionals in the dual of the stress space. Indeed the probability that a random stress is zero on $Z$ is precisely this power of $u$. Over an elementary group one independently selects $a$ scalar stresses, while for growing primes ranks of the finitely many systems stabilize. This proves (1) by inclusion-exclusion. A diagram can be discarded if some $U_v$ vanishes. We call the remaining diagrams covered, as over an infinite extension of $K$ a stress covering the rows exists exactly in this case.

The rank lower bound gives excess $b=2r-3m+2\ge0$. Since $r-m=(m+b-2)/2$, the ordinary sixth degree at $m=9,10$ requires $b\le5,4$, respectively, and at most the first three coefficients of the sum in (1). The elementary-group subleading coefficient needs only $b\le3,2$ and the first two coefficients. The [generator](../experiments/six_gen.cpp) uses arithmetic modulo 524287 to represent $\mathbb Q$. Original minors are at most $2^{18}$ in absolute value because $m\le10$ and all rows have norm at most two. Ranks of partial systems and their closures are therefore represented faithfully. Stress-space ranks with zero rows are also determined by comparison ranks, on the restriction of the diagram to the other rows. The same applies to systems on a subset of rows with some labels fixed to zero, by using an extra root in the comparison system.

## Simplifying the generation of closures

Any covered diagram has covered closure. A refinement preserving rank has the same closure. It remains connected because distinct components could translate independently. We generate a list containing all the covered closures of a given rank. Uncovered intermediates can be retained during the construction and filtered from the final list.

The new rule concerns **coincident** rows, whose points are forced to agree as vectors. Every two colors determine both coordinates, so a closed system has no coincidences exactly when any pair of rows occurs together in at most one color. Call such a system simple. Two closed systems can be joined by a comparison between two chosen blocks of the same color. This gives a closed system of rank one more than the sum of their ranks by the translation argument in [even.md](../proofs/even.md). A second basic operation is to impose an arbitrary extra comparison between different blocks and close again. This costs one additional rank.

**Duplication rule.** Every covered connected closure with at least one coincidence on $m>2$ points is obtained by duplicating a point of a smaller covered connected closure, or by joins of smaller covered connected closures followed by additional comparisons and closure.

To see this, identify coincident vertices $v,w$ and add their stress values componentwise in every color. The resulting diagram is closed because every solution corresponds to a solution before identification. Its rank is two less. All other rows are still covered. If the merged row is covered, reverse the identification by duplication. If it is always zero, restrict the stresses to the remaining rows. The sums in each remaining block vanish since the two deleted entries sum to zero within each color. Every component on the remaining rows admits row coverage. Close each such component in isolation. Add the coincident pair as its own two-row component. All these equalities belong to the original closure, and the two-row component has its own covering stress. Join the pieces by a spanning tree of original comparisons and then impose all remaining comparisons as needed. This proves the rule. The excess of the system just after the tree joins is the sum of the component excesses. Duplication increases excess by one and each additional independent comparison increases excess by two. Thus all the constructions stay in the indicated budget.


## Simple systems

We give the coverage argument to specify exactly which circuits the code needs. Work over an infinite extension of $K$ to choose one stress of the final closure that is nonzero at every incidence where this is possible. Join the nonzero incidences in each block by a clique. If this graph has several components, the comparisons between nonzero incidences within each component form a covered system. Their closures are contained in the final closure. Join them by a spanning tree and add further original comparisons as in the duplication rule.

For a connected graph of nonzero incidences we use the following rank inequality for any nonempty set $S$ of rows, and any system of rank $r_S$ on $S$ contained in the target,
\[
 r_S+\left\lceil\frac{3(m-|S|)}2\right\rceil\le r .
 \tag{2}
\]
Each component left on deleting $S$ either has two distinct vertices with neighbors in $S$ or is a singleton. Otherwise the one attachment vertex would be a cut vertex, excluded by the block-sum argument in [connected.tex](../paper/connected.tex). For each nonsingleton component take a path with distinct endpoints having neighbors in $S$. Order it along the path. From the remaining vertices repeatedly insert paths with endpoints already ordered or in $S$, as in the proof for the full graph. In more detail, every connected component still to be ordered has at least two distinct attachments to the ordered vertices together with $S$, since one would be a cut vertex. If one attachment is in $S$ place it first, and if both are in $S$ treat them as being at opposite ends. This gives an order of the outside vertices in which each has a neighbor among earlier vertices or $S$ and one among later vertices or $S$. A singleton has the required property too. Expose in both directions, treating $S$ as known each time. At each vertex the two counts of independent new pivots add to at least three because every row has at least three active colors. One direction therefore gives (2). In particular the excess on $S$ cannot exceed that of the target.

A minimal nonempty support of a stress is an ordinary circuit. It has precisely one dependency because otherwise one could kill one nonzero incidence. Keep just the active rows and restrict each block to the nonzero incidences. This is connected, since otherwise supports could be restricted to components. On $s$ rows, with $e'$ comparisons, $a$ rows of valence four and all others of valence three, its excess is
\[
 b'=2e'-3s=a+\sum_{B:\,|B|\ge2}(|B|-2).
\]
In a simple target its closure is simple and $b'\le s-4$, since rational or field solutions have at least three dimensions including translations. At least four rows are therefore trivalent. A circuit on a smallest possible number of rows can be assumed already closed. If the closure forced an additional comparison between two distinct color blocks, retain this one comparison as well as the circuit. There is a second independent stress, by the increase of the number of comparisons with rank unchanged. The new comparison concerns only one color. Among trivalent vertices, the only ones at which that color was missing and is now present are at most two singletons used as endpoints. At some trivalent row the local relations thus still form a space of dimension one. Take a nontrivial linear combination of the two stresses vanishing at that row, then restrict to a minimal nonempty support. This contradicts minimality of the number of rows. In particular omission of nonclosed ordinary circuits at the top excess in the generator is harmless.

Such ordinary circuits are enumerated in the shared code [sub10.cpp](../experiments/sub10.cpp), with the directive `TQ_SIMPLE_SEEDS` enabled. First choose the four-valent rows and all blocks of size at least three. The remaining edges are pairs. A partial choice of the larger blocks is remembered by the multiset over present rows of their valence type and their four block identifiers, up to the permitted color symmetries and interchanges of block identifiers. A repeated signature means an actual isomorphism of these data. The partial choices use nonincreasing block sizes, so their remaining constraints are identical. In the pair step two as-yet unprocessed rows with the same valence type and identical incidence lists to date, with a singleton denoting no constraint, can be interchanged. The test compares actual lists, including the existing larger blocks. Newly introduced rows are numbered consecutively. After the initial larger blocks and four-valent rows, one can expose a connected completion in this order since there is always another incident edge until all rows are reached. The color symmetries used throughout form the group of order eight preserving the partition of the directions into the two axis directions and the two diagonal directions, allowing interchange of those two classes. They are generated by swapping coordinates, negating one coordinate and changing to sum and difference coordinates.

When the missing color is known at both ends of an edge between two trivalent rows, the common block sum determines the ratio of their two row scalars. These ratios are signed powers of two with exponents in $\{-1,0,1\}$. On adding an edge in the same propagated component, its constraint creates a cycle test. The exponent sum using a simple path has absolute value at most ten. The residues in the code represent a negative sign by 64 and the signed exponent modulo 128 in total. On a cycle the unique representative for the exponent in $[-10,10]$ recovers its sign bit as well. For the large prime only the positive power with exponent zero can equal one. In a small field the cycle product is tested in that field, also allowing negative exponents by clearing the denominator. All candidate circuits receive a complete linear algebra test after propagation.


## Extending a seed

Suppose we have a simple target with connected graph of active incidences. Starting with an ordinary circuit as above, let $S$ be the rows already included, and suppose a connected closed subsystem on them contained in the target has been produced. We do not require the intermediate subsystem to be covered. If it uses all rows, add any remaining comparisons one by one, closing after each addition.

Otherwise freeze all variables on $S$ at zero and consider the remaining incidences. In a block meeting $S$, replace each remaining incidence by a **pin**. This means one scalar equation setting its color label to zero. In the dual stress formulation remove the corresponding singleton block-sum requirement. A pin is active at the boundary of $S$ by the choice of the graph. Minimize the projected support subject to retaining a particular active pin. This yields a circuit. Indeed a nonzero stress on a proper subset omitting the specified pin could be subtracted to cancel some other incidence, and one retaining it would contradict minimality directly.

Write $t$ for the number of new rows, $e'$ for the number of comparisons including pins, $a$ for the number of four-valent rows and $p$ for the number of pins. The internal graph on these rows is connected, since components would give independent projected stresses. The projected rank is $e'-1$. Summing the row relations shows that the pin vectors cancel, hence $p\ge2$. When pins are attached to old blocks of their colors the rank increment is at least $e'-1$, and the excess increment is at least
\[
 d'=2e'-2-3t=(p-2)+a+\sum_B(|B|-2).
\]
The sum here runs over internal nonsingleton blocks. We have $d'\le t$ by the projected-rank bound $2t$. By (2) we need only $d'\le5$, so $p\le7$. The exact rank increment is $e'-1$ or $e'$. It is $e'-1$ precisely when the linear combination of old labels with coefficients given by the unique projected dependency is identically zero on the old solution space. This is the only compatibility condition for the projected linear system.

With two pins they must have the same color and opposite frequencies. Summing the row relations dotted with the point variables shows that their labels coincide under the internal comparisons. Restoring their pair as an ordinary block gives an ordinary circuit. Its stress injects into the projected circuit and the nonzero witness extends. Thus one ordinary join with this circuit, and an additional comparison if the old endpoints are distinct blocks, already include the desired extension. Its closure on the new rows has the same excess $d'$ and is covered. The ordinary join is performed on systems of strictly smaller size. If just two pins were attached, the added equality of old labels also belongs to the target by the forced equality just proved.

When $3\le p\le7$ the code constructs the projected circuits directly. Here $t\le m-4\le6$, since an initial simple circuit needs at least four rows. Use one specified pin of color zero at the first vertex, up to relabelling. Process each row and its colors in order, choosing among a missing incidence, a pin and a new internal block whenever the color is free. An internal block is completed using any eligible known vertices and then consecutive fresh vertices. Internal pairs already sharing a block are forbidden. Connectedness makes such an exposure possible. Budget one unit for each pin, each four-valent vertex, and each incidence beyond two in an internal block. This is exactly $d'+2$. Use the linear circuit test. To remember an isomorphism class of projected systems, add three indistinguishable marker rows sharing a block with the corresponding pins in each color. Any other coincident class would have to share at least three pin colors by simplicity, and therefore cannot have size three under the seven-pin bound. A row with all four incidences pinned would give two independent stresses on that row and cannot occur. Thus the three markers are identifiable. The ordinary canonical code is applicable.

The generator attaches each projected class in every relative color orientation and with every choice of old block for each pin, including singletons and repeated choices. A prescribed attachment making a new and an old vertex share two colors, or otherwise violating simplicity, may be discarded. The direction scaling under color changes in the code is fixed by $L_{q[c]}T=s_c L_c$ for the relabelling $q$; see the function **scales**. For example, put $D=\det(L_{q[0]},L_{q[1]})$, and write $D L_{q[2]}=a L_{q[0]}+b L_{q[1]}$ and $D L_{q[3]}=c' L_{q[0]}+d L_{q[1]}$. Choosing the first two scales as $bD,aD$ gives the last two as $ab,c'b$ since $c'b=-ad$. This is invertible in every field used. It justifies the compatibility test on the old space. Closing the result preserves containment in the target.

The construction therefore reaches the target by induction on size, followed at each size by increasing excess. The bound on the excess of an intermediate simple closure on $s$ rows is $\min(s-4,b_{\rm max})$ by (2) and a nonconstant solution. At the last step all covered systems survive the final test, and uncovered systems are discarded.

The canonical code records at each vertex the four block sizes and the first earlier occurrence of each color block. It determines all partitions. In each allowed color orientation, maximize the word of successive records lexicographically, branching on ties and multiplying by the number of choices for genuinely coincident vertices. In particular, every mapping onto the maximum word is counted and these mappings form a coset of the stabilizer. The labelled multiplicity is $8m!$ divided by that stabilizer order.


## Computing the contribution of a closure

Consider a closure with stress space $V$. To refine a block into $b$ parts, impose the zero sum on each part except the last. These $b-1$ forms belong to $V^*$. Over all blocks together the restrictions must be independent. Indeed we lose exactly one comparison per new restriction, and the loss of rank is the number of restrictions minus the dimension of their span. When the restrictions are independent the closure cannot change, since the comparison rank is unchanged and every comparison in the refinement belonged to the old system. Thus the original incidence weights can be summed by taking each set partition of each block once. The common table builder in [sub10_eval.cpp](../experiments/sub10_eval.cpp) chooses the part containing the least remaining row, then recurses. It checks independence and deletes an option if it already forces any row to be zero. Further restrictions cannot repair that. Within each block, equal spans are combined by adding their weights.

### Direct sum

In [six_eval.cpp](../experiments/six_eval.cpp), the function **direct** recurses through the tables, requiring all restrictions independent and all rows covered. At the end quotient $V^*$ by the span of the chosen forms, so the $U_v$ are now represented by the reduced row forms. There is a constant 1 in the sum in (1). The linear coefficient is minus the number of distinct lines among the $U_v$. For the quadratic coefficient, consider all distinct planes that occur as $U_v$ or are spanned by two different lines. If a plane contains $j$ of the distinct lines, its coefficient is $j-1$. Indeed the sum of coefficients on all subspaces contained in this plane is zero by expansion of $(1-1)^a$ over the $a>0$ rows whose spaces lie in it. The constant and line contributions are $1-j$. This also handles a plane occurring as a $U_v$ with no lines in it.

### Two nested spaces

An independent procedure, the function **run_pair**, treats each block table as one step and the inclusion-exclusion for each row as another step. If $U_v$ contains $U_w$, then killing row $v$ implies killing row $w$, so it is enough to take just $w$ in the union of forbidden events. We keep an antichain of row spaces, removing equal copies. The state contains two spaces $A\subseteq B$ in $V^*$. The first is the span of the block restrictions so far, subject to the independence test. The second is their span together with any row spaces selected in the inclusion-exclusion. At a block step add the same forms to both spaces, checking independence only in $A$. At a row step either do nothing or add the row space only to $B$ and change the sign. In unrestricted dimension, the final power of $u$ is $\dim B-\dim A$ by (1).

To limit state size, order the steps and for each cut let $R$ be the span of all future forms. We may keep $A\cap R$ and $B\cap R$, since for any $U\subseteq R$,
\[
 (A+U)\cap R=(A\cap R)+U,\qquad
 U\cap A=U\cap(A\cap R).
\]
Charge the exponent
\[
 \delta=\dim(B/(B\cap R))-\dim(A/(A\cap R))
\]
on forgetting the outside coordinates. These are dimensions of images in the quotient by $R$, so $\delta\ge0$ and the charge will never change on further additions in $R$. At successive cuts we charge only the additional amount by applying this rule to the previously retained spaces. At the last cut $R=0$ and the sum of all charges is the desired exponent. Each state carries weights through degree two or the requested smaller degree. Thus terms already above the truncation can be removed.

The coordinate change takes a basis by processing the steps backwards. Every suffix span is an initial segment of the coordinates. Row reduction with the **rightmost** pivot convention gives intersection by keeping just rows with pivots in that segment and gives quotient dimensions by counting pivots outside it. States are compared in full. Hashing affects time only. The alternate solver for just the constant and linear terms in larger dimensions is the one detailed in [sub10.md](sub10.md).

### Symmetries of coincident rows

[The symmetry solver](../experiments/sym_eval.cpp) is for the leading weight at the highest rank, where only coverage is required. In addition to $A\cap R$ retain the distinct row spans modulo $A$ that can still be killed. A row with a reduced form outside $R$ can never be killed by restrictions in $R$. Here reduction uses the rightmost pivots, so such a form is outside $A+R$ as well. For each remaining row one keeps its span in the quotient. If a row is killed the state is discarded.

Swapping coincident rows preserves every block and acts on the stress space by interchanging their frequencies in each column. It therefore preserves every remaining block table with its weights, including the tests for already forced zero rows used in making each table. It also preserves $R$. To perform the dual action use the two free row-frequency coordinates in the last two columns. For each $j\in\{1,2\}$ there is a stress $w_j$ with those two coordinates $+e_j$ at one of the rows and $-e_j$ at the other, zero elsewhere. The other frequencies then follow from the row equations, and the block sums vanish by coincidence. If $\ell_j$ is the difference of the two corresponding row forms, the swap acts on a form $v$ by
\[
 v\longmapsto v-\sum_{j=1}^2 v(w_j)\ell_j .
\]
This follows by testing on the row forms, which span the dual. The code also asserts this action on every row form. The implementation uses swaps within sufficiently large coincidence classes and descends lexicographically whenever a serialized state decreases. The procedure terminates, and the weight of future completions is invariant under each operation. It is immaterial whether every orbit has a unique local minimum, since each actual merger is justified by a genuine permutation.


### Collinear clusters

The largest collinear closures have all rows equal in one common color, with the same partition into coincidence classes in each of the remaining three colors. Use symmetry to take the common color to be the first axis. The stress coordinates on a row can be chosen as $t,u$, with the four incidences, up to nonzero color-dependent constants, given by
\[
 t,\quad u,\quad u+t,\quad u-t .
\]
For example take frequencies $(t,u,-(t+u)/2,(u-t)/2)$. Thus both $t$ and $u$ have zero sum separately on each coincidence class. This proves that the stress space is a direct sum of spaces of dimension $2(b-1)$ on classes of sizes $b$.

[The cluster solver](../experiments/cluster.cpp) handles the three noncommon colors first. The two partitions for $u+t,u-t$ are taken up to simultaneous permutation of the class and interchange, with orbit multiplicity. Interchange is realized by negating $u$ throughout the class, up to nonzero multiples of the equations. This fixes $t$ and preserves all future constraints, including the common block. Each row permutation extends to a symmetry of the common block. As the third partition ranges over every choice, the total is invariant on the pair orbit. The orbits are computed by adjoining adjacent swaps and interchange until no new pair remains.

After processing the three partitions in a class, take $R$ to be the span of the $t$-coordinates and use the preceding intersection and coverage rule. The states can be merged further by permutations of the class. These states are combined by direct sum before processing the single common block. Its partitions are enumerated recursively with the same independence and coverage tests. The output before multiplying by the labelled multiplicity is checked against the general solvers in every collinear case at lower excess, including the extra cases of weight $-3919104$ for five pairs on ten rows and $117013248$ for classes $4,2,2,2$.

### Arithmetic and scope of the checks

For $m\le10$ the absolute sum of partition weights over all labelled diagrams is at most $(m!)^4$. Row inclusion-exclusion costs at most $2^m$, and the separate orbit prefix can cost at most $8m!$. Their product is below $2^{127}-1$ at $m=10$. The partial choices in a block use the absolute weights of permutations with specified cycles, and every set of completed steps admits a completion as partitions (regardless of whether it will be accepted). Thus the same factorial bound applies at intermediate steps before the linear restrictions. A collision class is merged using its actual orbit multiplicity. The sum over completed closures after including labelled multiplicities also respects the labelled bound, since each diagram has one closure. Field products use signed 64-bit intermediates, including at most twenty products per scalar product. The tables assume a prime modulus. The generic prime 524287 can be checked by trial division through 724. The canonical keys and serialized row spaces are compared as full sequences, so there is no possibility of a false match from a hash collision.

The inputs for $\mathbb F_p$ with $p=5,7,11,13,17,19$ use the subleading solver, including the first row-zero loss. In characteristic five the rational-rank increase of two is also measured by [torsion2.cpp](../experiments/torsion2.cpp). Its distinct implementation in [lead14_double.cpp](../experiments/lead14_double.cpp), the proof that these sums compute exactly the desired double contributions and the exclusion of larger effective rank losses appear in [lead14.md](lead14.md#checking-the-two-rank-increases-at-nine-and-ten-rows).

## Reproduction

Run the following commands at the repository root. The long computation uses a dedicated directory and resumes at the last complete stage on interruption. An individual output is installed only after the producing process succeeds. The short calculation uses the included [rational](../experiments/six.csv) and [elementary field](../experiments/six_fields.csv) tables, the independent [11 and 12 row table](../experiments/sub12.csv), the [leading atoms](../experiments/lead14.csv) and the [partial probabilities](../experiments/partial.csv).

~~~sh
python3 experiments/six_resume.py /tmp/queens-six --sanitize
python3 experiments/six.py --sympy
~~~

The first command regenerates only the nine- and ten-row tables. See [sub12.md](sub12.md), [lead14.md](lead14.md) and [arithmetic.md](arithmetic.md) for the other data. In the second command, omitting the optional flag needs only the Python standard library. It checks all 64 cyclic divisibility profiles by direct power series. With SymPy it compares the full sixth coefficient as a polynomial in $g_p$, using Euler differential operators. See [six.out](../experiments/six.out).

The rational results are as follows.

| $m$ | $[u^4]C_m^*$ | $[u^5]C_m^*$ | $[u^6]C_m^*$ |
|---:|---:|---:|---:|
|9|154115619840|−6146751864960|118355849740800|
|10|−1343579892480|32706383109120|185365109664000|

Here are the ordinary arithmetic coefficients $[u^6g_p]C_m$, using the recovery formula (2) of [lead14.md](lead14.md). Put $A_p$ equal to the leading difference between the elementary field and rational runs, $U_p-U_0$ equal to the subleading difference, and $D_m=[u^7g_5^2]C_m$. The tabulated number is $U_p-U_0+A_p-[p=5]D_m$. The extra term is necessary because a quadratic dependence on $g_5$ shifts the degree by two on elementary groups.

| $p$ | $m=9$ | $m=10$ |
|---:|---:|---:|
|5|−172687334400|955161849600|
|7|11563776000|118313395200|
|11|17418240|1335398400|
|13|−267079680|0|
|17|0|0|
|19|0|0|

The [full assembly](../experiments/six.py) gives
\[
 a_6(G)=\frac{10759085147}{32400}-\frac{3145927}{15}x_5+\frac{603751}{9}x_7+
 27208x_{11}+9164x_{13}+582x_{17}+32x_{19}+2x_5^2,\qquad x_p=g_p-1.
\]
This is a coefficient at **ordinary** degree six. The uniform precision after substitution for general abelian groups also requires considering higher ordinary degrees.

