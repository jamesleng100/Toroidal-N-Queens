# First appearances, index growth and cyclic orders

This note studies whether the first appearance of each prime power in [the period criterion](../paper/periods.tex) survives evaluation at density one. It also gives a growth law for the underlying indices. Write \(k(d)\) for the least number of points besides a root in a translation-reduced full-rank system of attack equalities with index exponent divisible by \(d\). Let \(\Lambda_j\) be the joint period of the polynomial coefficients through order \(j\), before specializing the density.

**Results and limitations.**

* [The signed expansion](#audit-of-the-signed-expansion) agrees with [the preceding review](periods_review.md). [Cyclic orders](#exact-cancellation-in-one-fixed-color) permit an exact positive forest sum in a fixed color at balanced minima. [The final survival criterion](#eliminating-the-two-side-product-condition) gives strict positivity at density one under balance and exclusion of two motions supported on a single color.
* [The finite sign proofs](#eleven-minority-rows-and-the-degree-eleven-signs) reach **every \(k(d)\le12\)**, including cases where balance fails. Thus specialization preserves the joint period through degree eleven. The exact joint periods are computed through degree ten. The general density-one survival question remains open in this note.
* [The rank and period limits](#a-common-asymptotic-for-the-minimal-ranks-and-periods) and [the ordinary-board variant](#other-denominator-problems-with-the-same-constant) give a common constant \(\Gamma\). One has
\[
 \lim_{d\to\infty}\frac{\log d}{k(d)}=\log\Gamma,\qquad
 \lim_{j\to\infty}(\log\Lambda_j)^{1/j}=\Gamma,\qquad
 1.79162<\Gamma<1.82283.
\]
  The rank limit even holds for unrestricted integers \(d\). The lower estimate uses [a two-point recurrence](#a-transfer-construction-for-every-index) with sparse adjustments, realizing **exact cyclic** index \(d\) for every large \(d\) in at most \((1+o(1))\log d/\log\alpha\) points, where \(\alpha=\exp(2\mathcal G/\pi)\) and \(\mathcal G\) is Catalan's constant. The matching variational limit uses a second construction from any fixed scalar ratio.
* The upper bound uses both incidence matrices of the determinant expansion. The first version gives (14). [The improved uniform constant](#improvement-of-the-uniform-upper-constant) is \(\beta_*=\sqrt{27/8}\exp(-1/128)\). [The motion bound](#a-general-reduction-of-the-motion-dimension) uses it to reduce the possible degree of the first polynomial to \(1.192\,k(d)\) for all sufficiently large prime powers, with combined class imbalance and extra dependencies at most \(0.058\,k(d)\). [The planar specialization](#related-determinant-and-planar-bounds) gives \(\tau(G)\le (\sqrt{27/8}\exp(-1/100))^{|E(G)|}\) for planar multigraphs.
* [The modular restriction](#a-modular-restriction-valid-at-every-first-appearance) gives one Smith factor divisible by the target, and forbids proper zero subsums of the stress labels in a color block. At targets \(p^a\) with \(a\le33\) and \(p\) sufficiently large, the entire primary part is cyclic of order exactly \(p^a\).

The sections retain intermediate proofs so that the finite sign argument, the limit construction and the improved determinant estimate can be read separately. Run all finite and numerical checks with `bash experiments/period_sign_check.sh` in the project root.

## Audit of the signed expansion

Let \(d=p^a\) with \(p>3,\ a\ge1\), put \(k=k(d)\) as in the paper and \(q=k+1\). Points have two coordinates. Call the four forms \(X,Y,S,D\), in the order \(x,y,x+y,x-y\). By a pattern we mean a partition in each color, with a nonsingleton block imposing equalities of that form. A comparison is an equality between two points in one color. The following polynomial is the coefficient of \(\mathbf1_{d\mid n}\) in the degree \(k-1\) term of either expansion in the paper.

\[
 B_d(t)=\sum_{m=q}^{2k-2}(-1)^{m-q} B_m t^m,
 \qquad B_q>0,\quad B_m\ge0.
\]

Here the contributing diagrams before collecting signs are connected patterns on \(m\) rows with the following properties.

1. The rational rank of the comparisons is \(r=m+k-1\).
2. Each row belongs to at least three nonsingleton colors.
3. There is a character of exact order \(d\) of the saturation of the integral comparison lattice modulo the lattice.

Each pattern on labelled rows is weighted by the number of these characters, divided by \(m!\), times the product of the signed factors \((-1)^{b-1}(b-1)!\) over all block sizes \(b\).

I checked the reduction as follows. The rank excess on \(v\) vertices in \(h\) components is \(r-v+h\). It is nonnegative by taking a spanning tree in each component. It must be at least \(k\) in a system with the indicated character by contraction as in the paper. A prime power in the least common multiple of a collection of divisors already occurs in one of them. Thus at the earliest possible order the term carrying \(d\) occurs linearly in the connected exponent, since other terms have positive order after factoring out the Gaussian. A row touching fewer than three active colors can be discarded before expanding any signed measures by pair independence. If \(s\) rows split into two points each when expanding those measures, the graph has at most \(1+s\) components. Equality is necessary by excess. Thus the split pairs form a tree on the components, one component carries \(d\), and all the others have zero excess. For \(s>0\), take a leaf away from the distinguished component. It has exactly one split endpoint and at least one ordinary vertex since the split endpoint has an active color. Take a spanning tree in this component. At a leaf vertex of that spanning tree other than the split endpoint, the whole rational row space uses a single color direction, contradicting the three active colors. Hence no split terms remain.

Here are details justifying the sign after grouping. In any independent comparison basis of the pattern every vertex initially sees at least two colors by projection onto its coordinate pair. A cut vertex separates systems with independent relative coordinates after rooting at that vertex. Their excesses add and their index groups add directly. One system would carry the prime power, leaving zero excess elsewhere. Its complement would contain a tree branch with a degree-one vertex away from the cut, impossible. A vertex with exactly two colors could be eliminated by a pivot in each color, replacing remaining equalities at this vertex by differences. The determinant of those pivots is a unit away from two. The residual graph is connected since the original vertex was not a cut vertex. The new excess is \(k-1\), impossible. Two colors joining the same pair would likewise allow contraction by two pivots with loss of one excess. This also excludes agreement in two colors within the original pattern, by extending those two comparisons to a basis.

Group the comparison-subset expansion by rational row space and by a character of order \(d\) on its integral saturation. Use all comparisons in this space killed by the character. The alternating sum over spanning subsets has sign \((-1)^r\) and nonzero magnitude by the greedy scan in the paper. No spanning subset is lost to a connectivity or color condition, since connected components and vertex projection ranks are determined by the common rational space, and the preceding basis argument applies to every such subset. Conversely the partition weights sum exactly the alternating signs of the comparison subsets giving the specified partitions. This proves the claimed signs. The upper endpoint uses the paper's filtration at width at least one. Nonzero \(B_m\) is equivalent to existence of a contributing independent basis with \(m\) vertices. In this sense the audit agrees with the preceding review.

## Balanced systems and the motion space

Call the prime power **balanced at its minimum** if every independent system on \(q\) points of full rank \(2k\) carrying \(d\) has exactly \(k\) axis comparisons and \(k\) diagonal comparisons. This can be certified by excluding indices divisible by \(d\) for the systems with at most \(k-1\) minority comparisons, using the two-graph determinant bound in the paper. For instance this applies at \(k=8\) to \(d>19\).

For a contributing pattern take the space \(V\) of rational solutions modulo translations. Write \(f=\dim V=m-q\). For a comparison \(e\), write \(\ell_e\in V^*\) for displacement along the line of its color, in units of a primitive vector in its kernel and with either orientation on the pair. For any comparison basis \(A\), the \(\ell_e\), \(e\in A\), span \(V^*\) by connectivity. Contracting an edge with \(\ell_e\ne0\) imposes one further independent equation, identifies its endpoints and retains the torsion order by injection of saturation quotients. Iteration shows that any basis of \(V^*\) among the displacements of \(A\) contracts to a full system on \(q\) points carrying \(d\). At each step the remaining comparisons are independent. The merged vertex still sees at least two colors, so the argument above guarantees three. The displacements of the surviving edges are the old ones restricted to the common kernel of the displacements contracted.

**Lemma.** Under the balance hypothesis the following statements hold at every contributing pattern.

* The comparisons along any choice of trees on the color blocks are independent.
* Every rational motion is a sum, unique modulo translations, of motions supported on the individual colors. A motion supported on \(c\) has zero displacement on each comparison of any other color.
* If \(a_c\) is the number of connected components after deleting all comparisons of color \(c\), the motions supported on \(c\) have dimension \(a_c-1\). Consequently \(f=\sum_c(a_c-1)\).

**Proof.** If a comparison \(e\) outside a basis \(A\) uses an edge \(g\) of the other class in its expression, exchange \(g\) for \(e\). The remaining edges \(A-\{g\}\) are still connected by the absence of a cut vertex and the minimum degree. Hence we can use the same contractions for both bases, contradicting balance on \(q\) points. So every comparison follows from its own class. The two directions in each class are independent, and within one direction a comparison follows exactly when joined by a same-color path. This proves the first assertion.

In a fixed \(A\), the numbers of each class among a basis of the \(\ell_e\)'s are fixed by balance. Taking a maximal independent subset of the axis displacements first and then doing the same with the diagonal displacements first shows their spans form a direct sum. Dually every motion decomposes into motions supported on these two classes. If all diagonal edges are stationary then projecting the displacements onto the two axes separately gives two motions supported on individual colors. In the diagonal class use the two diagonal directions instead. These sums are direct by connectivity. A motion supported on \(c\) translates each component away from \(c\) by a vector in the kernel of its form after a global translation. These choices are free except for simultaneous translation. This proves the lemma.

In particular the signed factors at a balanced minimum can be implemented by giving each block a directed cyclic order. Each order contributes sign \((-1)^f\) to the total, since the total of all \(b-1\) equals the rank.


## Exact cancellation in one fixed color

There is a useful positive sum for the class of terms whose motions are all supported on a **specified** color \(c\). The class includes all the stationary terms \(m=q\). More generally the same summation works in the presence of other motions, by keeping their joint sign outside the sum. Assume balance throughout this section.

For a pattern with cyclic orders, draw each non-\(c\) block as its directed cycle. Singleton blocks can be ignored. The directed graph \(D\) obtained in this way has strongly connected components equal to its ordinary components. Write \(s\) for their number, so the dimension of the motions supported on \(c\) is \(s-1\).

In one component of \(D\) take a point \(v\), and delete all cycles passing through \(v\). Consider the ordinary components \(P_i\) of what remains of that component, omitting \(v\) and including isolated points. They attach to \(v\) by the cycles just deleted. Each \(P_i\) meets at least two of the three possible colors there. For if it meets just one, replace \(v\) by two copies, in the same \(c\)-block, allocating the other blocks at \(v\) to the two copies according to membership in \(P_i\) or its complement. This splits off \(P_i\) together with its copy. The complement is nonempty since \(v\) has at least two active colors besides \(c\). This operation preserves the index group. Indeed the two copies agree in color \(c\), and a translation of the separated piece in the kernel of \(c\) makes the copies coincide. This works over any abelian group, by using a primitive generator for the kernel. Conversely there is one free translation parameter. Equivalently, integral coordinates adapted to the two copies give a unit pivot for their agreement in \(c\) and one free variable. The rank increases by one and the excess is unchanged. Each point still has two-dimensional projection, but the copy on \(P_i\) uses just two colors, contradicting minimality as before. The same index and rank argument applies to a split between any two nonempty groups of the \(P_i\).

**Canonical splitting at a vertex.** Remove only the vertex \(v\) from its component of \(D\), preserving directed edges between other vertices. Each \(P_i\) remains strongly connected. Any two such pieces are met by a common directed path left from a cycle at \(v\), since both use at least two of three colors. Thus the strongly connected components of \(D-v\) within the component of \(v\) have a unique linear order by reachability. Every path from a cycle at \(v\) traverses them in that order, possibly skipping some. Replace \(v\) by one copy in each of these components. Give each non-\(c\) cycle through \(v\) its restricted cycle in each piece, with the corresponding copy at the start. In the \(c\)-cycle of \(v\) put the copies consecutively in their reachability order. If \(v\) was a singleton, this means the cyclic order of that list. The preceding paragraph proves that this is an allowed split, also when done one cut at a time.

This operation is independent of the order in which the vertices are treated. Here is a proof. Suppose \(w\ne v\) belongs to a piece \(U\) after the split at \(v\). In the old graph with \(w\) removed, the vertices of every other piece in this component are mutually reachable with \(v\). Indeed each other piece is strongly connected without \(v,w\), and has a cycle through \(v\) avoiding \(w\), since it meets at least two colors at \(v\) whereas \(w\) lies in at most one cycle with \(v\). Identifying all these other pieces with \(v\) in the graph with \(w\) removed therefore leaves the reachability order unchanged. The resulting graph is precisely the graph on \(U\) with its copy of \(v\) and with \(w\) removed, up to loops. To check this, along each cycle through \(v\) the vertices in \(U\) form a single interval in the linear order after \(v\). Collapsing other intervals gives the indicated restriction even when \(w\) breaks the path. Thus all cuts at \(w\) persist in the same order. If two vertices \(v,w\) are both to be split, the copies on the sides facing each other are determined by this same rule. The pieces on the sides away from each other are disjoint. The non-\(c\) cycles restrict to the same cycles in either order, and the substitutions in the \(c\)-cycles commute. Finally no split is possible immediately at a new copy, by strong connectivity of its piece before adjoining that copy. The preceding commutation proves that none becomes possible there later.

Call the result of all splits \(A\). Each non-\(c\) component of \(A\) remains strongly connected upon removing any one point. Write \(a\) for the number of components and construct a multigraph \(M\) with these \(a\) components as vertices. For every directed adjacency in a \(c\)-cycle take one distinguishable edge with the indicated endpoints in \(M\). Loops are harmless. A two-element \(c\)-cycle gives two edges. The multigraph is connected, and deleting any single edge leaves it connected because the underlying cycle provides an alternative route.

**Forest correspondence.** All decorated patterns with fully split pattern \(A\) are obtained by taking a forest \(F\) in \(M\). To perform an elementary contraction take a \(c\)-arc \(u\to v\) between distinct current components. Identify these two points and erase that adjacency from the \(c\)-cycle. In every non-\(c\) color concatenate the two lists after \(u,v\), in that order, to make the list after the new point. No block besides the one in color \(c\) is common. This is the inverse of an ordered split. Deleting the new point leaves the two old pieces in order, with every old vertex still present except for the two contracted endpoints. Each component after deleting either endpoint meets at least two of the three colors, so there is a forward path between any piece on the first side and any piece on the second. All interpiece edges go forward. Thus the split is among the canonical ones, and the fully split pattern is unchanged. The rank and index statements also follow by reversing the translation argument.

The possible sets of contractions are exactly forests, since at each step the two old components must be different and become one. To see independence of the order, two disjoint arcs in a forest cannot share another cycle in two pairs of endpoints, as that would give parallel edges of the forest. If they share a non-\(c\) cycle in one pair, concatenation simply inserts disjoint lists before or after the corresponding vertices of that cycle. If two arcs meet at a point they are consecutive on its \(c\)-cycle. Their concatenations agree in either order by associativity. Contracted arcs thus give ordered paths within each \(c\)-cycle, and their original lists and any marked adjacencies are recovered by the canonical splitting rule. This proves the correspondence up to simultaneous relabelling.

Write \(h\) for the number of characters of exact order \(d\) and \(g(A)\) for the number of automorphisms of \(A\) as a tuple of partitions with directed cyclic orders, including the color names. Each glued object has the same \(h\) and its automorphisms are exactly the stabilizer of the corresponding forest, by canonicity. The \(1/m!\) normalization of labelled sums is equivalent to reciprocal automorphism weighting. Thus at \(t=1\) the group of terms for \(A\) contributes
\[
  \frac{h}{g(A)}\,(-1)^{f_A-a+1}
    \sum_{\substack{F\subseteq E(M)\\F\text{ a forest}}}
     (-1)^{a-1-|F|}.                                             \tag{1}
\]
Here \(f_A\) is the motion dimension on \(A\).

The integer sum in (1) is strictly positive. It equals \(T_M(0,1)\) in Tutte notation, but an elementary proof follows by deletion and contraction. Ignore loops. A connected multigraph with a bridge gives zero by toggling that bridge. A single vertex gives one. At any ordinary nonbridge edge, deletion and contraction give the sum of the two smaller connected-graph answers by partitioning forests according to membership. Contraction preserves absence of bridges, so induction gives nonnegativity for all connected multigraphs and strict positivity for the bridgeless ones.

In any contraction along \(c\) the motion spaces of the other colors are unaltered. Indeed the points being identified already move together in each of those motions. Conversely a motion in the contracted pattern lifts by copying the identified vertex. Hence
\[
 f_A-a+1=\sum_{b\ne c}(a_b(A)-1)
\]
is constant over the class in (1). The summation shows that **all contributions whose motions are supported on a specified color have positive sum**, including all stationary diagrams in that sum. This holds without a bound on the dimension of the motions. It does not justify summing that positive result over colors, which would count every stationary diagram four times.


## A survival criterion across all four colors

For \(k\ge4\), let \(T(j)\) be the maximum spanning-tree count of a connected multigraph with \(j\) edges, unrestricted in the number of vertices. Put
\[
 \begin{split}
 U_k &= T(k-1),\\
 V_k &= \max\{T(a)T(b): a+b=k,\ a,b\ge4\},\\
 W_k &= \max\{T(a)T(b)T(c): a+b+c=k,\ a,b,c\ge2\}.
 \end{split}
\]
Use zero for an empty maximum. Any valid upper bounds for these numbers may be substituted. A tighter \(U_k\) may also use the minimum of the two complementary tree counts in the paper, including their rank constraints. \(V_k\) can use admissible determinant bounds at ranks \(2a,2b\), or can be dropped entirely when \(d\) is prime.

**Proposition.** If \(d>\max(U_k,V_k,W_k)\) then \(B_d(1)>0\). In fact \(B_d(t)/t^q\ge B_q/3\) for \(0<t\le1\).

**Proof.** By \(U_k\) and monotonicity of \(T\), full-rank systems at the minimum are balanced. Consider any \(s\ge2\) components after deletion of one color \(c\). By symmetry take \(c=Y\). The directions can be interchanged by a coordinate change invertible away from two. Each component has at least three vertices and at least two diagonal comparisons since at each vertex at least two colors among \(X,S,D\) occur, and no pair is joined twice.

Choose \(s-1\) contractions using the \(Y\) edges connecting these components as a spanning tree. Complete to a full-rank system using other contractions. To apply the next argument when \(s\ge3\), first contract **all** other-color motions, leaving the \(s\) components for \(Y\) unchanged. This is possible by the motion decomposition. Contraction in another color identifies two points in one \(Y\)-deleted component, since the edge itself is present there. The new vertices continue to have at least three active colors, so the preceding vertex and diagonal lower bounds still hold. At that stage all the remaining motions are supported on \(Y\). There are exactly \(k\) diagonal comparisons left, since contracting all \(s-1\) remaining \(Y\) directions does not change that count. Call the numbers of diagonal comparisons in the components \(b_1,\ldots,b_s\). In the determinant of the full system, contracting the \(X\)-forest gives a graph on diagonal edges assembled by gluing the component graphs at individual vertices along the chosen tree of \(Y\) identifications. Indeed take the block trees in those colors directly from the pattern before the identifications. Its tree count thus factors. Consequently
\[
 d\le \prod_{i=1}^s T(b_i).
\]
If \(s\ge3\), the right side is at most \(W_k\) by combining factors, since multigraphs can be joined at a single vertex. This would be a contradiction. Hence every color has at most two components after deleting that color.

Suppose there are exactly two such components for \(Y\). As before we may first contract the other motions, without increasing the number of crossing \(Y\) labels. To justify this detail, an identification of endpoints \(u,v\) within one component merges their two old \(Y\) labels. A merger within one component cannot produce a new crossing label unless at least one input label crossed already. Consequently the number of crossing labels cannot increase, which suffices below. Now let \(l\) be the number of crossing \(Y\) labels, and retain their two parts as separate blocks when counting the internal equations on each side. We must have \(l\ge1\). If \(l=1\), the single crossing comparison is a unit pivot in the relative \(Y\) translation. The index group is a direct sum and the two side excesses add to \(k\). Each side has positive excess by the two-color condition there, which gives minimum degree two in an independent comparison graph. Thus \(l=1\) is impossible.

If \(l=2\), the side motion dimensions modulo their own translations add to one by the rank count, so one side has full rank. In the other side the difference \(\Delta\) of its two marked \(Y\) labels varies rationally, since otherwise the second crossing comparison would be dependent. Write the sizes of the two sides as \(a+1,b+1\), so \(a+b=k\). After the first comparison eliminates the relative \(Y\)-translation, the last equation equates the two versions of \(\Delta\). The determinant after rooting and deleting the unused translation is the product of two full determinants, one on the rigid side and one on the other side with \(\Delta=0\) imposed as an extra attack. This follows by block triangularity. If either factor has \(p\)-valuation at least the exponent of \(p\) in \(d\), this alone need not imply a cyclic factor of order \(d\). Instead, if either determinant is a unit at \(p\), the \(p\)-primary index of the whole system is that of the other side by unit elimination, contradicting minimality. Thus both are divisible by \(p\), requiring \(a,b\ge4\) by the central-binomial bound. Their product is bounded by \(V_k\), again impossible. For prime \(d\) one can conclude already from either factor being divisible by \(p=d\). This proves that in any two-component case at least three different \(c\) labels cross, giving at least six directed crossing adjacencies.

Write \(D_f=B_{q+f}\), taking it to be zero beyond the allowed range. A pattern of motion dimension \(f+1\) admits at least \(6(f+1)\) directed contractions, by the preceding bounds in the \(f+1\) colors with two components. A pattern of dimension \(f\) has at most \(4-f\) inverse operations, since each of its other colors has one component and canonical splitting gives at most two. These facts can be counted with the normalization already used in (1). More explicitly for any fixed color, within an orbit of the fully split pattern the two-component case has exactly one forest of size zero and as many forests of size one as there are directed crossing adjacencies. The corresponding terms differ only by the number of such adjacencies and by the sign. Summing over the colors yields
\[
 6(f+1) D_{f+1}\le(4-f)D_f,\qquad 0\le f\le3 .
\]
There are no terms at \(f>4\). Pairing successive powers now proves the proposition.

In particular this gives a check independent of the ten-row orbit search for \(d\in\{23,25,29,31,37\}\) conditional on \(k(d)=8\), except for \(25\) where the \(V_k\) bound on the product of two five-row determinants can be tight. At \(k=8\) use the two-graph exclusion of admissible orders above 19 with seven minority rows from the paper, and \(W_k\le20\) using \(T(2),T(3),T(4)=2,3,5\). For 25 one obtains nonnegativity from the same argument with four adjacencies replacing six. The preceding review gives the exact positive values.


## A stronger uniform bound on the arithmetic indices

The graph estimate needed for \(T\) above can also strengthen the paper's unconditional bound on the periods. Write \(\rho=\sqrt{27/8}\).

**Theorem.** For every connected multigraph with \(d\ge2\) edges and any number of vertices, the number of spanning trees satisfies
\[
            \tau\ \ll\ \rho^d\,\frac{\log(2+d)}{d}.
\tag{2}
\]
The implied constant is absolute.

The logarithmic factor in the numerator comes from delaying a trace estimate until the nonreal spectrum is small. The technique below uses the determinant identity in [the paper](../paper/index.tex), retaining a penalty for irregular degrees. This argument does not need a regularity assumption.

### Irregularity penalty

It suffices to consider a loopless graph of minimum degree at least two. Removing loops or removing leaves and their incident edges does not change the count. The right side of (2) is increasing for \(d\ge2\) as a function of integer \(d\), as is seen by its successive ratios. The cases with at most one remaining edge are immediate. Write \(s\) for the number of vertices, \(D_v\) for the degrees and
\[
 b=\sum_v|D_v-4|.
\]
We use \(\lambda=1/d\) and the variables \(q_a,h_v,B\) of the paper's proof of its spanning-tree lemma. The arcs \(a\) are both orientations of each edge, with reversal written \(\bar a\). In particular
\[
 q_a^{-1}=\lambda+D_{a^-}
                   -\sum_{b'^+=a^-,\,b'\ne\bar a}q_{b'},
 \qquad h_v=\lambda+D_v-\sum_{a^+=v}q_a,\qquad
 B_{ab'}=q_a\mathbf1_{b'^+=a^-,\ b'\ne\bar a}.
\]
Here \(a^-\) is the tail and \(a^+\) the head. We recall that \(0<q_a<1\), \(h_{a^-}q_a=1-q_a q_{\bar a}\) and
\[
 \log\det(L+\lambda I)
    =\log\det(I-B)+\sum_{e} F(x_e,y_e)
                  +\sum_v \frac{\lambda}{h_v}\log h_v ,
\tag{3}
\]
where \(L\) is the Laplacian and \(x_e=(1-q_{\bar a})/h_{a^-}\), \(y_e=(1-q_a)/h_{a^+}\) for \(e=\{a,\bar a\}\). These end values are positive, have sum less than one on each edge and sum to \(1-\lambda/h_v\) at each vertex. Formula (3) follows directly from the same factorization of \(I-B\) as in the paper. The edge function is
\[
 F(x,y)=g(x)+g(y)-(1-x-y)\log(1-x-y),
 \qquad g(x)=-x\log x+(1-x)\log(1-x).
\]

Put \(H=8/3\), \(c=\log H-1\), so \(-0.020<c<0\). A strengthened tangent bound is
\[
 F(x,y)\le \log\rho+c(x+y-1/2)
          -\tfrac12\bigl[(x-1/4)^2+(y-1/4)^2\bigr].              \tag{4}
\]
Indeed at fixed \(t=x+y\) the derivative in \(x\) of \(F(x,t-x)\) is \(\log(y(1-y)/(x(1-x)))\). For \(x\ge y\), this is at most \(-4(1-t)(x-y)\), by \(\log z\le z-1\) and \(x(1-x)\le1/4\). Integration and symmetry give a loss at least \((1-t)(x-y)^2\) from the symmetric value. The second derivative of \(F(t/2,t/2)\) is \(-1/t+1/(2-t)-1/(1-t)\le-3\). Its value and derivative at \(1/2\) are \(\log\rho,c\). Thus the loss relative to the tangent is at least
\[
       \tfrac32(t-1/2)^2+(1-t)(x-y)^2.
\]
This dominates \(((t-1/2)^2+(x-y)^2)/4\). For \(t>3/4\) use \((x-y)^2\le t^2\) and \(5(t-1/2)^2/4\ge(t-3/4)t^2\), the latter by differentiation on \([3/4,1]\). This proves (4).

By Cauchy--Schwarz at each vertex the total quadratic loss in (4) is at least
\[
 \sum_v\frac{(D_v/4-1+\lambda/h_v)^2}{2D_v}
 \ \ge\ \frac{1}{160}\sum_{D_v>4}(D_v-4).
\]
The last inequality uses \((D_v-4)/D_v\ge1/5\) whenever \(D_v>4\). Summing the tangent terms leaves \(c(s-d/2)=(c/4)\sum_v(4-D_v)\) and the extra vertex terms are bounded by \(\lambda s/H\) using \((\log h_v-c)/h_v\le1/H\). Since \(s\le d\), the total upper bound is
\[
 \log\det(L+\lambda I)
 \ \le\ \log\det(I-B)+d\log\rho-\tfrac1{1000} b+1.            \tag{5}
\]
The lower bound \(\det(L+\lambda I)\ge\lambda s\tau\) follows by the tree formula. If \(b\ge d/4\), (2) follows at once from \(\det(I-B)\le1\) and (5), absorbing a factor \(d\). Henceforth assume \(b<d/4\), so \(d/s\) is bounded by an absolute constant.

### A nonreal eigenvalue estimate for the weighted walk

Write \(l=b+1\) and \(y_a=1-q_a\) on arcs, separately from the edge-end notation in (3). The fixed point equation gives
\[
 y_a=\frac{\lambda+\sum_{b'^+=a^-,\,b'\ne\bar a} y_{b'}}
              {1+\lambda+\sum_{b'^+=a^-,\,b'\ne\bar a} y_{b'}} .
\]
Call a vertex of degree at least three a branch vertex. There is a branch vertex by the bound on \(b\). Every chain of degree-two vertices has length at most \(b/2\), since there are at most that many such vertices, and there is no connected component consisting entirely of degree-two vertices. Hence
\[
     \min_a y_a\ \gg\ l^{-1}.
\]
To see this, write \(u=\min y_a>0\). For an arc from a branch vertex \(y_a\ge 2u/(1+2u)\). Passing down a chain uses the lower bound \(y\mapsto y/(1+y)\) at most \(l\) times. Thus \(u\ge 2u/(1+2(l+1)u)\).

Conjugate \(B\) by the diagonal matrix with entries \(y_a\), writing \(P_{ab'}=B_{ab'}y_{b'}/y_a\). On outgoing arcs from \(v\) put
\[
 z_a=y_{\bar a},\qquad
 T_{ab'}=\frac{z_{b'}}{h_v-z_a}\mathbf1_{a\ne b'},\qquad
 \pi_a=\frac{z_a(h_v-z_a)}{h_v}
       =\frac{y_a y_{\bar a}}{1-q_a q_{\bar a}} .
\]
The matrix \(T\) acts separately at each tail vertex. It has row sums at most one. If \(R\) reverses arcs, then \(P=TR\). The matrix \(T\) is self-adjoint for the weighted inner product with weights \(\pi_a\), by \(\pi_a T_{ab'}=z_a z_{b'}/h_v\) at distinct arcs with common tail. Also \(R\) is a self-adjoint isometry since \(\pi_a=\pi_{\bar a}\). In particular \(P\) has row sums
\[
        1-\frac{\lambda q_a}{y_a}\in[1-O(l/d),1).
\]
Its spectral radius \(\sigma_0\) is a real eigenvalue in the same interval, by the row sum bounds for a nonnegative matrix. All weights satisfy \(0<\pi_a\le1\), and every positive product \(\pi_a T_{ab'}\) is at least a constant times \(l^{-3}\), since \(h_v\le D_v+1\le b+5\).

We claim that each nonreal eigenvalue \(\sigma\) of \(P\) satisfies
\[
                 1-|\sigma|^2\ \gg\ l^{-8}.                     \tag{6}
\]
Take \(Pf=\sigma f\) with \(\sum_a\pi_a|f_a|^2=1\). Since \(T\) and \(R\) are self-adjoint, \(\langle TRf,Rf\rangle_\pi=\sigma\langle f,Rf\rangle_\pi\) forces \(\langle f,Rf\rangle_\pi=0\). Put
\[
 E=\sum_{v}\sum_{\substack{a^-=b'^-=v\\a\ne b'}}
                   |f_{\bar b'}-\sigma f_a|^2 .
\]
Then \(E\ll l^3(1-|\sigma|^2)\). In fact, for each \(a\) take the variance of the values \(f_{\bar b'}\) with weights \(T_{ab'}\), including a zero of mass one minus the row sum. This variance is at least \(\sum_{b'}T_{ab'}|f_{\bar b'}-\sigma f_a|^2\). Summing with weights \(\pi_a\) gives at most \(1-|\sigma|^2\) by reversibility and the row sum bound.

At a branch vertex and any arc \(a\) from it, choose two more distinct outgoing arcs \(b',c'\). Three defects from \(E\) control a reversal, by writing
\[
 f_{\bar a}-\sigma f_a
   =(f_{\bar a}-\sigma f_{b'})
     -(f_{\bar c'}-\sigma f_{b'})
     +(f_{\bar c'}-\sigma f_a).
\]
There are at most \(b+4\) arcs per vertex, so
\[
           \sum_{a^-\text{ branch}}|f_{\bar a}-\sigma f_a|^2
               \ll l E.                                        \tag{7}
\]
Call an edge good if both endpoints are branch vertices. All but at most \(2b\) oriented edges are good, so there is at least one good edge. On the good arcs, applying (7) at both ends yields
\[
       |1-\sigma^2|^2\sum_{a\text{ good}}|f_a|^2\ll lE .
\]
For any other arc one may proceed along directed edges to a good arc in \(O(l)\) steps, allowing reversals at branch vertices. Indeed first follow any chain to a branch, then take a shortest path to a good edge. All edges before the last can be taken among the at most \(b\) bad unoriented edges. At each step \(a\) followed by \(a'\), the error \(f_a-\sigma f_{a'}\) is bounded by \(3\sqrt E\) by the definition of \(E\) or the reversal identity. Since \(|\sigma|\le1\), this gives \(|f_a|\le |f_{a_0}|+O(l\sqrt E)\) for a good arc \(a_0\). The normalization and \(\pi_a\le1\) now imply
\[
   1\ll l\sum_{a\text{ good}}|f_a|^2+l^3 E,
   \qquad |1-\sigma^2|^2\ll l^3 E .                            \tag{8}
\]

Finally let \(a\) leave a degree-two vertex. Follow its chain backwards to an arc \(a_0\) from a branch, at distance \(t\le l\). In the two orientations the defects give
\[
 f_{a_0}=\sigma^t f_a+O(l\sqrt E),
 \qquad f_{\bar a}=\sigma^t f_{\bar a_0}+O(l\sqrt E).
\]
Using the branch reversal, we get
\[
 |f_{\bar a}-\sigma f_a|\le t|1-\sigma^2||f_a|+O(l\sqrt E).
\]
Summing squares with weights \(\pi_a\) over these arcs and using (7) for the others gives, by (8),
\[
  1+|\sigma|^2=\|Rf-\sigma f\|_\pi^2
      \ll l^2|1-\sigma^2|^2+l^3 E\ll l^5 E.
\]
This proves (6).

### Trace and conclusion

Take \(M=\lceil C l^8\log(2+d)\rceil\) with a large absolute \(C\). The trace series for \(-\log\det(I-B)\) has nonnegative terms, since the matrix is nonnegative and its spectral radius is below one. Pair even terms with the next odd term, replacing both denominators by the larger denominator. The real eigenvalues \(\sigma\) contribute nonnegatively to each pair, because \(\sigma^{2j}(1+\sigma)\ge0\). The total error from the nonreal eigenvalues in pairs with \(j\ge M\) is \(O(1)\), by (6) and the bound
\[
 \sum_{j\ge M}\frac{4d}{2j+1}\exp(-c_0j/l^8)=O(1)
\]
for an absolute \(c_0>0\) and sufficiently large \(C\). For example the sum is bounded by the first term plus an integral, and substitution \(w=j/l^8\) bounds the integral by a constant times \(d\exp(-c_0 M/l^8)\). Retaining just the spectral radius from the real eigenvalues now gives
\[
 \begin{split}
 -\log\det(I-B)
   &\ge\sum_{j\ge M}\frac{\sigma_0^{2j}(1+\sigma_0)}{2j+1}-O(1)\\
   &\ge\log\frac{1}{1-\sigma_0}-\log M-O(1).
 \end{split}
\]
The second inequality follows by bounding the discarded initial harmonic sum and summing \(1/(2j)-1/(2j+1)\). The row sum estimate yields
\(\det(I-B)\ll l^9\log(2+d)/d\). The penalty \(\exp(-b/1000)\) in (5) absorbs the entire power of \(l\). Since \(d/s\) is bounded, the determinant lower bound proves (2).


### Consequences for the arithmetic cutoff

Write \(j\) for the ordinary order of a coefficient. On a connected comparison system with excess at most \(j+1\), pass to full rank and use the smaller direction class as the diagonal class, as in the paper. There are at most \(j+1\) diagonal edges. Taking either contracted graph in the two-tree estimate gives, by (2), the uniform improvement
\[
             |A|\ \ll\ \rho^j\frac{\log(2+j)}{1+j}                \tag{9}
\]
on the admissible index order. If the number of diagonal edges is less than two or one of the two contracted ranks is zero, the determinant has admissible part one. Otherwise use the increasing bound in (2) as a function of the number of edges. The argument applies unchanged after identifying roots of several components and in the split-row bound on \(C_m\).

The same estimate holds for the largest divisor needed in a cyclic coefficient \(a_j(n)\), \(P_{j,n}(t)\) or \(Q_{j,n}(t)\). To see this, the ratio of the maximum order at each positive degree \(i\) to \(\rho^i\) is uniformly at most some \(\xi<1\). Indeed it tends to zero by (9), and equality at any individual positive degree is impossible in the paper's bound because \(\rho^i\) is never an integer. In a product of \(h\) positive degrees totalling \(j\), including the degree of an operator as a factor with index order one if necessary, the largest degree is at least \(j/h\). Use (9) on it and the ratio \(\xi\) on the others. This loses only a bounded multiple of \(h\xi^{h-1}\) relative to (9). The period \(\Lambda_j\) of the polynomial coefficients therefore satisfies
\[
       \log\Lambda_j\ \ll\  \rho^j\frac{\log(2+j)}{1+j}.
\]
Indeed the logarithm of the least common multiple of all positive integers through \(N\) is \(O(N)\). One proof doubles from \(r\) to \(2r\), bounding the increment by \(\log\binom{2r}{r}\le 2r\log 2\) because each prime power in \((r,2r]\) increases the corresponding valuation in that binomial by at least one. The period of the full-board specialization divides the same bound in the sense that it divides the least common multiple just used.

In terms of a prime power \(d\) this strengthens the lower bound to
\[
  k(d)-1\ \ge\ \log_\rho d+\log_\rho\log d
                       -\log_\rho\log\log d-O(1)
\]
as \(d\to\infty\), by (9) and the elementary bounds \(k(d)=\Theta(\log d)\) in the paper. None of these upper bounds on periods requires that the first appearance at \(t=1\) survive.


## A transfer construction for every index

Here is an unconditional improvement in the other direction. Write
\[
 {\cal G}=\int_0^1\frac{\arctan t}{t}\,dt
          =\sum_{j\ge0}\frac{(-1)^j}{(2j+1)^2},\qquad
 \alpha=\exp(2{\cal G}/\pi)=1.79162\ldots .
\]
For every integer \(d\to\infty\) one can realize a full-rank attack system with **cyclic** index group of order exactly \(d\) on at most
\[
            (1+o(1))\frac{\log d}{\log\alpha}
\]
points. In particular \(k(d)\le(1+o(1))\log_\alpha d\) for every prime power in the question. The construction uses sparse adjustments to a fixed integral linear recurrence. It is unnecessary to solve a problem about the prime factors of individual recurrence values.

### An integral recurrence using two points per step

Fix \(L\ge2\) throughout the construction and put \(r=2L\). The current state is a column of \(r\) scalars, ordered as
\[
       x_{i-L+1},\ldots,x_i,\quad y_{i-L},\ldots,y_{i-1}.
\]
We keep these entries as available coordinate labels and retain the points \(P_j=(x_j,y_j)\) for \(i-L+1\le j<i\). Add the point
\(Q_{i+1}=(x_{i+1},y_{i-L})\) by specifying its second coordinate and matching its difference to \(P_{i-L+1}\). Add \(P_i=(x_i,y_i)\) by specifying its first coordinate and matching its sum to \(Q_{i+1}\). Thus
\[
 x_{i+1}=x_{i-L+1}-y_{i-L+1}+y_{i-L},\qquad
 y_i=x_{i+1}-x_i+y_{i-L}.
\]
These are all unit pivots. The state advances from \(i\) to \(i+1\) by a matrix \(A\in{\rm GL}_r(\mathbb Z)\), since one recovers the discarded \(y_{i-L}\) from the second equation and \(x_{i-L+1}\) from the first. The characteristic polynomial is
\[
  P_L(z)=(z^L-1)^2+z^{L-1}(z-1)^2.
\]
For instance eliminate the shifts in \(zI-A\) for \(z\ne0\). With \(x_i=X\), \(y_i=Y\), the two equations remaining are
\[
 (z-z^{1-L})X+(z^{1-L}-z^{-L})Y=0,\qquad
 (1-z)X+(1-z^{-L})Y=0.
\]
The second equation uses the first to replace the expression for \(x_{i+1}\) by \(zX\). Their determinant is \(z^{1-2L}P_L(z)\), and the eliminated factors are monomials up to sign. Both characteristic polynomials are monic of degree \(2L\) with nonzero constant term, giving the assertion.

The polynomial is reciprocal. Its only unit roots are the two copies of 1, since on the unit circle
\[
  e^{-\mathrm iLt}P_L(e^{\mathrm it})=
         -4+2\cos(Lt)+2\cos t .
\]
The root at 1 has multiplicity exactly two by expansion at 1. Let \(E\) be the real invariant subspace of the generalized eigenspaces outside the unit disk and let \(P\) be projection onto \(E\) along the others. Write
\[
          s=L-1=\dim E,\qquad M_L=|\det(A|_E)|>1 .
\]
The inverse powers of \(A|_E\) decay exponentially and the powers on the complementary space grow at most polynomially. These estimates allow Jordan blocks.

### Compressing a primitive column lattice

For this fixed matrix, choose an \(r\)-by-\(s\) matrix \(W'=(W,w)\) consisting of standard coordinate columns such that \(PW'\) is an isomorphism onto \(E\). Choose \(s\) coordinate rows \(J\) whose restriction to \(E\) is invertible. Given a large integer \(m\), we shall choose an integral \(s\)-by-\(r\) matrix \(U\) with
\[
 \begin{array}{ll}
  U=H J+O(H^{1/2}),& \log H=O_L(m/\log m),\quad H\to\infty,\\[2pt]
  B=U A^m W &\text{has rank }s-1\text{ modulo every prime.}
 \end{array}                                                     \tag{10}
\]
For \(s=1\) the second condition is empty. In general the arithmetic condition on the tall matrix \(A^m W\) holds automatically by unimodularity and the choice of standard columns. We must retain it with just \(s\) rows.

Select the rows of \(U\) successively. For \(j\le s-1\), require the first \(j\) rows times \(A^m W\) to have rational rank \(j\). At every \(j\le s\), require rank at least \(j-1\) modulo every prime. At stage \(j\), only primes where the preceding \(j-1\) rows have rank \(j-2\) need attention. They divide some nonzero \((j-1)\)-row minor, choosing the empty minor 1 if \(j=1\). As long as all entries chosen so far are bounded in magnitude by \(\exp(m)\), that minor is at most \(\exp(C_L m)\) in absolute value, for a constant depending only on \(L\). Consequently at most \(C'_L m/\log m\) primes need attention. This uses just that the product of \(b\) distinct primes is at least \(b!\).

At each such prime the new row must avoid a proper linear subspace modulo that prime by the full column rank of \(A^m W\) there. It suffices to avoid one hyperplane containing the subspace. To enforce the rational rank when needed one can likewise avoid a single rational hyperplane. Assign each forbidden hyperplane to the last coordinate of its defining linear form having nonzero coefficient over the relevant field. Choose the coordinates in order. At a given coordinate with \(b\) assigned primes one must avoid one residue for each prime and at most one extra rational number. In any interval of \(N\) consecutive integers the number avoiding the modular exclusions is at least
\[
              N\prod_p(1-1/p)-2^b\ge N\,2^{-b}-2^b
\]
by inclusion-exclusion and the Chinese remainder theorem. Thus \(N=4^{b+2}\) suffices. Take \(H=\lceil\exp(C''_L m/\log m)\rceil\) with a large enough fixed \(C''_L\) so that \(\lfloor H^{1/2}\rfloor\) dominates all these interval lengths. For large \(m\) every entry remains below \(\exp(m)\). This proves (10), including existence using arbitrarily placed intervals around the desired target entries.

As \(m\to\infty\),
\[
        |\det(U A^m W')|\ \asymp_L\ H^s M_L^m.                    \tag{11}
\]
Indeed \(U A^m P W'\) has determinant of this order by factoring through \(E\), with inverse norm \(O_L(H^{-1}\exp(-c_L m))\). The complementary term is \(O_L(H(1+m)^r)\) and so changes the determinant by a relative \(o(1)\).

### Setting the target integer

Take \(m=\lceil\log_{M_L} d\rceil\). By (10) the maximal minors of \(B\) have gcd one. Hence there is an integer column \(h\) of length \(s\) with
\(\det[B,h]=d\) by expansion in the last column. In real coordinates in the basis \(U A^m W'\) the last coordinate of \(h\) is
\[
           d/\det(U A^m W')=O_L(1)
\]
by (11). Subtract integer combinations of the columns of \(B\) to put the other coordinates in \([-1/2,1/2]\). Denote the resulting integer column again by \(h\). Thus
\[
       h=U A^m z,\qquad z\in\mathbb R^r,\quad \|z\|=O_L(1),
       \qquad \det[B,h]=d .                                      \tag{12}
\]

The next step realizes \(h\) without directly multiplying by a large integer entry of \(h\). Take time indices \(0=t_0<t_1<\cdots<t_b=m\) with gaps \(l=\lfloor c'_L\log m\rfloor\) except possibly the last, which may be shorter. Round \(A^{t_j}z\) componentwise to an integer vector \(n_j\). Then \(n_0=O_L(1)\) and
\[
       c_j=n_j-A^{t_j-t_{j-1}}n_{j-1}=O_L(\sqrt m),\qquad
       h-U n_b=O_L(H).
\]
For the first estimate subtract the two exact trajectory values before bounding the rounding errors, and choose \(c'_L\) sufficiently small for \(\|A\|^l\le\sqrt m\).

Root one point at zero, and introduce \(s-1\) scalar parameters \(\theta\) and one further scalar \(a\) by points with those first coordinates and second coordinate zero. Use the initial state \(W\theta+n_0 a\), and after each block of steps add the vector \(c_j a\) to the state. The terminal state is
\(
       A^m W\theta+n_b a .
\)
Require \(U\) applied to this state plus \((h-U n_b)a\) to be zero in all \(s\) coordinates. The residual system on the parameters is exactly
\(
        B\theta+h a=0.
\)
By (10) and (12) its index group is cyclic of order \(d\), since the gcd of its minors of size \(s-1\) is one.

For completeness all the steering and terminal operations can be implemented with attack comparisons. The root provides zero labels. A first coordinate can be copied into a second by imposing difference zero, and vice versa. To form a sum or difference of two available scalars in a first coordinate, make a point with those scalars as first and second coordinates and copy its sum or difference to a point with second coordinate zero. Each operation therefore costs a bounded number of new points with two unit pivots apiece. The initial state and its required pairs of coordinates are obtained this way using \(O_L(1)\) points. A table of all integer multiples of \(a\) with coefficients of absolute value \(O_L(\sqrt m)\) costs \(O_L(\sqrt m)\) points by successive additions and subtraction. Thus each steering operation, including restoring all needed points \(P_j\) from the adjusted state, costs \(O_L(1)\). At the end use binary doubling and addition for the \(O_L(1)\) multiplications by constants of absolute value \(O_L(H)\), costing \(O_L(\log H)\) points. For the final test equate the computed first coordinates to the root's first coordinate. All auxiliary pivots are unimodular. The total number of points is therefore
\[
        2m+O_L(m/\log m).
\tag{13}
\]

### The growth constant

By the elementary circle integral for the log modulus of a polynomial, or by factoring \(P_L\) over the complex numbers and integrating the linear factors,
\[
       \log M_L=\frac1{2\pi}\int_0^{2\pi}
                     \log(4-2\cos Lt-2\cos t)\,dt.
\]
For a linear factor the identity follows by expanding \(\log(1-z)\) inside the disk and factoring out any root of modulus greater than one. The unit root follows by the integrability of \(\log|\sin(t/2)|\) and passage from inside the disk. As \(L\to\infty\) the integral tends to the two-dimensional average of \(\log(4-2\cos u-2\cos t)\). Indeed near \(t=0\bmod 2\pi\) the absolute value is bounded by \(\log 8+|\log(2-2\cos t)|\) independently of \(u\). On the rest of the interval one may use uniform continuity and average over periods of length \(2\pi/L\).

For fixed \(t\) the average in \(u\) is \(\log(a+\sqrt{a^2-1})\) with \(a=2-\cos t\), by the same linear-factor integral. This equals \(2\operatorname{arsinh}|\sin(t/2)|\). Hence
\[
        \lim_{L\to\infty}\log M_L
           =\frac4\pi\int_0^{\pi/2}\operatorname{arsinh}(\sin x)\,dx
           =\frac4\pi\,{\cal G}.
\]
The last equality follows by differentiating the integral with \(\sin x\) replaced by \(t\sin x\), which gives \((\arctan t)/t\) by substitution \(u=\cos x\). In particular \(\sqrt{M_L}\to\alpha\). Taking any sufficiently large fixed \(L\) in (13), then sending \(d\) to infinity and finally \(L\) to infinity, proves the asserted bound. There is no need for the constants in (10) or (13) to be uniform in \(L\).

The period criterion now implies
\[
              \liminf_{j\to\infty}(\log\Lambda_j)^{1/j}
                    \ \ge\ \alpha .
\]
Indeed every fixed \(\beta<\alpha\), \(\beta>1\), eventually allows all prime powers \(d\le\beta^j\) prime to 6. As in the paper, the least common multiple of the first \(N\) integers with the powers of two and three removed is at least \(2^N/((N+1)N^2)\). This conclusion concerns the polynomial coefficients. It uses no conjecture about the full-board specialization.


## A stricter exponential bound using both graphs

The preceding uniform multigraph estimate improves a polynomial factor in the index bound. For the attack matrices one can exploit the *interaction* of the two graphs and improve the exponential base itself. The proof in this section only needs the determinant identity (3) and the original two-tree setup in the paper. It does not require the nonreal-spectrum estimate.

**Theorem.** Put \(\beta=\sqrt{27/8}\,\exp(-1/300)<1.832\). If a comparison system on \(v\) points in \(h\) components has rational rank \(r\) with \(r-v+h\le i+1\), \(i\ge0\), its admissible index order is at most \(\beta^i\). The same bound applies to the divisors in the degree \(i\) polynomials and their full-board specialization. In particular
\[
 \alpha\le
 \liminf_{j\to\infty}(\log\Lambda_j)^{1/j}
 \ \le\
 \limsup_{j\to\infty}(\log\Lambda_j)^{1/j}
 \ \le\ \beta,\qquad \alpha=\exp(2{\cal G}/\pi)>1.791.
\tag{14}
\]
As before these are the joint periods of the polynomials in density. The upper bound alone applies to their full-board values.

### The determinant of two incidence matrices

Reduce to a full-rank comparison basis on at most \(i+2\) points as in the paper. Choose the minority class as diagonals, preserving the odd part. Eliminate the two axis forests by unit pivots. The remaining determinant has the form
\[
                    \det[N_G',N_H'] .
\]
Here the two connected multigraphs \(G,H\) have the same labelled set of \(d\le i+1\) edges. Their incidence matrices \(N_G,N_H\) have edges as rows, with one vertex column deleted in each for the primes on the symbols above. The signs on diagonal rows can be absorbed by independently orienting the two graphs. The vertex counts \(s_G,s_H\) satisfy \(s_G+s_H=d+2\). A loop in one graph makes that row zero in its incidence block. Pivot the nonloop in the other graph, contracting its endpoints, and discard the loop. A loop in both would give determinant zero. Thus we may suppose both graphs loopless, reducing \(d\) if necessary. Should one rank become zero the absolute determinant is at most one. We suppose it is nonzero throughout.

Write \(P_G,P_H\) for orthogonal projections in \(\mathbb R^d\) onto the incidence column spaces. By the block Gram determinant and \(\log(1-z)\le-z\),
\[
   \log|\det[N_G',N_H']|
      \le \tfrac12(\log\tau_G+\log\tau_H)
                   -\tfrac12\operatorname{tr}(P_G P_H).
\]
Indeed choose an orthonormal basis in each column space, extracting one factor \(\sqrt{\tau}\) per graph by the tree formula. The determinant of the new Gram matrix is the product of \(1-\sigma_j^2\) for the singular values of the matrix of inner products between bases. Their squared sum is the indicated trace.

Write \(D_G,D_H\) for the diagonal degree matrices. Since \(N_G^T N_G\le 2D_G\) by the edge inequality \((a-b)^2\le2a^2+2b^2\), the positive semidefinite matrix \(N_G D_G^{-1}N_G^T\) has norm at most two and image in the range of \(P_G\). Thus \(P_G\ge N_G D_G^{-1}N_G^T/2\), and likewise for \(H\). Taking traces of products of these bounds gives, for \(M=N_G^T N_H\),
\[
    \log|\det[N_G',N_H']|\le
      \tfrac12(\log\tau_G+\log\tau_H)-Q,\qquad
    Q=\tfrac18\sum_{u,v}\frac{M_{uv}^2}{D_G(u)D_H(v)}.            \tag{15}
\]
The entries of \(M\) are integers. A zero column says that the signed incidence vectors of the \(G\)-edges in the corresponding \(H\)-star sum to zero. Those edges therefore form an even-degree subgraph of \(G\).

### Two losses in the spanning-tree estimate

Use (3) separately in each graph with \(\lambda=2H_0/s\), where \(H_0=8/3\) denotes the scalar called \(H\) in (3)–(5), and \(s\) is the current vertex count. Keep \(c=\log H_0-1\). Write \(b_G^+=\sum_u(D_G(u)-4)_+\), and likewise for \(H\). We use the one-sided strengthening of the tangent bound
\[
 F(x,y)\le\log\rho+c(x+y-1/2)
          -\tfrac43\big[(1/4-x)_+^2+(1/4-y)_+^2\big].          \tag{16}
\]
If both coordinates are at most \(1/4\), use \(g''(x)\le-8/3\) there and concavity of \(-(1-t)\log(1-t)\), \(t=x+y\). If only \(x\le1/4\), maximize \(F(x,y)-c(x+y)\) over \(y\) at fixed \(x\). Its derivative in \(y\) is
\(\log((1-x-y)/(H_0 y(1-y)))\), decreasing and nonpositive by \(y=3/8\). At a maximum the \(y\) coordinate is therefore at most \(3/8\), so the same Taylor argument applies with \(g''(y)\le0\) there. If neither coordinate is small the original tangent bound suffices.

At each vertex of degree \(D>4\), the sum of positive deficits \(1/4-x\) at its ends is at least \((D-4)/4\), since the end values sum to at most one. Thus the loss from (16) is at least
\(
 (D-4)^2/(12D)\ge(D-4)/60.
\)
Retain also the term \(-W_G=\log\det(I-B_G)\) from (3). Here \(B_G\) is the nonnegative matrix of that identity, with spectral radius less than one. The Jensen bound on the positive Laplacian eigenvalues used in the paper now gives, with \(r_G=s_G-1\),
\[
 \log\tau_G \le d\log\rho+c(s_G-d/2)
         +2-\log(2H_0)
         -r_G\log\left(1+\frac{H_0r_G}{d s_G}\right)
         -b_G^+/60-W_G.
\]
Use the analogous estimate for \(H\). Since \(r_G+r_H=d\), averaging the two logarithmic terms by the convexity proved in the paper and using (15) yields
\[
 \begin{split}
 \log|\det[N_G',N_H']|\le{}&
 d\log\rho+\log(e/2)-\tfrac d2\log(1+H_0/(d+2))\\
 &-(b_G^++b_H^+)/120-(W_G+W_H)/2-Q.                        \tag{17}
 \end{split}
\]
Here \(e=\exp(1)\).

### Charging short cycles or a nonzero inner product

Suppose for now \(d\ge100\) and \(s_G,s_H\ge d/3\). Then \(\lambda_G,\lambda_H\le4/25\). We claim
\[
        W_G+Q\ \ge\ \frac{s_H-b_H^+-b_G^+}{150}.                 \tag{18}
\]
Consider each vertex \(v\) of \(H\) with degree at most four. There are at least \(s_H-b_H^+\) such vertices. Put \(\delta_u=(D_G(u)-4)_+/D_G(u)\).

* If column \(v\) of \(M\) is nonzero, it has two distinct nonzero entries \(u_1,u_2\) because its sum is zero. The column's contribution to \(Q\) is at least
\[
     \frac1{64}\bigl(1-(\delta_{u_1}+\delta_{u_2})/2\bigr)
\]
by integrality and \(1/D_G(u)\ge(1-\delta_u)/4\).
* If the column is zero, choose a simple cycle \(C_v\) in the even-degree subgraph consisting of its edges in \(G\), allowing a two-cycle on parallel edges. Its length is at most four. In the series \(W_G=\sum_{\ell\ge1}\operatorname{tr}(B_G^\ell)/\ell\) each distinct cycle gives at least
\[
                      2\prod_{u\in C_v}(D_G(u)+\lambda_G)^{-1}
\]
by both orientations and all starting positions, using the fixed-point lower bound on \(q\). Distinct cycles give distinct walks. A cycle can be selected by at most two vertices of \(H\), since its edges must all meet each selecting vertex there. A length-four cycle cannot be selected twice, since this would use all edges at two degree-four vertices of \(H\) as parallel edges between them, contradicting connectivity and \(s_H>2\). Even after sharing a cycle between the selecting vertices the contribution per vertex is at least
\[
 \min\left(\frac2{(4+4/25)^4},\frac1{(4+4/25)^3}\right)
        \prod_{u\in C_v}(1-\delta_u)
 \ \ge\ \frac1{150}\left(1-\sum_{u\in C_v}\delta_u\right).
\]
This uses \(D_G(u)+\lambda_G\le(4+4/25)\max(1,D_G(u)/4)\).

The loss charged to any \(u\) in the two bullets after using \(1/150\) throughout is at most \(D_G(u)\delta_u\) inside the common factor. Indeed each occurrence in a selected cycle uses two distinct edges of \(G\) at \(u\) incident with \(v\) in \(H\). A selected nonzero entry uses at least one such edge and charges just \(\delta_u/2\). Summing over \(v\) gives at most \(2D_G(u)\) edge incidences to use. This proves (18). By symmetry
\[
    (W_G+W_H)/2+Q\ \ge\ (d+2)/300-(b_G^++b_H^+)/150 .
\]
Together with the degree penalty in (17) the total loss in its second line is therefore at least \(d/300\). If instead some \(s<d/3\), then \(b^+\ge2d-4s>2d/3\), so that the degree penalty alone exceeds \(d/300\).

For \(d\ge8\) the first line of (17) is at most \((d-1)\log\rho\), as proved in the paper. For \(8\le d\le100\) it is already at most \((d-1)\log\rho-d/300\). For this check the function
\[
      (d/2)\log(1+H_0/(d+2))-\log(e\rho/2)-d/300
\]
is concave, by differentiating twice. It is positive at both endpoints, since
\((19/15)^4>e^{1+8/300}\rho/2\) and
\((157/153)^{50}>e^{1+1/3}\rho/2\). These numerical inequalities follow, for example, by summing the exponential series through degree ten and bounding the tail by a geometric series with ratio \(1/8\). For \(3\le d\le7\) the bounds \(3,6,10,20,35\) are at most \(\beta^{d-1}\) respectively, and for \(d\le2\) the admissible part is one. This proves the determinant claim in every case. Applying the split-row argument and multiplying bounds as in the paper now proves the theorem. The upper estimate on the joint period in (14) follows by taking a least common multiple as above.



## A common asymptotic for the minimal ranks and periods

In fact a limit in (14) exists, and determines \(k(d)\) asymptotically **uniformly over all prime powers** \(d=p^a,\ p>3\). This is independent of whether their full-board specializations have the same periods. The key is a composition operation that transfers the rate from a *single* good index to every sufficiently large target.

**Theorem.** Define
\[
      \Gamma=\sup_{p>3\ {\rm prime},\,a\ge1}
                     (p^a)^{1/k(p^a)} .
\]
Then
\[
 \alpha\le\Gamma\le\beta,\qquad
 \lim_{d\to\infty}\frac{\log d}{k(d)}=\log\Gamma,\qquad
 \lim_{j\to\infty}(\log\Lambda_j)^{1/j}=\Gamma.                 \tag{19}
\]
The middle limit is over all allowed prime powers. In particular the prime and fixed-prime power limits are the same.

### Making a scalar ratio from an arbitrary index

Take a prime power \(D=p^a\) and a full rank comparison basis on \(k+1\) points realizing it, \(k=k(D)\). One can take an independent basis since deleting dependent comparisons enlarges the set of modular solutions. Fix a root and let \(C\) be the resulting square matrix of order \(2k\). The largest power of \(p\) dividing its index group exponent is \(p^b\) with \(b\ge a\). By Smith reduction the entries of \(p^b C^{-1}\) have denominators prime to \(p\), and at least one is a unit modulo \(p\). Take a column \(w\) nonzero modulo \(p\), corresponding to a comparison \(e\) of some color \(c\), and write \(\ell\) for the form in color \(c\). Regard \(w\) as an assignment of two coordinates per point with zero at the root.

The graph obtained from \(C\) by deleting *all* comparisons of color \(c\) is connected. Otherwise translating one component away from the root in the kernel of \(\ell\) is a nontrivial rational solution. Consequently some point \(v\) has \(\ell(w_v)\ne0\bmod p\). Indeed if all vanish, then on each remaining comparison the displacement is killed by two independent forms modulo \(p\), and hence zero. By connectivity this would give \(w=0\bmod p\).

Remove the one comparison \(e\) from the basis. The resulting system modulo translations has a one-dimensional rational solution space spanned by \(w\). The two ordered point pairs, namely the endpoints of \(e\) and the pair \(v,\text{root}\), give values \(p^b\) and \(\ell(w_v)\) for their gaps in form \(\ell\). Write the ratio of these values in lowest terms, reversing one pair to make it positive. Its numerator is divisible by \(p^b\). Interchange the two gaps if necessary so that the larger value divided by the smaller is
\[
                S/T,\qquad S>T\ge1,\qquad (S,T)=1,\qquad S\ge D .
\]
Nothing here requires the original determinant to be a prime power.

This yields a fixed system with two ordered pairs, called input and output. Their gaps in the *same* form \(\ell\) on a suitable integral solution are \(hT,hS\), for some positive integer \(h\), by clearing denominators. On every rational solution the output gap equals \(S/T\) times the input. One copy costs just \(k\) new points to insert into an existing construction with a specified available gap \(\ell(P)-\ell(Q)\). Identify the negative endpoint of the input with \(Q\), and equate the form at its positive endpoint to \(\ell(P)\) by one comparison. Translation invariance and the nonzero input on the one-dimensional solution space give a unique rational extension. In particular this uses precisely \(2k\) new equations. In modular arithmetic over any modulus, an input of the form \(hT u\) admits an extension with output \(hS u\) by using \(u\) times the integral assignment and translating it. No divisibility assumption on \(h\) is needed.

### Steering a rational ratio at sparse times

For any target integer \(n\ge2\), put \(m=\lceil\log_S n\rceil\). For large \(m\) put \(l=\lfloor(\log m)/(2\log S)\rfloor\), and choose
\(0=t_0<t_1<\cdots<t_z=m\) with gaps \(r_j=t_{j+1}-t_j\) equal to \(l\) apart from a possibly shorter last one. There exist integer digits \(c_j\) with
\[
       n=\sum_{j=0}^z c_j S^{m-t_j} T^{t_j},\qquad
       |c_j|\le 2S^l.                                            \tag{20}
\]
Indeed set \(n_0=n\). Choose \(c_j\) in the residue class
\(c_j S^{m-t_j}\equiv n_j\bmod T^{r_j}\) nearest the real number \(n_j/S^{m-t_j}\), and put \(n_{j+1}=(n_j-c_j S^{m-t_j})/T^{r_j}\). Then
\(
 |n_{j+1}|/S^{m-t_{j+1}}\le S^{r_j}/2.
\)
This proves the digit bound by induction, taking \(c_z=n_z\).

Introduce a free first coordinate \(a\) and zero second coordinate, with a separate root at zero. Begin with gap \(b_0=h c_0 a\) in color \(c\). Iterate the system \(m\) times. At step \(i\), take \(b_{i-1}\) as the input, and write \(y_i\) for the output. Take \(b_i=y_i+h u_i a\), where \(u_i=c_j\) if \(i=t_j\) with \(j\ge1\), and zero otherwise. End by requiring \(b_m=0\). Over \(\mathbb Q\) the identity
\[
                 T^m b_m=h n a
\]
shows full rank. The auxiliary operations can be performed by unit pivots as for (13). In detail, use a table of the first coordinates \(h u a\) for \(|u|\le 2S^l\), of cost \(O_{S,h}(S^l)\). At any adjustment the two coordinates of the positive gap endpoint can be combined to form its \(\ell\) value. Add the selected first coordinate, and realize the result as an \(\ell\) value at a new point by putting the other coordinate zero. This costs \(O(1)\) points and leaves the negative endpoint unchanged. For a zero digit no adjustment is needed. All constants in this construction may depend on the initial system. The total number of points is
\[
                k m+O(m/\log m).                                 \tag{21}
\]

For a prime power target \(n\), the system has a solution modulo \(n\) with \(a=1\), even if \(n\) and the original index have common factors. Here are the details, which matter when \(p\) is held fixed in (19). Use scaled variables \(\widetilde b_i,\widetilde y_i\) and prescribe \(b_i=h\widetilde b_i,\ y_i=h\widetilde y_i\). We require
\[
 \widetilde b_0=c_0,\quad
 T\widetilde y_i=S\widetilde b_{i-1},\quad
 \widetilde b_i=\widetilde y_i+u_i,\quad
 \widetilde b_m=0.
\]
If \(T\) is a unit modulo \(n\), solve forwards starting at \(c_0\). The final zero holds by (20). Otherwise \(S\) is a unit, so solve backwards from zero. The initial value is \(c_0\) since
\(
 T^m\widetilde b_m
    = S^m(\widetilde b_0-c_0)+n.
\)
For each step the pair \((\widetilde b_{i-1},\widetilde y_i)\) is \((T u,S u)\) for some \(u\), since at least one of \(S,T\) is a unit. Thus each step extends using the integral assignment. This proves the assertion without dividing by \(h\). The same construction would work for a general modulus by the Chinese remainder theorem. Since \(a=1\) the solution has exact order \(n\).

### Deducing the limits

For every fixed \(D\), formulas (20)–(21) yield
\[
          \liminf_{n\to\infty}\frac{\log n}{k(n)}
                   \ge \frac{\log S}{k(D)}
                   \ge \frac{\log D}{k(D)}
\]
over all allowed prime powers. Taking the supremum over \(D\) proves the rank limit by definition of \(\Gamma\). The bounds in (14) or the direct index and recurrence estimates give the stated interval for \(\Gamma\). For every fixed \(1<\gamma<\Gamma\) the period criterion eventually includes all allowed prime powers up to \(\gamma^j\), while it excludes all above \(\Gamma^{j+1}\). The elementary least-common-multiple lower bound used above, and the product upper bound, prove the period limit. This proof applies even to exceptional small underlying primes and uses no information about how often the determinant of a comparison basis is itself a prime power.


## Other denominator problems with the same constant

The limit in (19) also controls the maximal exponent of an attack basis, including its factors at two and three, and two natural statistics for the ordinary square board. This gives a connection with the vertex denominators studied by [Chaiken, Hanusa and Zaslavsky](https://arxiv.org/abs/1807.04741) and [Bill Parker](https://mind37.com/papers/queens-vertex-denominators). I make no claim about equality of the ordinary counting period and the vertex denominator.

For \(q\) labelled points let \(E_q\) be the maximum exponent of a comparison lattice of full rank \(2q-2\) after translation, **with no prime restrictions**. Write \(R_q\) and \(L_q\) for the maximum and least common multiple, respectively, of the denominators of ordinary queens inside-out vertices. Here a vertex is a point of \([0,1]^{2q}\) uniquely specified by attack equalities and boundary equalities setting coordinates to zero or one. Its denominator is the least positive integer clearing all its coordinates. This definition permits coincident points as required for the intersections of the arrangement. Then
\[
         \lim_{q\to\infty} E_q^{1/q}
       = \lim_{q\to\infty} R_q^{1/q}
       = \lim_{q\to\infty}(\log L_q)^{1/q}
       =\Gamma.                                                 \tag{22}
\]

### A sparse primitive linear combination

Use the following elementary observation. For any integer \(D\ge2\) and integer vector \(z\) with \(\gcd(D,z_1,\ldots,z_b)=1\), there is a linear form \(a\cdot z\) coprime to \(D\) with
\[
       \sum_{j:a_j\ne0}(1+\log(1+|a_j|))=O(\omega(D)),
\]
where \(\omega(D)\) counts distinct prime factors. For each prime take one usable index, keeping at most \(\omega(D)\) coordinates in all. As in (10), assign each prime to the last retained usable coordinate, and choose the coefficients in order to avoid the one forbidden residue per assigned prime. If a coordinate has \(b'\) assigned primes then an interval of length \(4^{b'+2}\) suffices. The bound follows by summing. The argument works unchanged for one integer linear form *per prime*, requiring only that each corresponding coefficient vector is nonzero at that prime. This observation, together with the arithmetic operations in (13), realizes such a linear combination with \(O(\omega(D))\) new points.

Take an attack basis matrix \(C\) at \(q\) points with one root at zero and exponent \(D\). Thus \(D C^{-1}\) is integral and at each prime dividing \(D\) some row is nonzero modulo that prime. Choose a sparse integral right-hand side \(b\) as above so that
\[
            z=D C^{-1} b,\qquad \gcd(D,z_1,\ldots,z_{2q-2})=1.
\]
Introduce a free first coordinate \(t\) with second coordinate zero and solve \(C x=b t\) instead of \(C x=0\). Each changed comparison is implemented by calculating the form at one endpoint plus \(b_i t\), making this a form value on an auxiliary point, and equating that value to the form at the other endpoint. As a system modulo translations this has one-dimensional rational solution space, and the auxiliary costs are \(O(\omega(D))\). It has an integral assignment \(t=D,\ x=z\). Choose a second sparse linear form in \(x\) with value coprime to \(D\) there, and realize it as another first coordinate. The two first coordinates measured from the root thus provide a ratio whose reduced larger term \(S\) is at least \(D\). Reversing an ordered pair handles a negative value.

This is exactly a system to which (20)–(21) apply, with \(k\) replaced by the number of points besides the root. Thus \(\Gamma\ge D^{1/(q+O(\omega(D)))}\). Since the row norms of the reduced comparison matrix are at most two, \(\log D=O(q)\). The factorial estimate gives \(\omega(D)=O(q/\log q)\) for large \(q\). Taking a maximum proves \(\limsup E_q^{1/q}\le\Gamma\), since a basis suffices to maximize the exponent.

For the ordinary board, select independent equations specifying a vertex and choose one boundary condition per axis, necessary to remove translations. Difference all other boundary conditions against the one on their own axis. Their linear parts become comparison rows. Together with the original attack rows and after removing translations, these give a full comparison basis. Modulo the denominator \(D\) of the vertex, the assignment obtained by scaling by \(D\) satisfies this basis and has order \(D\) even after quotienting by translation. Indeed there is a zero residue in each axis from the chosen boundary conditions, and the joint gcd with \(D\) is one. Hence \(D\) divides the exponent of the basis. This proves \(R_q\le E_q\), and the same upper limit bound for \((\log L_q)^{1/q}\) follows from \(L_q\mid{\rm lcm}(1,\ldots,E_q)\).

### Ordinary vertices from a directed chain

Fix a scalar-ratio system from the proof of (19), with fixed \(k,S,T,h\). Use the construction (20)–(21) for target \(n\) but omit the last equation \(b_m=0\), giving one rational parameter after translation. Set \(a=1\) and the initial root at zero. Then \(b_m=h n/T^m>0\). Every coordinate is \(O(\sqrt m\, b_m)\) in absolute value, with constants depending only on the fixed system. Indeed \(|u_i|,|c_0|\le 2\sqrt m\), so solving forwards gives \(|b_i|\ll\sqrt m (S/T)^i\) by a geometric sum. In each copy the displacements from its input anchor are bounded by a fixed constant times \(|b_{i-1}|\). Each adjustment can also be made with displacement \(O(\sqrt m)\) in the positive endpoint by changing just one coordinate. The auxiliary points for these operations have coordinates bounded by a constant times the largest coordinate used in them, plus \(O(\sqrt m)\). Even accumulating displacements over all earlier steps now gives \(O(\sqrt m(S/T)^m)=O(\sqrt m\,b_m)\), as \(n>S^{m-1}\).

Realize \(b_m\) itself as a first coordinate. Using \(O(\log m)\) more points, create the extremal first coordinates \(\pm A b_m\), where \(A\) is a power of two between \(m\) and \(2m\). Do the doubling by copying \(x\) to a point \((x,x)\) and then copying its sum to \((2x,0)\). Negation uses \((0,x)\) and copying the difference. These operations stay within \([-A b_m,A b_m]^2\) for sufficiently large \(m\), and all earlier points are there as well. Translate and scale so the two first-coordinate extremes become zero and one and the smallest second coordinate is zero. The result is a vertex. Its attacks leave just the two translations and the scale, and the three boundary conditions determine them uniquely. The difference of the normalized first coordinates for \(a\) and the root is
\[
                       \frac{T^m}{2 A h n}.
\]
Thus the vertex denominator is divisible by \(n\) whenever \((n,T)=1\).

For every fixed \(\gamma<S^{1/k}\), \(\gamma>1\), these vertices are realizable with \(q\) points for all sufficiently large \(q\) and all large \(n\le\gamma^q\) coprime to \(T\), by (21). Extra coincident copies of the root fill any unused places. The largest such integer is at least \(\lfloor\gamma^q\rfloor-T\). For their least common multiple one may remove from the elementary lower bound only the finitely many small integers and all prime powers supported on the fixed primes dividing \(T\), at a polynomial cost in \(\gamma^q\). Taking \(\gamma\) up to \(S^{1/k}\) and the supremum over the starting systems proves the lower bounds in (22).

One can also extend \(k(D)\) by its comparison definition to **all** integers \(D\ge2\). Because the elementary cyclic construction works for every \(D\), the unrestricted value is finite. The upper bound for \(E_q\) and the Chinese remainder theorem in (20)–(21) then give the same rank limit
\(
       \log D/k(D)\longrightarrow\log\Gamma
\)
without a prime-power restriction. This last extension is a statement about comparison systems only. A divisor with several distinct prime factors can enter the polynomial expansion by products of smaller divisors.

### Divisibility of individual ordinary vertex denominators

Let \(v(n)\) be the least \(q\) giving an ordinary vertex of denominator divisible by \(n\). In fact
\[
                     v(n)\sim\log_\Gamma n
\]
for **all** integers \(n\to\infty\). The lower bound follows from \(R_q\). For the upper bound choose the original ratio \(S/T\) so that \((\log S)/k\) is arbitrarily close to \(\log\Gamma\) and \(k\) arbitrarily large. This is possible by (19). There is also a ratio \((S+T)/S\) on \(k+O(1)\) points besides the root. Use the old output as input, and realize the sum of the two old gaps as the new output in the same color, using a bounded number of additions and copies as in (13). The number of extra points is absolute and the solution space remains one-dimensional after translation. This second ratio is greater than one and its numerator rate \(\log(S+T)/(k+O(1))\) is again arbitrarily close to \(\log\Gamma\) from below, or larger.

Factor \(n=n_0 n_1\) where \(n_1\) is the full part of \(n\) supported on the primes dividing \(T\). Use the first ratio for \(n_0\) and the second for \(n_1\), so each target is coprime to the denominator of its ratio. The ordinary vertex construction applies to both. Bounded targets cost a bounded number of points, by first realizing a large enough power of any such target greater than one, and omitting a target of one. The disjoint union of the two sets of labelled points in the same unit square is a vertex, since their separate specifying equations remain of full rank. Its denominator is the least common multiple of their denominators, hence a multiple of \(n\). The logarithms of the two target sizes sum to \(\log n\), and all constants in the two constructions can be held fixed while \(n\to\infty\). Taking the two rates to \(\log\Gamma\) proves the assertion.


## Further first appearances at density one

Here are consequences of the survival criterion requiring only small computations with incidence determinants.

* The complete set with \(k(d)=9\) is \(41,43,47,49,53\). They all have \(B_d(1)>0\). Thus the specialization preserves the joint period through degree **eight**. With the preceding review's result through degree seven, the degree-eight joint period is
\[
             6183948445675\cdot 41\cdot43\cdot47\cdot7\cdot53
                =190103424450275260925 .
\]
* Each of \(59,61,67,71,73,79,83,109\) has \(k(d)=10\), and the survival criterion proves strict positivity for \(67,71,73,79,83,109\). The [ten-edge test](#ten-minority-rows-and-the-next-degree) below adds 89 and proves completeness at \(k=10\). The two smaller examples \(59,61\) both have **unbalanced** minimal bases.

The exact basis certificates in [period_sign_witness.py](../experiments/period_sign_witness.py) use perturbations of the eleven-queen example from [Parker](https://mind37.com/papers/queens-vertex-denominators), except for \(59,61\) where the systems come directly from a pair of graphs below. The certificates check squared systems of comparisons at a zero root using fraction-free integer elimination. Each determinant has absolute value \(d\), and for \(49\) a cofactor nonzero modulo seven certifies the exponent.

The lower bounds on minimal ranks use [period_sign_pairs.cpp](../experiments/period_sign_pairs.cpp). The same bounds certify balance. Let \(b\) be the number of minority rows. For \(b\le7\) the paper suffices. We have the following two short enumerations of possible absolute determinants in the two-graph calculation after interchanging classes if necessary.
\[
 \begin{array}{c|c|l}
 b&\text{cutoff}&\text{absolute determinants at least the cutoff}\\ \hline
 8&41&45\\
 9&59&59,\ 60,\ 61,\ 63,\ 64,\ 65,\ 66,\ 69,\ 75
 \end{array}
\]
For \(b=9\), realizing \(59,61\) needs at least **eleven** points. All the bounds hold regardless of whether the comparisons come from a decorated basis as used in the sign argument.

Here are details of the verification. For the two connected graphs, the smaller rank is at most four. Ranks zero through three cannot meet the corresponding cutoff by the elementary Laplacian estimate \((2b/r)^r/(r+1)\) at positive rank \(r\). Thus both ranks are four at \(b=8\), and they are four and five at \(b=9\). Loops are impossible by the same estimate with \(b-1\) edges. Generate every multiset of \(b\) pairs on the specified vertex set in lexicographic order, keeping vertices in order of nondecreasing degrees. When earlier vertices are already finished, prune a violation of that order. Keep one representative up to permutations preserving degrees. The tree counts are cofactors of the Laplacians. There is just one graph at the first cutoff, with 45 trees. At the second cutoff the rank-four and rank-five lists have 10 and 11 graphs respectively.

For every pair of graphs \(G,H\), precompute the signed incidence minors \(a_I,b_J\), indexed by row subsets. Test every bijection \(\pi\) from the edges of \(G\) to those of \(H\). For a valid determinant summand we must have \(a_I\ne0\) and \(b_{\pi(I^c)}\ne0\). With the first \(t\) edges paired, the distribution of their membership bits in \(G\) trees and the distribution of the matched bits in complements of \(H\) trees provide a pruning bound. Sum the minimum of the counts at each bit string to upper bound the number of possible summands for any extension. Prune only below the required cutoff.

For any remaining pairing, set \(w_I=a_I b_{\pi(I^c)}\) times the sign of the row reordering listing \(I\) in increasing order, followed by \(I^c\) in order of increasing \(\pi\) values. For an arbitrary subset \(Z\) of rows in which to reverse the relative orientations, the signed determinant becomes
\(
    \sum_I(-1)^{|I\cap Z|}w_I .
\)
Evaluate these sums by the binary Walsh transform. Even the crude bound \(2^9\) controls their arithmetic. In the fraction-free computations the matrices have dimension at most five, with entries bounded by nine, so the crude permutation bound \(5!\,9^5\) on minors suffices for all signed 64-bit intermediate products.

Finally any actual point has a pair of labels, one in each contracted axis graph. Each matched pair of graph edges requires two points with the corresponding endpoint labels. There are exactly two ways to pair the endpoints. At \(59,61\) exhaust all \(2^9\) choices per successful pairing. The union of the required pairs of labels always has at least eleven elements. Conversely eleven suffice for both, as verified by the exact bases. This check gives a lower bound without any restriction on how often points or axis classes may repeat.

At \(k=9\) the first line excludes every unbalanced basis carrying an allowed prime power \(d\ge41\), and excludes their appearance at smaller ranks. Also \(V_9=40\), \(W_9=32\) using \(T(2),\ldots,T(6)=2,3,5,8,16\) from the preceding review. The sign proposition applies. At \(k=10\) both lines exclude unbalanced bases for the indicated primes at least 67, and all smaller ranks. Here \(W_{10}=64\) and the prime case does not need the \(V_{10}\) test. Together with the eleven-point constraint for \(59,61\), this proves the claims.

## Checks and sources

Run the following from the repository root with assertions enabled.

~~~sh
python3 experiments/period_sign_witness.py
g++ -std=c++17 -O2 -Wall -Wextra experiments/period_sign_pairs.cpp -o /tmp/tq-period-sign-pairs
/tmp/tq-period-sign-pairs
python3 experiments/period_sign_transfer.py
~~~

The last program checks explicit control choices in the two-point recurrence on small examples with \(2\le L\le5\), including targets much larger than machine integers. It verifies the generated comparison lists by unit elimination and exact determinants, independently of the initial control choices. The witness program also checks the rational transfer (19)–(21) after the extra arithmetic pivots are eliminated. Dropping one comparison in the determinant-109 example gives a ratio \(109/55\). Five moduli test both forward and backward propagation, the Chinese remainder step, and common factors that are nonunits in the target ring.

For context on the spanning-tree estimates see [McKay's 1983 paper on regular graphs](https://users.cecs.anu.edu.au/~bdm/papers/SpanningTrees1983.pdf) and [Filip Majchrzak's preprint](https://aixiv.online/abs/2611.02967) on irregular multigraphs, also linked by [DOI](https://doi.org/10.5281/zenodo.24523144). The regular base \(\rho\) and the nonbacktracking determinant approach are related to this earlier work. The proofs here use the specific determinant identity developed in [the project's index section](../paper/index.tex). No estimate on \(\tau\) better than the one proved there is taken as an external input.


## Survival at the unbalanced minima 59 and 61

The two smaller primes at \(k=10\) can also be handled. The finite part of this argument requires only the unbalanced comparison bases and two rounds of inverse contractions. The contribution of the other bases is controlled by the same sign inequalities as before.

**Proposition.** For \(d=59,61\), the first coefficient is strictly positive at \(t=1\), indeed \(B_d(t)/t^{11}>0\) for \(0<t\le1\).

### The possible three-component exception

We first tighten the \(W_{10}\) test in the balanced calculation for these primes. If there are at least three components, with \(d\ge59\) dividing the determinant, the only possibility in the product bound is \(2+2+6\) diagonal rows. Indeed all other partitions into parts at least two give at most 50. The two two-edge graphs must each have two trees, hence be parallel pairs. The graph with six edges must have at least 15 trees, so it is \(K_4\). Ranks one and two are excluded by the Laplacian bound. At rank four the trivial upper bound \(\binom64=15\) cannot be met since deleting two edges can isolate a vertex of degree at most two. Higher ranks are immediate. At rank three a graph other than \(K_4\) has at most 13 trees. Use the four-cycle and diagonal bound \(4a^2(6-3a)\), with \(4a+b=6\), from the paper. The only integer \(b\) giving a bound at least 14 is \(b=1\). Then the cycle multiplicities summing to five give at most seven trees without the diagonal by equalizing them, and at most six with the diagonal by the product bound. Loops can be discarded.

Consequently one of the two contracted graphs \(G\) has tree subsets precisely the unions of a \(K_4\) tree with one edge from each of two disjoint parallel pairs. This follows from the gluing at single vertices in the \(W_k\) argument. The other graph \(H\) has rank five. The number of complementary tree pairs is at most 64. An absolute determinant divisible by 59 or 61 would require an **odd** number of such pairs at least 59.

Here is a parity argument excluding this possibility. Denote the two pairs in \(H\) by \(\{e_0,e_1\},\{f_0,f_1\}\), and its remaining six-edge graph on the same vertices by \(R\). For each \(i,j\), count the successful complementary trees using \(e_i,f_j\) in \(H\). This is the overlap of the prescribed complement triples of \(K_4\) with the trees of \(R\) after identifying endpoints of \(e_i,f_j\). A choice forming a cycle would count zero, impossible since each count must be at least eleven. Each count is at most 16. If the quotient of \(R\) is not \(K_4\) it is at most 13 by the preceding bounds. If it is \(K_4\) the count cannot be 15, as both families of 16 triples contain each edge eight times and thus cannot differ by just one replacement. Call a count of 16 perfect. There is at least one perfect count, since the total deficit is at most five.

Suppose a perfect choice is changed in just one pair and the new quotient is still \(K_4\). Then the new choice is perfect too. To see this contract the common chosen edge first, leaving \(R\) on five vertices. If all five are nonisolated, the remaining contraction to give \(K_4\) must join the unique vertices of degrees one and two, with the others of degree three. If one vertex is isolated, \(R\) on the other four vertices is already \(K_4\) and every successful contraction has the same labelled trees. These exhaust the possibilities. Thus any nonperfect neighbor of a perfect choice has deficit at least three. Among the four counts at least three must now be perfect. Indeed if there were just one or two, at least two nonperfect choices would be neighbors of some perfect choice.

Label the perfect choices \(00,01,10\). If the two \(f\)'s or two \(e\)'s are parallel the sum is even. Otherwise after contracting \(e_0\) the six marked edges of \(R\) form \(K_4\) and an isolated vertex, by the preceding argument on \(00,01\). Thus before contraction, \(R\) is either \(K_4\) with two isolates or a \(K_4\) with one vertex split into \(u,v\) of degrees one and two, and one isolated vertex \(z\). In the former case any successful pair simply connects the isolates to the core and leaves the same labelled trees. In the latter case \(e_0\) joins \(u,v\), and both \(f\)'s attach \(z\) to the other five vertices. Since \(10\) is perfect, after contracting \(f_0\) the edge \(e_1\) must again join \(u,v\). It cannot be parallel to \(e_0\) before contraction. Hence \(f_0\) joins \(z\) to one of \(u,v\), and \(e_1\) joins it to the other.

Write the other three core vertices as \(A,B,C\), with \(u\) joined to \(A\) only and \(v\) to \(B,C\). In choice \(11\) the pair identifies one of \(u,v\) with one of \(A,B,C\), since \(f_1\) is distinct from \(f_0\) and cannot form a cycle with \(e_1\). Identifying neighbors produces a loop and at most eight trees. Identifying \(v\) with \(A\) leaves a leaf \(u\) and a triangle with multiplicities \(2,2,1\), again only eight trees. The only remaining possibility identifies \(u\) with \(B\) or \(C\). Relative to the perfect quotient \(00\), this replaces one edge \(VA\) of \(K_4\) by \(BA\) or \(CA\), where \(V\) denotes the previously merged \(u,v\). The overlap is twelve. Eight trees omit \(VA\), and of those using it precisely four still give trees, as is seen by deleting \(VA\) and requiring the new endpoint \(B\) or \(C\) on the \(V\) side. This makes the total even. The contradiction excludes three or more components.

There is a short independent check in [period_sign_triples.cpp](../experiments/period_sign_triples.cpp). Start at one perfect choice. The labelled \(K_4\) can be taken with edges opposite to the corresponding \(G\) edges, since complementation and the opposite-edge map interchange the tree families with themselves. Any two labellings with the same trees agree up to vertex names, by considering the four triangles. The two edges of the perfect choice in \(H\) are either disjoint or a path. Lift the six \(K_4\) edges through this contraction in every way, and try every pair of other nonloop edges. Loops would give an unsuccessful choice. Among 20,475 candidates there are no odd overlaps at least 59.

### Exceptional bases and extra comparisons

Say that a comparison basis is exceptional if some sequence of contractions along movable comparisons leads to an unbalanced basis on eleven points. At eleven points this simply means unbalanced. A pattern is exceptional if it contains such a basis. If it contains none, the balance lemma applies locally. Indeed the proof used only the balance of the eleven-point systems obtained from all choices of basis of the pattern and all contractions in those bases. Thus each nonexceptional pattern has independent block equations, a direct sum of color motions, and balanced counts after removing the motion dimensions of the two classes.

Here is the exact calculation of the exceptional possibilities. Use the two-graph program above for unbalanced bases on eleven points. By the determinant exclusions the minority count is nine. Fix diagonals as the minority, with five first-coordinate and six second-coordinate classes after contracting the axis forests. This costs a factor at most four in the number of orbits under row permutations, by the class and axis symmetries. The corner check proved that at least eleven pairs of axis labels are used. So all eleven points are determined, with the axis blocks given by the labels. The diagonal blocks are generated by the nine comparisons. For each common edge the relative sign in the determinant, multiplied by the sign of the endpoint matching, determines whether the color is \(S\) or \(D\). All these choices are output by the program with the flag `--emit`.

In [period_sign_unbalanced.py](../experiments/period_sign_unbalanced.py) group the resulting block patterns by row permutations, using the canonical form from the preceding review, keeping the color names. For each such independent pattern, apply all inverse contractions as in that review. After adding a new copy in a chosen common color, distribute each of the other three old block tails between the two copies in all ways, requiring each copy to see three colors. No two copies could have previously agreed in two colors. Conversely identifying the copies recovers the old independent block equations, so the new block equations are independent, with rank increased by one. Test for a rank drop modulo the prime. Apply the same operation once more to every success. This covers every basis with an unbalanced descendant, by reversing its sequence of contractions.

For each success also count extra comparisons between distinct blocks that are in the modular row span. This test bounds the possible additional comparisons in a pattern containing the basis at the same rank and carrying the prime. Indeed the index of the basis has just one factor \(p\), by contraction and the index bound \(\rho^9<p^2\). A redundant rational comparison preserving the factor \(p\) must therefore already lie in the row lattice localized at \(p\), hence in the row span modulo \(p\). At eleven points this condition is sufficient too, since the basis then has full rank and its modular kernel after rooting is one-dimensional.

| \(p\) | Eleven points, no extra | Eleven points, one extra | Twelve points | Thirteen points |
|---:|---:|---:|---:|---:|
| 59 | 44 | 24 | 4 | 0 |
| 61 | 48 | 12 | 4 | 0 |

All listed patterns have trivial row automorphism groups. Those at eleven points have weight at least two, where weight means \(\prod_B(|B|-1)!\). The four at twelve points in each case have weight two and no extra comparisons. In particular there are no dependent patterns contributing at twelve points or above. Otherwise exchanging a basis comparison in the other class by the balance lemma would witness exceptionality, and the computation excludes the extra comparison. There are no exceptional patterns on thirteen or more points.

### A local sign estimate in the presence of dependencies

At eleven points let \(I\) be the sum of weights of independent block patterns carrying the prime, divided by \(11!\) on labelled rows. Separate it according to the modular closure, which consists of all comparisons killed by the corresponding character. All patterns in a common closure carry \(p-1\) characters, since the only nonzero characters are multiples of one another at this prime. Write \(I_0\) for the portion where there is no extra comparison. The table implies \(I_0\ge176\) for each prime. Indeed at least 44 distinct orbits have weights at least two, and exchanging the axes gives as many other orbits since their class sizes five and six are unequal.

Any dependent closure contains an exceptional basis by the balance lemma. By the table it therefore has just one extra block equation. Its weight \(w_*\) occurs with a minus sign, and the independent patterns in it have total weight \(W\ge3w_*\). Here are details of the latter inequality. Regard all the formal color block equations as the direct sum of the spaces of coefficient vectors of sum zero on each block. The one rational dependence has components \(\xi_B\) in those spaces, supported on at least three colors since any two forms are independent. Whenever \(\xi_B\ne0\), splitting its block into \(A,B\setminus A\) with \(\sum_{i\in A}\xi_B(i)\ne0\) removes the dependence. All such refinements have the same modular closure because their rational rank remains full and the prime assignment still satisfies them. The ratio of their total weights to \(w_*\) for this one block is at least one. To see this remove all entries zero in \(\xi_B\) first. Reintroducing a zero leaves the ratio unchanged, as in each valid unordered split the factors for enlarging the two parts are their two sizes, adding to the old block size. With just \(s\) nonzero entries, for \(s=2\) there is one valid split of ratio one, and for \(s\ge3\) the singleton splits alone give ratio \(s/(s-1)\). Summing over at least three blocks proves the inequality.

No closure of larger formal dimension is possible, and any proper full-rank refinement of one of the dependent closures is independent. Thus the normalized stationary coefficient satisfies
\[
                 D_0/(p-1)\ \ge\ I_0+\tfrac23(I-I_0).
\]
As before \(D_f=B_{11+f}\). The exceptional portion of \(D_1/(p-1)\) is at most \(4\cdot4\cdot2=32\). The nonexceptional portion is at most \(4I/6\) by the directed contraction count. To check the latter in this setting, a nonexceptional one-motion pattern has a unique moving color. It has at least six crossing adjacencies by the prime case of the two-side argument, and yields independent balanced stationary patterns. Conversely a decorated independent balanced stationary pattern has at most one such inverse in each color. Indeed all its canonical splits in that color preserve the rank and group, and add just motions in that color. The balanced count after contracting them back allows the three-component exclusion proved above. Hence at most one split is possible. This uses only the block equations of the stationary pattern, even if its closure has an additional comparison.

All levels \(f\ge2\) are nonexceptional. Pairing \(D_2\) with \(D_3\) gives a nonnegative contribution since \(18D_3\le2D_2\). \(D_4\) is nonnegative and larger levels vanish. For these contraction estimates the same local argument works. The canonical splits in any one color add just motions in that color, and retain balanced counts after removing the pure motion dimensions. To justify this even for a new split, each old pure motion lifts by copying the point at the split, the two split pieces in nonmoving colors follow the same constraints, and the dimension increases by exactly one. Contractions on a pure motion likewise restrict the other motion spaces bijectively. Thus the two-side and three-component tests apply throughout. It follows that
\[
       B_d(t)/((p-1)t^{11})
         \ge \tfrac13 I_0-32 \ge 176/3-32>0
           \qquad(0<t\le1).
\]
This proves the proposition.

To reproduce the exceptional checks, use the two-graph executable compiled above.

~~~sh
/tmp/tq-period-sign-pairs --emit > /tmp/tq-period-sign-rows
python3 experiments/period_sign_unbalanced.py /tmp/tq-period-sign-rows
g++ -std=c++17 -O2 -Wall -Wextra experiments/period_sign_triples.cpp -o /tmp/tq-period-sign-triples
/tmp/tq-period-sign-triples
~~~


**Corollary.** All first appearances with \(k(d)\le10\) survive at density one. Indeed every as yet unlisted prime power at \(k=10\) exceeds 83 by the lists above. The two-graph exclusion gives balance, and \(V_{10}\le80,\ W_{10}\le64\). Thus the joint periods of the polynomial and full-board coefficients agree through degree nine.


## Ten minority rows and the next degree

The same calculations can be extended by one order with a second finite program. In particular all first appearances with \(k(d)\le11\) survive at density one. The argument also gives the precise list
\[
     \{d:k(d)=10\}=\{59,61,67,71,73,79,83,89,109\}.
\]
Hence the joint period of the full-board coefficients through degree nine is
\[
       15112958389093046031671966824863658775 .
\]

### Larger pairs of incidence matrices

In [period_sign_ten.cpp](../experiments/period_sign_ten.cpp) take ten minority rows and test all allowed prime powers at least 89. Either rank at most three gives an upper bound below 89 by the Laplacian estimate. With a loop there are at most nine useful edges. At ranks four or five the preceding enumeration gives at most 81 trees, and at rank six the binomial bound is 84. So again use loopless graphs. For five, six and seven vertices respectively there are 22, 74 and 20 isomorphism classes reaching the cutoff. Their largest tree counts are 125, 135 and 117. Thus a prime power of interest divides the determinant precisely when it equals its absolute value.

The code uses the same two-graph calculation as before, with these additional steps.

* To test all unordered pairs of suitable graphs, prefer the graph with more edge symmetries as the second one. Its vertex permutations preserving adjacency, together with permutations of parallel edges, act on its edge indices. When pairing the next edge, require its image to be the smallest in its orbit under the subgroup fixing already chosen images pointwise. This meets every orbit of pairings by successive minimization. The arbitrary row signs in the Walsh test and the two possible endpoint matchings per edge are retained. A graph symmetry affecting orientations is therefore harmless. Swapping the roles of the two graphs is the interchange of axes, so the list covers every basis up to this interchange and relabelling.
* The tree-profile bound uses an order of first-graph edges chosen greedily for unevenness of restricted tree counts. No pruning depends on optimality of this order. At each step the count for a membership bit string is the number of first-graph trees realizing that string. The number of partners is the corresponding count for complements of second-graph trees on the currently matched edges. Summing the positive parts of the first counts minus their partner counts gives a lower bound on the number of first-graph trees lost. Prune only when this leaves fewer than the required cutoff. The counts fit in unsigned bytes by the directly computed maxima.
* The target determinants are odd, so an even number of complementary tree pairs can be skipped. Test all relative sign choices in the remaining cases. For every successful pair and sign, minimize the number of required axis label pairs exactly as before. Here the code for a point of axis labels \(i,j\) is \(8i+j\). For the unbalanced calculation, output all realizing the prescribed number of points. The row orientations and matching choices give the diagonal colors as in the first program.
* All determinant arithmetic is integral. In particular the intermediate minors in the tree computations are bounded by the numbers of subsets of at most eleven edges, by Cauchy–Binet and total unimodularity of the incidence matrices. The latter follows by expanding in a column with at most one nonzero entry, or observing the zero row sums when every row has two entries in a square submatrix.

The 3,215 graph pairs give the following complete minima over their endpoint matching problems. A dash means no signed determinant reached that absolute value.

| Absolute determinant | 89 | 97 | 101 | 103 | 107 | 109 | 113 | 121 | 125 | 127 | 131 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Fewest label pairs | 11 | 12 | 12 | 12 | 13 | 11 | – | 13 | – | – | – |

This proves the exclusions needed for the exact list at \(k=10\). In addition to the earlier witnesses, [the certificate file](../experiments/period_sign_witness.py) now includes \(89\) on eleven points and
\[
       97,101,103,107,113,121,125,127,131,137,139,149,151
\]
on twelve. The latter have \(k(d)=11\) by the exclusions. The checks of proper cofactors include \(121,125\), ensuring cyclicity in both cases.

### Survival at \(k=11\)

At this level \(W_{11}\le96\). Indeed \(T(7)\le24\) follows either from the four-vertex argument or by the small-graph bound below. For \(b=7\), the rank three bound is 24 as in the paper. At rank four a graph on five vertices has a vertex of degree at most two. A leaf reduces to six edges. At a degree-two vertex, trees using one of its edges contribute at most \(2T(5)=16\), and those using both contribute at most \(T(5)=8\) by contracting the two edges, with zero contribution for parallel edges. Higher ranks give at most 21 by the binomial bound. These estimates with \(T(2),\dots,T(6)\) prove the displayed bound for \(W_{11}\).

The only composite prime powers at this level which could meet \(V_{11}\le128\) are 121 and 125. At 121 the two-side obstruction needs both sides divisible by eleven, requiring ranks \(2a,2b\) with \(a,b\ge6\), since determinants with at most five minority rows have admissible part less than eleven. At 125 one of the two factors must be divisible by 25 and the other by five, requiring \(a\ge8,\ b\ge4\) after interchanging the factors. Both are impossible at \(a+b=11\). Thus the two-side test gives at least six directed choices in all cases here.

From the ten-row table the only possible unbalanced minima at \(k=11\) are \(97,101,103\). For these, the exceptional-pattern argument applies without need for the parity lemma. Here are the finite data, with symmetries handled as in the two-graph calculation. The table includes the earlier two primes for comparison. Count orbits under row permutations in the output, before taking any other color symmetries.

| \(p\) | Stationary, no extra | Stationary, one extra | Weight sum without extras | First lifts | Second lifts |
|---:|---:|---:|---:|---:|---:|
| 59 | 44 | 24 | 168 | 4 | 0 |
| 61 | 48 | 12 | 176 | 4 | 0 |
| 97 | 52 | 32 | 246 | 0 | 0 |
| 101 | 54 | 12 | 200 | 4 | 0 |
| 103 | 12 | 16 | 48 | 4 | 0 |

Again all representatives have trivial row automorphism groups, first lifts have weight two and no extra comparisons, and the factor at most four from missing color symmetries suffices. In fact in any of the five cases we can strengthen the inequality with \(I_0\) above. Let \(I_{\rm exc}\) be the portion of \(I_0\) with an unbalanced stationary basis. No contraction from a nonexceptional one-motion pattern produces such a basis, by definition. Thus the nonexceptional part of \(D_1/(p-1)\) is bounded by \(2(I-I_{\rm exc})/3\). With the same stationary inequality as before, this gives
\[
            B_d(t)/((p-1)t^{k+1})
                \ge I_{\rm exc}-32\ge 48-32>0
                 \qquad(0<t\le1).
\]
This finishes the sign proof at \(k=11\).

The program [period_sign_unbalanced.py](../experiments/period_sign_unbalanced.py) uses a stress test to expedite the inverse contractions. Each independent basis here has a unique row dependence up to scale modulo \(p\), since \(p^2\) exceeds the index bound. Express the dependence by signed coefficients \(z_{ic}\) on the points of each color block, summing to zero on each block. At each point \(i\) they satisfy \(\sum_c z_{ic}\ell_c=0\) for the color forms \(\ell_c\). These descriptions are equivalent since any tree basis in a block represents all sum-zero vectors uniquely, also modulo \(p\). In a split of one point into two agreeing in color \(c\), any dependence at the new size projects by adding the two sets of coefficients to one at the old size. The projection is injective. If all projected coefficients vanish, the other points have zero coefficients, which forces zero at the copies away from \(c\) by their block sums, then also in \(c\) by point equilibrium. Thus a dependence on the split must be the old one, up to scale, at the untouched points. At one copy its coefficients away from \(c\) must equal the negatives of the corresponding sums on its assigned block tails. Pair the equilibrium at that copy with a vector in the kernel of \(\ell_c\). This gives exactly the scalar test using \(\det(\ell_c,\ell_b)\) for each other color \(b\) in the code. Every failure can be discarded. Every success is checked by modular rank directly. Finally \(p^2\) exceeds the index bound also for all these lifts, by the contraction reduction, so counting characters and testing extra comparisons work as at \(59,61\).

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra experiments/period_sign_ten.cpp -o /tmp/tq-period-sign-ten
/tmp/tq-period-sign-ten --emit > /tmp/tq-period-sign-ten-rows
python3 experiments/period_sign_unbalanced.py /tmp/tq-period-sign-ten-rows
~~~


## Eleven minority rows and the degree-eleven signs

**Theorem.** All first appearances with \(k(d)\le12\) survive at density one. In particular the joint periods of the polynomial and full-board coefficients agree through degree eleven. The complete list at \(k=11\) is
\[
 \{97,101,103,107,113,121,125,127,131,137,139,149,151\}.
\]
Thus the joint period through degree ten is
\[
  72290017476545836059685617456801600433344823245422724562821125 .
\]
The proof below does not require the complete list at \(k=12\).

### Eleven-edge test

Use [the same program](../experiments/period_sign_ten.cpp) with `-DPERIOD_SIGN_ELEVEN` at cutoff 157. Either complementary rank at most three is excluded by the Laplacian bound. There are between five and eight vertices in each graph. A loop or a leaf is impossible. After discarding it the ten-edge bounds apply on five through seven vertices. Four vertices give the smaller Laplacian bound and eight give at most \(\binom{10}{7}=120\). Thus the program may fix each possible sorted degree sequence with entries at least two and total 22. For each, it fills each row of the upper triangle of adjacency multiplicities in order, at each step consuming one unit at each endpoint involved. It advances a row only after all its remaining degree has been assigned to vertices of larger index. The check that the remaining degree fits among the later endpoints and the final isomorphism reduction preserve all required classes.

For five through eight vertices respectively the graph lists have \(3,114,110,4\) members, with largest tree counts \(175,225,231,168\). In particular the determinant has absolute value at most 225 by the rank sum, and tree-profile counts still fit in unsigned bytes. The 12,552 graph pairs give minimum endpoint count **thirteen** at absolute determinants
\[
               157,163,167,169,173,179,181,191,199.
\]
No signed values \(193,197,211,223\) occur in absolute value. This exhausts the allowed prime powers between 157 and 225. None can occur at twelve points, proving completeness at \(k=11\). Each of the nine realized values has \(k=12\), as [the certificates](../experiments/period_sign_witness.py) verify including the cofactor test at 169. These are also the only possible unbalanced minima with \(k=12\), by the number of minority rows. The least common multiple at order ten multiplies the preceding answer by
\(
 97\cdot101\cdot103\cdot107\cdot113\cdot11\cdot5\cdot127\cdot131\cdot137\cdot139\cdot149\cdot151 .
\)

### Excluding three components

At \(k=12\), the only partitions of twelve among three or more sides, each of size at least two in diagonal rows, with product of tree counts at least 157 are \(2+4+6\) and \(2+2+8\). Here \(T(8)=45\) follows by the same five-vertex list as above, augmented by the six-vertex check at cutoff 40 in [period_sign_large_triples.cpp](../experiments/period_sign_large_triples.cpp). Ranks at most three use the Laplacian estimate, and ranks at least six use the binomial bound. More than three sides can also be checked directly by the smaller bounds. As before we only need the product bound for independent patterns with pure motions and balanced counts after removing their dimensions.

In the \(2+4+6\) case the factors must be \(2,5,16\), the last one from \(K_4\). The determinant must have absolute value at least 157 and be odd since it is a multiple of the target and at most 160. There are ten groups of sixteen trees of \(G\), by fixing the choices in the first two factors. With the choice of the four-edge factor fixed, consider the two groups for the different choices in the parallel pair. At least one has all sixteen complements successful in \(H\), since a single loss is impossible by the \(K_4\) parity argument above and the total loss is at most three. In \(H\), contract the two required edges of the four-edge factor and consider the remaining six \(K_4\)-labelled edges on five vertices. Contracting one member of the parallel-pair labels in \(H\) gives the perfect \(K_4\) choice. As proved in the parity argument, these six edges must form a \(K_4\) plus an isolate or a \(K_4\) with one vertex split. In the latter case a different identification gives at most twelve successes, by exactly the count there of replacing \(VA\) by \(BA\) or \(CA\), or at most eight for the other identifications. Hence both groups have all sixteen successes. This holds at every choice of the four-edge factor and would give an even determinant.

Here are details for the \(2+2+8\) case. The contracted graph \(G\) has two parallel-pair factors and an eight-edge core with at least 40 trees. The core has five vertices by the eight-edge bounds. The other graph \(H\) has seven vertices. In the notation of the earlier parity argument the four choices of \(e_i,f_j\) in \(H\) give a total of at least 157 successful complementary trees, so one has at least 40. Take this choice as \(e_0,f_0\). These edges form a forest and after contracting them the remaining eight edges form a graph on five vertices with at least 40 trees. All four special edges must be nonloops since a failed choice would leave at most \(3\cdot45\) complements.

The program [period_sign_large_triples.cpp](../experiments/period_sign_large_triples.cpp) checks this short list of possibilities as follows.

1. There are three five-vertex cores reaching 40 trees, with counts \(40,40,45\). Test each core of \(G\) against each possible contracted core of \(H\) over all \(8!\) edge bijections. Keep only choices with overlap at least 40. In the edge order of the latter core record the family \(\mathcal F\) of four-sets complementary to trees of the former, together with every possible vector of the corresponding signed minors. For a set \(T\in\mathcal F\) this sign includes the sign of the row permutation on the \(G\) tree rows under the bijection and the factor \((-1)^{\sum_{i\in T^c}i}\) in zero-based indices.
2. For each retained family undo the contraction of \(e_0,f_0\). These edges are disjoint or form a two-edge path, so split two different vertices into pairs or one vertex into three. The two parallel-pair factors of \(G\) are interchangeable. Hence it suffices to put the contracted vertices in increasing order, with the common vertex of a path distinguished. Distribute every incidence of the core on each split vertex among its preimages. These are 12,099 lifts in total.
3. For any two possible new edges \(a,b\) in the seven-vertex set let \(Q(a,b)\) count those \(T\in\mathcal F\) that are completed to a tree by \(a,b\). If the four edges of \(T\) are acyclic, their three components must be joined by two distinct component pairs. The sum of the two integer component labels distinguishes the three possible pairs. This gives all \(Q\) values. Now try every \(e_1,f_1\) among the 21 possible nonloop pairs each. Of the 5,335,659 tests, 592 have odd \(\sum_{i,j}Q(e_i,f_j)\ge157\).
4. For these cases complete the signed minor vectors by the corresponding \(H\) tree minors on \(T,e_i,f_j\), including an extra \((-1)^{i+j}\) for the two special pairs. This is the Laplace expansion up to a common sign. To see this, order the eight core rows first, followed by the two pairs in order. In \(G\) give the parallel copies equal orientations, and take a basis of potentials relative to the attachment vertex in each glued factor. This makes the core and pair minors a direct product. The alternating sign of the complementary rows on the two pairs is the stated one. Indexing signs by the \(H\) subset instead of the \(G\) subset affects just the overall sign for each Walsh character. Apply the binary Walsh transform to include all relative orientations.

The 4,736 sign checks give only \(159,165,171\) as odd absolute determinants at least 157. None is a multiple of an allowed prime power at least 157. This rules out the three-component case.

### The exceptional calculation and the prime square

At \(k=12\) repeat the output and inverse tests used at \(k=11\). The finite data are as follows. The axis labels have total class count thirteen. As before a factor of four accounts for the class and axis symmetries. Each displayed orbit has trivial row automorphism group.

| \(d\) | Stationary, no extra | Stationary, one extra | Weight sum without extras | First lifts | Second lifts |
|---:|---:|---:|---:|---:|---:|
| 157 | 338 | 128 | 1872 | 16 | 0 |
| 163 | 60 | 28 | 272 | 0 | 0 |
| 167 | 30 | 20 | 92 | 0 | 0 |
| 169 | 32 | 8 | 128 | 0 | 0 |
| 173 | 12 | 4 | 48 | 0 | 0 |
| 179 | 16 | 12 | 56 | 0 | 0 |
| 181 | 12 | 8 | 48 | 0 | 0 |
| 191 | 4 | 0 | 8 | 0 | 0 |
| 199 | 8 | 0 | 16 | 0 | 0 |

Only 157 has any first lifts, all of weight four and with no extra comparisons. For a prime \(d\) the earlier argument giving a lower bound \(I_{\rm exc}\) minus the normalized exceptional first-lift weight applies verbatim. For 157 the subtracted bound is \(4\cdot16\cdot4=256<1872\).

At \(169=13^2\) the index bound \(\rho^{11}<13^3\) guarantees a single cyclic 13-primary factor of order 169 for any basis carrying this prime power. The number of characters is now \(\varphi(169)\) in place of \(p-1\). In the program every initial basis has determinant of absolute value 169 and a single rank deficit modulo thirteen. In testing a split, use the stress test modulo thirteen first. Any successful stress lift modulo thirteen has a one-dimensional stress space by the injectivity proved above. Eliminate with unit pivots modulo 169 and reduce the remaining row against them. It must vanish modulo 169 to give the required exponent, which is exactly the Smith criterion here. At all targets the program counts extra comparisons by reducing the equality on the right kernel, using free columns of the unit elimination as independent variables. Vanishing of all the resulting coefficients is equivalent to membership in the modular row span. At 169 this is again necessary for a redundant comparison preserving the specified character. The character is faithful on the cyclic primary factor. The test also suffices at full rank after rooting, since the modular right kernel is then the one cyclic factor. Thus the closure calculation and the exclusion of dependent patterns in positive motion dimension apply unchanged.

For 169 one cannot drop \(V_{12}\) by the old product bound. The two-component cuts still give at least **four** choices, since one crossing label alone would yield a direct sum and contradict minimality. Here is a useful strengthening of the stationary argument. Let \(I_{\rm bal}\) denote the portion of the independent stationary weight with balanced counts. In any closure with one extra equation containing an unbalanced basis, the unbalanced independent refinements alone have total weight at least the weight of the closure. Indeed start with the unbalanced independent partition. The extra equation merges two blocks of one color. In the resulting single dependence, the component on that merged block is nonzero since splitting it recovered the independent equations. The weighted split estimate in the local sign proof gives ratio at least one for independent splits of this same block. Every such split returns exactly the same two class counts as the unbalanced witness. Consequently
\[
       D_0/\varphi(169)\ge I_{\rm bal}+I_{\rm exc}.
\]
On the other hand all first lifts from unbalanced bases are absent. Thus \(D_1/\varphi(169)\le 4 I_{\rm bal}/4=I_{\rm bal}\), and pairing the higher powers using the four-choice bound also gives a nonnegative total. This proves strict positivity at 169.

Finally any \(d\) at this level outside the nine unbalanced possibilities is balanced, exceeds 180, and either is prime or exceeds \(V_{12}\le256\). The survival criterion finishes all cases. This gives an order-by-order proof through degree eleven, leaving general \(k\) open.

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -DPERIOD_SIGN_ELEVEN experiments/period_sign_ten.cpp -o /tmp/tq-period-sign-eleven
/tmp/tq-period-sign-eleven --emit > /tmp/tq-period-sign-eleven-rows
python3 experiments/period_sign_unbalanced.py /tmp/tq-period-sign-eleven-rows
g++ -std=c++17 -O3 -Wall -Wextra experiments/period_sign_large_triples.cpp -o /tmp/tq-period-sign-large-triples
/tmp/tq-period-sign-large-triples
~~~


## Improvement of the uniform upper constant

This final refinement replaces \(\beta\) throughout the note, including (14), (19) and (22), by
\[
             \beta_*=\sqrt{27/8}\,\exp(-1/128)
                  =1.8228207467\ldots .
\]
In particular the bound on the admissible part of an index is \(\beta_*^i\) with no extra constant. We use three iterations of the fixed point and retain the cost of degrees below four. All scalar inequalities with decimal endpoints in this section are checked by rational bounds in [period_sign_constants.py](../experiments/period_sign_constants.py).

### Tangent bound on both sides

With \(F,c,H_0,\rho\) as in (16), a stronger inequality is
\[
 F(x,y)\le\log\rho+c(x+y-1/2)-
    \sum_{z\in\{x,y\}}^{\rm with\ multiplicity}
       \left[\frac43(1/4-z)_+^2+\frac45(z-1/4)_+^2\right].
\tag{23}
\]
If both variables are on the lower side this is (16). If both are on the upper side, the symmetric bound at their sum gives a quadratic loss of at least \(3(x+y-1/2)^2/2\) as in (4), which suffices.

In the mixed case let \(x\le1/4\le y\). Add the displayed quadratic penalties to \(F(x,y)-c(x+y-1/2)\) and maximize over \(x\) for each \(y\), calling the maximum \(\phi(y)\). At \(1/4<y<1\) there is a unique interior maximizer. The derivative in \(x\) decreases strictly since \(g''(x)\le-8/3\), starts positive and ends negative at the upper endpoint \(\min(1/4,1-y)\). At the maximizer one has
\[
  R=H_0(1-x)e^{(8/3)(1/4-x)},\qquad
  y=1-x(1+R),\qquad A=\frac1{1-x}+\frac83 .
\]
Here \(R'=-AR\) as a function of \(x\), and \(xA\le1\). Differentiation, using stationarity in \(x\), gives
\[
 \phi'(y)=\log\frac{R}{H_0 y(1+R)}+\frac85(y-1/4),\qquad
 \phi''(y)=\frac85-\frac1y+\frac{A}{(1+R)(1+R(1-xA))}.
\]
For \(y\le2/5\) the second derivative is negative. If \(x\ge1/5\), we have \(y\le 8/25\) by \(R(1/5)\ge12/5\), and the last term is at most \(4/3\). If \(x\le1/5\), then \(R\ge12/5\) and \(1-xA\ge1/5\), so the last term is at most \(4/((1+12/5)(1+12/25))<9/10\). Since \(\phi'(1/4)=0\), the function decreases up to \(2/5\). From \(2/5\) to \(5/8\), bound \(R\le H_0 e^{2/3}\) in the first derivative. The resulting upper bound is decreasing and is negative at \(2/5\) by
\(
 e^{2/3}(e^{6/25}-16/15)<2/5 .
\)
Beyond \(5/8\) the second derivative is positive. Thus it suffices to compare the endpoints of the full interval. At \(1/4\) the value is \(\log\rho\). At one the limiting pair is \(x=0,y=1\) and the value is \(-c/2+1/12+9/20<\log\rho\). This proves (23).

At a degree \(D>4\) this gives loss at least \((D-4)/60\) as before. For \(D<4\) use \((z-1/4)_+^2\ge (z-1/4)/6-1/144\) at each end. Since the ends sum to \(1-\lambda/h_v\), the resulting loss is at least
\[
        \frac{4-D}{60}-\frac2{15}\frac{\lambda}{h_v}.
\]
The extra term can be combined with the vertex terms before maximizing, since \((\log h-c+2/15)/h\le e^{2/15}/H_0\).

Put \(a=6/5\), use \(\lambda=aH_0/s\) in each graph and write \(b_G^+=\sum_u(D_G(u)-4)_+\) as before. Averaging the two estimates exactly as in (17), with \(\sum(4-D)_+=b_G^++b_H^++8\) summed over both graphs, gives
\[
\begin{split}
 \log|\det[N_G',N_H']|\le{}&
      d\log\rho+C(d)-\frac1{15}
      -\frac{b_G^++b_H^+}{60} -\frac{W_G+W_H}{2}-Q,\\
 C(d)={}&-1-\log a+a e^{2/15}
        -\frac d2\log\left(1+\frac{aH_0}{2(d+2)}\right).
\end{split}                                                     \tag{24}
\]

### Iterating the walk estimates

For each graph define lower reference values
\[
 t_0=(4+\lambda)^{-1},\qquad t_{i+1}=(4+\lambda-3t_i)^{-1}.
\]
For an arc \(b\) with tail \(u\), set \(M_u=\max(1,D_u/4)\), \(\delta_u=1-1/M_u\), and
\[
 \epsilon_b^{(0)}=\delta_u,\qquad
 \epsilon_b^{(i+1)}
  =\delta_u+\frac{t_i t_{i+1}}{M_u^2}
           \sum_{\substack{b'^+=u\\ b'\ne\bar b}}\epsilon_{b'}^{(i)}.
\]
Then
\[
             q_b\ge t_i(1-\epsilon_b^{(i)}).
\]
At \(i=0\) this follows from \(q_b\ge1/(D_u+\lambda)\). For the induction use
\(D_u+\lambda-(D_u-1)t_i\le M_u/t_{i+1}\) and
\(1/(M+x)\ge1/M-x/M^2\) for \(x\ge0\).
The defects at the third step satisfy
\[
                  \sum_b\epsilon_b^{(3)}\le (721/500)b^+ .
\tag{25}
\]
Indeed the initial total is \(b^+\), and the sum of coefficients for an incoming arc in the recursion is \((D_u-1)t_it_{i+1}/M_u^2\le 3t_it_{i+1}\). The \(t_i\)'s are at most their values at \(\lambda=0\). Using those values in \(g_0=1,\ g_{i+1}=1+3t_i t_{i+1}g_i\) gives \(g_3<721/500\).

For \(d\ge41\) use the following rational weights, written in decimal form for brevity.

| Edge count | \(L\) | \(J\) |
|---|---:|---:|
| \(41\) to \(69\) | \(0.014\) | \(0.0025\) |
| \(70\) to \(109\) | \(0.0152\) | \(0.0039\) |
| \(110\) or more | \(1/64\) | \(0.005\) |

If both graph sizes are at least \(19d/50\), then \(t=t_3\) in either graph satisfies
\[
       2J\le L\le1/64,\qquad
       2L\le2t^3,\qquad L+J\le2t^4,\qquad J\le2t^5.
\]
These follow by using the upper bound \(\lambda\le aH_0/(19d/50)\) at the left endpoint of each range in the three iterations.

We claim
\[
       W_G+Q\ \ge\
         L s_H-(L-J)b_H^+-(721/500)L b_G^+.                     \tag{26}
\]
Give each \(H\)-vertex of degree at most four weight \(L\), each of degree five weight \(J\) and all others zero. The sum is at least \(L s_H-(L-J)b_H^+\) by \(2J\le L\). As in (18), use each vertex \(v\) of positive weight as follows.

* For a nonzero column choose two distinct nonzero entries \(u_1,u_2\) and use their share of \(Q\), which is at least
\[
       (16D_H(v))^{-1}\bigl(1-(\delta_{u_1}+\delta_{u_2})/2\bigr).
\]
The leading constant is at least the prescribed weight. For each entry choose an edge incident with \(v\) in \(H\) and \(u_i\) in \(G\), and take the orientation \(b\) with tail \(u_i\). Charge at most \(L\epsilon_b^{(3)}/2\) against the assigned weight since \(\delta_{u_i}\le\epsilon_b^{(3)}\).
* For a zero column choose a simple cycle among the incident edges in \(G\), of length \(\ell\le D_H(v)\). Each distinct chosen cycle contributes at least
\[
       2t^\ell\left(1-\frac12\sum_{b\text{ on the cycle}}\epsilon_b^{(3)}\right)
\]
to \(W_G\), where the sum is over both orientations of the edges. Indeed use both oriented walks and bound each product by \(t^\ell\) times one minus the sum of the corresponding defects, trivial when the sum exceeds one. The total weight of vertices choosing this cycle is at most \(2t^\ell\). To see this, a cycle can be chosen at most twice. Lengths two and three allow two weights \(L\). At length four, two vertices of degree four sharing the entire cycle are impossible by connectivity of \(H\), so the total is at most \(L+J\). At length five there can only be one vertex of degree five selecting the cycle, with weight \(J\). Thus charge each selecting vertex at most \(L\epsilon_b^{(3)}/2\) for each arc of the cycle.

In both bullets a fixed directed arc \(b\) of \(G\) can be charged only at the two endpoints in \(H\) of its underlying edge, at most once at each. This follows even if the two nonzero entries selected for a column use opposite orientations of the same edge. The total charge is bounded by (25) times \(L\), proving (26).

By the same bound with the graphs interchanged, and \((L-J)+(721/500)L\le1/30\), the last three subtractions of (24) sum to a loss of at least \((d+2)L/2\). If a graph has fewer than \(19d/50\) vertices, then \(b^+>12d/25\) there. Its degree penalty alone is at least \((d+2)L/2\) in all three ranges.

### Endpoints and small orders

It remains to use
\[
        C(d)+\log\rho+\frac{d-1}{128}
                  \le\frac1{15}+(d+2)L/2 .
\]
After rearrangement the slack is a concave function of \(d\) on each of the first two ranges, by differentiating \(d\log(1+aH_0/(2(d+2)))\) twice. On the final range it is increasing. Its values at \(41,69,70,109,110\) exceed \(0.007,0.004,0.047,0.049,0.073\), respectively. At \(10\le d\le40\) the first line of (17) already gives \((d-1)\log\beta_*\) as an upper bound by the same concavity check at ten and forty. At eight and nine the smaller complementary rank is at most four, so the elementary Laplacian bounds 52 and 83 suffice. At three through seven use \(3,6,10,20,35\) as before. The cases up to two are immediate for the admissible part. This proves the sharpened determinant bound and hence the asserted replacement of \(\beta\). The arithmetic checks use only
`python3 experiments/period_sign_constants.py`, which encloses logarithms by the series for \(2\operatorname{artanh}((x-1)/(x+1))\) and exponentials by Taylor series, each with a geometric bound on its positive tail.


## A general reduction of the motion dimension

There is a quantitative restriction on the first polynomial even beyond the finite sign calculations. It rules out a large part of the interval of possible interfering powers in the signed expansion at the start of this note. No balance is assumed. Put
\[
     R=\log\rho,\qquad \sigma=\log(27/16)=2R-\log 2 .
\]

**Proposition.** Suppose \(B_{q+f}(d)>0\) with \(q=k(d)+1\). Take any contributing pattern at this power, allowing also its closure in the rational span for a fixed character. Let \(\ell\) be the number of rational dependencies after using just a spanning tree of comparisons on each color block. Let \(h\) be the codimension in the full rational motion space of the sum of the four spaces of motions supported on single colors. Then
\[
 \begin{split}
   \sigma(f+4)+(2R-\sigma)h+2R\ell &\le 4\bigl(k(d)R-\log d\bigr),\\
   h+\ell&\le 2\bigl(k(d)-1-\log_{\beta_*}d\bigr).
 \end{split}                                                     \tag{27}
\]
In particular the first polynomial has degree at most \(1.192\, k(d)\) for all sufficiently large admissible prime powers. The combined quantity \(h+\ell\) is then at most \(0.058\,k(d)\). It has a combinatorial interpretation as the range of the number of axis comparisons in the full-rank systems obtained by basis choices and contraction.

### A loss per component

We use
\[
            T(b)\le 2\rho^{b-2}\qquad(b\ge2).
\tag{28}
\]
Here is a proof using only (16), the tree bound and a small arithmetic check. For a connected multigraph of rank \(r=s-1\ge1\) and \(b\) edges, take the one-graph version of (17) before averaging, with \(\lambda=2H_0/s\). Discard \(W_G\) and use \(b^+\ge(2b-4s)_+\), which gives
\[
 \log\tau-bR\le
   2-\log(2H_0)+c(s-b/2)-\frac{(2b-4s)_+}{60}
       -U_b(r),\qquad
 U_b(r)= r\log(1+H_0r/(b(r+1))).
\]
Loops may be replaced by nonloop edges. The two terms involving \(s-b/2\) are together nonpositive, since \(-1/50<c<0\). If \(b\ge16\) and \(r\ge2b/5\), use \(\log(1+z)\ge2z/(2+z)\) to get
\[
 U_b(r)\ge\frac{2H_0/5}{1+(5/2+H_0/2)/16}
          > 2-\log(2H_0)+\sigma .
\]
For \(b\ge60\) the right side of the estimate for \(\log\tau-bR\) is maximal at \(s=b/2\) over real \(s>1\). Indeed \(0<U_b'(r)\le H_0/b\) by \(\log(1+z)\le z\), and \(c+1/15>H_0/b\). At that maximum \(r\ge2b/5\) as needed. For all remaining \(2\le b<60,\ 1\le r\le b\) the Laplacian bound \((2b/r)^r/(r+1)\) is at most \(2\rho^{b-2}\). The final loop over these cases in [period_sign_constants.py](../experiments/period_sign_constants.py) checks the squares as rational numbers. This proves (28).

### Counting motions by classes

Use all comparisons of the pattern. Denote the rational row ranks of the axis and diagonal comparisons by \(n_A,n_D\), and the dimensions spanned in \(V^*\) by their respective displacements by \(x_A,x_D\). Then
\[
 n_A+n_D=2k+f+\ell,\qquad x_A+x_D=f+h .
\]
The first identity uses independence of block trees within a class. For the second, motions supported on one class have dimension \(f\) minus the displacement rank of the other class. They split into motions on their two individual colors by the projection argument from the balance lemma, which requires only stationarity on the other class. Thus the sum of all single-color spaces is direct, giving the claimed identity.

**Invariance under changing the basis.** Every comparison basis spans the same displacement spaces in each class separately. To prove this for the diagonal class, express any diagonal comparison as a rational combination of basis comparisons. For each motion \(v\), apply that row identity to the coordinate assignment obtained from \(v\) by keeping just its first coordinates and setting the second coordinates to zero. The axis rows still vanish. On every diagonal comparison the value is the first-coordinate difference, which is exactly its displacement up to sign. Thus the omitted diagonal displacement is a combination of just the diagonal displacements in the basis. The other class follows by the coordinate change interchanging the classes. In particular the freedom in selecting the two class counts of a comparison basis is independent of the freedom in the two class counts of a displacement basis inside it.

Write \(b_A=n_A-\ell-x_A,\ b_D=n_D-\ell-x_D\), so \(b_A+b_D=2k-h-\ell\). To minimize the final number of diagonal comparisons, start with a comparison basis containing a basis of all the axis rows. It has \(n_D-\ell\) diagonal comparisons. Contract a maximal independent set of its diagonal displacements, numbering \(x_D\) by the invariance just proved, and then the remaining motions. This gives exactly \(b_D\) diagonal comparisons. The symmetric argument gives \(b_A\) as the minimum axis count. In fact all axis counts in the integer interval \([b_A,2k-b_D]\) occur. The possible axis counts in a comparison basis range from \(n_A-\ell\) to \(n_A\), and in the displacement basis from \(f-x_D\) to \(x_A\), each filling the interval by ordinary one-element basis exchanges. Subtracting the latter from the former gives the claim and proves the range interpretation. Since the smaller class size \(b\) in any such full-rank basis satisfies \(d\le\beta_*^{b-1}\), both \(b_A,b_D\ge1+\log_{\beta_*}d\). This proves the second bound in (27).

Now take one axis color \(c\) and denote by \(a_c\) the number of components after deleting its comparisons in the pattern. Choose a comparison basis containing a basis of the axis rows as above. Deleting color \(c\) in this basis gives at least \(a_c\) components, and indeed exactly \(a_c\). To see equality, a motion stationary on all non-\(c\) edges of the basis is stationary on every diagonal edge by the invariance proof. In the other axis color every block has a spanning tree in the basis. Thus the pure motion dimension is unchanged, and this equals the number of components minus one. Contract first a maximal independent set of diagonal displacements, then a maximal independent set among remaining displacements in the other axis color. Exactly the pure motions supported on \(c\) are left. The contractions have not changed \(a_c\), since they were all internal to its components. There are \(b_D\) diagonal rows left. As in the two-side test, every component has at least two diagonal rows. Completing the contractions along a spanning tree of the components and then taking the tree bound on the opposite axis gives
\[
            d\le\prod_{j=1}^{a_c} T(b_j)
                   \le \exp(b_D R-\sigma a_c),
            \qquad \sum_j b_j=b_D .
\]
This estimate is valid even when the class called diagonal has more than \(k\) comparisons, by expanding the determinant on precisely those rows. The corresponding bound with \(b_A\) holds for each diagonal color by the class symmetry. Sum the four inequalities and use \(\sum_c a_c=4+f-h\). The result is the first bound in (27).

Finally (19) implies \(\log d/k(d)\to\log\Gamma\ge\log\alpha\). In particular
\[
    \limsup\frac f{k(d)}\le \frac{4\log(\rho/\alpha)}{\sigma}
                  <0.192,\qquad
    \limsup\frac {h+\ell}{k(d)}\le 2(1-\log_{\beta_*}\alpha)<0.058 .
\]
The numerical inequalities are certified in the same constants file using the alternating series for \(\mathcal G\) and for the arctangents in Machin's identity. Thus (27) restricts all contributing supports, including in situations where there is more than one mixed motion. It does not exclude a zero of the remaining signed polynomial at one.


## Eliminating the two-side product condition

There is a further improvement to the survival criterion that is independent of the finite calculations. In the criterion at the start of the note the \(V_k\) test can be dropped **for strict positivity**, including at prime powers with nontrivial exponent. The stronger \(B_q/3\) lower bound there retains its original hypotheses.

**Theorem.** Suppose the prime power \(d=p^a\) is balanced at its minimum and that no contributing pattern has a two-dimensional motion space supported entirely on a single color. Then \(B_d(t)/t^q>0\) for \(0<t\le1\). In particular \(d>\max(U_k,W_k)\) suffices.

### Exact subadditivity at a fixed prime

First,
\[
              k(p^{u+v})\le k(p^u)+k(p^v)
              \qquad (u,v\ge1).                                 \tag{29}
\]
Here is a special gluing using no auxiliary points. In each of two minimal full-rank bases let the true exponent at \(p\) be \(p^b,p^{b'}\) respectively, with \(b\ge u,\ b'\ge v\). Call the two systems \(A,B\). Use a star in each color block of \(B\), which does not change its row lattice. Root one point in each system. For \(B\) choose a column of \(p^{b'}B^{-1}\) nonzero modulo \(p\), as in the ratio construction. Its row label is some comparison \(e\) in color \(c\), joining a star center \(i\) to a leaf \(j\). Take \(i\) as root of \(B\) by changing translation coordinates. Whether the column is nonzero is unchanged by this unimodular change. A prescribed color \(c\) can be attained by symmetry, since the coordinate transformations used here are invertible at \(p\).

As in the proof of (19), any nonzero column of \(p^b A^{-1}\) modulo \(p\) has a nonzero gap in color \(c\) on some pair \(x,y\) of \(A\). This used only connectivity after deletion of \(c\). Identify \(i\) with \(x\) and replace the comparison \(ij\) by the comparison \(yj\) of color \(c\). In coordinates relative to the two original roots, the new full matrix is block triangular with diagonal blocks \(A,B\), and the only off-diagonal entry block is \(e_{\rm row} L\) up to sign. Here \(e_{\rm row}\) is the coordinate column indexed by the comparison \(e\), and \(L\) is the row giving the color-\(c\) gap on \(x,y\). The corresponding block of the inverse, scaled by \(p^{b+b'}\), is up to sign
\[
          (p^{b'} B^{-1} e_{\rm row}) (L p^b A^{-1}) .
\]
It is integral at \(p\) and nonzero modulo \(p\). Thus the exact exponent at \(p\) is \(p^{b+b'}\), proving (29).

This construction can be repeated in the **same color**. Indeed the indicated column on the new \(B\) part, up to a nonzero scalar, is the chosen column of \(p^{b'}B^{-1}\), and again has a nonzero gap in \(c\) *inside that part*. This gives the next \(x,y\) there. Alternatively keep the two copies \(i,x\) as separate points and add the single comparison \(ix\) in \(c\). This introduces one unit pivot and a completely free relative translation in the kernel of \(c\). The rank increases by one, as does the number of points, preserving the excess and the index. For repeated attachments, separating all such copies gives one free translation at every step, since one can make each next identification by translating the entire remaining chain in the kernel. All original vertices retain their three or more colors. At the star endpoints the removed comparison is replaced by another of the same color at each endpoint. The components after deletion of \(c\) are exactly the original pieces. We used that every minimal full-rank basis has the three-color property, by the cut and pivot argument at the start of the note.

Consequently under the hypotheses of this theorem there cannot be positive integers \(a_1,a_2,a_3\) with
\[
     a_1+a_2+a_3\ge a,\qquad
     k(p^{a_1})+k(p^{a_2})+k(p^{a_3})\le k(p^a).
\tag{30}
\]
A strict cost saving is impossible by (29) and monotonicity. With equality the separated construction is an independent basis carrying \(d\) with exactly two pure motions on one color, contrary to the hypothesis.

### The rigid subset in a two-factor gluing

If the theorem's conclusion were false at one, the four-choice version of the contraction count would be sharp at the first two levels. To see this, the motion hypothesis implies \(a_c\le2\) in every contributing pattern. Otherwise contract all the other motions first and then all but two directions in \(c\). One crossing label in a two-component case is impossible by the direct-sum argument. Thus the estimates with four directed choices apply and give
\[
     4(f+1)D_{f+1}\le(4-f)D_f .
\]
They yield strict positivity for \(t<1\). At one a failure would require \(D_1=D_0\). In that case every decorated stationary pattern must have one possible inverse operation in every color, and each one-motion pattern must have exactly two crossing labels. Indeed each contributes to the weighted double count with positive weight, each stationary pattern admits at most four inverses, and every first lift has at least four contractions, with more than four if there are three or more crossing labels.

Take one such first lift. Its rigid side and its other side made rigid by the extra gap comparison, as in the \(V_k\) argument, have sizes \(r+1,s+1\), \(r+s=k\). Let their exponents at \(p\) be \(p^u,p^v\). Then \(u+v\ge a\), by the inverse formula for a block triangular matrix. Eliminating the first crossing comparison fixes the relative translation in color \(c\). After the unused translation is discarded, the square matrix is block triangular with the stated two diagonal blocks. Both \(u,v\) are positive since neither smaller system could carry \(d\) alone. By (29),
\[
            k\le k(p^u)+k(p^v)\le r+s=k .
\]
Thus both factors already have minimal sizes for these powers. We can take independent block bases for them.

For a full system on a vertex set \(V\) with independent block equations, define
\[
        r(U)=\sum_{\text{blocks }F}(|F\cap U|-1)_+
            \qquad (U\subseteq V).
\]
This is the rank of the restricted block equalities since one can take a tree on each intersection first. Call a subset with at least two vertices tight if \(r(U)=2(|U|-1)\). Neither of the two factors has a proper tight subset. For if it did, root inside that subset, take its equations first, and identify its points when forming the quotient system. The matrix is block triangular with full-rank comparison systems on the subset and the quotient. Their two exponents at \(p\) have valuations adding to at least the original valuation by the inverse formula. Both valuations must be positive by minimality of that factor. Together with the other original side these give (30), a contradiction.

Use these two factors as \(A,B\) in the construction of (29), in the identified version, to obtain a new stationary pattern \(C\) on \(q\) points. The row counts have full rank by the block triangular calculation. The two chosen points \(x,y\) of \(A\) are in different \(c\)-blocks, and the deleted star edge at \(j\) in \(B\) has made \(j\) a singleton in that color until joined to \(y\). Write \(x=i\) for the common point of \(A,B\).

**Claim.** The only proper tight subset of \(C\) is the entire \(A\) side.

Indeed, if \(U\) contains \(x\), its restricted rank is at most \(r_A(U\cap A)+r_B(U\cap B)\). Joining blocks at \(x\) does not affect this sum, and attaching \(j\) to \(y\) compensates at most the one lost comparison when \(j\in U\). If \(U\cap A=\{x\}\) and \(j\in U\), even that compensation is absent since \(x,y\) lie in distinct \(c\)-blocks. Thus tightness requires each intersection to be a singleton or the entire corresponding side, and \(B\) alone is not tight. This proves the claim for sets containing \(x\).

For \(x\notin U\), a subset entirely on one side has no added internal rank and cannot be tight. Suppose \(U\) meets both sides. If two or more blocks through \(x\) meet \(U\), adding \(x\) would make a tight \(U\) into a tight \(U\cup\{x\}\), since it would add at least two equations and rank cannot exceed \(2|U|\). This contradicts the preceding paragraph unless \(U\cup\{x\}\) is the entire system. In that last case at least three equations are added since \(x\) has three active colors, again impossible. Hence at most one block through \(x\) can meet a tight \(U\). There are then at most two extra internal equations beyond the two restricted sides, one by a merger through \(x\) and one through \(yj\). To be tight the two disjoint intersections would both have to attain full rank, so both would be singletons by the absence of proper tight subsets in the factors. A double comparison on a pair is impossible. This proves the claim.

### A color with no inverse

At \(i\) in \(B\) choose two active colors \(c_1,c_2\) distinct from \(c\). Let \(c_3\) be the fourth color. Any inverse operation in \(c_3\) on the stationary pattern \(C\) would, under the assumed equality case, have two crossing labels. Its rigid side therefore gives a proper tight subset of \(C\). Indeed its internal comparisons still hold among its points after the single identification, and it had full rank there. So this rigid side has to be \(A\).

Every block of a color other than \(c_3\) which meets both \(A\) and its complement must then contain the point of identification. Before identification such a block could not cross the two sides. In particular the \(c_1,c_2\) blocks through \(x\) both meet the complement, by their original activity at \(i\) in \(B\). They only intersect at \(x\), since two common colors on a pair are impossible. The point of identification must be \(x\). But the \(c\)-block joining \(y\) and \(j\) crosses the sides and does not contain \(x\). This contradiction proves that some stationary pattern lacks an inverse in one color, for every choice of its cyclic orders. The equality case is impossible, proving the theorem.


## Related determinant and planar bounds

The matrices in (15) are also the **bi-incidence matrices** studied by [Alan Bu and Yuchong Pan, *Planarity via Spanning Tree Number*](https://doi.org/10.1137/24M1660395). Their unrestricted determinant problem asks for the largest absolute determinant of a square concatenation of two incidence submatrices. The definition of an incidence submatrix allows at most one \(+1\) and one \(-1\) in each row, with all other entries zero. They relate the unrestricted problem to the planar spanning-tree problem. See also the [Kenyon planar question](https://aixiv.online/problems/kenyons-planar-spanning-tree-conjecture) and [Majchrzak's preprint](https://aixiv.online/abs/2611.02967). The conclusions here are upper bounds. Neither identifies the conjectural planar maximum base \(\alpha\) as exact.

For \(d\ge3\), the proof of (24) bounds the **whole** absolute determinant of a \(d\)-by-\(d\) bi-incidence matrix by \(\beta_*^{d-1}\). Indeed append the omitted root column to each incidence submatrix by taking the negative row sums. A zero row in that block gives a loop. Nonvanishing of the full determinant implies connectivity in each graph. The estimates after pivoting loops used actual determinants except when at most two rows remain. That case costs at most two in absolute value, enough if the starting dimension is at least three. Thus no assumption about a queens realization is needed here.

Write \(\Delta_d\) for that maximum absolute determinant. Then
\[
                 \alpha\le\Gamma\le\sup_{d\ge1}\Delta_d^{1/d}
                         \le\beta_* .
\]
Indeed the determinant reduction at a minimal prime power \(p^a\) produces a determinant divisible by \(p^a\) on at most \(k(p^a)\) rows. The small cases have \(\Delta_1=1,\ \Delta_2=2\). In particular Bu and Pan's conjectural equality of the bi-incidence maximum with the planar tree maximum, together with the proposed planar bound \(\alpha^d\), would force \(\Gamma=\alpha\). This is a conditional implication only.

**Planar specialization.** For every planar multigraph with \(d\) edges,
\[
            \tau\le \left(\sqrt{27/8}\,\exp(-1/100)\right)^d
                    <1.819^d\qquad(d\ge1).
\tag{31}
\]
Use a connected plane graph \(G\) and its dual \(H\). Orient the edges of the dual from the left face to the right face of the corresponding directed primal edges. Then \(N_G^T N_H=0\) by summing oriented edges around each face. Euler's formula gives \(s_G+s_H=d+2\). The complements of primal trees are dual trees. Indeed a cycle in the complement would separate the primal graph by a curve crossing only edges outside a given tree, which is impossible. The number of complementary edges is \(s_H-1\), and the argument also works with the graphs interchanged. Thus the two tree counts agree and by Gram orthogonality
\[
                    |\det[N_G',N_H']|=\tau_G=\tau_H.
\]
This gives (31) for \(3\le d<270\) by \(\beta_*^{d-1}\le(\rho e^{-1/100})^d\) there. The cases \(d<3\) are immediate.

For the stronger estimate at larger sizes use induction. Discard loops and treat bridges or cut vertices by component multiplication of tree counts, rooting the pieces at the cut vertex if needed. We may assume \(G\) has no loop, bridge or cut vertex. A graph with just two vertices, or a cycle, has \(\tau=d\) and satisfies the bound. Exclude these cases. Then \(G,H\) are both loopless, and each star of one graph corresponds to a simple cycle of the other, distinct for distinct stars. For the \(G\)-stars this follows since deleting one vertex leaves the rest connected, so its star is a minimal cut. Its dual edges are even at every vertex by the incidence orthogonality and any simple cycle among them would already give a cut by separation. The stars are distinct since \(G\) has more than two vertices. For the \(H\)-stars, the facial boundary walks of \(G\) are simple cycles. Two visits to a vertex on one boundary would permit a simple closed curve through the two corresponding corners and otherwise in the open face, separating edges at that vertex, contrary to connectivity after deleting it. Two faces with the same boundary cycle would leave no room for further edges on either side. Parallel edges forming a two-cycle are included in these observations.

In (24) change \(a\) to \(7/10\), still with \(\lambda=aH_0/s\). The same derivation applies to every \(a>0\). Also retain the additional degree penalty \(Z_G\) and its counterpart for \(H\), where
\[
         Z_G=\sum_{u:D_u\ge6}\frac{(D_u-4)(D_u-5)}{15D_u}.
\]
Indeed at a degree above four the quadratic loss was at least \((D_u-4)^2/(12D_u)\), which exceeds \((D_u-4)/60\) by precisely that extra term. Thus subtract \((Z_G+Z_H)/2\) in (24). We have \(C(d)<0\) for \(d\ge270\) by the calculation at 270 and monotonicity. If either graph has \(s<7d/20\), then \(b^+>3d/5\), already giving the required \(d/100\) saving by (24).

For both sizes at least \(7d/20\), we have \(\lambda\le1/50\) and \(t_3\ge131/400\) in the three iterations. Use \(E_b=\epsilon_b^{(3)}\). These numbers are at most one by induction in the recursion, since \(t_i\le1/3\) and \((D-1)/(9M^2)\le1/M\) for \(M=\max(1,D/4)\). We will use the individual defect penalty
\[
           P(E)= E/50 +(E-1/2)_+/20 .
\]
Its sum over directed edges of \(G\) is at most
\[
          \sum_b P(E_b)\le \frac{721}{25000}b_G^+ + Z_G.
\tag{32}
\]
To check this, (25) handles the first term. For an arc from degree \(D\), \(E_b\le 1-1/M+(13/121)(D-1)/M^2\) by the initial upper bound one and \(t_2 t_3\le13/121\). This is at most \(1/2\) for \(D\le5\). For \(D\ge6\) use
\[
 \frac1{20}\left(\frac12-\frac4D+
                     \frac{208(D-1)}{121D^2}\right)_+
       \le \frac{(D-4)(D-5)}{15 D^2}.
\]
After multiplication by \(60D^2\) the difference ignoring the positive part is a quadratic positive at six and increasing thereafter. Summing per vertex proves (32).

For a cycle of length \(\ell\) on one of the two graphs, the contribution to its \(W\) from the two orientations is at least
\[
      \frac1{50}+\frac{4-\ell}{80}
            -\frac12\sum_{b\text{ on the cycle}} P(E_b),          \tag{33}
\]
with both orientations included in the sum. Only \(\ell=2,3,4,5\) need checking since the two constants sum to a negative number at greater lengths. For one orientation multiply its product bound \((131/400)^\ell\prod_b(1-E_b)\) by two and add the single-orientation sum of \(P(E_b)\). The resulting expression is separately affine on each box cut out by \(E_b=1/2\), and so attains its minimum with all \(E_b\) in \(\{0,1/2,1\}\). A single one pays at least \(P(1)=0.045\), sufficient for any length at least two. With \(j\) values \(1/2\) and the rest zero, use
\[
       2(131/400)^\ell 2^{-j}+j/100
                     \ge 1/50+(4-\ell)/80 .
\]
These fourteen inequalities are included in the constants script. Averaging the two orientation inequalities proves (33).

Sum (33) over the cycles corresponding to all stars of \(H\). Each arc of \(G\) is counted twice in the defect sum, so
\[
        W_G\ge s_H/50+(4s_H-2d)/80
                      -(721/25000)b_G^+ - Z_G .
\]
Use this and its symmetric counterpart in (24) with the extra penalties retained. The \(Z\)-terms cancel. The remaining degree penalty is sufficient because \(721/50000<1/60\). The average of the two star estimates before defect losses is \((d+2)/100+1/20\). This proves (31).


## A modular restriction valid at every first appearance

The stress calculation also has an unconditional structural consequence for large or small prime powers. Let \(d=p^a\) and let \(C\) be a contributing independent comparison basis at the first order, with any allowed motion dimension. A stress of order \(d\) is a vector \(\lambda\) of row coefficients modulo \(d\) with \(C^T\lambda=0\) and with at least one coefficient a unit modulo \(p\).

**Proposition.** Every stress of order \(d\) has nonzero coefficient modulo \(d\) at every edge. There is exactly one Smith factor of \(C\) divisible by \(d\). At each active color block, the corresponding signed stress labels on its points sum to zero modulo \(d\), with no proper nonempty subsum zero. These conclusions hold even when \(p\) is fixed and \(a\) increases.

**Proof.** Smith reduction identifies the allowed stresses with the solutions to the separate diagonal equations modulo \(d\), since the original comparison rows are independent over \(\mathbb Q\). In particular a stress of order \(d\) exists. Deleting one edge of the comparison basis keeps the graph connected by the cut and degree arguments. It would reduce the excess by one. If the coefficient on that edge vanished modulo \(d\), the remaining rows would still admit a stress of order \(d\), hence still carry the prime power by Smith reduction. This contradicts minimality.

If two Smith factors were divisible by \(d\), take the two corresponding stresses given by the two coordinate vectors in the Smith basis. Their reductions modulo \(p\) are linearly independent. For any edge, one can form a linear combination of them with at least one unit multiplier whose coefficient there vanishes modulo \(d\). Indeed for two coefficients not both zero modulo \(d\), divide integer representatives by the largest common power of \(p\) allowed by their two valuations and take the two resulting integers in reverse order with one negated. The combination remains primitive by the independence modulo \(p\). This is impossible by the preceding paragraph. The same uniqueness among the Smith factors divisible by \(d\) holds for a whole contributing pattern, since it is a quotient of the group of any of its comparison bases and still carries \(d\).

The stress labels in one block are the signed vertex sums of edge coefficients in its tree. They determine the edge coefficients uniquely under any change of tree by taking cut sums. If a proper nonempty subset had sum zero, choose a tree joining the two parts by a single edge. The coefficient on that edge would vanish. This change of basis is integral unimodular, so it preserves primitivity and the comparison basis property. Applying the first assertion in the changed basis proves the zero-sum assertion.

As a quantitative consequence write the primary part of any contributing index group as \(\mathbb Z/p^b\oplus J\), \(b\ge a,\ \exp(J)<d\) for nontrivial \(J\). Its number of characters of exact order \(d\) is
\[
                    \varphi(d)\,|J|.
\]
The improved index bound and (19) give
\[
       p^{b-a}|J|\le\beta_*^{k(d)-1}/d
             \le d^{\,\log(\beta_*)/\log(\alpha)-1+o(1)}
             \le d^{0.0297}
\]
for all sufficiently large \(d\). In particular for every \(1\le a\le33\) and all sufficiently large \(p\), every such primary part is cyclic of order exactly \(d\). This leaves the signed diagram count as the possible source of cancellation in that range.

