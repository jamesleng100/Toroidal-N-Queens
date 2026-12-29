# The first possible degree on an even number of rows

This note proves a diagram rule for a part of the expansion in the paper. It gives a small independent computation of coefficients which otherwise involve summing over four partitions of ten rows. It applies over the rationals and in each fixed characteristic greater than three. The main asymptotic does not require this note.

## Statement

Use the connected coefficients $C_m$ from the paper and write $m=2h$. Let $K$ be $\mathbb Q$ or $\mathbb F_p$ with $p>3$ prime. Define
\[
 L_{2h}(K)=\lim_{|G|\to\infty}|G|^{h-1}C_{2h}(G)
\]
where for $\mathbb Q$ we use cyclic groups of prime order tending to infinity, and for $\mathbb F_p$ we use $G=(\mathbb Z/p)^d$ with $d\to\infty$. The first number is the coefficient of $u^{h-1}$ in $C_{2h}$ for every admissible cyclic board, by the filtration in the paper. A number in fixed characteristic may also count arithmetic terms of higher ordinary degree.

Put $d_1=(1,0),d_2=(0,1),d_3=(1,1),d_4=(1,-1)$. We use *color* for the index of a direction. Start with the following objects on disjoint nonempty sets of labelled vertices. Call each object a piece.

1. On two vertices take all four colors, each giving one pair.
2. On an even number $s\ge4$ of vertices take a simple cubic graph that remains connected after deleting any two edges. Color the edges properly with the four colors. Orient each edge in either direction. Require nonzero scalars $a_e\in K$ with
   \[
   \sum_{e\ni v}\epsilon_{v,e} a_e d_{\mathrm{color}(e)}=0
   \quad\text{at every }v,
   \]
   where $\epsilon_{v,e}=1$ at the tail and $-1$ at the head. Reversing an orientation and negating the scalar makes no change. Only existence matters. Each edge gives a pair of its color. In each color the vertices with no pair give singleton blocks.

Join pieces into a tree as follows. One joining step takes two systems on disjoint vertex sets, selects one block of the same color in each, and merges the blocks. Count only distinct final objects on the $2h$ labels. Equivalently, take a bipartite tree with one type of node the pieces and the other type the final blocks. Each incidence specifies one of the piece's original blocks, called a leg. Each leg is used once. At a block node all legs have the same color. Unmerged blocks are of degree one. The representation by labelled pieces and final blocks is unique.

For each final block $B$ sum over partitions $\tau$ of its individual vertices. Make a multigraph $J_\tau$ on the parts of $\tau$, with one edge for each pair leg, between the parts containing its endpoints. A loop is allowed. Ignore singleton legs in drawing edges. The weight at $B$ is the product
\[
 \prod_{A\in\tau}(-1)^{|A|-1}(|A|-1)! .
\]
Require $J_\tau$ connected, with a single vertex counting as connected. A bridge is an edge whose removal disconnects the graph. No bridge may come from a piece of size $\ge4$, and a piece of size two may supply at most one bridge over all its legs.

**Theorem.** $L_{2h}(K)$ is the sum of the products of these weights over the choices just described. The only characteristic dependence in the rules is the scalar test in item 2.


## Rank and stress

Write $\pi$ for four partitions of the rows. At a block $B$ of color $c$ impose equality of all $d_c\cdot P_v$ for $v\in B$, with $P_v\in K^2$. This requires $|B|-1$ equations. Let $e$ be the total number of equations and $r$ their rank. A stress is a choice of scalars $\alpha_{v,c}$ with sum zero within each block, such that
\[
 \sum_{c=1}^4\alpha_{v,c}d_c=0
\]
at every row. These scalars record the linear dependencies among the equations and form a space of dimension $e-r$. Indeed one can write the comparisons using differences from one representative in each block. The coefficients on those differences specify all but the representative entry in that block.

Say a stress covers the rows if it is nonzero at each row in at least one color. A system admits such a stress over an infinite field if every row is nonzero in some stress, since a finite union of proper linear subspaces cannot cover a vector space over an infinite field. Throughout the proof in finite characteristic we use an infinite extension of $\mathbb F_p$. This changes neither ranks nor whether any particular coordinate is identically zero. The test in item 2 needs no extension as the space of solutions there has dimension at most one.

The Fourier calculation in the proof of the connected bound in the paper gives
\[
 \int 1_\pi\,d\mu^{\otimes m}
 =
 |G|^{-e}\#\{\text{stresses with no zero row, valued in }\widehat G\}.
\]
For the two sequences of groups in the limit, this is zero eventually if the rows cannot be covered, and $|G|^{-r}(1+O_m(|G|^{-1}))$ otherwise. For growing primes all relevant ranks stabilize at their rational values, including the ranks obtained by imposing a zero row. For $G=(\mathbb Z/p)^d$ there are $d$ independent scalar systems, and requiring a zero at any given row reduces the dimension by at least one in each scalar system. A union bound suffices.

As in the paper, join rows that occur with nonzero entries in a common block in a covering stress. This gives a graph $H$ with no isolated vertices and no cut vertex in any component. Indeed if deletion of one vertex splits a component, summing the row equations over each part gives a nontrivial relation at the deleted vertex using only the colors incident with that part. These color sets are disjoint since all nonzero rows in the same block form a clique. Each part needs three colors, which is impossible.

Inside a component of $s$ rows the rank is at least $\lceil 3s/2-1\rceil$. Use the ordering and its reverse from the paper. Each internal vertex has a neighbor in each direction and at least three incident colors, giving a combined cost of at least three independent comparisons. The two endpoints each give at least two. These costs measure rank, since in the chosen order the independent comparisons use the variables of a row not used previously. Comparisons joining the components add at least one per edge of a spanning tree by translation. Thus when $\pi$ is connected its rank is at least $3h-1$. It follows that $L_{2h}(K)$ equals the sum of the Möbius weights of all connected $\pi$ of rank $3h-1$ admitting row coverage.


A relative version will be helpful. Suppose $H$ is connected and a nonempty set $S$ of vertices is fixed. The comparisons remaining on the other $t=m-|S|$ vertices have rank at least $\lceil 3t/2\rceil$, after setting all variables of $S$ to zero. Contract $S$ to a root. In each component outside $S$, include the root as an additional vertex. There is no cut vertex, since deleting an outside vertex in the original graph leaves it connected, and the outside component is connected before adding the root. Start on a cycle through the root and insert paths with new internal vertices between already ordered endpoints as in the paper. A connected graph on at least three vertices without a cut vertex has every vertex on a cycle, by joining two neighbors after deleting the vertex. Use the root at both ends of the order along that cycle and keep it at both ends when inserting paths. Read the other vertices in both orders with the root already fixed. In either order every outside vertex has an earlier neighbor, counting the root. Every original color to the root counts in both orders. Thus the sum of the two costs is at least three for every such vertex. A single outside vertex adjacent to the root has cost two in each order. This proves the relative bound. In particular if explicit comparisons on $S$ already have rank $b$, the whole system has rank at least $b+\lceil 3t/2\rceil$.

## Determining the forced equalities

Close a system by merging, in each color, every two blocks whose labels agree on every solution. Its rank is unchanged. We will now show that the closures of the connected systems contributing to $L_{2h}(K)$ have precisely the tree description in the theorem.

If $H$ has more than one component, all components must have even size and be at their minimum ranks, by equality in the rank bound for $\pi$. Choose a spanning tree of comparisons between them in $\pi$. The internal comparisons on the nonzero incidences and this tree already give the entire rank. They therefore have the same solution space as $\pi$. This reduces the construction to the case $H$ connected.

Take a nonzero stress with minimal incidence support contained in the given connected stress. Its restrictions to the nonzero incidences alone have one degree of freedom. Otherwise cancel a nonzero incidence using a second independent stress. Its graph is connected, since otherwise one could restrict to a component. Let $s$ be the number of its rows. With only these incidences let $e'$ be the number of comparisons, so the rank is $e'-1$. The relative bound with these rows fixed gives $e'-1\le 3s/2-1$. If $a$ counts rows with all four entries nonzero and $b$ is the sum of the block sizes minus two per block over the nonempty blocks of nonzero incidences, then
\[
 2e'=3s+a+b.
\]
Consequently $a=b=0$. The support consists of pairs in a connected trivalent graph, and $s$ is even.

Suppose that nonempty $S$ has now been built, of even size and rank $3|S|/2-1$, and not all vertices have been used. Here the comparisons in the construction may be any forced equalities on $S$. Consider stresses on the remaining vertices alone. For a block meeting $S$, allow a variable at each outside incidence without the block-sum condition. Call these the anchored incidences. All other blocks retain the condition. Keep the row equations on the outside vertices. There is a solution nonzero at some anchor by restricting the original connected covering stress, as it has a crossing block. Fix one such anchor, and minimize the support subject to having a nonzero entry there. The space on the chosen support is again one-dimensional. An independent second vector could first be made zero at the distinguished entry, then used to cancel another entry of the first vector.


Let $t$ be the number of outside rows used and let $e'$ count comparisons within the participating unanchored blocks plus one per anchored incidence. The rank on these rows with $S$ fixed is $e'-1$, by the same dependency description, now with one homogeneous equation for each anchored incidence. The full rank is at least
\[
 (3|S|/2-1)+(e'-1)+\lceil 3(m-|S|-t)/2\rceil
\]
by another application of the relative bound. Thus $2e'\le3t+2$. On the other hand $2e'=3t+a+b+k$ with $a,b$ as above, $b$ restricted to unanchored blocks, and $k$ the number of anchored incidences. Summing the row equations shows that the $k$ nonzero anchored scalars, multiplied by their directions, add to zero. Hence $k\ge2$. Equality forces exactly two anchors of the same color, with opposite scalars. Every participating row has degree three and every unanchored active block is a pair. The two anchored incidences are on different rows.

In any solution take the dot product of each row equation with its point and sum over the new rows. The internal terms cancel in pairs and the two remaining terms show that the two anchored labels must be equal. Pair these new rows in that color to make another trivalent graph. The graph is connected by minimality of the support, since any component away from the two anchor entries could have been discarded. It supports a nonzero stress everywhere. In a connected trivalent graph such a stress is unique up to scaling, as the relation at each vertex is unique and involves all three colors. Thus the new graph has rank $3t/2-1$. Join it to $S$ by one anchored comparison. This adds one rank by translation. The enlarged $S$ has the required rank for iteration. At termination the constructed equalities have full rank $3h-1$, so their solution space is exactly the original one.

## Reduction of the trivalent graphs

In a connected trivalent stress graph a cut of one edge is impossible by summing the row equations on one side. A cut of two edges must have both edges of the same color and opposite signed currents on either side. The endpoints in each side are distinct by the coloring. The two edge labels must agree in every solution, by taking the dot products with the row points on one side as above. Replace the crossing edges by a pair of that color inside each side, joining its two endpoints there. Join the two systems by a single comparison of that color. The new comparisons are equivalent to the original ones and the two smaller trivalent graphs inherit stresses. Both sides are connected, since a disconnected side would give a smaller cut.

Continuing gives either two vertices with three pairs, whose closure has all four pairs, or simple cubic graphs remaining connected after two edge deletions. Indeed two parallel edges in a larger cubic graph would yield a cut of size two around their endpoints. We check that each of the simple graphs is already closed. Deleting any two vertices $v,w$ leaves it connected. Otherwise each component needs at least three edges to the deleted vertices. There must be exactly two components and no edge $vw$. If three of the edges from $v$ go to one component, the original graph is disconnected. If two go to one component, adjoining $v$ to that component gives a two-edge cut. Both alternatives are impossible.

If an extra comparison between $v,w$ were forced, a dependency including it with nonzero coefficient would exist. At all other vertices the original three incident coefficients must be proportional to the original stress, with a common proportionality factor by the connectivity just proved. Subtract that multiple of the original stress. What remains uses the extra comparison and possibly a single edge already between $v,w$. As any two different directions are independent, the extra comparison must duplicate that edge.


When two closed systems are joined by one comparison of color $c$, the closure merely merges the chosen blocks. Relative translation perpendicular to $d_c$ rules out any other color across the join. A forced comparison across the join in color $c$ requires the two label differences from the joined blocks to be identically equal. The systems before translation can vary independently and contain the zero solution, so both differences must be zero. This also shows there are no new forced comparisons within either system. This argument permits the reduction of individual trivalent graphs before making all remaining joins.

The tree of pieces is recoverable. Two rows belong to the same piece exactly if they remain connected after deleting the comparisons in any one final block. Rows in a piece remain connected since at most one of its edges was removed. For distinct pieces the block on their joining path in the bipartite tree separates them. Thus piece membership, the blocks induced on each piece and the incidence tree are determined. Conversely every incidence tree of the stated form can be built by successive joins, for example by going outwards from any piece. Its closure has rank $3h-1$ by summing the piece ranks and adding one per join.

## Refinement and its weight

Fix a closed system of this type. Every $\pi$ with this closure is obtained by refining each block $B$ independently into a partition $\tau$. If $J_\tau$ is disconnected, the resulting $\pi$ is disconnected. In fact deletion of the block node $B$ in the bipartite tree separates the pieces at the different legs, and no leg can connect two different components of $J_\tau$. The converse for certain refinements below uses the bridge condition.

A stress for a refinement is a stress for the closure, as we can sum the refined block equations. For any leg its incident entries have sum zero. This follows by cutting the tree at that leg and summing the row equations over the pieces on its side. Only this color can give a nonzero sum, so the sum must vanish too. Consequently singleton legs have zero frequency. On each piece of size at least four there must be a nonzero multiple of its trivalent stress to cover all rows. On a piece of size two there are four scalars subject to the two row relations at one end, with their negatives at the other end. At least three are nonzero. On the other hand the stress on a block $B$ must be a circulation on $J_\tau$, using the two opposite values on every pair leg. All bridges must carry zero. These give the necessary bridge conditions of the theorem.

Conversely, suppose the multigraphs are connected and the bridge conditions hold. In each multigraph take a circulation nonzero on all edges other than bridges. This is possible over an infinite field since each such edge lies on a cycle, counting loops as cycles, and one can avoid finitely many proper subspaces. On each piece take a stress with zeros on precisely the singleton legs and the bridge legs. For a size-two piece with one bridge use a relation on the three remaining colors. With no bridge use a generic vector in the relation space. Starting at any node of the tree, scale the vector at each successive node to agree with the previous node on their common leg, with the sign determined by the orientation. Across zero legs any scale is acceptable. The result covers every row.


It remains to show that the refinement has the full rank. At a piece $A$ let $d_A$ be its stress dimension, one or two. At a block $B$ let $a_B$ denote its number of pair legs and $k_B$ its number of parts after refinement. The circulation space on $J_\tau$ has dimension $a_B-k_B+1$ because it is connected. A stress on $\pi$ is precisely a choice of these piece stresses and circulations with one scalar equation of agreement per pair leg.

The agreement equations are independent. Suppose there were a nonzero linear combination of them vanishing identically. Regard its supporting legs as edges in the bipartite tree. At any piece of size at least four, a nonzero combination must use at least two incident legs since every pair evaluation is nonzero as a functional. At a size-two piece it must use at least three, since any two evaluations on the two-dimensional relation space are independent by independence of the complementary two directions. Now remove all edges that are bridges in their block multigraphs. This removes none at a larger piece and at most one at a two-vertex piece. Thus a nonempty forest remains, with degree at least two at every incident piece. At a block the removed evaluations are identically zero on circulations. A single remaining evaluation there cannot vanish identically, since a nonbridge is on a cycle. So the remaining block degrees are also at least two, impossible in a nonempty forest.

It follows that the stress dimension is
\[
 \sum_A d_A+\sum_B(a_B-k_B+1)-\sum_B a_B
 =\sum_A d_A-\sum_B(k_B-1).
\]
The closure has stress dimension $\sum_A d_A$, by taking every $k_B=1$. The number of comparisons has fallen by exactly $\sum_B(k_B-1)$, so rank is unchanged. The refinement has the specified closure and must be connected, since different connected components could be translated independently. The products of the block weights are exactly its Möbius weight. This proves the theorem.

## The test for a cubic graph

At a vertex with incident colors $i,j,k$, the coefficients
\[
 \det(d_j,d_k),\quad \det(d_k,d_i),\quad \det(d_i,d_j)
\]
give a nonzero relation, unique up to a scalar factor. The entries are in $\{\pm1,\pm2\}$. Choose the scalar arbitrarily at a root and propagate it by each edge, imposing opposite currents at the endpoints. An untraversed edge back to a known vertex imposes an equality of two signed powers of two. The test over $\mathbb Q$ requires exact equality, while in characteristic $p$ equality modulo $p$ suffices. In particular, with $s$ vertices the only possible new successes are at primes dividing some $2^j\pm1$ for $1\le j\le s$. Indeed along a simple cycle each vertex contributes a ratio of two local coefficients, with exponent at most one in absolute value. Fundamental cycles of a spanning tree are simple. A mismatch of signs at exponent zero is impossible to repair in odd characteristic.


## Removing the joins by Lagrange inversion

There is a useful cancellation in the tree formula. Write $D_{2j}(K)$ for the number of **labelled** simple pieces on $2j$ vertices, for $j\ge2$. Colorings count separately. Define
\[
 B(w)=-3\frac{w^2}{2!}+\sum_{j\ge2}(-1)^jD_{2j}(K)\frac{w^{2j}}{(2j)!}.
\]
We obtain the explicit formula
\[
 \boxed{\displaystyle
 L_m(K)=-\frac{(m-1)!}{4m+1}[w^m]\bigl(1-wB'(w)\bigr)^{4m+1},
 \qquad m=2,4,6,\ldots.}
\]
In particular, the entire table of color frequencies can be dispensed with. All generating functions in the proof are formal.

### The block weight

Take $k$ distinct pair legs and $s$ distinct singleton legs in the same block with $k+s>0$. The two endpoints of a pair are distinguishable. The total weight for a connected multigraph with **exactly** the set $S$ of designated edges as bridges, for any $S\subseteq[k]$, is
\[
 (-1)^{s-1+|S|}\frac{2^k(2k+s-1)!}{(k+1)!}.
 \tag{1}
\]
Indeed the generating function of the weights for arbitrary partitions, with exponential variables for the two types of legs, is $1+y$. The sum of Möbius weights on $2k+s$ individual symbols vanishes when that number is at least two. Taking the logarithm gives the sum over connected multigraphs, since connected components partition the set of legs. Thus this sum vanishes for every positive $k$.

Now prescribe that a set $S$ of edges be bridges without constraining other edges. Deleting the prescribed edges from a connected multigraph leaves $|S|+1$ components joined by the prescribed edges as a tree. Fix this tree, the placement of its endpoints, and the assignment of all other legs to the components, leaving the internal partitions free. Within a component, endpoints of the deleted edges are just additional singleton symbols. The preceding vanishing shows that the sum is zero unless all pair legs were prescribed. This also works for $S$ empty. Inclusion-exclusion gives the weight for exactly $S$ by multiplying the all-bridges sum by $(-1)^{k-|S|}$.

For $k=0$ the all-bridges sum is $(-1)^{s-1}(s-1)!$. For $k\ge1$ the multigraph must itself be a tree on $k+1$ parts. Give the parts distinct temporary labels, choose an edge labelling and endpoint orientations, and assign the $s$ singletons. For degrees $1+l_i$ the number of trees is $(k-1)!/\prod_i l_i!$, by Prüfer coding. If part $i$ has $s_i$ singletons its weight has magnitude $(l_i+s_i)!$. The sign of the product is $(-1)^{k+s-1}$. The sum of magnitudes is
\[
 \frac{2^k k!}{(k+1)!}(k-1)!\,s!
 \sum_{\sum l_i=k-1}\sum_{\sum s_i=s}
 \prod_{i=1}^{k+1}\binom{l_i+s_i}{s_i}
 =
 \frac{2^k}{k+1}(k-1)!\,s!
 \binom{2k-1}{k-1}\binom{2k+s-1}{s}
 =
 \frac{2^k(2k+s-1)!}{(k+1)!}.
\]
The inner sum uses the coefficient of $y^s$ in $(1-y)^{-2k}$. This proves (1).

The bridge restrictions now decouple over pieces. Begin with the weight in (1) for $S$ empty at every block. On each two-vertex piece choose no bridge or one of its four legs as a bridge, changing the sign for each selected leg. This multiplies the weight by $1-4=-3$ per two-vertex piece. Nothing else is required. The block weights have bivariate exponential generating series
\[
 \begin{split}
 W(a,b)&=\sum_{k+s>0}(-1)^{s-1}\frac{2^k(2k+s-1)!}{(k+1)!}
 \frac{a^k b^s}{k!s!}\\
 &=\log(1+b)-\sum_{k\ge1}\frac{C_k}{2k}
 \left(\frac{2a}{(1+b)^2}\right)^k,\qquad
 C_k=\frac{1}{k+1}\binom{2k}{k}.
 \end{split}
\]
Let $C(z)=\sum C_k z^k$, so $C=1+z C^2$ by the binomial expansion. Differentiating gives
\[
 W_b=\frac{C(2a/(1+b)^2)}{1+b}=:T,\qquad
 W_a=-T^2=:X,\qquad
 (1+b)T=1+2aT^2.
\]

### Rooted incidences

Let $x$ mark labelled rows and define the piece series with variables $X,T$ weighting a pair or singleton leg, respectively,
\[
 P(x,X,T)=-3\frac{x^2}{2!}X^4+
 \sum_{j\ge2}D_{2j}(K)\frac{x^{2j}}{(2j)!}X^{3j}T^{2j}.
\]
Cut an incidence of the bipartite tree to form two rooted trees with an open leg of a specified color and specified type. The direction transformations in the paper act transitively on colors and preserve the scalar test, so their generating functions depend only on the type and side of the cut. Let $a,b$ be the generating series on the piece side for a pair or singleton, and $X,T$ the corresponding series on the block side. Each block is an unordered set of attached piece-side trees, of the same color as its open leg. Every such child carries at least one row label, accounting for the factorials in $W$. Specifying an additional distinguished leg is differentiation. On the piece side one chooses a leg of the stated type and color, then attaches block-side trees on all other legs. These legs are distinguishable by the rows of the piece. Consequently
\[
 a=P_X/4,\qquad b=P_T/4,\qquad X=W_a,\qquad T=W_b.
\]
Here the factor $1/4$ reflects that differentiation in $P$ chooses a leg in any of the four colors. These equations specify the series recursively by total degree in $x$, with $a,b$ of zero constant term. If $L(x)=\sum_{m\ge2,\ m\text{ even}}L_m(K)x^m/m!$, then $xL'(x)=xP_x(x,X,T)$, since the marked row picks out its root piece uniquely. The derivative of $P$ is partial in this identity.

Every term of $P$ satisfies $2X P_X+T P_T=4xP_x$, by counting the four incidences per row. Substituting $X=-T^2$ and $w=xT^4$ gives $P=B(w)$, $xP_x=wB'(w)$ and
\[
 T=1+2aT^2-bT=1-xP_x=1-wB'(w),\qquad
 w=x(1-wB'(w))^4.
\]
Finally $xL'=1-T$. Write $f(w)=1-wB'(w)$. The Lagrange inversion formula gives, for $m\ge1$,
\[
 [x^m]T=\frac{1}{m}[w^{m-1}]f'(w) f(w)^{4m}
       =\frac{1}{4m+1}[w^m]f(w)^{4m+1}.
\]
Together these identities prove the stated extraction formula.

