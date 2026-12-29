# Arithmetic indices and the leading even diagrams

I found no counterexample to [the spanning-tree bound](../paper/index.tex).
A refinement uses the **two** contracted graphs at once. For the arithmetic
group in a nonzero term \(u^i h_A\) of \(C_m\), it gives
\[
             |A|\le (27/8)^{i/2}.
\]
At \(i=5,6\) the respective bounds can be taken to be **13 and 19**.
These last two bounds concern connected coefficients. Products can have
order 25 at degree six. The exponential bound persists under all the
products and operators in the paper.

## Checks on the original estimate

In [the contraction step](../paper/expansion.tex) a new independent row
does preserve the old saturation quotient as a subgroup. The chosen edge
has unequal endpoints in a rational solution, so its second comparison
with unit determinant really is independent. Eliminating these two
differences removes two unit pivots. After the separate contractions,
identifying roots uses the integral coordinates relative to each root.
It discards only free translations. A comparison basis of the resulting
full-rank system can increase the index by a multiple. Interchanging the
axis and diagonal classes preserves the odd part, which is all that is
needed afterwards.

For the contracted graph in the paper, the principal cofactor after
normalization at vertex \(v\) is \(D_v\tau/\prod_wD_w\). Summing verifies
the product \(2d\tau/\prod_wD_w\), including the multigraph case. The
remainder in the cubic Taylor bound is
\(-\int_0^x t^3/(1-t)\,dt\le0\) on the entire indicated interval. The
trace estimate counts an edge with multiplicity \(m\) first with weight
\(m^2\), then with the smaller weight \(m\). After the substitution
\(t_v=D_v/b\), the error to absorb at \(v\) is
\((t_v-1)^2/(2bt_v)\). It is at most the logarithm deficit because
\(bt_v\ge\max(1,t_v)\). The derivative of the final logarithm in \(r\)
is at least \(\log4-5/4>0\). The prefactor at \(s=6\) already satisfies
\(e^{11/6}/12<(2e^{-1/16})^{-1}\). The small cases also check out.
For seven edges on four vertices the degree and multiplicity terms in
the squared Laplacian trace are at least 50 and 18 respectively, and
\(3\cdot100^{2/3}>64\), as required.

## A stronger rate by using both contracted graphs

Take the basis and root as in the paper and let \(d\le i+1\) be the
number of diagonal comparisons after the possible interchange of classes.
Write \(r_1+r_2=d\) for the numbers of diagonal comparisons assigned to
the respective coordinates in any nonzero expansion summand. Contract
each axis forest separately. In graph \(j\) this leaves \(s_j=r_j+1\)
vertices, with the diagonal rows now edges. A summand is nonzero exactly
when its two complementary sets of diagonal rows are trees in the two
graphs. It has absolute value one. Thus the determinant has absolute
value at most \(\min(\tau_1,\tau_2)\le\sqrt{\tau_1\tau_2}\). A zero \(r_j\)
gives at most one summand. Otherwise both graphs are connected and we may
replace loops independently by nonloop edges for upper bounds on their
tree counts.

Here is a self-contained determinant estimate for a connected loopless
multigraph with \(s=r+1\ge2\) vertices, \(d\) edges, degrees \(D_v\) and
Laplacian \(L\). Put
\[
 \rho=\sqrt{27/8},\qquad H=8/3,\qquad c=\log H-1 .
\]
For any \(\lambda>0\) I get
\[
 \boxed{\ \log\det(L+\lambda I)
       \ \le\ d\log\rho+c(s-d/2)+\lambda s/H .\ } \tag{1}
\]

### Proof of (1)

Write \(a\) for a directed edge and \(\bar a\) for its reversal. Use
subscripts \(a^-,a^+\) for its tail and head. Define
\[
 q_a=\left(\lambda+D_{a^-}-
            \sum_{b^+=a^-,\ b\ne\bar a}q_b\right)^{-1},
 \qquad h_v=\lambda+D_v-\sum_{b^+=v}q_b .
\]
Simultaneous iteration from zero is increasing and bounded by
\(1/(1+\lambda)\), hence supplies a solution with \(0<q_a<1\). Then
\(h_v>0\) and \(h_{a^-}q_a=1-q_aq_{\bar a}\). The matrix
\[
 B_{ab}=q_a\,\mathbf1_{\{b^+=a^-,\ b\ne\bar a\}}
\]
is nonnegative. On \(y_a=1-q_a>0\) it satisfies \(By=y-\lambda q<y\).
After diagonal conjugation by these entries its maximum row sum is
strictly less than one. Thus
\(\det(I-B)=\exp(-\sum_{k\ge1}\operatorname{tr}(B^k)/k)\le1\).

Let \(Q=\operatorname{diag}(q_a)\), let \(P\) interchange reverse edges,
and put \(T_{av}=\mathbf1_{a^-=v}\), \(U_{va}=\mathbf1_{a^+=v}\).
Factoring \(I-B=I+QP-QTU\) and using the identity
\(\det(I-XY)=\det(I-YX)\) gives
\[
 \det(I-B)=\prod_{e=\{a,\bar a\}}(1-q_aq_{\bar a})
                   \frac{\det(L+\lambda I)}{\prod_v h_v}.
\]
Indeed the \(a\)-entry of \((I+QP)^{-1}QTf\) is
\((f_{a^-}-q_{\bar a}f_{a^+})/h_{a^-}\).
Consequently \(I-U(I+QP)^{-1}QT=(L+\lambda I)\operatorname{diag}(1/h_v)\).

For an edge \(e=\{a,\bar a\}\), set
\[
 x=\frac{1-q_{\bar a}}{h_{a^-}},\qquad
 y=\frac{1-q_a}{h_{a^+}}.
\]
Then \(x=q_a(1-q_{\bar a})/(1-q_aq_{\bar a})\), likewise for \(y\),
and \(x+y<1\). Summing the quantities at all ends incident to \(v\)
gives \(1-\lambda/h_v\). Therefore
\[
 \log\det(L+\lambda I)
 \le\sum_e F(x,y)+\sum_v\frac{\lambda}{h_v}\log h_v,
\]
where
\[
 \begin{aligned}
 F(x,y)&=x\log h_{a^-}+y\log h_{a^+}-\log(1-q_aq_{\bar a})\\
 &=g(x)+g(y)-(1-x-y)\log(1-x-y),\\
 g(x)&=-x\log x+(1-x)\log(1-x).
 \end{aligned}
\]
The substitution uses \(q_a=x/(1-y)\). At fixed \(t=x+y<1\) the
maximum is at \(x=y=t/2\), since the derivative in \(x\) is
\(\log(y(1-y)/(x(1-x)))\) and has the sign of \(y-x\).
The resulting function \(F(t/2,t/2)\) is concave for \(0<t<1\), since
\(g''(t/2)<0\). Its value and derivative at \(t=1/2\) are
\(\log\rho\) and \(c\). The tangent bound summed over the edges leaves
\[
 d\log\rho+c(s-d/2)+
       \sum_v\lambda\frac{\log h_v-c}{h_v}.
\]
The last quotient is at most \(1/H\), with equality at \(h_v=H\).
This proves (1).

### Extracting the tree count

The \(r\) positive Laplacian eigenvalues have product \(s\tau\) and
sum \(2d\). By convexity of \(\log(1+\lambda/x)\) on positive \(x\),
\[
 \det(L+\lambda I)\ \ge\
 \lambda s\tau\left(1+\frac{\lambda r}{2d}\right)^r.
\]
Take \(\lambda=2H/s\) separately for each contracted graph. The average
of \(s_j-d/2\) is one. Also the function
\(x\log(1+(H/d)x/(x+1))\) is convex on \(x>0\), with second derivative
\[
 \frac1x\left((1+x)^{-2}-(1+(1+H/d)x)^{-2}\right)>0 .
\]
Averaging the two logarithmic estimates at \(r_1+r_2=d\) therefore gives
\[
 \sqrt{\tau_1\tau_2}
 \ \le\ \rho^d\frac{e}{2}
             \left(1+\frac{8}{3(d+2)}\right)^{-d/2}.
\]
The right-hand prefactor of \(\rho^d\) is at most \(1/\rho\) for
\(d\ge8\). At eight this is the inequality \(e\rho/2<(19/15)^4\).
The denominator increases since \(d\log(1+H/(d+2))\) does, by
\(\log(1+z)\ge z/(1+z)\). For \(3\le d\le7\) the central binomial
bounds \(3,6,10,20,35\) are all below \(\rho^{d-1}\). At \(d\le2\)
the admissible part is one. Thus \(|A|\le\rho^i\). This proof uses
no external spanning-tree extremal result.

## Seven edges and the degree-six cutoff

For \(d\le6\), the ordinary Laplacian bound in the paper gives at most
16, whose largest admissible order is 13. At \(d=7\) the only admissible
order above 19 left by the bound 24 is 23. Suppose it occurs. The chosen
basis determinant has absolute value 23, since 23 divides it. The
smaller contracted rank must be three, as rank two gives
\((14/2)^2/3<17\). Thus this graph has four vertices. It must be
\(K_4\) with one edge doubled.

Indeed a loop leaves at most six usable edges. If a pair is missing,
think of the graph as a weighted four-cycle with one diagonal of
multiplicity \(b\) and cycle-edge multiplicities averaging \(a\), where
\(4a+b=7\). Trees avoiding that diagonal contribute at most \(4a^3\)
by averaging two multiplicities at a time in the elementary symmetric
polynomial of degree three. Trees using the diagonal contribute at
most \(4a^2b\) by the arithmetic-geometric mean applied to the two
sums of weights at the other vertices. Thus the total is at most
\(4a^2(7-3a)\le5488/243<23\).

The doubled \(K_4\) has 24 spanning trees. Exactly 23 must have complements
which are trees in the other graph, by parity of the signed determinant.
Represent this complement condition by a binary matrix \(N\) of size
\(3\times7\) whose rows form a basis for the kernel of the other graph's
reduced incidence matrix modulo two. A three-set is a basis of \(N\)
exactly when its complement is a tree, since projection of the kernel
onto the three coordinates must be injective.

Omit either copy of the doubled edge. Of the 16 trees of the resulting
\(K_4\), at least 15 are bases of the corresponding six columns of \(N\).
Every pair of edges extends to at least three trees. The six columns
are therefore distinct and nonzero. Among six distinct nonzero vectors
in \(\mathbb F_2^3\) there are four dependent triples, each vector
appearing twice. For a fixed vector there are five possible partners,
with just one sum equal to the missing nonzero vector. The same counts
hold for the four triangles of \(K_4\). These two triple families cannot
differ by just one replacement because their incidence counts at each
edge agree. Thus all 16 trees are bases. Applying the argument with
both omissions shows all 24 complements are trees, a contradiction.

## What this implies for arithmetic extraction

At degree five the only nontrivial admissible orders are \(5,7,11,13\),
each giving just \(g_p=|G[p]|\). At degree six **in a connected
coefficient** we have \(|A|\le19<5^2\). At \(i=7\) already
\(\rho^7<5^3\), and \(\rho<5\), so every \(i\ge6\) has
\(|A|<5^{i-4}\). Since \(5^{w(A)}\le |A|\), no such term can reach
effective degree four. The same conclusion holds using the original
bound \(24\) at six and \(2e^{-1/16}\) in place of \(\rho\).

Consequently for \(m=9,10\) the difference between the leading
elementary-\(p\) coefficient at degree four and the generic one is
exactly \([u^5 g_p]C_m\), because the filtration forbids arithmetic
in their ordinary degree four. Terms with \(m\ge11\) cannot contribute
arithmetic at ordinary degree five. At smaller \(m\), lower-order
arithmetic must be retained, as in the partial-count computation.
An exponential product at degree six can contain \(g_5^2\) from two
copies of the wheel, of effective order four. Thus the extraction must
take place **before** exponentiating, as done in the scripts.

## A shorter sum for the leading even coefficients

There is a closed evaluation of **all** the joins and bridge masks in
[the even rule](../proofs/even.md). Let \(Q_j(K)\) count its labelled
simple pieces on \(2j\) vertices, \(j\ge2\), summed over colors. Neither
orientations nor stress scalars are counted. Then
\[
 \boxed{\displaystyle
 L_{2h}(K)=-\frac{(2h-1)!}{8h+1}
 [t^h]\left(1+3t+
 \sum_{j=2}^h\frac{(-1)^{j+1}Q_j(K)}{(2j-1)!}\,t^j
 \right)^{8h+1}.} \tag{2}
\]
The counts of edges in the separate colors are unnecessary. This
provides a check on the tree enumeration in the existing script.

### The block sum

At a final block with \(a\) pair legs and \(b\) singleton legs, the
signed weight of connected refinements with bridge set **exactly**
\(S\subseteq[a]\) is
\[
 (-1)^{|S|} w(a,b),\qquad
 w(a,b)=(-1)^{b-1}\frac{2^a(2a+b-1)!}{(a+1)!}.
 \tag{3}
\]
To see this, first require a set \(T\) of bridges, allowing additional
bridges. If a pair outside \(T\) exists, interchange its endpoints by
multiplying the permutation of the block by their transposition. Use
its cycles as the parts of the refinement, so its sign and number of
choices give exactly the Möbius weight. Connectivity is transitivity
under this permutation and the transpositions for the pair legs. After
deleting any one leg in \(T\), these generated orbits are also unchanged
by the multiplication since the toggled transposition is still among
the generators. Hence the conditions persist while the sign reverses.
Only \(T=[a]\) can have nonzero weight. Boolean inversion gives a factor
\((-1)^{a-|S|}\) times this last weight.

With all pairs bridges, their graph is a tree on \(a+1\) parts. When
\(a=0\) the sole part gives (3) directly. For \(a\ge1\), temporarily
label the parts. Give part \(i\) degree \(k_i+1\) and \(b_i\) singletons.
The tree count by the Prüfer word is \((a-1)!/\prod k_i!\).
Assign the pair labels and their ends in \(2^a a!\) ways and distribute
singleton labels in \(b!/\prod b_i!\) ways. The unsigned part weights
are \(\prod(k_i+b_i)!\). Dividing out the temporary labels, the
unsigned total becomes
\[
 \frac{2^a a!(a-1)!b!}{(a+1)!}
 [x^{a-1}y^b](1-x-y)^{-a-1}
 =\frac{2^a(2a+b-1)!}{(a+1)!}.
\]
Its sign is \((-1)^{a+b-1}\) because there are \(a+1\) parts.
This proves (3).

In particular all admissible bridge choices can be summed at the
pieces. Each two-row piece contributes \(1-4=-3\), independently of
the joins, and every larger piece contributes one. The remaining block
factor is \(w(a,b)\).

### Rooting the incidence tree

Use exponential generating functions on the row labels, with \(z^j\)
marking \(2j\) rows and denominator \((2j)!\). Put \(c_1=-3/2!\),
\(c_j=Q_j/(2j)!\) for \(j\ge2\). Let \(p_j,l_j\) be the total numbers
of pair and singleton legs at a piece. They are \(4,0\) at \(j=1\)
and \(3j,2j\) otherwise. Always \(2p_j+l_j=8j\).

Let \(A,B\) be the series for a piece with the leg to its parent block
specified to have one fixed color and to be respectively a pair or a
singleton. Let \(U,V\) be the series for a block with a given parent
leg of the same two types. All four colors give equal series because
the color symmetries preserving the scalar test act transitively. The
piece's other legs are distinguished by their rows. Averaging the number
of choices for the parent leg over colors now gives
\[
 A=\frac14\sum_{j\ge1}p_j c_j z^j U^{p_j-1}V^{l_j},\qquad
 B=\frac14\sum_{j\ge2}l_j c_j z^j U^{p_j}V^{l_j-1}.
\]
The children of a block are unordered. Their contributions are
\[
 (U,V)=\sum_{a,b\ge0}
 \big(w(a+1,b),w(a,b+1)\big)\frac{A^a B^b}{a!b!}.
\]
Write \(C(x)=\sum_{a\ge0}\binom{2a}a x^a/(a+1)=1+xC(x)^2\) and
\(x=2A/(1+B)^2\). Summing (3) first over \(b\) gives
\[
 V=C(x)/(1+B),\qquad U=-C(x)^2/(1+B)^2=-V^2 .
\]
The second identity uses \([x^a]C(x)^2=[x^{a+1}]C(x)\).
Thus \(V=1-BV+2AV^2\), giving
\[
 1-V=BV+2AU=\sum_{j\ge1}2j\,c_j z^j U^{p_j}V^{l_j}
            =\sum_{h\ge1}L_{2h}\frac{z^h}{(2h-1)!}.
\]
The last equality roots the incidence tree at the piece containing
a **marked row**, with \(2j\) choices of that row. Substitution of
\(U=-V^2\) gives \(V=\phi(zV^8)\), where \(\phi\) is the series in
parentheses in (2), extended to all \(j\). Lagrange inversion at
\(Z=z\phi(Z)^8\) gives
\[
 [z^h]V=\frac1h[t^{h-1}]\phi'(t)\phi(t)^{8h}
        =\frac1{8h+1}[t^h]\phi(t)^{8h+1},
\]
proving (2).

## A filtration at the first possible effective degree

Here is an additional consequence. Write \(w_p(A)=\dim A[p]\), put
\(\ell_m=\lceil m/2-1\rceil\), and take \(p>3\).
In \(C_m\) the terms with \(i-w_p(A)=\ell_m\) can be obtained directly
from the connected unsplit equality systems \(\pi\) having rank \(m+\ell_m\) over
\(\mathbb F_p\) and admitting row coverage over its algebraic closure.
Their weights are the ordinary partition weights. For even \(m\),
\[
 [u^i h_A]C_m\ne0,\quad i-w_p(A)=\ell_m
 \quad\Longrightarrow\quad
 w_p(A)\le\left\lfloor\frac{m}{s_p}\right\rfloor ,
 \tag{4}
\]
where \(s_p\) is the smallest size of a simple cubic piece that works
modulo \(p\) and fails over the rationals. The right side is zero when
no such size exists.

### Why a row invisible in characteristic \(p\) costs extra rank

Consider a connected pattern \(\pi\) with \(e\) comparisons, and suppose
it admits a stress \(\beta\) covering all rows in **some** admissible
finite abelian group. Let \(J\) be the set of rows nonzero somewhere
on the \(\mathbb F_p\)-stress space, and \(R\) its complement. Suppose
\(t=|R|>0\). Restrict the blocks to \(J\), omitting empty intersections.
Let \(\alpha\) be the number of connected components of this restriction,
with \(\alpha=0\) when \(J\) is empty.

Restriction to \(J\) is an isomorphism of the characteristic-\(p\)
stress spaces, since rows in \(R\) are identically zero and all
restricted stresses extend by zero. The rank on \(J\) is at least
\(3|J|/2-\alpha\) by the connected covering argument applied to its
components over an infinite extension. The rank on **all** rows is
exactly this restricted rank plus the number \(e'\) of comparisons
removed.

Now count \(2e'\) against the at least \(3t\) nonzero incidences of
\(\beta\) on \(R\). A block entirely in \(R\) of size \(l\ge2\)
contributes \(2(l-1)\ge l\), and a singleton has zero stress. A block
meeting \(J\) and using \(l\) rows of \(R\) contributes \(2l\), leaving
at least \(l\) after charging the nonzero incidences. Each component of
\(J\) has at least one such crossing incidence by connectivity. If it
has exactly one, that incidence must have zero stress. Indeed sum the
row equations of \(\beta\) on this component, use the block sums, and
only that one outside incidence times its direction survives. Thus there
are at least **two** unused units per component of \(J\). This proves
\[
 2e'\ge3t+2\alpha,\qquad
 r_p(\pi)\ge 3|J|/2-\alpha+e'\ge3m/2.
\]
The latter exceeds \(m+\ell_m\), including for odd \(m\).

### Recovering the first layer from actual groups

Fix an arbitrary admissible \(G_0\) and use
\(G=G_0\oplus(\mathbb Z/p)^k\) as \(k\to\infty\). By the preceding
argument, any connected pattern without row coverage over
\(\overline{\mathbb F}_p\) either never contributes or has rank too high
to survive after multiplication by \(n^{\ell_m}\). For patterns admitting
that coverage, \(r_p\ge m+\ell_m\). A random choice of the \(k\) scalar
stresses misses a given row with probability at most \(p^{-k}\).
Thus at equality in rank, asymptotically every stress on \(G_0\)
contributes with the full elementary factor. Writing \(r\) for the
rational rank and \(A_\pi\) for the admissible part of the unsplit
Smith quotient, the limiting contribution is
\[
 w(\pi)\,|G_0|^{r_p-e}\#\{\text{stresses on }\widehat{G_0}\}
   =w(\pi)\,|G_0|^{r_p-r} h_{A_\pi}(G_0).
\]
Here the stress count follows from Smith reduction of the transpose,
and \(r-r_p=w_p(A_\pi)\). On the other hand applying the known
filtration term by term gives precisely the limit
\(\sum_{i-w_p(A)=\ell_m} [u^i h_A]C_m\,|G_0|^{\ell_m-i}h_A(G_0)\).
Independence on all base groups \(G_0\) identifies the two finite sums.

For even \(m\) use the closure from the characteristic-\(p\) diagram
rule. Adding its equalities can only increase the rational rank of
\(\pi\). The closure rank over either field is the sum of the ranks of
its pieces plus one per join, by translation. A simple piece has at
most one stress dimension. The two-row piece has exactly two over both
fields. The only increase in rational rank comes from simple pieces
failing the rational scalar test. They are disjoint on the rows, proving
(4).

### The full Smith group on this layer

One can recover the arithmetic group of each such refinement without
taking a Smith form of the board equations. Work over \(R=\mathbb Z[1/6]\).
For each simple piece propagate a formal scalar \(t_i\) on a spanning
tree using the local relations. On every other edge keep the current
computed at one chosen end, assigning its negative at the other. Each
resulting pair value is a unit multiple of \(t_i\). The discrepancies
on the remaining ends impose exactly \(d_i t_i=0\), where \(d_i\) is
their scalar gcd with factors of two and three discarded. Set \(d_i=0\)
if all discrepancies vanish. In particular \(p\mid d_i\) for every
exceptional piece with nonzero \(d_i\).

For any admissible finite abelian group the stresses of a refinement
are still given by matching piece values to block circulations and
imposing those discrepancy equations. Indeed the leg-sum proof by
cutting the tree works over this group. The local cubic relations have unit coefficients on their
support, so the scalar propagation is exact after requiring the
discrepancies to vanish.

Temporarily omit the discrepancy equations. Let \(E\) be the matching
matrix, using two free parameters on each two-row piece and fundamental
cycle parameters on each block. Each pair leg gives a single equation.
The forest proof of independence applies over every field of
characteristic zero or greater than three. It only uses that the formal
simple-piece evaluations are nonzero, the two-row evaluations are
pairwise independent, and the block evaluations vanish precisely at
bridges. Hence \(E\) has unit Smith factors over \(R\). Its kernel is
free of rank \(e-r_p\), and the same parametrization works over every
admissible group. On this kernel denote the linear form for \(t_i\)
by \(f_i\).

For every subset \(S\) of pieces with \(d_i\ne0\), the rank of the
\(f_i\) for \(i\in S\) is the same over all these fields. To prove
this, impose \(t_i=0\) on those pieces before matching. Remove singleton
legs, which give no equations, and root each remaining tree. Each
subtree allows either all values or just zero at its parent leg.
The dimension of the solutions at a prescribed allowed value is
constant. Compute both data inductively from the children. At a node
set to zero the leg evaluations whose child requires zero, then test
whether the parent evaluation vanishes on the resulting subspace.
The local ranks are field-independent for every set of legs. This
holds immediately at either kind of piece. At a block, forcing given
legs to vanish leaves the circulation space after deleting those edges,
whose dimension is determined by the edge, vertex and component counts.
The subtree fiber dimensions add to the local fiber dimension. This proves
the assertion by computing the dimension of the simultaneous kernel.

For a prime \(q>3\), sort the pieces with nonzero \(d_i\) by increasing
\(v_q(d_i)\). Keep each \(f_i\) independent of the previously kept
forms over \(\mathbb Q\). The kept forms have full row rank modulo \(q\),
so they can be used as coordinates over \(\mathbb Z_{(q)}\). A discarded
form is a linear combination of earlier kept forms over that ring, and
its equation is redundant on any \(q\)-group because its valuation is
at least theirs. Consequently the \(q\)-primary elementary divisors of
\(A_\pi\) are precisely the nonunit \(q^{v_q(d_i)}\) for the kept forms.
This follows by counting stresses on arbitrary \(q\)-groups in the
new coordinates and comparing with the transpose Smith formula.
In particular
\[
 |A_\pi|\mid\prod_{d_i\ne0}d_i,\qquad
 \exp(A_\pi)\mid\operatorname{lcm}_{d_i\ne0} d_i
\]
with empty product and lcm equal to one. If just one piece fails the
rational test then \(A_\pi\) is cyclic of order exactly its \(d_i\).
Indeed \(f_i\) is nonzero, since the original covering stress over
\(\overline{\mathbb F}_p\) is nonzero on that piece.

## Review of the even rule and numerical checks

I checked the classification including the following potential points
of failure.

* A chosen covering stress may require an infinite field extension. This
  does not change ranks or the incidence coordinates that are identically
  zero. The final cubic test has at most one dimension, so its success
  descends to the base field.
* In the relative rank bound the contraction of a nonempty set of old
  rows keeps every original color to that set available. Those comparisons
  can be used in both orders. A connected component of the outside graph
  with its root restored has no cut vertex. In particular, deleting any
  outside vertex still leaves paths to the root by the original no-cut
  property. Thus each new row supplies at least three pivots across the
  two orders, including for a one-row component. This argument also
  works modulo comparisons forced on the old rows.
* At a minimal support with the old rows pinned, an independent second
  stress can first be made zero at the designated pin. Cancelling another
  entry then preserves the pin. Thus the stress dimension is one, and the
  rank bound permits only two pins of one color. Combining them to a
  pair gives both a nonzero equilibrium and a forced equality. The single
  new comparison to the old rows realizes the entire permitted rank
  increase. The construction only needs comparisons forced by the target
  until the very last rank equality.
* In a two-edge cut of a trivalent piece the two colors agree and both
  endpoints on each side are distinct. The dot product argument shows
  equality of the two cut labels on every solution. For simple pieces
  surviving every such deletion, deleting any two vertices leaves a
  connected graph by the cubic degree count. Subtracting a multiple of
  the unique stress therefore rules out any extra forced comparison.
  Across a join, translations perpendicular to the joined direction and
  then arbitrary independent solutions on the two sides exclude all
  other new equalities. Deleting one block separates rows in different
  pieces precisely when it lies on their path in the incidence tree.
* At a refined block a bridge vanishes on every circulation. The matching
  equations between piece stresses and block circulations remain independent.
  In a putative dependency each participating simple piece needs at least
  two legs and a two-row piece needs at least three. Deleting the bridge
  legs leaves at least two on every such piece. At a block every remaining
  evaluation is nonzero on some circulation, forcing at least two there
  too. This contradicts finiteness of a nonempty forest. This is the
  step ensuring that the bridge test recovers full rank.

In [even.py](../experiments/even.py) each set of joins is a hypertree on
ordered pieces. Two identical nontrivial joins would already give a
cycle. Replacing each join by the star rooted at its first member tests
connectivity, with the prescribed total edge count enforcing acyclicity.
A two-row piece of join degree \(d\) with no bridge so far has \(4-d\)
unused pairs, giving the factor \(1-(4-d)=d-3\) after taking out their
common sign. The factorials in the unordered type sum remove permutations
only among equal types. In [even_cubic.py](../experiments/even_cubic.py)
a given breadth-first array has one preimage per automorphism, since
all labellings producing that array respect its discovery order. Scaling
the root by \(2^m\) suffices for all divisions on a discovery path.
The discrepancy gcd test detects existence of a nonzero scalar assignment
in each requested characteristic. A simple cycle can even use
\(|j|\le\lfloor m/2\rfloor\) in the signed power \(2^j\), as explained
in [the earlier arithmetic review](referee_arithmetic.md).

The new Lagrange section of [even.md](../proofs/even.md) agrees with the
independent derivation (2) after \(t=w^2\). In its block proof the
components after cutting prescribed bridges have distinct endpoints
from the cut edges, giving the required individual singleton labels.
The direct transposition involution above is another proof of the same
vanishing. The partial derivative \(xP_x\) only marks the root piece's
rows, giving the correct factorial. The power extraction in
[lagrange.py](../experiments/lagrange.py) uses \(4m+1\) factors,
and all 30 stored comparisons and bridge tests passed.

### Independent enumeration over all characteristics

[The separate C++ check](../experiments/index_audit.cpp) assigns the
colors **during** discovery. Choose the root label first. Process vertices
in discovery order, visiting the three participating colors in increasing
order. Each new edge goes to an eligible later vertex already seen or
the next new name. For every fixed root and labelled graph this traversal
is unique. Conversely assign the remaining names to the nonroot labels
arbitrarily. Thus the multiplier is \((m-1)!\), times four to undo the
choice of omitted root color. No enumeration of graph isomorphisms is
needed.

For the cut test use as binary cycle basis the fundamental cycles of the
discovery tree. Each nontree edge gets its own bit. Taking the XOR of
these bits across a rooted subtree gives the column of its parent edge,
since each internal nontree edge contributes twice. A zero column or two
equal columns gives exactly a cut of size one or two. Indeed the binary
cycle space is the kernel of the incidence matrix, and its orthogonal
complement is the row space of cuts.

The four local equilibrium vectors are hard-coded in the order of the
omitted color. The search keeps the gcd of **all** non-tree discrepancies,
stripping only factors of two and three. Each remaining prime divisor
works, and gcd zero works in every characteristic. All integer currents
are bounded by \(2^{2m}\) for \(m\le12\). The labelled totals, even at
twelve rows, fit in signed 64 bits, with growth checked before addition
and multiplication. The [Python check](../experiments/index_audit.py)
uses the multinomial expansion of (2), comparing every generic piece-size
partition, the six columns of totals through ten rows, and all 30 leading
entries. The generic twelve-row value also agrees with
[lead12.out](../experiments/lead12.out).

| Rows | Characteristic | Labelled simple pieces | Leading connected term | Change from generic |
|---:|---:|---:|---:|---:|
| 2 | generic | 0 | -3 | 0 |
| 4 | generic | 24 | -408 | 0 |
| 6 | generic | 6240 | -269760 | 0 |
| 8 | generic | 3286080 | -439387200 | 0 |
| 8 | 5 | 3447360 | -439225920 | 161280 |
| 10 | generic | 4395202560 | -1343579892480 | 0 |
| 10 | 5 | 4801628160 | -1342592858880 | 987033600 |
| 12 | generic | 10472092646400 | -6651794788531200 | 0 |
| 12 | 5 | 11962745625600 | -6644019634560000 | 7775153971200 |
| 12 | 7 | 10477201996800 | -6651789679180800 | 5109350400 |

Every prime \(p>3\) absent at a size in the table gives the generic
value there. Hence \(s_5=8,\ s_7=12,\ s_p\ge14\) for \(p\ge11\).
By (4) the leading terms up to twelve rows have \(w_p(A)\le1\).
Together with the small-degree index bounds this yields, for constants
independent of the board,
\[
 \begin{aligned}
 [u^5]C_{10}/10!&=\text{constant}+272g_5,\\
 [u^6]C_{12}/12!&=\text{constant}+16232g_5+(32/3)g_7.
 \end{aligned}
\]
The second conclusion needs a further argument such as (4), because
the original index bound alone permits order 25 at degree seven.
These statements concern the indicated connected coefficients only.

To reproduce the checks, run the following from the project root.

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -pedantic experiments/index_audit.cpp -o /tmp/tq-index-audit
/tmp/tq-index-audit 12 | python3 experiments/index_audit.py
python3 experiments/lagrange.py experiments/cubic.csv
~~~
