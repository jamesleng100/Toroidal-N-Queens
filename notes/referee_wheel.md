# Independent referee report on the arithmetic terms

I checked [the wheel appendix](../paper/wheel.tex), [the first coefficients](../paper/corrections.tex), [the connected expansion](../paper/expansion.tex), and the arithmetic refinement in [the factorial report](referee_factorial.md), including its use in [the factorial bound](../paper/factorial.tex). I found no counterexample or missing case. In particular the third cyclic coefficient is \(c+2\gcd(n,5)\), and the uniform second-order correction for arbitrary admissible abelian groups is correct. This review concerns the local expansion and takes the analytic localization estimate as input.

There are two useful improvements. One can dispense with the entire classification of cubic graphs. Also, the bound on divisibility tests at order \(j\) can be reduced to
\[
 d\le F(j+1),\qquad F(s)=\binom{s}{\lfloor s/2\rfloor}.
\]
This is smaller than \(F(\lfloor3j/2\rfloor)\) for every \(j\ge4\). At \(j=1\) both bounds exclude every nontrivial admissible divisor. In particular at order four only divisibility by five and by seven can enter. No prime square or product of two distinct admissible primes can enter through order five.

## The minor bound and the ranges of ranks

For an attack system \(S\) put \(L_S=(\mathbb Q S)\cap\mathbb Z^{2v}\). Its index means \([L_S:\mathbb Z S]\). A rational basis selected from \(S\) has the same saturation and index a multiple of the original one. The minor argument in the draft is sound. Once the columns are fixed, a fixed number of the diagonal rows must supply their \(x\) part. Each resulting determinant is zero or a signed product of two incidence minors, each of absolute value at most one. The substitution \((x,y)\mapsto(x+y,x-y)\) followed by dividing the originally diagonal rows by two gives an equivalence over \(\mathbb Z[1/2]\). This preserves all odd elementary divisors, including their exponents. With \(a\) axis rows and \(r-a\) diagonal rows in a basis, the odd index is at most
\[
 \min(F(a),F(r-a))\le F(\lfloor r/2\rfloor).
\]
In particular, writing \(A\) for the torsion group after removing the 2- and 3-primary parts, one has
\[
  5^{w(A)}\le |A|\le F(\lfloor r/2\rfloor).
\]
For \(r\le7\) there is no nontrivial \(A\). For \(r=8,9\) the only nontrivial possibility is \(\mathbb Z/5\). Thus neither a higher prime power nor two independent factors can be hidden in a single rank drop at these degrees.

For every \(r\ge10\), the effective order \(r-w(A)\) is at least nine. At \(r=10\) use \(F(5)=10<25\). Each increment of \(r\) increases the upper bound for \(|A|\) by a factor at most two, so \(F(\lfloor r/2\rfloor)<5^{r-8}\) persists. This can replace the final paragraph of the wheel proof. The original argument also works. Wheel rows obtained by paths in a color tree lie in the full row span over both fields. The two extra comparisons remain independent on the subspace where the five points coincide, on which the entire wheel span vanishes.

## A shorter proof of the classification

The following reduction can replace the first two parts of the appendix, using the minor bound above. Keep the five-vertex calculation and the final count.

1. Choose a rational basis of attack rows. It still has a rank drop modulo \(p>3\), since its rank there is bounded by the rank of the full system. Its rows of any one color form a forest. Within each color tree, changing to any spanning tree preserves the integral row lattice by summing signed rows along paths.

2. Discard isolated vertices. If a vertex is used in just one or two colors, make it a leaf in each of its active color trees and delete it with its incident rows. Both ranks drop by the number of these rows, since their coefficients on this vertex are independent over both fields. The rank defect persists. Every new color block is contained in an original color block. Continue until all remaining vertices use at least three colors. Rational independence is preserved throughout.

3. For the remaining \(v\) vertices and \(e\) rows,
\[
 8\le e\le\min(9,2v-2),\qquad 3v\le\sum_B |B|\le 2e,
\]
where only nontrivial blocks are counted. Hence either \((v,e)=(5,8)\) or \((6,9)\). At five vertices the possibilities are precisely the two in the appendix. The five-vertex argument therefore applies first. In particular **every** system on five vertices of rational rank eight with a rank drop must have a vertex used in four colors. Indeed no deletion of a nonisolated vertex is possible there by the rank-seven bound, so the wheel arises on these same five vertices.

4. At six vertices all blocks are pairs and each vertex has three distinct colors. The graph is connected, since two components would give rank at most \(12-4=8\). Rank nine allows a nonconstant rational solution, and some edge has different endpoints in this solution. Add a comparison of a second color on that edge. The rational rank rises to ten, and the modular rank is at most nine. The two comparisons now identify the endpoints over both fields. Collapse them, reducing both ranks by two. This gives a five-vertex system of rank eight with a rank drop. But every surviving vertex still has at most three active colors. In particular the merged vertex has lost the color of the contracted edge, since that color was used just once at each endpoint, and the added comparison disappears too. This contradicts step 3.

The proof uses no assumption of simplicity in step 4. The contracted edge cannot have a differently colored parallel edge because its endpoints were distinct in the rational solution. Collapsing can create loops or repetitions, which can be discarded.

The original reduction using modular coefficients is also valid. Edge coefficients on a forest with all vertex sums zero vanish by peeling leaves. Restriction to nonzero incidences in each tree keeps its modular zero-sum vector and selects a subspace of its rational row span. The different tree spans are in direct sum over the rationals because the original rows were a basis. This proves both properties needed from the restricted system.

I also checked the longer cubic proof as written. The primitive triples have a coefficient of magnitude two only at the lone axis in a triple with two diagonals. On a cycle the powers of two of a given sign occur only at transitions of the corresponding sense. In a square attaining absolute exponent two the two opposite pairs therefore force disjoint classes of unused colors. In \(K_{3,3}\) each such pair exhausts its two-color class at the common outside neighbor, leaving the last edge impossible. In the prism the outgoing matching coefficients sum to zero after weighting by directions. Two equal colors and a different third are impossible. For a common outgoing color normalized to \(X\), each internal incidence has magnitude one in its primitive triple, so the outgoing triple is proportional to a permutation of \((-2,1,1)\). Reduction preserves its distinguished entry for \(p>3\). This validates the lifting arguments.

## Checks on the wheel and its multiplicity

At five vertices rational rank eight means that all rational solutions are translations. Any nonconstant modular solution has distinct points. Imposing a coincidence that holds in such a solution and collapsing would give rank six on four vertices with a rank drop. In particular no two points share two colors.

For the triple block each of its three points has two further incident pairs and must meet both outside points. The outside points cannot be on the triple line. Normalizing the line to \(X=0\), each outside point \((a,b)\) gives the same set of heights \(b,b+a,b-a\). Since three is invertible, the two \(b\)'s agree, and the two first coordinates must be opposites. The assignment of heights then lifts with \(a=1,b=0\) over the rationals.

With just pairs, deleting the unique degree-four vertex leaves a simple two-regular graph on four vertices. The table of edge equations in the appendix is correct. In the alternating case the closing factor is \(2^{i+k}+2^{j+\ell}\). The only value with any prime divisor above three is five. In rim order \(XS,YS,YD,XD\), the two valid color lists are respectively \(D,X,S,Y\) and \(Y,D,X,S\). Each gives a properly colored wheel. Over an arbitrary admissible group, the center is free and the only residual constraint is \(5c=0\), with the other coordinates fixed by \(c\). The probability is \(n^2|G[5]|/n^{10}=u^8g_5\). For \(c=1\) modulo five, the two triples \((a,b,d)=(-2,1,-2),(-1,2,2)\) show that neither missing pair attacks. Distinctness excludes second colors on the prescribed pairs. Thus any extra internal comparison kills the modular freedom.

After rationally identifying the five vertices, two comparisons involving outsiders are independent unless their unordered pairs and colors coincide. The same assertion holds over every field in question. With at most one extra rank, joining an outsider to two different blocks of the same wheel color forces an extra internal comparison by transitivity. The remaining options are exactly a single attachment or an isolated outside pair. Each gives a factor \(u\), also for noncyclic groups. Only the five original vertices have at least three active colors. There is no second choice of wheel in an extension.

The labeled multiplicity is \(\binom m5\cdot5\cdot4!\cdot2\) with no rotation or reflection divisor, since spokes are distinguished by color. The eight pair blocks give weight \(+1\). Attaching to a block of size \(b\) multiplies the weight by \(-b\). The block sizes in each color sum to five including the singleton, so the sum is \(-20\) per outsider. A new outside pair contributes \(-4\) after summing colors. This verifies both coefficients in the proposition.

## Cancellations and interpretation

The elementary \(H_2,H_3,H_4\) counts require only that two and three be invertible. In the triple-intersection count the two exceptional choices \(b=2a,a/2\) are allowed and distinct for \(a\ne0\). The substitution gives \(C_2=-3+4u-u^2,\ C_3=48u+O(u^2),\ C_4=-408u+O(u^2)\). Since \(V_1(D)=3t^2\partial_t^2/2\), the first correction is \(-5t^2/2+8t^3-7t^4/2\), giving two at \(t=1\).

The separation lemma is valid on the full family of admissible groups. Varying a fresh prime-power summand separates the Laurent degrees. At a fixed degree the grid of multiplicities of cyclic primary summands distinguishes all source groups. Appending an elementary abelian summand then isolates each exponent \(r-\dim A[p]\), starting with the smallest. This justifies the filtration after equal terms have been collected. In particular an arithmetic term of ordinary degree \(i\) in \(C_m\) needs \(m\le2i\). The formal polynomial formula for \(W_m\) also agrees with zero when \(m>n\). Each summand then has either \(H_j=0\) or the factor \((1-nu)^4\) at \(u=1/n\).

In the numerator for \(W_6\), the part taken from \(H_5\) is subtracted with multiplier \(6(1-5u)^4\). Its arithmetic terms through degree nine are exactly \(g_5(1440u^8-28800u^9)\), matching \(H_6\). The log cannot mix a size-five component into size six because \(C_1=0\). Thus through ordinary degree three the only arithmetic contribution in the exponent is \(240g_5u^3t^5/5!=2g_5u^3t^5\). Products with positive-degree terms and operator corrections raise its degree. On cyclic boards the two values of \(a_3\) are \(c+2\) if \(5\nmid n\) and \(c+10\) if \(5\mid n\), including every power of five. The coefficient of \(\mathbf1_{5\mid n}\) is eight.

Uniformly on abelian groups, \(g_5\le n\), and degree ten in \(H_6\) has effective order at least nine. After division by \(u^6\) these latter terms cost \(O(u^3)\). The filtration handles all larger components. The only extra term needed through effective order two is therefore \(2g_5u^3\), giving the stated shift of two for elementary abelian 5-groups.

## A stronger bound on all arithmetic data

The argument in the factorial report giving \(F(\lfloor3j/2\rfloor)\) is correct. In particular, in a contributing product of \(W\)'s in the logarithm the sum of numerator ranks is at most \(m+i\), and the filtration gives \(m\le2i\) for a surviving nontrivial \(h_A\). The following improvement uses the connected equalities directly.

**Contraction.** For an attack system of rational rank \(r\) on \(v\) vertices with \(h\) connected components, including isolates, the odd part of its index is at most
\[
 F(r-v+h). \tag{1}
\]
First take a connected system. If \(r<2v-2\), choose an edge with distinct endpoints in a nonconstant rational solution as in step 4 above. Add a second color on it, choosing one whose determinant with the first is \(\pm1\), always possible. The new row \(f\) is rationally independent of the old system \(S\). Consequently
\[
 L_S/\mathbb Z S\longrightarrow L_{S\cup\{f\}}/(\mathbb Z S+\mathbb Z f)
\]
is injective. An old saturation vector equal to an old lattice vector plus a multiple of \(f\) must have that multiple zero. Identifying the two endpoints now removes two unit pivots by integral row and column operations, preserving the new index. Equivalently use their coordinate differences as two variables, eliminate these variables with the two comparisons, and keep the remaining attack equations on the contracted graph.

The resulting connected system has parameters \(r-1,v-1\) and index divisible by the original one. The deficit \(2v-2-r\) has decreased by one. Iterate until the system is rigid, when its rank is \(2(r-v+1)\) in terms of the original parameters. The minor estimate gives (1) for a connected system. Multiply over components, using \(F(s)F(t)\le F(s+t)\) by binomial convolution. This proves (1).

**Applying (1) to each connected integral.** Fix a connected four-partition pattern on \(m\) vertices. Expand \(\mu^{\otimes m}\) and consider a term with \(t\) positions receiving \(\nu_0\). At each such position use two independent uniform board points \(P,Q\) and supply the four labels
\[
 X(P),\ Y(P),\ S(Q),\ D(Q).
\]
These have precisely the independent uniform law \(\nu_0\), since \(Q\mapsto(S(Q),D(Q))\) is invertible on every admissible group. This splits a vertex into two, assigning its axis incidences to the first and its diagonal incidences to the second. The resulting attack system on \(m+t\) vertices has \(h\le t+1\) components including isolates, since identifying the \(t\) split pairs recovers a connected graph. If its rational rank is \(r\), the term in \(C_m\) is a scalar multiple of \(u^i h_A\) where \(i=r-m\). Equation (1) gives
\[
 |A|\le F(r-(m+t)+h)\le F(i+1). \tag{2}
\]
This argument applies before any cancellation. In particular nontrivial \(A\) requires \(i\ge3\).

**Products.** The bound (2) survives multiplication for admissible orders. If \(i,k\ge3\), then
\[
 F(i+1)F(k+1)\le F(i+k+1)
\]
except at \(i=k=3\). Indeed \(F(s+2)/F(s)=4-2/(\lceil s/2\rceil+1)\) is nondecreasing. Thus the ratio of the right side to the left side is nondecreasing when either index increases by two. By symmetry the base cases besides the exception are \((3,4),(3,5),(4,4)\), giving \(60\le70,\ 120\le126,\ 100\le126\). At \((3,3)\), each admissible order at most \(F(4)=6\) is at most five, and \(25\le F(7)=35\). This permits induction on the number of nontrivial factors. Trivial factors with nonnegative degree and the operators \(u^a V_a(D)\) preserve the bound. Thus every \(A\) contributing at order \(j\) after the Gaussian is removed has order at most \(F(j+1)\).

Finally \(h_A(\mathbb Z/n)\) counts characters of \(A\) of order dividing \(n\), so grouping by exact order proves the asserted bound on divisibility tests. At fixed \(j\), primes \(p>F(j+1)\) and all powers of such primes have the same coefficient as any admissible integer free of primes through this cutoff. For smaller \(p\) the dependence on \(v_p(n)\) is through \(\min(v_p(n),\lfloor\log_p F(j+1)\rfloor)\), even for a test involving several primes. The bound controls individual tests. A period may be the least common multiple of many tests.

The factorial estimate on \(\sum_d|\lambda_{j,d}|\) in the draft's remark is consistent with this interpretation. Greedy cancellation works at fixed saturation and finite character, with at most the index many characters for a given basis. Indicator products take least common multiples and the coefficient norm is submultiplicative. At fixed Taylor degree \(j\), the absolute sum over \(m\) converges by \(O(4^{-m}(m/\rho)^j)\), justifying the passage to the coefficient norm at \(t=1\).
