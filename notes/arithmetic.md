# Verification of the arithmetic and numerical coefficients

Throughout this note $u=1/n$. The event of no repeated label among $k$ independent, ordered cells has probability $H_k$. Thus $n^{2k}H_k$ counts ordered placements and, for $k\ge1$, $n^{2k-2}H_k$ counts ordered placements whose first cell is fixed at the origin. We work first with the expressions $u^r\prod_d |G[d]|$ on all abelian groups of admissible order. On a cyclic board the factors become $\gcd(n,d)$. Specializing every such factor to one gives the **generic** polynomial $H_k^*$ valid for all sufficiently large primes. In a formula $g_j$ denotes $|G[j]|$ before specializing to cyclic groups.

## Three ways to compute partial counts

### Directly on a board

[verify_partial.py](../experiments/verify_partial.py) fixes the first point by translation. It takes one representative of each orbit of the second point under the actions
\[
 (x,y)\longmapsto (ax,ay),\ (y,x),\ (x,-y),\ (x+y,x-y)
\]
with $a$ a unit. The fourth transformation permutes the four directions up to factors of two. The orbit formula enumerates all compositions, since the last map squares to multiplication by two and conjugates signed coordinate permutations into signed coordinate permutations. The check uses the actual generated points, including nonunit coordinates on composite boards. The remaining $k-2$ points form a clique in the graph of nonattacking cells. The recursion keeps only larger candidate indices and intersects neighbor lists, counting each clique once. Multiplying by $(k-2)!$ restores the order.

The much smaller [interpolate.py](../experiments/interpolate.py) only counts triangles and four-cliques after fixing two points. It verifies the six-row data needed for the second correction, using the interpolation in the manuscript. Its only dependency is the Python standard library.

### Four directions by partitions

[partial_polynomials.cpp](../experiments/partial_polynomials.cpp) computes $H_0,\ldots,H_8$ as exact finite sums with arithmetic factors. The CSV field labelled **rank** is the exponent of $u$. It does not change when we take $n$ divisible by an exceptional prime. The column **gcd_factors** is a list of integers separated by multiplication signs. The number 1 in this column means a term without torsion. A row with coefficient $c$, rank $r$ and entries $d_i$ contributes $c u^r\prod_i g_{d_i}$.

For the first three columns $x,y,x+y$ use the partition expansion of injectivity. A partition with blocks $B$ has weight $\prod_B (-1)^{|B|-1}(|B|-1)!$. Use the orbits of the first two partitions under simultaneous label permutations and their interchange. This is an exact quotient, since the interchange preserves all equalities in $x+y$ and $x-y$. The program uses adjacent transpositions and the interchange, traverses the whole orbit, and multiplies by the number of distinct pairs reached. The third partition runs over its full range for each representative. Two rows tied in any two of these columns give a duplicate in $x-y$, hence the whole term is zero. Such triples can be discarded before the fourth-column calculation.


For the fourth column, require its first $k-1$ labels to be distinct. The event that the last repeats one of them is then a disjoint union. Recurse without an equality at the last label, and subtract the branches identifying it with each earlier label. This is exact inclusion-exclusion. It also stops a branch as soon as the equations force two of the remaining labels to be identical.

The equality computation starts with free variables for blocks in $x$ and $y$. The probabilities for those blocks contribute one power of $u$ per comparison. If a new equality has a coefficient which is a unit in every admissible group, meaning an integer of the form $\pm 2^i3^j$, solve for that variable and gain another power of $u$. The remaining variables stay freely uniform before imposing any deferred equations. Multiply all forms by the pivot and divide by the previous pivot, which are both units. This is fraction-free elimination. The divisions have assertions of zero remainder. If no such pivot exists, defer the equation and use ordinary integral row and column operations on the deferred system at the end. A diagonal form suffices. A nonzero diagonal $d$ contributes $u|G[d]|$. Factoring out two and three has no effect on these kernels on admissible groups.

If the current rank is the truncation limit, any further nontrivial comparison costs at least one more power. The branch therefore keeps just the no-additional-equality term if no nontrivial equation is pending. This truncation is by ordinary degree. The table at degree 14 is complete because the translation freedom bounds the rank by $2k-2$ for $k\ge2$.

An early implementation without the previous-pivot division produced large intermediate values. The overflow checks failed and those outputs were discarded. The final table uses the corrected division with assertions and signed integer overflow and division sanitizers. A separate run truncated at rank ten gives exactly the same coefficients through that rank. The sum of absolute weights on labelled rows is bounded by $(k!)^4$ by the cycle formula. The recursive fourth-column rule has at most $k!$ leaves per initial triple. The final accumulation uses signed 128-bit integers.

### Line intersection recurrence

[generic.cpp](../experiments/generic.cpp) uses an independent recurrence. When $r$ nonattacking centers have already been chosen, each excludes $4n-3$ cells. Two excluded crosses have intersection size 12. For three or more centers meeting at one point their incident directions are distinct, so the number of centers is at most four. For $\ell=3,4$ let $F_{r,\ell}$ be the success probability on $r$ cells where the first $\ell$ are sampled on prescribed distinct lines through zero, and all other cells are free. The symmetries and relabelling make the direction choice irrelevant. Counting an intersection by its point, its ordered centers and their directions gives
\[
 H_{r+1}=\big(1-4ru+(6r^2-3r)u^2\big)H_r
         -4(r)_3 u^3 F_{r,3}+(r)_4 u^4 F_{r,4}.
\]
Missing terms for $r<\ell$ are zero. Indeed each chosen center must fall on its assigned line with probability $u$, and $\binom r\ell(4)_\ell$ equals $4(r)_3$ or $(r)_4$ respectively.


To evaluate the generic $F_{r,\ell}$ take the first points on $x=0$, $y=0$, $x+y=0$, and if required $x-y=0$. Eliminate one coordinate at each pinned point. The forbidden equations are homogeneous linear forms on the remaining variables. Normalize projectively and keep one copy of each form. For a pivot variable write the forms using it as $x+L_i$ and the others as $V$. Given all other variables, count a forbidden pivot value only at its first occurrence. Writing $A(V)$ for the probability of avoiding all the listed zeros, we obtain the deletion rule
\[
 A\bigl(V\cup\{x+L_i\}_i\bigr)=
 A(V)-u\sum_i A\bigl(V\cup\{L_i-L_j:j<i\}\bigr).
\]
In dimension two, $k\ge1$ different homogeneous lines meet at zero, giving $1-ku+(k-1)u^2$. This and the one- or two-form cases are the base steps.

The field of 524287 elements is used to represent the incidence relations. The program checks primality. Every minor involved in testing ranks of the original attack equations, with at most 10 points including the incidence center, is bounded by $2^{18}$ using translation invariance and the row norms. This argument also applies to the pinned system by retaining the pin constraints before eliminating those variables. The recurrence is valid over arbitrarily large extensions of the field, since equality, distinctness and independence of its forms persist. It computes the polynomial of the arrangement over these extensions, with $u$ the reciprocal field size. By inclusion-exclusion and the bound on original minors this polynomial is the generic one in characteristic zero. The field size itself is never used as a numerical sample for interpolation.

[recurrence.py](../experiments/recurrence.py) retains integral equations for smaller instances. For the stored generic run, all 61 entries through $H_8$ at ranks at most eleven agree exactly with the partition table after setting every arithmetic factor to one.

## From partial counts to corrections

[asymptotic_coefficients.py](../experiments/asymptotic_coefficients.py) implements the signed binomial transform for $W_m$, the connected logarithm, and the operators $V_j(t\,d/dt)$ from the paper. It computes $C_m$ recursively by separating the connected component of the first row. It evaluates the operators in the falling-factorial basis from finite differences at $0,\ldots,2j$. The identity $(t\,d/dt)_{\underline k}=t^k d^k/dt^k$ explains the repeated operation of differentiating a polynomial and subtracting $3t$ times that polynomial after removing the Gaussian. All coefficients here are exact rational expressions.

[fast.md](fast.md) documents the second approach by active diagrams. It computes the two remaining generic entries of degree four at nine and ten rows and all entries of degree four at smaller sizes, including arithmetic corrections. [The even-size classification](../proofs/even.md) yields a separate check of the ten-row input. The [cross-check script](../experiments/check_coefficients.py) combines the two methods. The term at degree three is obtained in full from the eight-row partial table alone.


## Reproducing the fifth correction

The additional generic inputs at nine and ten rows come from [the first subleading calculation](sub10.md). For eleven and twelve rows see [the leading calculation](lead12.md) and the [tree argument](../proofs/even.md). The last two rows with nonconstant arithmetic coefficients are nine and ten. The difference between the minimum-rank weight over $\mathbb F_p$ and over $\mathbb Q$ is the coefficient of $g_p-1$ at ordinary degree five, by the filtration in the paper. In particular the field computation does not weight that difference by $p-1$ until the cyclic specialization.

Run the following from the repository root. The prime 524287 exceeds the Hadamard bound for these comparisons and represents the characteristic-zero calculation. The other four field computations test small-prime corrections.

~~~sh
set -e
for p in 5 7 11 13 524287
do
    g++ -O3 -Wall -Wextra -std=c++17 -DFAST_PRIME="$p" -DFAST_NINE_LEADING \
        -fsanitize=signed-integer-overflow,integer-divide-by-zero \
        -fno-sanitize-recover=all experiments/fast.cpp -o "/tmp/tq-fast9-$p"
    "/tmp/tq-fast9-$p" 9 > "/tmp/tq-char9-$p.csv"
    cmp "/tmp/tq-char9-$p.csv" "experiments/rank9-char$p.csv"
done
python3 experiments/check_coefficients.py --fifth
~~~

The last command checks overlaps and reconstructs the five coefficients using exact rational arithmetic. The ten-row input is obtained from [lagrange.out](../experiments/lagrange.out). The independent computation in notes/lead12.md uses the field table in [lead12-fields.csv](../experiments/lead12-fields.csv). No full-board counts are fitted. The direct search through order 25 and published counts at orders 29 and 31 are used only for comparison.

