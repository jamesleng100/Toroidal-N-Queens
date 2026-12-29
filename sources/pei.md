# Reading notes on Pei and the permutation problem

I used [Zhaochen Pei, Higher Gowers Uniformity of the Primes with Power Savings, v1](https://hexagonmath.org/pdf/2612.08435v1), including the technical appendices. This is a Hexagon identifier. The [landing page](https://hexagonmath.org/abs/2612.08435) also links to that version. The paper is treated as a recent preprint. Its statements about the primes are not premises of the enumeration argument. These notes focus on the comparison, not a correctness certificate for the number theory.

## What is transferable

There are three different tests in the comparison. I used the first to find the phase orbits, the second to control the normalized error, and the third to isolate the arithmetic multiplicity.

| Pei | Test for the permutation problem | Consequence here |
|---|---|---|
| Theorem 1.2 and §§3–4 | What extra equation does a large contribution satisfy, beyond high uniformity? | Equality to high precision must hold simultaneously in a tensor inequality and in the product of the coordinate moduli. This yields equations for **every** directional increment. |
| Corollary 1.3 and §5.2 | Can one impose structure at some vertices and then use a mixed cube? | Prescribing sparse projections in some slots leaves an integral with an exceptional set of positions. Subtraction forces **every** remaining residual slot to have large support. |
| Lemma 5.4 and §§6.1, 6.4 | Which sets of cube vertices can carry a common local obstruction with least cost? | For cubic uniformity, complementary planes and the full cube both contribute. Uniform slot coverage fixes the allowed multiplicities, giving a different tail constant from the prime setting. |

The original problem contains no natural independent divisor variables with an integer product in a dyadic interval. Factoring a random matrix of frequencies into parameters, or writing a coordinate as a product modulo $n$, would not supply the coefficient bounds and increment geometry of a Type II sum. A direct invocation of the bilinear theorem runs into this missing hypothesis before it addresses sparsity.

## Reading the intermediate arguments

### The model and the Fourier problem

Sections 1 and 2 distinguish a cutoff by the size of a denominator from a cutoff by the primes that divide it. Pei also separates the pole term from terms associated with zeros. In Proposition 2.1 the key comparison at a rational frequency uses the same main term for both functions. Elsewhere spacing, a bilinear exponential sum estimate and control of oscillatory weights give the bound. Lemma 2.2 keeps track of both a supremum norm and a Fourier mass.

For queens the relevant contrast is between a character on the vector group and a product of functions on its individual coordinates. A character can have tiny correlation with permutations even when it is part of a superposition that has correlation one. Indeed a product of identical phases $e_n(t x^2+r x)$ is identically one on the set of permutations. An expansion with just the linear equations is incomplete. The calculation of the ordinary Fourier balls in the paper shows exactly how much is missed in aggregate.

### Moving frequencies, concatenation and compatibility

In §3 the increment used in a difference and the frequency window are linked by the same multiplier. A box norm alone does not retain the second piece of information. The proof passes from mass in the windows to an average over multiple slopes. Orthogonality imposes an alternating condition on selected frequencies around cubes. Extending cubes allows those conditions on many related faces. The construction of short integer relations in Lemmas 3.3 and 3.4 uses the face information to exploit the moving window. Lemma 3.5 and the proof of Proposition 3.1 then allow estimates using one fixed family of rational neighborhoods. Appendix A is the finite-group concatenation step. The induction in §4 deals with the energy of iterated differences. Both the range of the increments and the fact that a single multiplier recurs are important there.

Our substitute for this compression is a complex integral in dimension $4n$. A convex potential in the short proof, or a polytope in the longer proof, makes the cost of the unstructured variables subexponential after a Gaussian change of variables. A fixed loss in the base of a degree-$n$ polynomial therefore suffices. Near equality is tested on a tuple of four functions on **one** copy of $G$, rather than on the permutation indicator itself. The directions in the three complementary kernels annihilate the other three factors. For every shift $a$ one can select a character from the derivative of the remaining function. The cocycle identity on $a,b,a+b$ becomes an exact identity of these characters. Commuting two differences forces symmetry of the bicharacter. Finally testing the original four forms forces its polarization and the linear part to vanish on the board. The finite-group character gap at this last step is uniform even on highly composite orders.

### From a model for averages to a model for the norm

The grouping by Hamming weight in Corollary 1.3 and Lemma 5.10 leaves one vertex at the top level, so a lower-order norm of the whole sum can be used in the induction. Proposition 5.1 separates periodic and nonperiodic factors of a twisted tail. Sections 5.3–5.5 keep the lower-order estimate, the influence of zeros, and testing against polynomial phases logically separate. This distinction matters here. An estimate for a single average can exploit four compatibility relations. Uniformity requires a separate calculation on eight slots. The free and prescribed slots of the cube cannot simply be bounded by inserting $\|F\|_\infty$.

For example, the approximation used in the paper is
\[
 F_s(x)=n^2\,1_{\sum x_i=\sum x_i^2=0}\sum_{|A|\le s}\Pi_A F(x).
\]
Multiplying by a phase from the two constraint equations is free on a permutation slot. Low-support projections prescribed before taking the integral cost at most $4^{|A|}$ per fixed slot, and restricting their union to a small fraction of the positions absorbs that cost. In the mixed expansion a fixed projection forces its positions into the support union. Alternating the eight choices between $F$ and $F_s$ cancels all terms unless every vertex uses more than $s$ positions. This gives both a sparse error analysis and a rigorous inverse statement for quadratic tests. We do not bound a mixed four-form error solely by its cubic uniformity.

### Exact tails

The rank-versus-size observation in Lemma 5.4 makes the local terms for a proper subset of a cube different from the full-cube term. Section 6.1 separates factors common to all vertices and shows that cancellation cannot remove the entire leading tail. Sections 6.2–6.4 use covers by sets of vertices when the individual sieve increments carry independent coefficients.

In the permutation setting it is useful to expose positions both forwards and backwards. Conditional coincidences of labels have cost equal to their linear rank, while singleton fibers contribute an additional power estimate from the centered projection. On the three-cube the relevant inequality for an active set $J$ is $\operatorname{rank}(J)\ge 2+|J|/4$ when $|J|\ge4$. Equality occurs for a plane or the full cube. Two disjoint complementary planes consequently have the same order of magnitude as one complete cube pair. Only including the full cube would give $1/2$ in the leading residual eighth moment in place of $2$. The remaining $3/2$ comes from the six complementary pairs. At higher fixed cutoffs the constant is a coefficient of $\exp(z/2)(\sum_j z^j/(4^j(j!)^2))^6$. This calculation is particular to the three-cube and the permutation constraint.


### Progressions, local factors and the appendices

In §7 one sees two unrelated restrictions even after uniformity has been established. The model must be evaluated at its zero frequency, and one must justify the sum over the other frequencies. In §8 the restriction to digits introduces carries. A finite matrix counts compatible digits, so multiplying the single-term densities can give a wrong power of the range. Lemma 8.6 balances two bounds for Fourier sums against an intermediate norm for the digit weight. In our setting interpolation against the full permutation spectrum would cost exponentially much. We first reduce the dimension of the frequency problem by grouping positions, then use cancellation from centering and estimates on collisions. In particular a good norm bound on a residual is only part of the task.

Appendix A supplies the concatenation argument. There is also a useful comparison with the rank argument in Appendix B. A tensor on the cube with the Boolean index identities is tightly constrained once it vanishes under a contraction and all forms are units. The proof of Lemma B.2 tests the resulting linear functional on point indicators. Along a branch in the prime-power argument, a gain at each step that preserved the order would not survive an arbitrary fixed multiplicative loss per step. That proof controls the cost over a whole run. For queens, the parallel issue is summation over connected systems of growing size. Fixed-size power savings suffice for an expansion to fixed order. For the factorial bound we need to replace factorial losses from listing all systems by a bound after cancellation, before estimating coefficients on a shrinking circle. Appendix C in Pei makes the saving exponents explicit. Our constants in the contour argument are absolute and the cutoff is existential. The coefficient procedures require no choice of this cutoff.

### Which conclusions use the comparison

All structural and quantitative claims about permutation vectors are proved directly in the manuscript. None follows just from comparing the shapes of two functional equations. The place to test the analogy is the transition from a near-extremizer to the exact character-valued equation in the rigidity proof. For the norm estimate it is the transition from a mixed average to the constraint on the support size at **each** vertex. Both would fail for a general function known only to have a large cubic norm.

