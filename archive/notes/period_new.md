# An unconditional prime bound for the period at density one

Write \(A_e(u)=\sum_{j\ge0}a_j(e)u^j\), with \(a_j(e)\) evaluated at the
integer \(e\) by the periodic extension in [the paper](../paper/periods.tex).
In particular \(a_j(p)-a_j(1)\) is exactly the coefficient of
\(\mathbf1_{p\mid n}\) for prime \(p>3\). Let \(L_q\) be the least common
period of \(a_0,\ldots,a_q\) for the **full cyclic board**.

**Theorem.** For every prime \(p>3\), put
\(R=A_p/A_1=1+\sum_{j\ge1}r_j u^j\). Then
\[
  r_j\in\mathbb Z_{(p)}\quad(j<2p-2),\qquad
  p r_{2p-2}\equiv-13/2\pmod p.                                    \tag{1}
\]
Here \(\mathbb Z_{(p)}\) denotes rationals with denominator prime to \(p\).
Consequently, for every prime \(p>3\) the indicator of \(p\mid n\) appears
in some full-board coefficient by order \(2p-2\). For the one exceptional
residue at \(p=13\), use the known term \(48\mathbf1_{13\mid n}\) at
order five from [the earlier calculation](periods_review.md). In particular
\[
 \prod_{3<p\le(q+2)/2}p\ \mid\ L_q,
 \qquad \liminf_{q\to\infty}\frac{\log L_q}{q}\ge\frac12
\]
by the prime number theorem.

This gives a finite upper bound for the first occurrence of every prime
at density one, without assuming survival at the minimal order. It leaves
open whether the first occurrence is always at \(k(p)-1\), and the general
prime-power problem. In (1) the ratio is important because unrelated scalar
terms can have denominators divisible by \(p\).

## Removing the finite population factors

Let \(C_e(t,u)=\sum_{m\ge2} C_{m,e}(u)t^m/m!\) be the connected exponent
from [the expansion](../paper/expansion.tex), evaluating its arithmetic
multipliers at \(e\). Thus a rank \(s\) system of comparisons contributes a
multiple of \(u^{s-m}|\operatorname{Hom}(H,\mathbb Z/e)|\) with \(H\) its
index group. The constant in \(u\) in \(C_e\) is \(-3t^2/2\) and each
coefficient is polynomial in \(t\). Set
\[
 U_b(u)=\prod_{i=0}^{b-1}(1-iu)^{-3},\qquad
 \mathcal F(F)=\sum_{b\ge0}[t^b]F(t,u)\,U_b(u).
\]
Here \(U_b\) includes the third power. This operator is well-defined on
series whose \(u\)-coefficients are entire in \(t\), since the coefficients
of \(U_b\) are polynomial in \(b\). At each degree one takes the convergent
sum before considering any arithmetic. The paper gives
\(A_e=\exp(3/2)\mathcal F(\exp C_e)\).

An elementary integrality property will be useful. In a connected pattern
put a directed cycle on every block, including fixed points on singletons.
Its weight becomes the product of the four permutation signs. The group of
row permutations preserving these four permutations acts freely on rows.
Indeed, fixing one row forces every other row fixed by transitivity. Its
order divides \(m\), and the integral for a particular pattern, after
expanding the centered measures, is a Laurent polynomial in \(u\) with
integer coefficients. Summing by isomorphism classes therefore gives
\[
              D C_e\in\mathbb Z[t][[u]],\qquad D=t\partial_t,       \tag{2}
\]
since \(D\) multiplies each reciprocal automorphism order by \(m\).
The finite support in each order and absence of negative degrees follow
from the connected filtration after summation.

For \(m\ge0\) introduce
\[
 Z_m=\frac{\mathcal F(t^m\exp C_1)}{\mathcal F(\exp C_1)}.
\]
Then \(Z_m\in 1+u\mathbb Z[[u]]\) for all \(m\). Indeed,
\(U_{b+m}/U_b=\sum_{h\ge0} u^h P_{m,h}(b)\) with
\(P_{m,h}\in\mathbb Z[b]\) and \(P_{m,0}=1\) by expanding the \(m\)
extra factors. Hence
\[
 Z_m=1+\sum_{h\ge1}u^h
       \sum_{v\ge0}Z_v[t^v]\big(\exp(-C_1)P_{m,h}(D)\exp C_1\big).
\]
The expression in parentheses belongs to \(\mathbb Z[t][[u]]\) by (2)
and the product rule. Induction on the degree of \(u\), simultaneously for
all \(m\), proves the claim.

Let \(\Delta=C_p-C_1\), which starts in degree at least three. We have
\[
                   R=\sum_{m\ge0}Z_m[t^m]\exp\Delta.                \tag{3}
\]
Through degree \(2p-2\) this exponential uses fewer than \(p\) factors
of \(\Delta\), so no factorial denominator divisible by \(p\) occurs.
It therefore suffices to prove that all coefficients of \(\Delta\) below
that degree are \(p\)-integral, and the residue of
\(p[u^{2p-2}]\Delta(1,u)\) is \(-13/2\).

## Which symmetries contribute

The order \(j\) part of \(\Delta\) has degree at most \(2j\) in \(t\)
by the connected filtration at width at least one. Thus \(m\le4p-4\).
By (2) only \(m=bp\) with \(b=1,2,3\) can have a denominator divisible
by \(p\), in each case at most once. We count modulo \(p\).

Fix a row permutation \(\alpha\) with \(b\) orbits of length \(p\),
written as addition of one on \(b\) labelled copies of \(\mathbb F_p\).
Use just the connected four-permutation patterns fixed by \(\alpha\).
Identify patterns that differ by independent translations of the
\(b\) orbits. Each such class has exactly \(p^{b-1}\) members, since
the diagonal group of translations preserves each pattern and the
automorphism order divides \(bp\). Discard any pattern with a row active
in fewer than three colors, since its centered integral is zero.

For each remaining class, expand \(\mu=\nu-\nu_0\) at the rows. We call
a row with \(\nu_0\) split, so its four labels are independent. Use only
choices where each \(\alpha\)-orbit is wholly split or wholly unsplit.
Let \(s\) be the rational rank of the equality system, \(s_p\) its rank
over \(\mathbb F_p\), and \(l\) the number of split rows. If \(w\) is the
product of the four permutation signs, the residue is
\[
 p[t^{bp}]\Delta\equiv
 \frac1{b!}\sum_{\text{classes, choices with }s_p<s}
                  w(-1)^l u^{s-bp}\pmod p.                        \tag{4}
\]

To verify the normalization, a connected pattern with \(p\) dividing
its automorphism order has \(-1\bmod p\) automorphisms of order \(p\).
Each Sylow subgroup has order \(p\), and the number of such subgroups
is one modulo \(p\). All elements of order \(p\) have the cycle type of
\(\alpha\) by freeness. Marking such an element in the sum for
\(p[t^{bp}]\Delta\) therefore negates that sum modulo \(p\), including
the cases with no such elements which already give zero. There are
\((bp)!/(p^b b!)\) possible elements, and translations reduce the fixed
pattern sum by the factor \(p^{b-1}\) above. In a fixed integral, choices
of split rows which are not invariant occur in multiples of \(p\).
Finally the arithmetic multiplier changes by \(p^{s-s_p}-1\), equal
to \(-1\bmod p\) exactly for a rank drop. This cancels the marking sign
and gives (4).

## The two-orbit calculation

A permutation preserving \(\alpha\) permutes its orbits and adds a shift
on each. A cycle on \(c\) orbits has one of two effects on the equality
constraints. If its total shift vanishes, it identifies the respective
labels in \(p\) matched groups of size \(c\). Otherwise it forces a single
common label on all \(cp\) rows. In particular on one orbit the only
constraints force individual colors constant within that orbit, and there
is no rank drop. This follows by subtracting a base row from all others
and using independence of any two different colors over both fields.

When split rows occur, eliminate their independent labels block by block.
On blocks meeting unsplit rows this imposes just the original equalities
on those unsplit rows. On other blocks all but one label are eliminated.
All pivots are units. This excludes rank drops with a split orbit for
\(b\le2\). Also in any two-orbit test, an orbit active in at most two
colors may be eliminated using these colors as coordinates, leaving at
most one orbit and no torsion.

Call the two orbits \(A_i,B_i\) with \(i\in\mathbb F_p\), and let
\(z\) be the number of colors imposing matches
\(c(A_i)=c(B_{i+r_c})\). A nonmatching active color on an orbit
forces that color constant there. If at least two colors are constant
on one orbit then that whole orbit consists of one common point.
Every matching color on the other orbit becomes constant, leaving
only constant-color restrictions and equalities on the two common
points. There is no rank drop. Hence we may assume at most one constant
color on each orbit, with \(z\ge2\). Translate the two sets of indices so
one specified matching shift vanishes. This fixes the translation
ambiguity in (4).

We will use a cyclic shift \(T\) of period \(p\) on scalar sequences of
length \(p\). Over \(\mathbb Q\) a nonzero polynomial in \(T\) whose
coefficients sum to zero, written with exponents \(0,\ldots,p-1\),
vanishes only on constant sequences. Indeed a primitive \(p\)th root
has minimal polynomial \(1+\cdots+T^{p-1}\). Over \(\mathbb F_p\) the
shift module is \(\mathbb F_p[T]/((T-1)^p)\), so the corresponding kernel
dimension is the multiplicity of the root one, capped at \(p\).

### Two matched colors

Both orbits have one constant color. If the directions differ, work on
sequences modulo constants. The two variable coordinates vary in the
kernels of the two respective constant forms. The two matching equations
on those scalars have a determinant nonzero at \(T=1\) over \(\mathbb F_p\)
by independence of both pairs of directions. They thus force all
sequences constant, with no rank drop.

For the same constant color \(h\), choose coordinates \((x,y)\) with
\(y=h\) and the first matching color \(x\). The other matched form
is proportional to \(x+a y\) with \(a\) a unit at \(p\). With shifts
\(0,r\), the first coordinates agree termwise and the remaining equation
is
\[
                   (T^r-1)x=a(y_A-y_B).
\]
If the constants coincide by a common \(2p\)-cycle, or if \(r=0\),
there is no rank drop. Otherwise a constant increment gives a rank
drop since its \(p\)-fold sum vanishes just in characteristic \(p\).
The rational rank is \(4p-2\).

There are six choices of the matching pair, two choices of \(h\), and
\(p-1\) choices for \(r\). The two separate length-\(p\) cycles of color
\(h\) give \((p-1)^2\) choices. Each matched color has sign \(-1\)
and each length-\(p\) cycle has sign \(+1\). The signed sum is
\(12(p-1)^3\equiv-12\).

### Three matched colors

Take the first two matching forms as coordinates, with shifts \(0,r\).
The third, with shift \(s\), gives a single linear combination of
\((1-T^s)x\) and \((T^r-T^s)y\) with unit coefficients after eliminating
the first orbit. If the fourth form is inactive, the image is either
zero or the entire space of sequences of sum zero, over either field.
There is no drop.

Suppose the fourth form \(h\) is constant on \(B\). In coordinates
\((x,h)\) write the matching forms as \(x,x+a h,x+b h\), up to unit
multipliers, with \(a,b,a-b\) units. The equations become
\[
 x_A=x_B=x,\qquad
 a(h_A-h_B)=(T^r-1)x,\qquad b(h_A-h_B)=(T^s-1)x .
\]
If \(h_A\) is unrestricted, the remaining operator is
\(b(T^r-1)-a(T^s-1)\). Except when the two shifts are zero its rational
kernel consists of constants, and a drop occurs precisely for
\(br=as\bmod p\). The same condition holds with the orbits interchanged.
If \(h_A\) is also constant but separate, a rank drop occurs under the
same condition, since a nonzero shift with constant increment makes
\(x\) an affine progression in characteristic \(p\). A single common
\(h\) on both orbits gives no drop. In each successful case the shifts
are nonzero and distinct, and the rational rank is \(4p-2\).

Thus for each of four choices of \(h\) there are \(p-1\) successful
shift pairs. The choices of cycles for the constant labels contribute
\(2(p-1)+(p-1)^2\), and the three matched colors have total sign \(-1\).
The signed sum is \(-4(p-1)(2(p-1)+(p-1)^2)\equiv-4\).

### Four matched colors

Normalize the shifts of \(X,Y,S,D\) to \(0,r,s,t\). Eliminate \(A\)
by the first two matches. The remaining two-by-two operator on \(B\)
has determinant, up to sign,
\[
 f(T)=(T^s-1)(T^t-T^r)+(T^s-T^r)(T^t-1).
\]
Every entry has a factor \(T-1\). If \(f\) is nonzero as a rational
polynomial modulo \(T^p-1\), the rank is full away from the two
translations. Over \(\mathbb F_p\) a drop then occurs exactly when
\[
                   2st-r(s+t)=0\pmod p.                            \tag{5}
\]
Indeed, after factoring \(T-1\) out of the matrix, its constant matrix
at \(T=1\) is invertible precisely when the coefficient on the left
is nonzero. When singular, multiplying a nonzero kernel vector of that
constant matrix by \((T-1)^{p-2}\) produces an additional solution.

If \(f\) is zero modulo \(T^p-1\) over the rationals,
\[
  2T^{s+t}+2T^r=T^{s+r}+T^{t+r}+T^s+T^t.
\]
In particular \(s\) is either \(s+t\) or \(r\) modulo \(p\).
Substituting \(t=0\) or \(s=r\) into \(f\) shows that at least three
of the four shifts coincide. Three coincident shifts simply identify
points in the two orbits, with the last shift giving at most one
constant-color condition. There is no rank drop. Conversely, under
(5) any repeated shift forces at least three coincident ones.

The successful shifts are therefore exactly the distinct ones satisfying
(5). Choose \(r\ne0\) and \(s\notin\{0,r,r/2\}\), then
\(t=rs/(2s-r)\) is forced and gives distinct shifts. All these patterns
have rank \(4p-2\) and sign \(+1\), giving the sum
\((p-1)(p-3)\equiv3\).

Every successful pattern above is connected since two distinct shifts
join both orbits in one component. In total the two-orbit contribution
to (4) is
\[
               \frac{-12-4+3}{2}u^{2p-2}=-\frac{13}2 u^{2p-2}.      \tag{6}
\]
The independent modular rank check in
[period_new_orbits.py](../experiments/period_new_orbits.py) tests these
three sums at the primes from 5 through 23. The proof uses the calculations
above, independent of the program.

## Excluding the three-orbit term

We show that a rank drop with three orbits has rational rank
\(s\ge5p-1\), enough to exclude every term in (4) through degree
\(2p-2\). If a whole orbit is split, the remaining two unsplit orbits
must already have a drop, hence rank \(4p-2\) by the preceding calculation.
Every active color at the split orbit supplies at least \(p-1\) unit
pivots there, since the labels in it are either all equal or all matched
to unsplit labels. There are at least three such colors, which suffices.
With more split orbits no drop is possible.

Assume all three orbits unsplit. Call a color shared by two orbits if
one of its blocks meets both. This includes a common constant color and
a matched color. Let \(s_0\) be the rank on the three quotient points,
where we impose equalities in the shared colors. Decomposition under the
cyclic shift over \(\mathbb C\) gives
\[
                    s=s_0+(p-1)s_*.                                \tag{7}
\]
Here \(s_*\) is the rank on the three two-coordinate vectors in one
nontrivial mode. All nontrivial modes have the same rank by conjugacy
of the primitive roots. For a primitive \(p\)th root \(\zeta\), a matched
color in this mode equates the two labels up to a power of \(\zeta\).
A constant color within an orbit sets that label to zero. These rules
also follow by taking solutions of the form \(P_i=\zeta^i P\) on each
orbit.

If an orbit shares at most one color with the others, at least two
other active colors make its points all equal. After \(2(p-1)\) unit
pivots, eliminate that common point using the one shared label if
present. The induced conditions on the two remaining orbits have the
same two-orbit form, with the shared color, when present, forced
constant on those it meets and equal across them. Thus a rank drop
requires at least \(4p-2\) further rank, which suffices.

Suppose now each orbit shares at least two colors. If no pair shares
two colors, the quotient is a triangle with three distinct colors.
Every orbit then has a constant color in addition to its two shared
ones. We have \(s_0=3\). For \(s_*\le5\), take a nonzero solution in
a nontrivial mode. A nonzero vector on one orbit lies in the kernel
of its constant color and has both its shared labels nonzero. Hence
all three vectors are nonzero, and each shared edge is a match. Along
a matched edge the scalar coordinates in those three kernel lines
are related by a power of \(\zeta\) times a nonzero rational. Around
the triangle the shift factors must therefore multiply to one, since
one is the only rational \(p\)th root of unity. Translating the three
indices now sets every matching shift to zero.

In this last situation take the three base points at index zero, then
use the differences from these base points at each other index. The
comparison systems separate into one on the three base points and
\(p-1\) independent copies of the triangle of differences with the
constant colors set to zero. Each copy is a comparison system on at
most four points by adding a root for the zero labels. No such system
has \(p\)-torsion since the odd index bound in
[the expansion](../paper/expansion.tex) gives at most
\(\binom31=3\) in this size. This excludes a rank drop for
\(s_*\le 5\), and \(s_*\ge6\) already suffices by (7).

It remains to treat two orbits \(A,B\) sharing at least two colors, with
the third \(C\) sharing at least two colors with the pair. Hence
\(s_0=4\). In a nontrivial mode the vector on \(A\) determines that on
\(B\) by the two colors, then these determine the vector on \(C\).
Thus \(s_*\ge4\), and \(s_*\ge5\) gives the required rank from (7).
We show \(s_*=4\) would contradict connectivity.

In the equality case the vector on \(A\) is arbitrary, and the two
chosen colors between \(A,B\) must be matched. In those two form
coordinates the vector on \(B\) is obtained by multiplying by two
powers of \(\zeta\). The two chosen labels of \(C\) are likewise matched
to labels of \(A,B\). Their values are independent linear forms on
the vector at \(A\). This is immediate if they come from one orbit.
If one comes from each, proportionality would require an invertible
diagonal scaling by two \(p\)th roots to send one rational direction
to a different rational direction. When either direction is a
coordinate axis this is impossible, and otherwise the ratio of the
two roots would have to be rational and different from one. Thus all
three vectors range over the full plane. There are no constant colors.

Every active color now matches either two or three orbits. There must
be a triple since the total number of active incidences is at least nine.
If there are at least two triples, use their two forms as coordinates.
Between any pair the transfer is diagonal with entries powers of
\(\zeta\). Any further shared color forces that pair's transfer to be
scalar. Every orbit belongs to some further match by the activity
condition, so the pairs with scalar transfers connect the three orbits.
The three vectors are then a common vector multiplied by powers of
\(\zeta\). Translating the orbit indices removes all shifts since every
shared form has nonzero values for a suitable common vector. This
makes the pattern disconnected.

With just one triple, the three remaining colors must be matches on the
three distinct pairs. Normalize the triple shifts to zero and write the
common form as \(y\). Scale the three pair forms to \(x+a_i y\) with
distinct rational \(a_i\). Along an oriented cycle of the three pairs
the transfer rule is
\[
              x_{i+1}+a_i y=\omega_i(x_i+a_i y),
              \qquad \omega_i\in\langle\zeta\rangle .
\]
Consistency for arbitrary \((x_1,y)\) gives
\[
 \omega_1\omega_2\omega_3=1,\qquad
 (a_1-a_3)+(a_2-a_1)\omega_2\omega_3+(a_3-a_2)\omega_3=0.
\]
Fewer than \(p\) distinct \(p\)th roots are rationally independent
by the cyclotomic polynomial, and the three coefficients here are
nonzero and sum to zero. All three roots in the second equation are
therefore equal. Thus all shifts vanish, again contradicting connectivity.

This proves the three-orbit exclusion and completes (1) by (3), (4)
and (6).
