### A formula replacing the attachment search through thirteen rows

The structural argument permits a second evaluation with very few
inputs. Let \(G(x)\) be the labelled exponential series of odd atoms
of stress dimension at least two, weighted by all their refinements.
With \(B\) as above, put
\[
 R(x)=(x-B'(x))/4.
\]
This counts cubic groups with three specified, distinct pin colors,
with sign \((-1)^{(t-1)/2}\) on \(t\) rows from their internal pairs.
Indeed restoring a vertex gives a simple cubic piece with specified
missing color, so the unsigned labelled count is \(D_{t+1}/4\)
for \(t\ge3\). The singleton group accounts for the first \(x\).

For groups with three ordered pins of one specified color let
\(S_\lambda(x)\) be the corresponding signed series, with \(\lambda\)
the ratio of the second pin current to the first. The third ratio is
\(-1-\lambda\). In both series use the three-edge-connected graphs
justified below, with an artificial vertex for equal colors.
Through the required sizes I obtain
\[
 \boxed{G(x)=\tfrac{16}{3}(R^3-x^3)+8x^2R+
               \tfrac89\sum_\lambda S_\lambda^3+x^3R^4.}
 \tag{2}
\]
The [short calculation](../experiments/lead14_short.py) uses only the
even inputs and matches every attachment weight. It generates the
small \(S_\lambda\) by placing the three ordered pins on fixed rows,
choosing each row's missing color, matching the remaining incidences
in each color, and testing all cuts and the scalar equations. It
restores the \(t(t-1)(t-2)\) placements of the ordered pins. Terms
through \(t=7\) suffice for thirteen rows since the other two groups
have at least three rows each. For eleven rows \(t=5\) suffices.

Here are the details for (2). Connecting two groups by pairing their
three pins gives a three-edge-connected graph. A cut confined to one
group is excluded by the same property after restoring the artificial
vertex. A cut splitting both groups would need two internal edges
on each side. Indeed a split by one internal edge would require at
least two outgoing pins on both parts of a group. The result is
simple unless both groups are singletons. The same argument permits
replacing one cubic vertex of a simple three-edge-connected graph by
a group of distinct pin colors.

* For \((a,g)=(0,3)\), one member from each group forms each of the
  three triples. The group scales satisfy the three triple sums.
  Two free scales remain precisely when the three vectors of pin
  currents are proportional. For three distinct triple colors this
  is automatic. Choose the missing color in four ways and divide
  by \(3!\) for the groups. At most one singleton group is allowed
  to avoid coincidences. Including the triple weights \(2^3\)
  gives \(16(R^3-3x^2R+2x^3)/3\). Otherwise all triple colors
  must agree, and the three ratios \(\lambda\) must coincide.
  Now divide also by \(3!\) for the ordering of the triples. This
  gives \(8\sum_\lambda S_\lambda^3/9\).
* The shape \((3,2)\) cannot occur. The three quartic rows form
  a triangle. Each receives a pin in the color missing from the
  triangle and another in the color of the opposite edge. One of
  the two groups would have to use the missing color at least twice,
  hence at all three pins. Removing this group leaves the triangle
  receiving the opposite colors. At each of its three vertices the
  local relation on the same three colors would have to be scaled
  by opposite factors at adjacent vertices. This is impossible
  around the triangle in odd characteristic.
* At \((3,4)\) make a three-by-four array of pin colors, with one
  row per quartic vertex and one column per group. Each row is a
  permutation. Each column is constant or has three different colors.
  Two constant columns would force all four columns constant,
  requiring at least fifteen rows. Exactly one constant column is
  impossible. To see this, use color symmetry to take it to be \(X\).
  Normalize the relation on \(Y,S,D\) in the other columns to
  \((-2,1,-1)\), where \(S,D\) stand for the sum and difference
  directions. The second-coordinate equations at the three quartic
  rows each equate twice one scale to the sum of the other two,
  with a different doubled column in each row. All three scales
  are then equal, forcing zero current in the constant column.
  For four columns with distinct colors within each column, the
  equilibrium equations on the four group scales must have rank two.
  The short calculation tests the two remaining row permutations
  after fixing the first. It expresses each of the last two columns
  in the basis given by the first two at the first vertex, then
  checks these coefficients at the other vertices. In every field
  there are six successes, giving \(24\cdot6=144\) arrays. After
  dividing by \(3!4!\) this gives \(x^3R^4\). The twelve pin
  pairs give positive sign.

The successful constructions are closed atoms. In either nonempty
class every two columns of the three-by-four array are independent
when that array is used, and each pin current is nonzero for some
choice of the scales. Removing any cubic group leaves a simple
cubic piece. For the three-triple construction this joins the two
remaining groups. For the four-group construction this replaces the
three vertices on one side of \(K_{3,3}\) by the remaining groups.
The scale equations still admit a nonzero stress on all these
edges by proportionality in the first case and rank two in the second.
The projection onto this cubic piece is surjective. Its rank
difference from the full system is \((3t+1)/2\), already accounted
for by the \((3t-3)/2\) internal pairs and three pins of the deleted
group with one stress. Any two rows avoid at least one group,
so an extra equality would contradict closure of the corresponding
cubic piece. These two rows also stay connected after deleting the
comparisons of any one block, by the same cubic piece. Thus the
constructions need no additional closure or separating-block filter.
Their groups are recovered uniquely from the stress kernels. The
three proportional columns in the first case give distinct kernels
on the two-dimensional scale space, as do the four columns in the
second case since any two are independent.

The other two simple classes have weight zero. Finally the collapsed
triple gives \(8x^3\), and the duplicates contribute
\(-6x^2(B'(x)+3x)=24x^2(R-x)\). Collecting terms proves (2).

