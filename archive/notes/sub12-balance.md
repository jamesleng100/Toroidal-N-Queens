### Cubic circuits by signed frequencies

There is a faster independent search for ordinary closed cubic
circuits of excess two in
[sub12_balance.cpp](../experiments/sub12_balance.cpp). It also works
at excess zero. There are at most two blocks larger than pairs.
Remove these blocks. The remaining pair graph must be connected.
Indeed take any component and sum the row forces in it. The totals at
the larger blocks vanish separately if the colors differ or only one
larger block is present. For two blocks of the same color the totals
are opposite. Dotting the row forces with the corresponding point
locations and summing then gives the first total times the difference
of the two block labels, identically zero on the solution space.
Closure rules out identically equal labels, so again each total
vanishes. A proper component would therefore support its own stress.

Propagate through the connected pair graph and normalize the common
scalar. Each row now has sign \(\pm1\), a height \(h\ge0\), and an
omitted color. The minimum height is zero. Its four frequencies are
its sign times \(2^h\) times the corresponding row of
\[
 \begin{array}{c|rrrr}
  \text{omission}&X&Y&S&D\\\hline
  X&0&-2&1&-1\\
  Y&-2&0&1&1\\
  S&-1&1&0&1\\
  D&-1&-1&1&0
 \end{array}
\]
A pair connects equal heights or adjacent heights. Every boundary
between levels up to the maximum needs an axis omission just below
and a diagonal omission just above. These witnesses for distinct
boundaries are disjoint. Thus the maximum height is at most
\(\lfloor m/2\rfloor\).

The exceptional blocks have simple frequency patterns. Three signed
powers of two summing to zero have the form \((a,a,-2a)\). Four
such powers either form two opposite pairs or have the form
\((a,a,2a,-4a)\). For the latter assertion, a sum of two powers of
two determines the unordered pair by binary expansion. Three
positive powers summing to one power must first combine their two
equal smallest terms. Try all possible magnitudes and signs, fixing
one overall sign. The first exceptional color can be \(X\) and the
other can be \(X,Y\) or \(S\) by color symmetry.

At height \(h\) let \(a_h,b_h,c_h,d_h\) be the positive minus
negative row counts for the four omissions in the order shown.
Let \(X_h,Y_h,S_h,D_h\) be the signed imbalances at magnitude
\(2^h\) in the exceptional blocks of the respective colors. Since
the other incidences pair off, the table gives
\[
 \begin{aligned}
 X_h&=-b_{h-1}-c_h-d_h, & Y_h&=-a_{h-1}+c_h-d_h,\\
 S_h&=a_h+b_h+d_h, & D_h&=-a_h+b_h+c_h .
 \end{aligned}
\]
This determines first \(c_h,d_h\) and then \(a_h,b_h\) from the
preceding level, starting with zeros below level zero. Discard
nonintegral counts. Add arbitrary opposite-sign pairs of the same
height and omission to obtain all multisets of the required size.
Place the specified exceptional blocks and match each remaining
incidence to an opposite frequency in the same color. For a first
use of indistinguishable vertices one representative suffices. A
search following incidences from already touched vertices reaches
every vertex by connectivity. The code checks the circuit condition
and closure again by elimination.

