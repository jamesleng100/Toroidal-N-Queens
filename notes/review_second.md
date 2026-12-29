# Audit of the hand calculation of the second correction

I found no error in [second.md](../proofs/second.md), assuming the
tree-of-pieces and wheel formulas as requested.

* Direct expansion of the displayed binomial transform, with
  \(C_4=W_4-3C_2^2\), verifies all three initial rows. For five rows
  the rank-eight wheel term changes only the constant in \(x^8H_5\).
  The two slopes at order five give ten boards, so the two interpolation
  values are \(0,-912\). I recomputed the displayed \(P\), including
  \(P(1)=331632\) and \(P(5)=2940000\), and obtained
  \(b=-652320,c=320688\). The order-two terms are \(40800-9120=31680\).
* The mixed repeated directions in \(K_4\) give slopes \(-1,-1/2\),
  excluding that pair. The other two choices give 24 colorings, one per
  ordered triple at a specified vertex. The prism gives 24 completions
  with three different joining colors and 48 with one. On \(K_{3,3}\)
  the two common matchings would force identical remaining currents.
  For three omitted colors, a three-cycle forces inconsistent diagonal
  entries, the identity gives opposite nonzero sums, and a transposition
  requires \(2t_0=t_1+t_2\). This gives \(48+144=192\). I also exhaustively
  checked proper colorings of each graph by propagating rational vertex
  scalars with the determinant relation from [even.md](../proofs/even.md).
  The counts were independently \(24,72,192\). The complements give
  \(6!/12=60\) prisms and \(\binom63/2=10\) bipartite graphs, so
  \(D_4=24,D_6=6240\).
* The empty-bridge weights for one pair, one singleton, two pairs, one
  pair with a singleton, and three pairs are \(-1,1,-4,2,-40\).
  Relative to the separate legs the three merge factors are therefore
  \(-4,-2,40\). Each size-two piece also supplies \(1-4=-3\).
  A double join needs distinct colors at the middle piece, giving
  \(3\cdot4\cdot3\) choices. The signed contributions for the three size
  partitions are \(-6240,34560,-298080\), summing to \(-269760\).
* I expanded the Euler operators independently using
  \(g^{-1}Dg=D-3t^2\) as an operator. Both displayed exponential
  polynomials and every coefficient of the final polynomial agree.
  The two evaluations at one are \(2\) and \(-19/6\).
