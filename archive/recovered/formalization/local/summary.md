## Local relative asymptotic

The new local calculation uses only oddness. Divide the coefficient by the
fourth power of the permutation density. In degree m the centered expansion
has the shape

    choose(n,m) n^(-2m) Σ_u V(u).

Each of m rows chooses a cell and a mask. The mask omits either no direction
or one of the four. V factors into four independent centered permutation
moments. This is exact coefficient extraction, and no absolute error
estimate is applied at the original exponentially small scale.

For q² = n/(2m) a centered moment of k active slots with s singleton targets
has magnitude at most 4^k q^(-s). The proof deletes two equal targets via
the pointwise identity xy = -x-y-1 for distinct sample positions targeting
the same value. For a singleton target, averaging its value gives zero.
All choices avoiding the other targets give the same average by relabeling
the permutation, so one reduces to colliding choices.

Order the rows, charging q² for each direction shared with an earlier row
up to two directions, and m extra for a complete repeated cell. The sum
of charges over a fresh cell and mask is at most 110 n² independently of
the previous choices. Averaging the order and its reverse gives a score
of at least 2 per row, including the singleton saving. If a row has two
neighbors they straddle it in one third of the orders, providing a strict
gain. Unless every row belongs to an isolated identical pair with matching
masks, there is either such a row or a singleton. The repeated-cell charge
also controls assignments consisting entirely of pairs.

Thus for n ≥ 2m r⁶, the total error at fixed positive m after dividing the
sum of V by n^m is at most C_m/r. If m ≥ r² the whole term including the
binomial normalization has magnitude at most (4⁴·220·exp(1)/r)^m. A single
fixed choice of r gives a summable tail at all sufficiently small
proportional cutoffs.

An isolated pair contributes one positive mask and four negative masks.
The signed sum of the five choices is −3. The number of cells allowed
for a new pair differs from n² by at most 4mn. This gives the limiting
recurrence p₀=1, p₁=0, p_{m+2}=−3(m+1)p_m. Summing p_m/m! gives exp(−3/2).
