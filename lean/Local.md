# Why one phase contributes the factor $e^{-3/2}$

The local argument in Lean uses centered random permutation moments. It gives both the limit at each fixed degree and a summable bound up to a fixed positive fraction of $n$. Its estimates hold for odd composite orders as well as primes. The end of the proof is [`local_limit`](ToroidalQueens/LocalLimit.lean).

## Center the four factors

Write $X$ for the board polynomial, $p=n!/n^n$, and $\mathcal C(P)=n^{-2n}[\prod_{d,x}z_{d,x}]P$. In direction $d$ put

$$
 M_d=\frac1n\sum_x z_{d,x},\qquad
 Y_{d,x}=z_{d,x}-M_d,\qquad A=n^2\prod_d M_d.
$$

Expand $X$ using $M_d+Y_{d,x}$. For a cell $(x,y)$ write $L_d(x,y)$ for its four labels $x,y,x+y,x-y$. For odd $n$, any two different labels determine a cell bijectively. Hence after summing over cells the one- and two-centered terms vanish. The all-mean term is $A$. Exactly five kinds of term remain in $X-A$, specified by a mask that uses $Y$ in all four directions or omits exactly one direction. In an omitted direction use $M$.

A pick consists of a cell and one of these five masks. Let $u$ be a list of $m$ picks. For direction $d$, let $S_d$ consist of the positions active in that direction and let $a_i$ be their labels. Fix any distinct permutation inputs $e_i$ for the $m$ positions. Define

$$
 V(S,a)=\mathbb E_\pi\prod_{i\in S}\big(n\mathbf1_{\pi(e_i)=a_i}-1\big),
 \qquad W(u)=\prod_d V(S_d,a^{(d)}).
$$

Here $\pi$ ranges uniformly over all permutations. The finite identity proved by [LocalExpansion.lean](ToroidalQueens/LocalExpansion.lean) is

$$
 \frac{\mathcal C\!\left(\binom nm A^{n-m}(X-A)^m\right)}{p^4}
 = \frac{\binom nm}{n^{2m}}\sum_u W(u)=t_{n,m}.
$$

Indeed each direction has exactly $n$ linear factors, with the inactive and padding positions using the mean. To get the squarefree monomial, the variable choices must form a permutation in each direction. The factors of $1/n$ turn the sum into $p$ times the corresponding expectation. The factor $n^{2(n-m)}$ in the padding and the normalization $n^{-2n}$ leave $n^{-2m}$.

## A bound for singleton labels

Let $s$ count positions in $S$ whose label is used once. For $q\ge1$ with $2|S|q^2\le n$, [LocalSingleton.lean](ToroidalQueens/LocalSingleton.lean) gives

$$
 |V(S,a)|q^s\le 4^{|S|}.
$$

Two recurrences are responsible. If $a_i=a_j$ for distinct positions, the two indicator events cannot happen together. Expanding their product gives

$$
 V(S,a)=-V(S\setminus i,a)-V(S\setminus j,a)-V(S\setminus\{i,j\},a).
$$

Deleting these repeated positions preserves all existing singletons, so induction bounds this case. For a singleton $i$, summing over all possible labels at $i$ gives zero. By permutation symmetry changing its label to any unused label preserves $V$. Thus

$$
 nV(S,a)=\sum_{y\in a(S\setminus i)}
     \left(V(S,a)-V(S,a[i\mapsto y])\right).
$$

Each changed list now has a duplicate, and loses at most two singletons. With $U=|V|q^s$ the resulting inequality is $nU\le |S|(U+q^2 4^{|S|})$. The hypothesis gives the bound. For the full list put $s(u)=\sum_d s_d$. We get

$$
 |W(u)|q^{s(u)}\le (4^4)^m.
$$

## Exposure in a random ordering

Fix $m\ge1$ and take $q^2=n/(2m)$ with $q\ge1$. Reveal the picks in an order $\pi$. For each position $i$, count the number of its four cell labels seen previously, capped at two, and call this $h_i$. This count uses the full labels, including any omitted direction. Set $d_i=1$ if the cell itself appeared earlier and $0$ otherwise. Define

$$
 B_\pi(u)=\prod_i q^{2h_i}m^{d_i},\qquad
 G_\pi=s(u)+2\sum_i h_i,\qquad D_\pi=\sum_i d_i.
$$

For any fixed order the sum of $B_\pi$ over all lists is at most $(110 n^2)^m$. At the next step at most $4mn$ cells share a label with a revealed cell, at most $(4m)^2$ share two distinct labels, and at most $m$ repeat a cell. By [LocalCoin.lean](ToroidalQueens/LocalCoin.lean) the sum over cell choices is at most

$$
 n^2+4mnq^2+16m^2q^4+m^2q^4\le22n^2.
$$

The factor of five comes from the masks.

To see how the exponents help, call two positions neighbors when their cells share any label. Pair an order with its reversal. Each position has at least three active labels. Each is a singleton or can be seen from at least one side of the order. Consequently the position contributes at least four to the sum of the two $G$ scores, and at least six if it has a singleton. If it has two distinct neighbors, the latter lie on opposite sides in at least a third of the orders. In that event the contribution is again at least six. This gives expected contribution at least $7/3$ for a position with a singleton or two neighbors.

A position with neither must have one neighbor agreeing on all active labels, hence the same cell. It contributes at least $1/2$ on average to $D$. If all positions are of this kind, the two endpoints of every pair have the same active directions. Such a list consists of **isolated pairs** of identical picks, different pairs sharing no labels. The conclusions of [LocalOrder.lean](ToroidalQueens/LocalOrder.lean) are

$$
 \mathbb E G\ge 2m,\qquad
 3\mathbb E G + 2\mathbb E D\ge 7m,\qquad
 3\mathbb E G\ge 6m+1\quad\text{off the isolated pairs}.
$$

For $r\ge1$ with $r^3\le q$ and $r^e\le m$, suppose $3\mathbb E G+e\mathbb E D\ge6m+k$ on a collection $\mathcal A$. Comparing logarithms and using the arithmetic-geometric mean inequality over the orders gives

$$
 q^{2m}r^k\le\mathbb E_\pi \left(q^{s(u)} B_\pi(u)\right).
$$

This uses $\mathbb E G\ge2m$ when replacing $\log q$ by its lower bound $3\log r$ on the excess. Multiply by $|W(u)|$ and sum over $\mathcal A$. With $B_0=220\cdot4^4$, [LocalAggregate.lean](ToroidalQueens/LocalAggregate.lean) yields

$$
 r^k\sum_{u\in\mathcal A}|W(u)|\le (B_0 m n)^m.
$$

Averaging over the order before summing costs no factorial.

## Choosing a uniform cutoff

Take $r=2B_0\exp(1)$ and $0<\delta\le 1/(2r^6)$. When $r^2\le m\le\delta n$, the bound applies to all lists with $(e,k)=(2,m)$. Hence

$$
 |t_{n,m}|\le \frac{(B_0m)^m}{r^m m!}\le 2^{-m}.
$$

The second inequality follows from $m^m/m!\le e^m$. Crucially, the cutoff $\delta$ is a fixed positive number independent of $n$.

## The fixed-degree limit

For a fixed $m>0$, apply the same estimate with $(e,k)=(0,1)$ to lists outside the isolated pairs. Now $r$ can grow arbitrarily large with $n$. Their total contribution after dividing the sum by $n^m$ tends to zero.

For a paired list each active label occurs exactly twice. The duplicate recurrence leaves $-1$ per pair of labels in that direction to leading order. Each single deletion creates a singleton, so its error is $O_m(1/q)$. Induction in [LocalPairMoment.lean](ToroidalQueens/LocalPairMoment.lean) makes this estimate uniform over the paired lists. The same summation with $(e,k)=(0,0)$ controls the total error.

For a given pair the mask with four active directions contributes $+1$, and each of the other four masks contributes $-1$. The sum over masks is $-3$. There are $n^2$ choices of its cell before excluding at most $4mn$ cells that would share a label with another pair. Accordingly, after dividing by $n^m$, the main signed sum has limiting values

$$
 P_0=1,\qquad P_1=0,\qquad P_{m+2}=-3(m+1)P_m.
$$

The factor $m+1$ counts partners for a specified position. [LocalWickEstimate.lean](ToroidalQueens/LocalWickEstimate.lean) bounds the effect of forbidden cells by $O_m(1/n)$. Since $\binom nm/n^m\to1/m!$, we have $t_{n,m}\to P_m/m!$ at every fixed $m$. The uniform tail estimate now gives

$$
 \lim_{n\to\infty}\sum_{m\le\delta n}t_{n,m}
 =\sum_{m\ge0}\frac{P_m}{m!}
 =\sum_{j\ge0}\frac{(-3/2)^j}{j!}=e^{-3/2}.
$$

The summation goes through odd orders. The final coefficient splitting uses the additional coprimality with three.
