# How the uniform bound removes possible arithmetic factors

Here is a strengthening of [the connected expansion](connected.md) for all finite abelian groups $G$ with $n=|G|$ coprime to six. It also gives a way to predict exactly which arithmetic factors can enter the cyclic asymptotic. All constants in this note apply at a fixed order of expansion.

For a finite abelian group $A$ of admissible order put $h_A(G)=|\operatorname{Hom}(A,G)|$. For $A$ trivial this is one. Write $w(A)=\max_p\dim_{\mathbb F_p} A[p]$, the number of nontrivial invariant factors. Here $A[p]=\{x:px=0\}$, and $w(0)=0$. By the invariant factor decomposition, $h_A(G)\le n^{w(A)}$. Multiplying $h_A$ and $h_B$ corresponds to taking $A\oplus B$. The number $w$ is subadditive on direct sums.

**Separation lemma.** For a finite combination with rational or complex coefficients and integer $r$, collect isomorphic $A$ and identical $r$ first. If
\[
 \Big|\sum_{r,A} c_{r,A} n^{-r} h_A(G)\Big|\ \ll n^{-b}
\]
uniformly on these groups, every nonzero coefficient satisfies $r-w(A)\ge b$.

**Proof.** First, for the indices in a finite list of distinct pairs $(r,A)$ the functions $n^{-r}h_A(G)$ are linearly independent as functions of $G$. Vary a cyclic component of order $\ell^k$ for some prime $\ell>3$ absent from the list of orders of $A$, fixing the remaining group $G_0$. The factors of $\ell^{-kr}$ separate all $r$ by uniqueness of a Laurent polynomial on infinitely many points. For fixed $r$ take $G_0$ to be the product of cyclic groups of order $p^j$ with independent multiplicities $t_{p,j}=0,1,\ldots$ for each prime and exponent occurring in the list, including intermediate exponents. Then $h_A(G_0)$ is a monomial in the independent quantities $p^{t_{p,j}}$ of exponents
\[
 e_{p,j}=\sum_i\min(j,a_{p,i}),
\]
where $p^{a_{p,i}}$ are the elementary divisors of $A$ at $p$. The differences $e_{p,j}-e_{p,j-1}$ recover the number of divisors with exponent at least $j$, so the monomials are distinct. Uniqueness on the infinite rectangular grid gives independence.

Fix any prime $p>3$ and append a summand $(\mathbb Z/p)^k$ to an arbitrary fixed $G_0$. Each term changes by the factor $p^{-k(r-\dim A[p])}$. For each exponent smaller than $b$, growth as $k\to\infty$ forces the corresponding group of coefficients, evaluated on $G_0$, to sum to zero. This holds for every $G_0$, so independence proves each coefficient is zero. Take the maximum over primes to finish. $\square$

In the connected argument the expansion of $H_j$ by integer diagonalization gives a finite sum of $u^r h_A(G)$, $u=1/n$, by discarding all powers of two and three in a diagonal matrix. The terms in $W_m$ and $C_m$ are again finite such Laurent polynomials, since $U_m^{-4}U_j^4=\prod_{i=j}^{m-1}(1-iu)^4$. The uniform bound on $C_m$ and separation lemma give
\[
 c_{r,A}(C_m)\ne0\quad\Longrightarrow\quad
 r-w(A)\ge \lceil m/2-1\rceil
 \quad(m\ge2).
\]
For even and odd $m$, the first nonzero *ordinary* power of $u$ allowed by this bound therefore has a coefficient **independent of $G$**. More generally the asymptotic through uniform order $q$ is obtained by keeping precisely the terms with $r-w(A)\le q$ in the final polynomial, after expanding the connected exponential and differential operators through order $q$ in the nonconstant factors. This is finite, since $C_2=-3+4u-u^2$, every other term in the exponent has effective order at least one, and the terms with $m>2q+2$ are already in the error. Effective orders add or improve under multiplication. All errors are $O_q(n^{-q-1})$. This gives a single uniform expansion rule for cyclic and noncyclic boards. On cyclic groups every $h_A$ is bounded in $n$, so ordinary powers apply, and at order $u^q$ all arithmetic terms in the connected exponent come from $m\le 2q$.

In particular, on cyclic groups at order $u^3$ only the cumulants through $C_6$ can have arithmetic contributions. By [the line-intersection computation](../notes/referee_connected.md), all terms through $C_4$ are ordinary polynomials and through degree three $C_5$ contributes $240\gcd(n,5)u^3$ while $C_6$ has no arithmetic term. Thus the third relative coefficient is of the form $c+2\gcd(n,5)$ for a rational constant $c$ even without the computation of $H_7,H_8$. In particular two different periodic values do occur. To see that the arithmetic term cannot be absorbed into a constant with smaller error, use the families $n=5^k$ and $n=7^k$.

