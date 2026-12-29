# A shorter expansion by connected systems of partitions

This proof uses the exponential bound in [the sparse lemma](fourier_sparse.md). Its input for the term of order \(q\) stops at **\(2q+2\) positions**. The argument applies also to the abelian extension of [the rigidity lemma](structure-gradient-stability.md), with the periodicity assertion stated only for cyclic groups. Let \(n=|G|\) be coprime to six and let \(u=1/n\).

## Signed measure and logarithm

Let \(P\) be the uniform law of the tuple \(L=(x,y,x+y,x-y)\), \(P_0\) the product law of four uniform elements, and \(\mu=P-P_0\). For \(m\) independent rows write \(I_m\) for the indicator that all four columns are injective. Put
\[
 U_m=\frac{n^m}{(n)_m},\qquad H_m=\int I_m\,dP^{\otimes m},\qquad
 W_m=n^m\int I_m\,d\mu^{\otimes m},\qquad W_0=1 .
\]
For the normalized support coefficients \(b_m\) of the sparse lemma we have, for \(0\le m\le n\),
\[
 b_m=\frac{U_m^3 W_m}{m!},\qquad
 W_m=n^m U_m^{-4}\sum_{j=0}^m(-1)^{m-j}\binom mj U_j^4 H_j. \tag{1}
\]
Indeed, mark \(m\) positions by \(\mu\), leaving product law at all others. After averaging the other positions, the normalized permutation test in each column becomes \(U_m\) times injectivity on the marked positions. Multiplying by \(\binom nm\) gives the first identity. If just \(j\) positions among the \(m\) have law \(P\), the probability of injectivity on the \(m\) positions is \(H_j(U_j/U_m)^4\). Expanding \(\mu\) proves the second identity.

Define \(C_m\) by the formal expansion
\[
 \log\sum_{m\ge0}\frac{W_m}{m!}t^m
 =\sum_{m\ge1}\frac{C_m}{m!}t^m .
\]
Use \(W_m=0\) for \(m>n\). Let \(\pi\) consist of four partitions \(\pi_1,\ldots,\pi_4\) of the row indices, imposing equality of the indicated column within each block. Write \(1_\pi\) for the equality indicator and
\[
 w(\pi)=\prod_{j=1}^4\prod_{B\in\pi_j}(-1)^{|B|-1}(|B|-1)! .
\]
Inclusion-exclusion gives \(I_m=\sum_\pi w(\pi)1_\pi\). To check this, group permutations within each actual fiber by their cycles, and sum their signs. Call \(\pi\) connected if joining the vertices in each block gives a connected graph. Decomposing the four partitions into their common connected components gives
\[
 C_m=\sum_{\pi\ \mathrm{connected}} w(\pi)n^m\int 1_\pi\,d\mu^{\otimes m}. \tag{2}
\]
Indeed, the weights and integrals multiply on components, and expanding the exponential of the right side enumerates all set partitions into such components, with the multinomial factors for allocating row indices. This identity is formal and requires no convergence assumption.

## A rank saving from the nonzero Fourier relations

**Lemma.** \(C_1=0\), \(C_2=-3+4u-u^2\), and
\[
 |C_m|\le(m!)^4 n^{-\lceil m/2-1\rceil}\qquad(m\ge3). \tag{3}
\]

**Proof.** The signed mass of one row is zero. The probability \(H_2\) is \((1-u)(1-3u)\) by excluding the four lines through the first point, which intersect only there. Equation (1) gives the formula for \(C_2=W_2\).

Fix a connected pattern \(\pi\). For block \(B\) in column \(j\), the indicator that its coordinates are equal has the Fourier expansion
\[
 n^{1-|B|}\sum_{\substack{\alpha_i\in\widehat G,\ i\in B\\ \sum_{i\in B}\alpha_i=0}}
 \ \prod_{i\in B}\alpha_i(x_{ij}),
\]
where \(\widehat G\) is written additively. Each row law has transform
\[
 \widehat\mu(\alpha_1,\ldots,\alpha_4)
 =1_{\alpha_1+\alpha_3+\alpha_4=\alpha_2+\alpha_3-\alpha_4=0}
   -1_{\alpha_1=\cdots=\alpha_4=0}.
\]
Consequently \(0\le\int1_\pi\,d\mu^{\otimes m}\le\int1_\pi\,dP^{\otimes m}\), since all Fourier contributions are nonnegative and the latter integral also admits zero rows. When the former integral is positive, choose one of its frequency assignments. In every row at least three frequencies are nonzero by pairwise invertibility. In every block the nonzero frequencies sum to zero, so there are zero or at least two of them.

Form a graph on the rows by joining two in the same block when both frequencies there are nonzero. Every vertex has a neighbor. No component has a cut vertex. Indeed, suppose removing \(v\) splits its component into two or more parts. For any part \(D\), sum the two row relations over \(D\). The full blocks of nonzero frequencies cancel. Every other contribution is minus the frequency at \(v\) in a block incident with \(D\), with its column's direction vector as multiplier. Each such block meets only one part, since all of its nonzero rows form a clique. Thus the frequencies at \(v\) belonging to each part form a nonempty relation among the four directions. Each part requires at least three distinct directions. This is impossible with only four in total.

For a component of size \(s\ge3\), choose a linear order with every internal vertex having both an earlier and a later neighbor. For completeness, start on any cycle, ordered along a path obtained by deleting one edge. Each remaining connected piece must attach to at least two distinct vertices of the ordered set, since there is no cut vertex. Choose a path between two attachments with all internal vertices in the piece and insert them between the two attachments in path order. Iteration gives the required order. For size two use either order.

Expose independent uniform board points in this order. At a row with \(a\) distinct columns shared through nonzero incidences with earlier rows, the cost in probability to meet the equalities is at most \(n^{-\min(2,a)}\). For the reverse order let \(b\) be the analogous number. At every internal vertex \(a,b\ge1\) and \(a+b\ge3\), hence
\[
 \min(2,a)+\min(2,b)\ge3.
\]
At either endpoint the sum is at least two. Thus the better of the two orders costs at least \(\lceil(3s-2)/2\rceil\) powers of \(1/n\). The argument also applies to a two-vertex component, where this bound is two.

If there are \(h\) components, the nonzero incidences cost at least \(\sum_s(3s-2)/2=3m/2-h\) powers in total, with the sum taken over components. The original equality pattern is connected, so its remaining equalities include a tree connecting these components. Conditional on their internal nonzero equalities, the components are independent, and each chosen single label in each has uniform law by translating all its points by a common element of \(G^2\). Peeling the leaves of the tree therefore costs a further \(h-1\) powers. The exponents are integers, giving at least \(\lceil3m/2-1\rceil\) in all. This controls the integral with \(P\), and hence with \(\mu\). Finally \(\sum_\pi |w(\pi)|=(m!)^4\) by counting four permutations by their cycles. Inserting the factor \(n^m\) proves (3). \(\square\)

## Evaluation of the truncated series

Let \(D=t\frac{d}{dt}\) and define the polynomial \(V_j\) by
\[
 V_j(m)=[x^j]\prod_{i=0}^{m-1}(1-ix)^{-3}.
\]
This is a polynomial of degree at most \(2j\), since the coefficient of \(x^\ell\) in the logarithm is \((3/\ell)\sum_{i=0}^{m-1}i^\ell\), of degree \(\ell+1\). In particular \(V_0=1\) and \(V_1(m)=3m(m-1)/2\).

**Expansion theorem.** Fix \(q\ge0\) and \(\delta>0\) sufficiently small for both localization and the sparse estimate. Uniformly for \(|t|\le1\),
\[
 \sum_{m\le\delta n} b_m t^m
 =
 \sum_{j=0}^q u^j V_j(D)
 \exp\left(\sum_{k=2}^{2q+2} C_k \frac{t^k}{k!}\right)
 +O_q(u^{q+1}). \tag{4}
\]
Here and below \(\delta\) is fixed independently of \(q\).

**Proof.** Use the exponential bound for the sparse coefficients to discard \(m>L\) up to \(\delta n\), where \(L=\lceil A_q\log n\rceil\) for a sufficiently large constant \(A_q\). This costs \(O_q(u^{q+1})\). In the algebra of power series with norm \(\sum_m|a_m|2^m\), (3) gives
\[
 \left\|\sum_{k=2}^L C_k t^k/k!\right\|=O_q(1),\qquad
 \left\|\sum_{k=2q+3}^L C_k t^k/k!\right\|=O_q(u^{q+1}).
\]
Indeed, for either parity the ratio of consecutive majorants \(2^k(k!)^3 n^{-\lceil k/2-1\rceil}\) two steps apart is at most \(4L^6/n\). Exponentiating, the two exponentials cut at \(L\) and at \(2q+2\) differ by \(O_q(u^{q+1})\) in this norm, by submultiplicativity and the power series for the exponential. The coefficients of the former through \(L\) are exactly \(W_m/m!\).

For \(m\le L\), we have
\[
 U_m^3=\sum_{j=0}^q u^j V_j(m)+O_q\big((1+m)^{2q+2}u^{q+1}\big).
\]
For example, on \(|x|=1/(4(1+m)^2)\) the generating product is bounded by an absolute constant by taking logarithms. The estimate follows by Cauchy's formula and \(u(1+L)^2=o(1)\). The coefficient errors remain summable by the preceding norm bound, as any fixed polynomial in \(m\) divided by \(2^m\) is bounded. Replacing the finite sum through \(L\) of the shorter exponential with its entire series after applying \(V_j(D)\) gives an error \(O_q(u^{q+1})\) on \(|t|\le1\), by increasing \(A_q\). Equation (1) now proves (4). \(\square\)

For cyclic groups and each fixed \(k\), \(C_k\) is a polynomial in \(u\) with bounded periodic coefficients. One way to see this is to use (2). Expand each row of \(\mu\) as \(P-P_0\). For a term with \(a\) rows of \(P\) and \(b=k-a\) rows of \(P_0\) there are \(2a+4b\) independent scalar variables modulo \(n\). The block equations have an integer matrix \(M\) of rational rank \(r\). Diagonalizing by integer unimodular operations gives probability \(n^{-r}\prod_{i=1}^r\gcd(n,d_i)\), where \(d_i\) are the nonzero Smith factors. Multiplication by \(n^k\) gives a Laurent polynomial with periodic coefficients. On every admissible residue class (3) rules out all powers below \(\lceil k/2-1\rceil\). In particular no negative powers remain for \(k\ge2\).

A sharper restriction on the possible periods follows from (1). For \(H_j\), each row of the equality matrix has Euclidean norm at most two and the rank is at most \(2j-2\) by translation. For \(j\ge2\) the nonzero Smith factors divide any full-rank nonzero minor, hence are at most \(2^{2j-2}\) by Hadamard. The periodic coefficients of \(C_k\) can thus be expressed using \(\gcd(n,a)\) for \(a\le2^{2k-2}\). Through order \(q\) it suffices to take \(a\le2^{4q+2}\), with the degree cut in (4). This assertion bounds the possible dependence. There can be many cancellations.

Expanding the right side of (4) gives
\[
 e^{-3t^2/2}\left(1+\sum_{j=1}^q P_{j,n}(t)u^j\right)+O_q(u^{q+1}).
\]
The \(P_{j,n}\) have rational periodic coefficients and degrees at most \(4j\). Indeed an exponent term of positive order \(i\) has degree at most \(2i+2\le4i\) by (3). On applying \(D\) to the Gaussian times a polynomial, the polynomial degree increases by at most two. This proves the degree bound by \(\deg V_j\le2j\). This also gives an alternative proof of [the full expansion](fourier_expansion.md) with fewer required inputs. The exponential localization error allows the substitution \(t=1\) and multiplication by \(n^3(n!)^3/n^{2n}\) for the original toroidal count.

