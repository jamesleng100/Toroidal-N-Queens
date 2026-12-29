# Odd-order strong complete mappings

I reviewed [the odd-order section](../paper/odd.tex), including the use of localization, the spectral step, the phase obstruction, the estimate on connected patterns and the rectangle count. I found one scalar inversion in the draft I reviewed. The correction preserves the proof. Below I give an independent formula for the phase factor by a finite tensor presentation. It works also at the prime three.

## Checks of the proof

* The pair projection to \(P,Q\) has inverse \(y=(P^{-1}Q)^{-1/2}\), \(x=Py^{-1}\). The right-hand square root uses the unique power inverse on the odd-order group. The inversion and exchange of axes give exactly the two conditions of a strong complete mapping with the convention \(ab,a^{-1}b\).
* The walk on \(G\times G\) has Fourier scalar \(\mathbf 1_{\rho=\sigma}/(\dim \rho)^2\) on \(\rho\otimes\sigma\). Indeed averaging the conjugator gives \(\overline{\chi_\sigma(a)}/\dim\sigma\) against \(\rho(a)\), so taking the trace and dividing by \(\dim\rho\) gives this scalar. Eigenvalue one occurs exactly on \(N\)-invariants because \(N\) is normal and the quotient is \(G_{\rm ab}\) via multiplication. The gap is valid for the conjugation action on operators.
* I get \(R_{ax}R_x p=a p x^{-1} a x\). Its action on functions is the inverse sampled operator. The law is inversion-invariant. Passing to projectors loses at most the stated factor two. Averaging over \(N\) gives a positive trace-one operator commuting with \(N\), with a simple leading eigenvalue by the Hilbert--Schmidt error. Its leading line has constant modulus by transitivity. An exact normalized eigenvector \(U\) satisfies \(U(apa)=U(a^2)U(p)\), and thus \(U(a^{-1})=U(a)^{-1}\) by taking an odd-order square root. This yields the Jensen identity. The converse follows by zero error, so the normalized solutions are orthogonal since the action is transitive.
* At each fixed shift, the two left-translation ratios are within \(O(\lambda)\) of one another up to scalars. Indeed the squared distance of independent copies of their quotient is \(2(1-|\mathbb E(V_s/Z_s)|^2)\). Replacing one ratio by the other now gives exactly the approximate midpoint equation. Normality of \(N\) puts the normalized translate of \(U_s\) in \(\mathcal J\), so the approximate cocycle becomes exact by orthogonality.
* **Scalar correction.** For \(D_s f(x)=f(sx)/U_s(x)\) the composition is \(D_tD_s=U_s(t)^{-1}D_{st}\). The original draft had \(U_s(t)\). The projector argument uses conjugation by these operators and cancels either scalar. An invariant line gives the exact prescribed derivative by evaluating at the identity. The quotient of the two normalized functions is a character. This gives all exact tuples, and the first two slots are close to their exact values by independence of \(x,y\). The bound on the number of tuples, the \(1/3\) squared-mean gap and the rank-one and rank-two insertion tests suffice for the localization theorem. All directional derivative entropy estimates used there only require the six bijective pair projections.
* The sandwich calculation has \((sx^2s)^{-1}(sx)^2=s^{-1}x^{-1}sx\), conjugate to \([s,x]\) with the indicated sign. Both left and right multiplication by \(G'\) act by scalars on a Jensen phase. Thus its restriction to \(G'\) is conjugation-invariant. The two equalities \(U_{sg}=U_{gs}=U_s U_g\) for \(g\in G'\) show \(U_{sgs^{-1}}=U_g\) by comparing \(sg=(sgs^{-1})s\). All phases in \(\mathcal Q\) consequently descend to \(G/\gamma_4\).
* The product \(P(H)\) of a normalized \(H\) over the group satisfies \(P(H)^3=1\) by inversion and squaring. The tuple product is \(P(H)^{-2}=P(H)\). If \(3\mid|\gamma_4|\), the product is automatically trivial. Otherwise, after passage to the nilpotent quotient, a central subgroup of order three inside the derived subgroup of a nonabelian Sylow three-subgroup exists by the class equation. Both \(H\) and any \(U_x\) restrict to characters on that central subgroup, giving exactly \(H(x)^3\) as the product on each coset. The descended phase still satisfies the defining equations. If a quotient by a central subgroup were cyclic the group itself would be abelian, so noncyclicity survives. The direct-product argument for factors of coprime order is valid by multiplicativity on commuting pairs. In the obstructed case the transfer calculation on a generator of the cyclic Sylow subgroup counts its fixed cosets modulo cubes, correctly giving a surjection. The index of the image's kernel in the domain is the Sylow order, and the kernel size is prime to three, so the lifted phase has nontrivial product.
* The connected-pattern bound works for all four-column arrays with the pair property. A row seen in fewer than three nonsingleton columns contributes zero by integrating that row first. Leaf pieces with a unique private vertex are bridges to a cut vertex sharing at least three columns, precluding two such bridges at a common cut vertex. This proves the disjoint charging and leaf bound. The prescribed-endpoint ordering follows by extending an initial path, since every remaining component attaches in at least two places in a piece without a cut vertex. Every cut vertex has a later neighbor in a child piece and an earlier one in the parent piece. Summing the two capped counts gives the stated bound with integer rounding, also for \(m=3\) without a cut. Expanding the product signed measure costs \(2^m\), and the ratio comparison four steps apart is sufficient.
* In the count of triple intersections, the possibilities \(j,i\), \(l,i\), \(j,l\) for labels on \(ac,bc\) each specify one potential \(b,c\) for fixed \(a\). Removing the forbidden \(ab\) cases gives exactly the triple rectangle and three mixed rectangles, each counted once per specified role of \(o\). Averaging gives weights \(1/4\) per triple and \(1/2\) per pair. In the group array there are no three-direction rectangles, by the odd order of each relative permutation. The mixed counts in directions \(XY,PQ\) give \(bc=cb\), and in the second case \(z^2=bc\) uniquely determines \(z\). In directions \(XP,YP\) I get \(btb^{-1}=t^{-2}\) and \(b^{-1}tb=t^{-2}\), respectively. Each conjugacy class fixed by this power contributes \(n\) pairs, excluding the identity class for distinct corners. These checks give the stated value \(J=1+k+2k_*\) and agree with the abelian specialization including its three-torsion term.


### Explicit stability constants

For a phase equation with error \(\lambda\le 10^{-4}\), one can take a distance of \(500\lambda\) from some tuple up to independent scalar factors, measuring the sum of squared \(L^2\) errors and then taking the square root. Indeed the two translation ratios differ up to a scalar by at most \(4\lambda\), so the midpoint error is at most \(6\lambda\). The first projector is within \(32\lambda\) of its group average in Hilbert--Schmidt norm. A projector error \(\rho\) gives vector error up to a scalar at most \(\sqrt2\rho/(1-\rho)\), so the ratios are within \(46\lambda,50\lambda\) of their respective multiples of the same Jensen phase. Three times \(46\lambda\) is less than \(\sqrt2\), which suffices for the exact cocycle relation. The second projector errors are at most \(100\lambda\), giving vector errors at most \(143\lambda\) in each of the last two slots. The residual product of the first two slots thus has error at most \(287\lambda\) from a scalar. Its mean factors, so each normalized ratio has distance at most \(287\lambda\) from a constant of modulus one. The sum of the four squared errors is bounded by \(500^2\lambda^2\). In particular the tensor reduction with \(\lambda=4\sqrt\kappa\) gives an angular bound \(2001\sqrt\kappa\) for \(\kappa\le10^{-10}\).

## Computing the phase group by tensors

All groups in this subsection have odd order. Use additive notation for phase values in \(\mathbb T=\mathbb R/\mathbb Z\), with zero phase at the identity. Any fractions with denominator a power of two are taken on the odd-order subgroup of \(\mathbb T\). Write
\[
 H=G/\gamma_4(G),\qquad A=H',\qquad D=[H,A],\qquad
 V=H/A,\qquad W=H/D,\qquad C=A/D\subset W .
\]
Here \(D\) is central, \(A\) abelian, and \(W\) has a canonical additive abelian group structure described below. Write \(w_x\) for the image in \(W\) of \(x\in H\),
\[
 c(x,y)=w_{[x,y]}\in C,\qquad r(z,x,y)=[z,[x,y]]\in D .
\]
Take \(\operatorname{Sym}^2 W\) to be the quotient of \(W\otimes_{\mathbb Z} W\) by exchanges, writing \(v\odot w\) for a symmetric tensor.

**Tensor formula.** Let \(M\) be the quotient of \(A\oplus\operatorname{Sym}^2 W\) by the subgroup generated by
\[
 \left(
 r(z,x,y),\quad
 -4w_z\odot c(x,y)+2w_x\odot c(y,z)+2w_y\odot c(z,x)
 \right)
 \tag{1}
\]
for \(x,y,z\in H\). Then
\[
 \boxed{|\mathcal Q(G)|=|V|\,|M|.} \tag{2}
\]
In particular the multiplier in the enumeration formula is \(|V|^2|M|\). To impose (1) it suffices to take \(x,y,z\) among lifts of any additive generators of \(W\). This gives at most \((\log_3 n)^3\) relations on the direct sum of cyclic factors of \(A\) and the cyclic factors of the symmetric square. The latter factors have orders \(\gcd(d_i,d_j)\) for \(i\le j\) if \(W\) has cyclic factors of orders \(d_i\). No enumeration over group elements is required once these data and the commutator maps on generators are given.

### Commutator coordinates

The proof of descent in the manuscript lets us work with \(H\). We use \([x,y]=xyx^{-1}y^{-1}\). Since \([H,A]\) is central, bracketing an element of \(A\) with the other variable in \(H\) is multiplicative in each argument and trivial when the other variable is in \(H'\). In particular \(A\) is abelian. The commutator modulo \(D\) is alternating and biadditive on \(V\), by the class-two commutator identity in \(H/D\). The addition on \(W\) is
\[
 w_x+w_y=w_{xy[x,y]^{-1/2}} .
\]
It is commutative since \(xy=[x,y]yx\), and associative by the biadditivity of the central correction \(c\) modulo \(D\). In this notation
\[
 w_{xy}=w_x+w_y+\tfrac12 c(x,y).
 \tag{3}
\]
The map \(r\) is trilinear on \(V\). We often suppress the lifts of the inputs in \(c,r\).

The Jensen phases on \(H\) are exactly the characters of the additive group \(W\). Indeed the formula \(U(xy)=U(x)+U(y)+U([x,y])/2\) from the proof gives additivity on \(W\). Conversely (3) yields the Jensen equation for every additive character. Define
\[
 b(w_x,w_y)=[x,y]-\tfrac12\big(r(x,x,y)+r(y,x,y)\big)\in A.
 \tag{4}
\]
Here and below we add and subtract commutators as elements of the abelian group \(A\). This alternating map is bilinear. For a verification, put \(F(x,y)=[x,y]\). Then
\[
 F(xy,z)=F(x,z)+F(y,z)+r(x,y,z).
\]
Applying this to \(xy=[x,y]yx\) gives \(r(x,y,z)+r(y,z,x)+r(z,x,y)=0\). Replacing \(xy\) by \(xy[x,y]^{-1/2}\) in the formula for \(F(xy,z)\) adds \(r(z,x,y)/2\) to its right side. Substituting in (4) gives
\[
 b(w_x+w_y,w_z)-b(w_x,w_z)-b(w_y,w_z)
 =\tfrac12\big(r(x,y,z)+r(y,z,x)+r(z,x,y)\big)=0.
\]
Alternation follows immediately from (4), and \(b(w_z,c(x,y))=r(z,x,y)\).

### From phases to symmetric tensors

For \(f\in\mathcal Q(H)\) let
\[
 B(x,y)=f(xy)-f(x)-f(y).
\]
By the descent argument in [the manuscript](../paper/odd.tex), \(B\) factors through \(W\) in both variables, \(B\) is additive in the second variable, \(B(C,C)=0\), and \(f|_A=\ell\) is a character. The cocycle identity for \(B\) and (3) give
\[
 B(xy,z)=B(x,z)+B(y,z)+\tfrac12 B(x,c(y,z)).
 \tag{5}
\]
We write \(B(x,y)\) also for \(B(w_x,w_y)\). The map \(L(x,y,z)=B(x,c(y,z))\) is trilinear on \(V\), by \(B(C,C)=0\) and (5) applied with third argument in \(C\). Comparing (5) in the two orders yields
\[
 B(c(x,y),z)=\tfrac12(L(x,y,z)-L(y,x,z)).
 \tag{6}
\]
Using (3) in (5) and subtracting half of (6) gives the defect of additivity in the first variable as \(\tfrac14(L(x,y,z)+L(y,x,z))\). Consequently
\[
 P(w_x,w_y)=B(x,y)-\tfrac14 L(x,x,y)
 \tag{7}
\]
is bilinear on \(W\). It agrees with \(B\) when either argument is in \(C\), so \(L(x,y,z)=P(w_x,c(y,z))\).

Comparing \(f(xy)\) with \(f([x,y]yx)\) gives
\[
 \begin{aligned}
 \ell([x,y])
 &= B(x,y)-B(y,x)-B([x,y],yx)\\
 &= P(w_x,w_y)-P(w_y,w_x)
     +\tfrac34\big(L(x,x,y)+L(y,x,y)\big).
 \end{aligned} \tag{8}
\]
In the second line we used \(B([x,y],yx)=B(c(x,y),w_x+w_y)\) and (6). Taking the commutator of \(z\) with \([x,y]\) in (8) gives
\[
 \ell(r(z,x,y))=P(w_z,c(x,y))-P(c(x,y),w_z).
\]
For \(z=x\) and \(z=y\) the last difference equals \(\tfrac32 L(z,x,y)\) by (6). Hence (4) and (8) show
\[
 P-P^{\rm t}=\ell\circ b,\qquad P=S+\tfrac12\ell\circ b
\]
with \(S\) symmetric bilinear. Write \(S_z=S(w_z,c(x,y))\), \(R_z=\ell(r(z,x,y))\), using cyclic permutations for \(S_x,S_y,R_x,R_y\). Substituting \(P=S+\ell\circ b/2\) in (6) gives
\[
 S_z-\tfrac12 R_z=\tfrac12(S_x+S_y)+\tfrac14(R_x+R_y).
\]
Since \(R_x+R_y+R_z=0\), this is exactly
\[
 4 S_z-2 S_x-2 S_y=R_z .
 \tag{9}
\]
Thus \((\ell,S)\) is a character on \(M\).

### Integrating the tensor data

Conversely, start with any \((\ell,S)\) satisfying (9). Taking \(z\in A\) gives \(S(C,C)=0\) since \(c(x,y)\) generate \(C\). Put
\[
 P=S+\tfrac12\ell\circ b,\qquad L(x,y,z)=P(w_x,c(y,z)),\qquad
 B(x,y)=P(w_x,w_y)+\tfrac14 L(x,x,y).
\]
Then \(P(C,C)=0\), \(L\) descends to a trilinear map on \(V\), and (9) gives (6) by the preceding algebra. Thus (3) yields (5) by expanding \(B(xy,z)\). Additivity in the second argument on \(W\) gives \(B(x,yz)=B(x,y)+B(x,z)+L(x,y,z)/2\), proving the cocycle identity. Formula (8) holds in reverse, because \(P-P^{\rm t}=\ell\circ b\) and (6) still gives \(R_z=3L(z,x,y)/2\) for \(z=x,y\).

Consider the central extension \(E=\mathbb T\times H\) with multiplication
\[
 (s,x)(t,y)=(s+t+B(x,y),xy).
\]
The cocycle identity proves associativity. Comparing \((0,x)(0,y)\) with \((\ell([x,y]),[x,y])(0,y)(0,x)\) using (8) shows that every commutator in \(E\) has the form \((\ell(a),a)\), \(a\in A\). This graph is a subgroup since \(B(A,A)=0\), and the projection of the commutator subgroup onto \(A\) is surjective. Hence the graph equals \(E'\). The abelian extension \(E/E'\) of \(V\) by \(\mathbb T\) splits. To see this, lift a family of cyclic direct-factor generators of \(V\), and adjust each lift of a generator of order \(d\) by a \(d\)-th root in the circle so that its \(d\)-th multiple vanishes. These lifts give a section.

Let \(\chi:E\to\mathbb T\) be a retraction to the central subgroup and set \(f(x)=-\chi(0,x)\). Then \(f|_A=\ell\) and \(f(xy)-f(x)-f(y)=B(x,y)\). Additivity of \(B(x,\cdot)\) in \(W\) is exactly the Jensen condition required for \(f\). Two choices differ by a character of \(V\), and all those characters may be added. There are \(|V|\) such choices for each character of \(M\). This proves (2).


## Closed factor away from the primes two and three

Suppose \(3\nmid n\). Let \(K\) be the kernel of \(c:\bigwedge^2 V\to C\) and put
\[
 E_3=\bigwedge^3 V/(V\wedge K).
\]
Then
\[
 |V|\,|C|\,|\operatorname{Sym}^2 V|
 \ \le\ |\mathcal Q(G)|\ \le\
 |H|\,|\operatorname{Sym}^2 V|\,|E_3|.
 \tag{10}
\]
**Equality on the right holds whenever \(W\to V\) splits additively**, in particular if \(H\) has exponent a prime \(p>3\). Thus for exponent \(p>3\), with \(d=\dim_{\mathbb F_p} V\), the full multiplier is
\[
 |V|\,|\mathcal Q(G)|= |H|\,p^{d+\binom{d+1}{2}+\dim E_3}.
\]

To prove (10), characters \(\ell\) killing \(D\) and any symmetric \(S\) lifted from \(V\) solve (9), giving the lower bound. For the other bound, \(S(C,C)=0\) means its restriction to \(W\times C\) factors through \(V\times C\). The function \((w_z,c(x,y))\mapsto R_z\) is the restriction of \(\ell\circ b\) there. By Jacobi the three cyclic values \(R_z/6,R_x/6,R_y/6\) solve (9) in the respective \(S\)-slots. After subtracting them the new equations say \(2S_z=S_x+S_y\) and its cyclic permutations, hence all three entries are equal since three is invertible. Thus
\[
 (z,x,y)\longmapsto S(w_z,c(x,y))-\tfrac16 R_z
\]
is trilinear and alternating on \(V\). It defines a character of \(E_3\), since the last two variables enter through \(c\). There are \(|A|\) choices of \(\ell\), and at most \(|E_3|\) choices of this alternating form. For prescribed restriction to \(W\times C\), any two extensions differ by a symmetric form on \(V\). This proves the upper bound using \(|V|\,|A|=|H|\). With a splitting \(W\simeq V\oplus C\), every proposed alternating form defines a valid restriction to \(V\times C\), because it kills \(V\wedge K\). Extend arbitrarily on \(V\times V\), by symmetry on \(C\times V\), and by zero on \(C\times C\). This proves equality.

### Two tests of the hypotheses

**A nonsplit example.** For \(p>3\), take the additive group \(W\) generated independently by \(x,y,z,a,b\) of orders \(p^2,p,p,p,p\), respectively. Set \(C=\langle px,a,b\rangle\), \(V=W/C\). Use the alternating pairing \(c(x,y)=px,\ c(y,z)=a,\ c(z,x)=b\) on \(V\). The law
\[
 v*w=v+w+\tfrac12 c(v,w)
\]
is associative by bilinearity and centrality, with commutator \(c\). This gives a class-two group \(H=G\) of order \(p^6\), \(K=0\), \(|E_3|=p\). The alternating form in the proof must vanish because \(S(z,px)=pS(z,x)=0\). The lower bound is attained and the upper bound is strict. Hence the additive extension data of \(W\) can matter.

**A three-group.** For the Heisenberg group over \(\mathbb F_3\), \(V\) has dimension two, \(C=A\) dimension one and \(D=0\). The additive group \(W\) is elementary abelian. The sum \(S_z+S_x+S_y\) for a form vanishing on \(C\times C\) is alternating on \(V\), hence zero. In characteristic three this sum is exactly the left side of (9) up to a nonzero scalar. Thus \(S\) has three independent entries on \(V\times V\) and two more on \(V\times C\), and \(\ell\) is arbitrary. We get \(|\mathcal Q|=3^8\), while inserting the same dimensions in the split formula for \(p>3\) would give \(3^6\).

### A rank formula in characteristic three

When \(W\) is elementary abelian of exponent three, \(V,C\) are vector spaces and \(D\) is elementary abelian or trivial by trilinearity of \(r\). Write \(d=\dim V\), \(j=\dim C\). Define
\[
 F:V\otimes\bigwedge^2 V\longrightarrow D\oplus(V\otimes C)
\]
on \(z\otimes(x\wedge y)\) by
\[
 F(z\otimes(x\wedge y))=
 \big(r(z,x,y),\ z\otimes c(x,y)+x\otimes c(y,z)+y\otimes c(z,x)\big).
\]
The tensor formula gives
\[
 |\mathcal Q(G)|=|H|\cdot 3^{\binom{d+1}{2}+dj-\operatorname{rank}F}.
\]
Indeed the relations with \(z\in A\) first kill \(\operatorname{Sym}^2 C\). Splitting \(W=V\oplus C\), the other relations then have image in \(D\oplus(V\otimes C)\) equal to that of \(F\) up to a sign on the second component, since \(-4\) and \(2\) both equal \(-1\) in the field. This proof does not require \(A\) to be elementary abelian. In class two, \(D=0\) and \(F\) factors through \(\bigwedge^3 V\). In the Heisenberg example \(\bigwedge^3 V=0\), recovering the additional factor of nine.

## Reproducible checks

Run `python3 experiments/odd_audit.py` from the repository root. The script uses only group table constructors from the companion program. It computes the index of the lattice of relations (1) by integer row operations. In each column Euclidean operations leave one gcd pivot and zero out the new row there. Entries in subsequent columns may be reduced modulo the corresponding cyclic orders since the later triangular basis rows still generate a lattice containing those diagonal relations. At termination the index is the product of the pivots.

For small groups the script also solves the equations
\[
 f(xy)+f(xy^{-1})=2f(x)+f(y)+f(y^{-1}),\qquad f(e)=0,
\]
directly by the same integer algorithm. They are equivalent to the derivative definition of \(\mathcal Q\). The forward implication follows by taking a left difference in \(x\). Conversely the second difference on the left minus \(2f(x)\) is invariant under every left translation of \(x\), hence equals its value at the identity. Solutions have \(nf=0\) by the odd-order power formula. Taking the cokernel index after adjoining the diagonal relations \(n e_i=0\) therefore gives the count of all solutions.

The [recorded run](../experiments/odd_audit.out) matched the direct equations on all fifteen groups of order at most 81 in the table. The four-column system was solved separately in [odd.py](../experiments/odd.py). Its answers include one additional character factor \(|V|\), and agree in all thirteen common cases, including the order-125 Heisenberg group.

