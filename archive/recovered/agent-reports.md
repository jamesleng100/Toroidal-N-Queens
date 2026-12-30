# Saved agent reports

These are the final reports I could identify for this project. Headings give the task name and recorded UTC time. Text inside each block retains the wording and paths of the original report. A role may have reported several times. The reports describe different stages and can include preliminary results, errors, or unresolved questions. All postdate the first interval in [the chronology](first-minutes/chronology.tsv).

## fourier · 2026-12-29 00:51:38.899 UTC

````text
The sparse arc contributes
\[
e^{-3/2}\left(1+\frac2n+O(n^{-2})\right).
\]
I proved a full expansion with periodic rational coefficients and independently checked the first correction by exact elimination. I found no gap in the contour localization argument. Combined, these give the proposed sharp asymptotic, subject to fresh independent verification.

The proofs, audit, and reproducible computation are in `proofs/fourier_*.md` and `experiments/fourier_coefficients.py`.
````

## matching · 2026-12-29 00:52:04.713 UTC

````text
I found no substantive gap in the contour, stability, sparse-arc or higher-order proofs. The arithmetic factor \(n^3\), leading correction \(e^{-3/2}\), and first relative correction \(2/n\) all passed my checks. This is an internal mathematical review, without formal verification.

I recorded the audit in `proofs/matching_audit.md` and an independent weighted hypergraph proof for partial matchings in `proofs/matching_partial.md`. The latter gives relative precision when \((n-m)/n^{47/48}\to\infty\), with no conclusion at \(m=n\). Exact small-board experiments, their output, reproducibility notes and fact graph are in the corresponding `matching*` files.
````

## structure · 2026-12-29 00:54:19.844 UTC

````text
I completed the [gradient entropy and quadratic rigidity proofs](proofs/structure-gradient-stability.md), including the finite abelian extension. The phase multiplicity is \(n^2|\mathcal B(G)|\), where \(\mathcal B(G)\) denotes symmetric bicharacters. It equals \(n^3\) for cyclic groups.

I found no defect in the contour or sparse arguments. The [review checkpoint](checkpoints/structure-01.md) records what I checked. I also wrote [Pei research notes](notes/structure-pei.md) and an additional [normalized cubic uniformity proof](proofs/structure-cube.md). The latter still needs independent review.
````

## referee_b · 2026-12-29 00:59:29.535 UTC

````text
Completed [the independent referee report](notes/referee_b.md). I found no gap in the sparse estimates, periodicity argument, or transfer through localization.

A direct incidence count verifies the relative \(+2/n\) correction without relying on the elimination program. Exact checks passed for six admissible cyclic boards and \((\mathbb Z/5\mathbb Z)^2\). The inadmissible case \(n=9\) failed by precisely the amount predicted by its order-three elements.

The report also gives a shorter periodicity proof and extends the first correction uniformly to finite abelian groups of order coprime to six. The expansion is asymptotic at each fixed order. Convergence as the order grows remains unproved.
````

## referee_a · 2026-12-29 01:00:05.363 UTC

````text
I found no blocking flaw in the sharp asymptotic or the fixed-order expansion. Independent enumeration and interpolation confirmed the \(2/n\) correction.

The [referee report](notes/referee_a.md) details the contour and volume checks, parameter choices, sparse estimates, and suggested clarifications. I left the proof files unchanged. This review addresses mathematical correctness and does not establish priority.
````

## referee_c · 2026-12-29 01:02:17.579 UTC

````text
Wrote [the independent review](notes/referee_c.md). I found no fatal gap in the cube estimate, noncyclic extension, main enumeration, or partial matching result. I verified the residual constant \(2\) and the relative correction \(2/n\). The report gives three clarifications for the mixed contour and sparse arguments. No proof files were changed.
````

## referee_connected · 2026-12-29 01:13:09.903 UTC

````text
The connected expansion checks out. The independent recurrence confirms \(P_2(1)=-19/6\) for cyclic boards and matches every enumerated coefficient through six queens.

For general abelian groups, the second correction is \(-19/6+2|G[5]|/n\). This gives \(-7/6\) for elementary abelian 5-groups.

The [report](notes/referee_connected.md) includes the proof, a sharper logarithmic degree bound, and verification details. The [independent calculation](experiments/recurrence.py) runs with standard Python. I did not verify numerical coefficients beyond six queens.
````

## arithmetic_review · 2026-12-29 01:25:22.835 UTC

````text
Completed [the arithmetic review](notes/referee_arithmetic.md). The filtration argument holds. A code-free classification gives exactly 240 five-vertex patterns, proves cancellation at six vertices, and establishes \(c+2\gcd(n,5)\) for the third cyclic coefficient. The recurrence independently matched the arithmetic terms. The review leaves \(c\) unevaluated.
````

## shift · 2026-12-29 01:29:01.655 UTC

````text
I wrote and checked [proofs/shifted.md](proofs/shifted.md). For balanced shifts the uniform asymptotic is \(R=n^2g\,e^W(1+O(n^{-1/2}))\), where \(g\) is the common divisor of \(n\) and all shift differences. The exponent is sharp on prime squares. The proof gives an explicit arithmetic correction with \(O(1/n)\) relative error, an inverse criterion for the ordinary Fourier complement, and a finite expansion to any fixed precision. No other files were changed.
````

## factorial_check · 2026-12-29 01:32:36.416 UTC

````text
I found no gap in the factorial theorem. The [referee report](notes/referee_factorial.md) gives a shorter uniform remainder proof and sharpens the gcd bound to \(\binom{\lfloor3j/2\rfloor}{\lfloor3j/4\rfloor}\). It also explains how to extend the factorial estimate to several families of abelian groups. I changed only the report.
````

## cube_audit · 2026-12-29 01:41:54.852 UTC

````text
I found no substantive error in the mixed localization, moment estimates, or inverse theorem. The [referee report](notes/referee_cube.md) flags two minor wording issues and gives a stronger fixed-cutoff asymptotic. For \(r=\lfloor s/2\rfloor+1\), the residual eighth moment is \(n^{5-2r}(C_r+O_s(n^{-1}))\), with \(C_1=2\) and \(C_2=61/32\). The proof also recovers the draft’s \(6/n\) correction without separate Fourier counts.
````

## shift_audit · 2026-12-29 01:42:23.617 UTC

````text
Completed [notes/referee_shift.md](notes/referee_shift.md). I found no substantive gap for integer \(q\ge0\). The report verifies the composite-modulus correction and connected bound, gives a counterexample to interpreting \(q\) as real, and derives the prime-square relative error \(-1/P+3/(2P^2)+O(P^{-3})\). Only the requested report was edited.
````

## wheel_audit · 2026-12-29 01:43:50.889 UTC

````text
I found no error in the wheel classification, multiplicities, cancellations, or prime-power conclusions. The [referee report](notes/referee_wheel.md) gives a shorter proof that avoids classifying cubic graphs and improves the divisibility cutoff to \(\binom{j+1}{\lfloor(j+1)/2\rfloor}\). Through order four, only five and seven can affect the coefficients. I treated analytic localization as an input.
````

## main_falsify · 2026-12-29 02:04:20.633 UTC

````text
I found no fatal gap in the main asymptotic, the \(2/n\) correction, or their uniform abelian versions. I independently verified the contour Jacobian and Gaussian volume bound, checked two exact tensor families, and recomputed the small-board counts and first two corrections.

The [referee report](notes/referee_main_final.md) gives the derivations, scope, and two suggested clarifications. The [contour diagnostic](experiments/referee_main_contour.py) recovered \(1/2\) within \(4\times10^{-9}\). This is an independent AI review. It does not establish peer review or priority.
````

## coeff_fast · 2026-12-29 02:16:21.229 UTC

````text
The fourth cyclic correction is
\[
\boxed{a_4(n)=-\frac{286201}{360}+576\,\mathbf 1_{5\mid n}+164\,\mathbf 1_{7\mid n}.}
\]
The third is \(-1411/15+8\,\mathbf 1_{5\mid n}\).

The generic computation gives \([u^{12}]H_8^*=16330624564572\). The degree-four coefficients of \(C_8^*,C_9^*,C_{10}^*\) are respectively \(7783337520,\ 154115619840,\ -1343579892480\). I computed the last two directly, bypassing the full nine- and ten-row partial polynomials.

For \(C_6,C_7,C_8\), the arithmetic shifts at degree four multiplying \(g_5-1\) are \(90720,201600,161280\). Those multiplying \(g_7-1\) are \(19680,0,0\).

[The proof and reproduction instructions](notes/fast.md) include the improved subset rank bound, circuit enumeration, and uniform abelian formula through effective order three. [The full output](experiments/fast.out) includes both polynomials. The [independent check](experiments/fast_check.py) passed, and the ten-row coefficient agrees with the separate even calculation. The generic runs took 344 CPU seconds combined, plus about five for both elementary characteristics.
````

## inverse_ref · 2026-12-29 02:16:30.189 UTC

````text
I found no counterexample to either result. [The referee notes](notes/referee_inverse.md) supply the missing one-line justification for the prime partition cutoff and a linear-twist argument proving sharpness at the exact threshold. They also give a second-order formula and examples showing when the leading term cancels.

All 53 prime checks and 1,910 composite checks passed in about 2.2 CPU seconds. The [prime](experiments/inverse_check.py) and [composite](experiments/inverse_check_composite.py) scripts use exact integer arithmetic. I left the manuscript unchanged.
````

## holes · 2026-12-29 02:18:27.766 UTC

````text
Completed [proofs/holes.md](proofs/holes.md) and [experiments/holes.py](experiments/holes.py).

- The cyclic asymptotic holds uniformly over all placement sizes and odd orders, including the first correction and an additional divisor term for two missing labels.
- For odd abelian groups, the proof gives the leading arithmetic factor and a procedure for higher-order approximations.
- Every compatible choice of at most \(A n^{2/3}\) missing labels per column admits a completion for sufficiently large \(n\). The estimate includes the density adjustment and the squared line deficits.

Exact checks passed for two-hole arithmetic at 26 odd orders through 81, prescribed coefficients on 60 inputs, and 87 cases of the line-deficit correction. The proof relies on the paper’s localization theorem and remains a research draft.
````

## holes_audit · 2026-12-29 02:26:21.154 UTC

````text
I found no error in the four theorem statements or their proofs. Both the original tests and [independent exact checks](experiments/audit_holes.py) passed.

One sentence after (23) needs correction. Both unscaled compatibility probabilities tend to zero for fixed \(\ell\ge1\). The normalized quantity \(S_\ell\) can have different limits. I documented this and the full audit in [the referee report](notes/referee_holes.md). I left the proof unchanged as requested.
````

## scaled_review · 2026-12-29 02:29:15.635 UTC

````text
I found no unresolved proof gap in `paper/completion.tex`. The determinant, binary-kernel estimates, cutoff choices, normalization and robust-completion corollary all checked out.

I recorded the audit and three suggested clarifications in `notes/referee_scaled.md`. The independent exact calculation in `experiments/scaled_audit.py` matched the predicted coefficients through four active positions, including the odd-cycle sign and double-edge factor. It took about 1.3 CPU seconds per run. The uniform error estimate rests on the proof, beyond what this finite check verifies.
````

## fourth_audit · 2026-12-29 02:29:40.935 UTC

````text
The independent enumeration recovered \([u^4]C_9^*=154115619840\) across 657 candidate closures. It also confirmed the characteristic-five and characteristic-seven leading coefficients through eight rows. I found no missing diagram class or overflow issue.

The supplied tables reproduce \(a_4(n)=-286201/360+576\mathbf1_{5\mid n}+164\mathbf1_{7\mid n}\). The subleading eight-row count still relies on `fast.cpp`.

I added [the audit](notes/referee_fourth.md) and [the independent enumerator](experiments/audit_fourth.cpp), including reproduction instructions.
````

## treereview · 2026-12-29 02:45:59.971 UTC

````text
I found no defect in the spanning-tree estimate, degree-five extraction, even classification, or Lagrange inversion. [The referee notes](notes/referee_index.md) prove the stronger bound \(|A|\le(27/8)^{i/2}\), with connected bounds 13 and 19 at degrees five and six. They also derive a sharper filtration for the leading even terms.

The [independent enumeration](experiments/index_audit.cpp) and [coefficient check](experiments/index_audit.py) passed all 30 stored entries and every generic piece-size subtotal. Through twelve rows, only characteristics 5 and 7 differ from generic. I obtained
\[
[u^6]C_{12}/12!=\mathrm{constant}+16232g_5+\tfrac{32}{3}g_7.
\]
I verified the degree-five extraction rule, but the nine-row prime-field CSVs were unavailable for an end-to-end check of that calculation.
````

## fourth_audit · 2026-12-29 02:49:52.357 UTC

````text
The independent enumeration gives
\[
[u^5]C_{11}^*=757415372313600,\qquad
[u^5]C_{12}^*=-6651794788531200.
\]
Together they contribute \(15264185/3\) to \(a_5\). Both join calculations agreed, and the twelve-row result matches the separate cubic enumeration.

For \(c_m=[u^5]C_m^*\), the remaining formula is
\[
a_5(n)=\frac{554929349}{70}+\frac{c_9}{9!}+\frac{c_{10}}{10!}
-\frac{76}{3}\mathbf1_{5\mid n}+12324\mathbf1_{7\mid n}
+880\mathbf1_{11\mid n}+48\mathbf1_{13\mid n}.
\]
The elementary-field shifts for \(C_9,C_{10}\) are \(425295360,987033600\) at five and \(13547520,0\) at seven. Both vanish at eleven and thirteen.

[The proof and reproduction instructions](notes/lead12.md) accompany `experiments/lead12*`. Run `python3 experiments/lead12_fifth.py <c9> <c10>` once the two subleading inputs are available.
````

## treereview · 2026-12-29 03:21:00.534 UTC

````text
The proof in `paper/periods.tex` survived review. I proved that first-occurrence coefficients alternate in sign across powers of \(t\). The monomial conjecture fails at order seven for both \(23\) and \(25\), with respective coefficients \(492096t^9-8800t^{10}\) and \(201960t^9-10240t^{10}\). Both survive at \(t=1\), preserving the joint period \(6,183,948,445,675\) through order seven. Survival at arbitrary orders remains open.

For the elementary group \((\mathbb Z/5)^2\), the independent split-row argument and enumeration give \(307480320\) in \(C_9\) and \(-958003200\) in \(C_{10}\). The latter uses the corrected pair-pair merge factor \(-6\).

The proofs and reproduction commands are in `notes/periods_review.md`. All three new programs passed their final runs. No paper files were changed.
````

## fourth_audit · 2026-12-29 03:38:42.282 UTC

````text
The leading terms at order six are
\[
[u^6]C_{13}^*=5508198974909030400,\qquad
[u^6]C_{14}^*=-48634230651342336000.
\]
Their combined normalized contribution is \(2286852406/7\).

For \(x_p=|G[p]|-1\), the ordinary degree-six arithmetic terms are
\[
\frac{[u^6](C_{11}-C_{11}^*)}{11!}=20648x_5+3040x_7,\qquad
\frac{[u^6](C_{12}-C_{12}^*)}{12!}=16232x_5+\frac{32}3x_7.
\]

**No covered characteristic-five closure of rank 16 on eleven rows has rational rank 18 or higher.** I proved this structurally and checked it by two enumerations. The full search found 10,810 candidate atom orbits, with 4,532 increasing by exactly one rank.

I also independently confirmed the degree-seven \(g_5^2\) coefficients \(307480320\) on nine rows and \(-958003200\) on ten rows. Including these corrections gives cyclic sixth-order shifts of \(-12583228/15\) at five and \(1207502/3\) at seven.

[The proof and reproduction instructions](notes/lead14.md) cover the new formula for odd atoms, the rank bound, enumerations, and two separate assemblies of the sixth coefficient with the four remaining generic inputs explicit. The short formula in [lead14_short.py](experiments/lead14_short.py) reproduces all attachment weights without enumerating closures or refinements. The full search and all verification runs passed. I used only the requested `lead14*` files for this extension.
````

## strict_short · 2026-12-29 03:46:58.045 UTC

````text
I found no error invalidating the asymptotic or the \(+2/n\) correction. The [referee report](notes/referee_short.md) includes an explicit compatible choice of constants, independent coefficient calculations, and direct placement counts for \(n=5,7,11,25\). I recommend five clarifications. None changes the theorem. I did not assess priority or formally verify the proof.
````

## evenh_audit · 2026-12-29 03:58:31.223 UTC

````text
The fixed-\(h\) proof holds with relative error \(O_h(1/n)\). I found no missing factors. The [review](notes/referee_smallh.md) gives the full derivation, including a short permanent bound, a direct proof that the lattice phases agree, and the sparse block estimate.

[Exact checks](experiments/hfixed_lattice.py) passed for 11 quotient groups. The error estimate depends on \(h\) and does not cover growing \(h\).
````

## grow_h · 2026-12-29 04:17:59.897 UTC

````text
I found no fatal flaw in the growing-\(h\) proof or phase classification. The near-region estimate needs \(C\eta^{11/4}\) in place of the earlier \(2^{k+1}\eta^3\). Its final exponential bound survives.

I derived the uniform correction
\[
\frac{T(G)}{nh|\mathcal B(H)|(h!)^d d^n p_n^2 e^{-1/2}\theta_h}
=1+\frac1n\left(\frac32+\frac{3}{2|4G|}+\frac2{|3G|}\right)
+O\!\left(\frac1{nh}\right)
\]
as \(h\to\infty\). Groups with identical \(n,d,h\) can have different first corrections. The stronger error estimate uses the fixed-\(h\) leading theorem.

The full proof and a shorter independent \(O(1/h)\) argument are in [notes/referee_largeh.md](notes/referee_largeh.md). Both [small-moment checks](experiments/hgrow_first.py) and [order-four rank checks](experiments/hgrow_rank.py) passed. No other files changed.
````

## odd_audit · 2026-12-29 04:29:17.687 UTC

````text
I found one scalar inversion in `paper/odd.tex` line 69. It should read \(D_tD_s=U_s(t)^{-1}D_{st}\). Conjugation cancels the scalar, so the argument survives. I found no other gap in the odd-order proof.

I proved a tensor formula for \(|\mathcal Q|\) valid for all odd groups, plus a closed form when \(3\nmid n\) and the class-two quotient splits additively. The proof, bounds, counterexamples and explicit stability constants are in [notes/referee_odd.md](notes/referee_odd.md).

[The independent computation](experiments/odd_audit.py) matched all 15 direct equation checks and all 13 available four-column counts. [Results](experiments/odd_audit.out).
````

## coeff_fast · 2026-12-29 04:43:01.571 UTC

````text
Both interrupted jobs resumed from checkpoints and completed. The generic sixth-order connected coefficients are

\[
[u^6]C_{11}^*=-42\,143\,354\,154\,316\,800,\qquad
[u^6]C_{12}^*=205\,168\,585\,690\,252\,800.
\]

Their combined contribution after dividing by the respective factorials is **\(-1\,254\,908\,811/2\)**.

| Rows | Leading hyperplane sum | Upper-rank weight |
|---:|---:|---:|
| 11 | 10,901,923,933,824,000 | −31,241,430,220,492,800 |
| 12 | −76,111,661,767,680,000 | 129,056,923,922,572,800 |

The independent integer rank, closure and automorphism audit passed all 1,233,701 orbits. Direct refinement checks agreed on every leading orbit and all 94,655 upper-rank orbits of stress dimensions six and seven. Two independent cubic generators agreed on all 92,206 twelve-row excess-two atoms.

Both fifth-order scripts also confirmed \(+48[13\mid n]\).

Results and reproduction instructions are in [notes/sub12.md](notes/sub12.md), [experiments/sub12.csv](experiments/sub12.csv), and [experiments/sub12.py](experiments/sub12.py). All jobs have finished. These sixth-order values are generic, with arithmetic corrections left to your calculation.
````

## dir_contour · 2026-12-29 04:48:18.789 UTC

````text
I found no fatal gap in the contour, pairwise independent extension, mixed averages, cube estimates or lifting proof. One correction is required at `paper/directions.tex:590`. Divide \(\varphi\) by \(\varphi(0)\) before writing \(\varphi=e_n(P)\).

[Full audit and proofs](notes/referee_directions_contour.md) include three extensions for independent review.

- Sections 10–12 sharpen prime-field lifting to support \(2\lfloor a\rfloor\) and ambient correlation \(\gg_{a,d}p^{-a-d+1}\), with examples showing sharpness.
- Section 13 gives \(O_{d,m,q}(p^{-q-1})\) error for arbitrary bounded functions of \(m\) degree-\(d\) polynomials using support cutoff \(2q\). At \(q=0\) this yields \(O(1/p)\) total variation after conditioning on vanishing power sums.
- Sections 1–6 extend the weighted enumeration formula to bounded pair densities under phase separation and stability, with a determinant correction and no smallness assumption on the operator norm. This argument is separate from the main proof and warrants a second audit.
````

## six_audit · 2026-12-29 05:06:47.596 UTC

````text
The [sixth-order audit](notes/referee_six.md) found no discrepancy. I checked all 343,988 closure records, independently recomputed 318,813 weights and verified all 25 generic cases of maximum stress dimension. The independent arithmetic reconstruction agrees with \(a_6(G)\), including the quadratic term and the separate \(3052g_5^2u^7/3\) correction.

The audit includes four reproducible programs under `experiments/six_audit*`. Completeness still depends on the reviewed generation proof. I did not regenerate the eleven- through fourteen-row catalogues.
````

## weighted_review · 2026-12-29 05:08:05.580 UTC

````text
Completed [notes/referee_general_weighted.md](notes/referee_general_weighted.md). I found no mathematical flaw in the weighted theorem or the separate completion calculation under their stated hypotheses.

The note derives sharp counts for interval restrictions, prescribed residue counts, and arbitrary fixed periodic masks. A separate argument handles singular covariance, including two allowed residue classes. It identifies a factor \(\gcd(q,n/q)\) that cancels a profile restriction in the total count.

The exhaustive restricted \(n=25\) search found 200,000 boards. All 60 modular kernel tests passed. The new applications rely on the repository’s contour and phase arguments and still warrant independent review. I changed only the requested note.
````

## period_sign · 2026-12-29 05:16:41.097 UTC

````text
I completed the independent audit and added proofs and reproducible computations in [notes/period_sign.md](notes/period_sign.md).

- **Density-one survival holds for every \(k(d)\le12\)**, including unbalanced minima. The joint periods agree through degree eleven. The exact period through degree ten is \(72290017476545836059685617456801600433344823245422724562821125\).
- I proved a general survival criterion using balanced comparison bases and exclusion of two motions supported on one color.
- The minimal ranks and polynomial periods have a common exponential growth constant \(\Gamma\). Uniformly over prime powers, \(k(d)\sim\log_\Gamma d\), and \((\log\Lambda_j)^{1/j}\to\Gamma\), with \(1.79162<\Gamma<1.82283\).
- The upper bound uses both incidence matrices. It also gives a planar spanning-tree bound of \(1.819^{|E|}\).
- First-appearance polynomials have degree at most \(1.192k(d)\) for sufficiently large targets.

The [complete verification script](experiments/period_sign_check.sh) passed. Additional rational-transfer and numerical checks passed separately.

**The unrestricted density-one survival problem remains open.** These results concern the arithmetic of the expansion and do not independently establish the sharp enumeration formula.
````

## cyclic_ref3 · 2026-12-29 05:37:31.988 UTC

````text
Completed [the independent cyclic review](notes/referee_cyclic3.md). I found no critical gap in either localization argument, rigidity, or interpolation. I recommend the smooth deformation.

The report gives a shorter proof of the local estimate that preserves the exponential scale and recovers the \(2/n\) correction without Smith factors or frozen polynomials. Independent finite checks covered prime powers and mixed composites through \(n=77\). This remains a mathematical review without formal verification.
````

## cyclic_ref1 · 2026-12-29 05:38:38.114 UTC

````text
Both localization proofs stand independently. I found no mathematical gap in the cyclic asymptotic, including the \(n^3\) factor, \(e^{-3/2}\) constant, \(2/n\) correction, and uniform \(O(n^{-2})\) remainder.

The [referee report](notes/referee_cyclic1.md) includes an independent contour derivation, exact Jacobian tests, exhaustive checks of equality patterns through five rows, and direct partial counts for seven orders.

I recommend the smooth proof. Its closing sentence should clarify that \(L\) may depend on \(n\), with \(DL/\varepsilon=o(n)\) uniformly. The existing estimates already allow this dependence. Both drafts compiled cleanly. Human peer review and formal verification remain outstanding.
````

## cyclic_ref2 · 2026-12-29 05:39:00.066 UTC

````text
I found no mathematical gap in the short cyclic proof. The [referee note](notes/referee_cyclic2.md) reconstructs the argument, identifies the main failure scenarios, and records editorial suggestions.

I independently recovered the \(+2/n\) correction and checked all 7,311,616 five-row partition patterns against direct placement counts at seven admissible orders. The five-row torsion contribution first enters at degree three, leaving the first correction unchanged.

This is an independent mathematical review. Formal verification and priority assessment remain open.
````

## cyclic_smooth_second · 2026-12-29 05:46:54.837 UTC

````text
Independent review complete in `notes/review_elementary_B.md`. I found no gap in the cyclic proof and recovered the \(2/n\) correction. The review gives explicit compatible constants, a second composite-modulus argument, and finite checks through five rows. I recommend clarifying the domain of \(U_m\) and the phase normalization in the rigidity lemma. The manuscript is unchanged.
````

## cyclic_smooth_critical · 2026-12-29 05:48:17.052 UTC

````text
I found **no mathematical gap** in the stand-alone proof. I verified the contour normalization, composite-order estimates, and \(2/n\) correction. Direct four-row counts agreed at 11 orders, including 25, 35, 49, and 55.

The [referee report](notes/review_elementary_A.md) contains the detailed checks, explicit compatible parameter choices, and a tested fix for the PDF’s mislabeled lemma and proposition references. I left the paper unchanged. This was an informal mathematical audit. I did not verify the historical citations.
````

## explicit_ref · 2026-12-29 05:59:15.600 UTC

````text
For every \(n\ge10^{54}\) coprime to six, I obtained

\[
\left|\frac{T(n)}{e^{-3/2}n^3(n!)^3/n^{2n}}
-1-\frac2n+\frac{19}{6n^2}\right|
\le\frac{10^{30}}{n^3}.
\]

Thus the requested bound through \(2/n\) holds with \(C=19/6+10^{-24}\). Without enumeration, the proof gives \(C=3.22\times10^9\).

The [proof](notes/explicit_queens.md) uses Gaussian smoothing and a sum of squared attack determinants. The [exact checker](experiments/explicit_queens.py) passed all rational inequalities and enumerated 8,722 five-row and 275,199 six-row orbits. Direct counts also confirmed the five-row formula at orders 5 and 7.

The threshold is sufficient and may be far from optimal. I found no flaw in the elementary proof. This remains a mathematical draft without formal verification.
````

## cyclic_period_new · 2026-12-29 06:06:46.725 UTC

````text
Saved [notes/period_new.md](notes/period_new.md) and [experiments/period_new_orbits.py](experiments/period_new_orbits.py). The new argument shows that every prime \(p>3\) enters the full-board coefficients by order \(2p-2\). The two-orbit rank checks passed for primes 5 through 23.

I found no issue affecting the main proof. Survival at the first possible order and the general prime-power case remain open.
````

## explicit_audit · 2026-12-29 06:07:28.849 UTC

````text
[Referee note](notes/referee_explicit.md) saved. The full checker and independent enumeration confirm the coefficient \(-19/6\) and the explicit error bound for admissible \(n\ge10^{54}\). I found no mathematical defect. The note clarifies one phase choice used in the rigidity estimate. This was an independent review, not formal verification.
````

## cyclic_period_audit · 2026-12-29 06:07:41.891 UTC

````text
No defect affects the short period theorem or the main proof. Fresh runs confirmed the degree-seven values at 23 and 25 are 483296 and 191720. The local report is saved at `notes/review_period_sign.md`. It includes a shorter sign argument and exact joint periods through degree ten. I used existing successful outputs for the larger triple and eleven-edge tests and stopped their redundant rerun as requested.
````

## cyclic_period_new · 2026-12-29 06:07:58.164 UTC

````text
No issues found. Independent graph enumeration and symbolic expansion confirmed \(D_4=24\), \(D_6=6240\), \([u^2]C_5=31680\), \([u^2]C_6=-269760\), and the second correction \(-19/6\). Saved [the audit](notes/review_second.md).
````

## lean_stability · 2026-12-30 03:44:02.602 UTC

````text
All 13 Lean stability modules passed check 14. They prove `near_unique`, `stability_bound`, and `stable` without placeholders or added axioms. The quantitative bound gives squared overlap loss at most \(8194\kappa\) for odd \(n\) and \(\kappa\le10^{-6}\). The full enumeration theorem relies on other modules still in progress.
````

## lean_stability · 2026-12-30 04:00:17.642 UTC

````text
Check 17 passed all 13 stability modules, `LocalCenterAlgebra`, `LocalCenter`, and `LocalExpansion`. The reported theorem dependencies are limited to `propext`, `Classical.choice`, and `Quot.sound`. The separate audit failed on a missing `classical` declaration. You’ve added it, and the full replay is pending.

My independent review found no mathematical defect in the heat comparison or normalization. The mixed covariance gives the required \(4n\) time multiplier. The endpoint recovers \(n^{-2n}\) times the squarefree coefficient. The strict barrier has enough margin to absorb the net entropy.

`Sharp.toroidal_n_queens` and the explicit audit statement express the requested relative \(o(1)\) asymptotic over all admissible orders. The stronger \(2/n\) correction remains separate. Review notes are in `/tmp/tq-lean/stability/heat-review.md`.
````

## lean_local · 2026-12-30 04:00:19.139 UTC

````text
All 29 local modules passed build 17. The local proof establishes the factor \(e^{-3/2}\) via isolated pairs and controls the remaining degrees by a summable bound.

I independently checked `Sharp.lean` and `Audit.lean`. Both express the requested count and relative asymptotic
\[
T(n)\sim e^{-3/2}n^3\frac{(n!)^3}{n^{2n}}
\]
uniformly over all positive \(n\) coprime to 6. I found no missing multiplicity, sign, or arithmetic restriction. The admissible filter is nontrivial.

Build 17 reported only the standard Lean axioms for `toroidal_n_queens` and `local_limit`. The standalone audit needed the `classical` fix you applied. Its clean rerun and kernel replay remain for your verification. I made no source changes after the freeze.
````

## lean_pointwise · 2026-12-30 04:01:01.128 UTC

````text
All 31 pointwise and net modules passed Lean check 17. Both `pointwise` and `pointwise_net` depend only on `propext`, `Classical.choice`, and `Quot.sound`.

The independent review found no mismatch in the final theorem. It counts exactly the requested permutations and proves the relative asymptotic uniformly over all admissible orders. The stronger first correction remains conditional.

The audit’s expanded statement needed a `classical` declaration. The parent has added it and is handling the clean replay. I made no changes after the source freeze.
````

