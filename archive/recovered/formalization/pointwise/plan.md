# Pointwise estimates and derivative nets

This file records the mathematical interfaces and proof dependencies. Build
status lives in the numbered CI logs. The existence of a source file alone
does not imply a kernel check has passed.

## Pointwise localization

The main theorem is ToroidalQueens.pointwise in Pointwise.lean, with statement
PointwiseEstimate in PointwiseDefs.lean. For the large-radius region one can
use ToroidalQueens.residual_le and ToroidalQueens.prod_sqrt_norm_le by
importing PointwiseLarge.

Let B be the board tensor, A_v the twisted flat tensor, and P_v the binomial
expansion about A_v truncated after m terms of positive degree.

* PointwiseOverlap, PointwiseForm and PointwiseNear prove the cubic bound.
  For unit blocks and a phase with all squared overlaps greater than
  1-η², twist and split each vector into its constant and centered parts.
  Write U=F+a, V=G+b, W=H+c, X=K+d, capitals on the right centered.
  In the board form, B(U,V,W,X)-A is exactly the sum of
  B(F,G,H,X), B(F,G,c,K), B(F,b,H,K), B(a,G,H,K).
  Pairwise bijectivity kills the remaining terms. Cauchy–Schwarz bounds
  each of the four by η³. A phase failing the test has |A_v|≤1-η²/2.
* PointwisePolar, PointwiseSlot and PointwiseGap prove a quantitative
  product estimate. For block radii ρ_d and unit directions u_d set
  V=∏(ρ_d+γ). Let D_d=Σ_x(|u_d(x)|-1/√n)². Then the weighted product
  Vⁿ ∏(√n |W_i|) exp(-n E(y)) is at most
  exp(n(-4+8γ-Σ_d((ρ_d-1)²+ρ_d D_d/2))).
  This bound handles zero radii. It uses 1+t≤exp t on each enlarged
  radius and each modulus. A total deficit below L/4 with L≤1 forces
  D_d<L for all d.
* PointwiseBinomial, PointwiseWindow and PointwiseTails bound both
  complementary binomial sums with exponential generating weights.
  Take δ=t⁵, η=10t² and t≤10⁻⁵. The low-degree terms for far phases
  use tilt log δ. The omitted terms for a near phase use tilt log 2.
  Both are bounded by Vⁿ exp(-δ n/4) after perturbation by γ⁵, provided
  γ≤δ/128. PointwisePerturb supplies those perturbation estimates.
* PointwiseWeighted and PointwiseAssembly combine the common estimates
  with a single use of stability when no phase is near. Otherwise erase
  the unique near phase and estimate the omitted terms. For a stability
  tolerance κ take γ=min(δ,κ)/128. The weighted result before absorption
  is (1+n³)exp(-(4+2γ)n). The fourth term of exp(γn) pays for 1+n³.

## Finite derivative net

The main theorem is ToroidalQueens.pointwise_net in PointwiseNet.lean,
with statement PointwiseNet in PointwiseNetDefs.lean.

* PointwiseNetEnergy, PointwiseNetAtom, PointwiseNetChoice and
  PointwiseNetAverage prove a deterministic averaging lemma. For n input
  coordinates and a unit-ball vector a, use signed real and imaginary
  coordinate atoms of magnitude 8n/(⌊n|a_i|⌋+1), plus the zero atom.
  The full alphabet has n(4(n+1))+1 letters and is independent of a.
  Multiplying each chosen amplitude by |a_i| gives at most 8, dividing
  |a_i| by it gives at most (|a_i|²+1/n)/8. The supporting-functional
  argument gives one atom increasing squared residual by at most
  16 HS(M), with HS the sum of squared column norms. Greedy induction
  gives squared error at most 16 HS(M)/m for an m-letter average.
* PointwiseNetStage appends √(H/n) times the identity when HS(M)≤H,
  H>0. The same m-letter average has energy at most 66n/m and output
  squared error at most 32H/m, for 1≤m≤n.
* PointwiseNetDesign and PointwiseNetDerivative use only pairwise
  bijectivity of labels. Each trilinear derivative as a matrix in one
  input has HS equal to the product of the other two energies. Replace
  all three inputs successively with H=1,B,B² where B=66n/m. The
  output squared error is at most 320 B²/m. PointwiseNetControl turns
  this into a correlation estimate by Cauchy–Schwarz.
* PointwiseNetTest, PointwiseNetBoard, PointwiseNetFlat and
  PointwiseNetSet give four axis rotations, truncate candidates with
  squared norm above four, divide all by two and conjugate. The same
  construction includes the explicit weights for every flat term.
  A zero vector is added. Each testing vector has energy at most one.
* PointwiseNetSchedule takes k=⌊n^(1/4)⌋, m=k³. Squared error is at most
  320·1056²/k. Any exponential rate λ>0 eventually pays for the entire
  net, since its size is at most (33·alphabet)^(3m) and the ninth term
  of exp(λk/3) dominates 33·alphabet=O(k⁸). PointwiseNet telescopes the
  four slots on inputs of energy at most R². For t=ε/(4(2R)³) use
  τ=t/8 and net accuracy α=min(1,t/(2R)), both independent of λ.
