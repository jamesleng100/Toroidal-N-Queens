# Sharp relative asymptotic formalization plan
See 67a9ebb for checked normalization, admissibility, finite coefficient splitting. Goals LocalLimit (permutation expansion), PointwiseEstimate (stability and binomial estimates), exponential coefficient localization. Combine using n!/n^n ≥ exp(-n) and split_coefficient. Proof plans until checked.

## Extraction heat equation
For finite I, d=4n, E(x)=Σ|xᵢ|², z=y+r, w=conj(y+εr), set
F(t,y,r)=(√n)^d Σ_m P_m Πᵢ(zᵢ^(mᵢ) wᵢ + (t/n) mᵢ zᵢ^(mᵢ-1)).
Initial value P(z) Q(w). Final value F(1,0,0)=n^(-2n) coeff_ones P.
Take p Hermitian projector onto v (zero admissible), q=1-p, columns uⱼ,bⱼ. Then
4n ∂t F=Σⱼ(D²_(uⱼ,0)+D²_(iuⱼ,0)+ ε⁻¹ (D²_(0,bⱼ)+D²_(0,ibⱼ)))F.
Pure z and pure w second-order terms cancel. Mixed terms collapse using pp*+qq*=id. Disjoint products have no cross terms after tracing. Univariate real-parameter two-jets.

## Barrier
S=1+σ, B=Ct+E(y)/(S-t)+V(r),
V(r)=βE(r)+K/L log Σ_{s in net} exp(L Re⟨r,s⟩),
including zero and all four rotations of unit normals. L=λ n.
Select v=2βr+K weighted mean(s). All residual directions kill the first derivative of V. Summed squares for each frame against x are ≤E(x), and Σ E(uⱼ)≤1, Σ E(bⱼ)≤4n. Residual trace of V ≤ 4β(4n)+KL via dropping negative term in variance. Time derivative of exp(nB) strictly exceeds the same diffusion as F when nC>1/σ+4nβ/ε+KL/(4ε).
Attain max of |F| exp(-nB) on [0,1]×C^I×C^I by gaussian decay. At nonzero max rotate by fixed phase and take real part minus M exp(nB). Time derivative nonnegative if t>0. Each spatial direction's second derivative ≤0. Contradiction. Thus sup at t=0.

## Parameters
From pointwise b and γ, C=min(1,b/10), ε=M^-4, β=ε C/100, R=M^3. For E(y) or E(r)≥R², (1+n³)(const*(E(y)+E(r))^4)^n exp(-nβ(E(y)+E(r))) negligible by exp(x)≥x^13/13! and M large. Otherwise W=y+εr within γ. Choose σ such that σ R²≤C. Correlation τ with any net vector costs Kτ, K chosen after R and τ. Below τ board and twisted flat evaluate within γ^5 by telescoping four inputs. Choose λ small after K, net log cardinality small compared to λ n C/K.

## Net
Diagonal incidence implies HS squared norm of trilinear output as function of any one input equals product of energies of other two. Sequentially sparsify three unit inputs, with m=k³ and k⁴≤n<(k+1)⁴. Stage j previous energies O(n/m), squared error O((n/m)^j/m). Dictionary O(n²) atoms, no post-rounding. At coordinate aⱼ use ℓ=floor(n|aⱼ|)+1 and size 4n/ℓ. Sample signed real/imag atoms at this coordinate with probability |component|/size, else zero. Total probability ≤1 and second moment ≤8 at each coordinate. Greedy averaging m samples controls positive combination of input and output squared errors. Enumerate triples of words and normalize output normals. Cardinality exp(o(n)). Flat normals polynomially many.
