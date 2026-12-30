# Stable flat extremizers

Target Lean modules under lean/ToroidalQueens/Stability*.lean.

* Definitions in StabilityDefs are shared with PointwiseOverlap. The overlap is the mean of the phase-twisted scaled input.
* The reusable squared error `err` uses normalized counting measure. Its triangle inequality loses a factor of two. The same convention is used for all input functions, products, differences and approximants.
* StabilityDifference proves a uniform rigidity gap via mean nonvanishing. If a degree-two phase f is within squared error <1/2 of a scalar phase then every first difference lies within squared error <2 of one and has nonzero mean. A function with nonzero mean and constant differences is constant, by invariance of its mean under translations. Apply this twice.
* StabilitySeparation proves near_unique at η ≤ 1/10. A nearly saturated overlap yields squared error ≤2η² from a scalar multiple of the conjugate phase. Two such approximants have mutual squared error ≤8η², below the gap. Phase classification is injective for odd n.
* StabilityFlat uses the original two-factor Cauchy step. The product of normalized row and column inputs lies within squared error 2κ of the conjugate product of normalized diagonals up to phase. Rounding each input modulus to one costs κ in each input and 4κ for each pair. The rounded four-factor product has squared error ≤32κ from a constant.
* StabilityBoard takes three differences along the other three kernels, with all three shifts prescribed by pairwise independence. This costs 4³, giving squared error ≤2048κ.
* StabilityFourier and StabilityInverse prove an inverse lemma directly from normalized Parseval applied to the autocorrelation. A common bound t < 1/20 on all third differences yields squared error ≤t for each first difference from a phase times a character. Two frequencies in the cocycle compare with squared error ≤10t. They coincide by rigidity. Integration of the additive frequency map on ZMod n requires oddness. The second Fourier step costs a factor of two, yielding a chirp approximation with squared error ≤4096κ per input.
* StabilityCompatibility proves that the product of chirps is constant once κ ≤ 1/1000000, since the product is within squared error ≤2(16·4096κ+32κ) of a phase. Evaluation at zero identifies the scalar and injectivity of the additive character gives an exact compatibility equation. Negating exponents aligns the fitted phases with the twist convention.
* Stability gives the explicit estimate 1-|overlap|² ≤8194κ and then the uniform qualitative theorem stable.

Compilation status pending check 11. Initial check 9 verified StabilityDefs and identified two local proof repairs in StabilityMean. Both have been applied.

Check 12 compiled StabilityDefs, StabilityMean, StabilityScale, StabilityDifference, StabilityPair, StabilityCharacter, StabilityBoard, StabilityFourier, StabilitySeparation, StabilityFlat, and StabilityCompatibility. StabilityInverse had one beta-redex mismatch, now addressed by an explicit change at the chosen slope. The final composite theorem is queued for the next build.

Check 14 passed all 13 modules without warnings, errors or timeouts. near_unique, stability_bound and stable are proved unconditionally in the stated domains. No new axiom declarations or placeholders.
