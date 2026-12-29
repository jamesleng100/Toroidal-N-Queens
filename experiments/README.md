# Verification and reproduction

The eight-page proof is independent of all these programs. The commands below start at the repository root unless a block changes directory. We used Python 3 with assertions enabled and GNU C++17. The coefficient cross-checks use SymPy. The optional numerical integration needs NumPy. No experiment requires a network connection or a paid service.

## Quick checks

Run `make check`. This checks links and the fact graph, evaluates the small interpolation and rational inequalities, checks partial counting polynomials at nine admissible orders, reproduces the comparison tables and recalculates the higher coefficients from the saved integer sums. Full regeneration of every table takes considerably longer.

| Purpose | Command or record |
|---|---|
| Recover the second coefficient from orders 11 and 13 | `python3 experiments/interpolate.py` |
| Verify explicit bounds with the complete five- and six-row orbit sums | `python3 experiments/explicit_queens.py` |
| Derive the first five corrections using the stored inputs | `python3 experiments/check_coefficients.py --fifth` |
| Evaluate the sixth coefficient in 64 divisibility cases and check the formal differential operators | `python3 experiments/six.py --sympy` |
| Compare against labelled counts, with signed error defined as approximation divided by count minus one | `python3 experiments/compare.py` |
| Check the deformed Gaussian by quadrature in two complex coordinates | `OPENBLAS_NUM_THREADS=1 python3 experiments/smooth_integral.py` |

The quadrature is a finite numerical diagnostic. The negative control replaces the variable Jacobian with its initial value. See [the output](smooth_integral.out). For the longer direct test corresponding to [verify_partial.out](verify_partial.out) use

~~~sh
python3 experiments/verify_partial.py experiments/partial.csv 5/8 7/8 11/8 13/8 17/8 19/7 23/6 25/6 35/5
~~~

## Full-board counts

[Local counts](counts.csv) have no symmetry quotient. The order-25 result combines [77 branches](branches25.csv). Orders 29 and 31 in [compare.csv](compare.csv) are from [OEIS A007705](https://oeis.org/A007705). The formulas in the comparison use no fitting. To reproduce the exact searches, use

~~~sh
g++ -O3 -std=c++17 experiments/queens.cpp -o /tmp/tq-direct
/tmp/tq-direct 1 5 7 11 13 17 19 23
g++ -O3 -std=c++17 experiments/queens_shard.cpp -o /tmp/tq-branch
python3 experiments/queens_resume.py /tmp/tq-branch 25 /tmp/tq-25.csv
~~~

The optional importance sampler uses a separate implementation. The [recorded batches](samples.csv) contain integer sums including squared weights for orders with exact checks. [The report](samples_report.csv) includes empirical standard errors and ratios to the leading asymptotic. Reproduce them using

~~~sh
g++ -O3 -std=c++17 experiments/sample.cpp -o /tmp/tqsample
python3 experiments/sample.py check /tmp/tqsample
python3 experiments/sample.py report experiments/samples.csv
# Optional, longer regeneration from a fresh or partially completed CSV
python3 experiments/sample.py run /tmp/tqsample /tmp/tq-trials.csv
python3 experiments/sample.py report /tmp/tq-trials.csv
~~~

Translation supplies a factor $n$ for the initial placement at the origin. Forced moves in any of the four label classes preserve the number of completions. At each branch we choose a row having a minimum number $b$ of legal cells and select one of its cells uniformly, multiplying the weight by $b$. Below the fixed cutoff the suffix is counted exactly. If the solver finds a contradiction the weight is zero. With independent uniform draws the estimator is unbiased by induction, since the conditional expected weighted sum of the $b$ child counts is their sum. Rejection of a short initial interval of 64-bit values removes the bias of reduction modulo $b$. Explicit seeds make the implementation reproducible. All zero trials enter both empirical variance estimates.

The checks at $23,25,29,31$ used $400000,400000,1500000,1500000$ trials respectively. The signed discrepancies from exact counts were about $-0.63,1.65,2.18,-0.07$ empirical standard errors. These compare the sampler to exact counts. Only the four complete runs are included. No inference about the asymptotic follows from the sampling errors.

## Reconstruction of the finite sums

* [Arithmetic](../notes/arithmetic.md) describes the equality partition polynomials through eight rows, checks by the pinned-point recurrence and the independent fourth- and fifth-degree inputs.
* [Even sizes](../proofs/even.md), [active incidences](../notes/fast.md), [nine and ten rows](../notes/sub10.md) and [leading terms through twelve rows](../notes/lead12.md) explain the graph enumeration and cross-checks.
* [The sixth degree](../notes/six.md), [eleven and twelve rows](../notes/sub12.md), [leading terms through fourteen rows](../notes/lead14.md) and [the independent audit](../notes/referee_six.md) give the longer generation procedures and the checks on the integer sums.
* [The period check](../notes/periods_review.md) explains the additional finite tests at 23 and 25. These test arithmetic dependence at degree seven. The numerical appendix gives the full coefficients through degree six.

The compact CSV and plain text output files are the saved inputs and reference results. Temporary catalogues and executables are omitted.
