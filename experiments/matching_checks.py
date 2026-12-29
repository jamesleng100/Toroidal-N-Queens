"""Exact small-board matching counts and independent sparse coefficient checks.

Run with python3 experiments/matching_checks.py. Standard library only.
"""
from fractions import Fraction
from functools import lru_cache
from math import factorial, comb, exp, log, sqrt


def counts(n, k):
    # A row can either stay empty or contain a queen whose other labels are new.
    # Store other occupied labels in k-1 disjoint n-bit blocks.
    masks = []
    for a in range(n):
        row = []
        for b in range(n):
            labels = (b, (a + b) % n, (a - b) % n)[:k - 1]
            row.append(sum(1 << (n * j + t) for j, t in enumerate(labels)))
        masks.append(row)

    @lru_cache(None)
    def solve(a, used):
        if a == n:
            return (1,)
        result = list(solve(a + 1, used)) + [0]
        for cell in masks[a]:
            if cell & used:
                continue
            for j, multiplicity in enumerate(solve(a + 1, used | cell)):
                result[j + 1] += multiplicity
        return tuple(result)

    answer = solve(0, 0)
    solve.cache_clear()
    return answer


def ratios(n, k, answer):
    return [Fraction(count * factorial(m) * n ** ((k - 2) * m),
                     (factorial(n) // factorial(n - m)) ** k)
            for m, count in enumerate(answer)]


def interpolated(n, ratios):
    # n active positions sampled with Bernoulli probability s independently,
    # inactive positions use independent labels in each column.
    return [comb(n, m) * sum((-1) ** (m - i) * comb(m, i) * ratios[i]
                            for i in range(m + 1))
            for m in range(n + 1)]


def test(n, k):
    answer = counts(n, k)
    assert answer[0] == 1 and answer[1] == n ** 2
    assert answer[2] == n ** 2 * (n ** 2 - 1 - k * (n - 1)) // 2
    if k == 4:
        assert answer[-1] == {5: 10, 7: 28, 9: 0}[n]
    r = ratios(n, k, answer)
    a = interpolated(n, r)
    assert a[0] == 1 and a[1] == 0
    assert a[2] == comb(n, 2) * (r[2] - 1)
    assert sum(a) == r[-1]
    print(f"n={n} k={k} counts {answer}")
    print("  first sparse coefficients", a[:5])
    print("  partial ratios vs predicted correction")
    print(" ", " ".join(f"{float(x):.5f}/{exp(-(k-1)*(k-2)*(m/n)**2/4):.5f}"
                       for m, x in enumerate(r[:-1])))
    for rho in (0.25, 0.5, 0.75):
        p = 1 - rho
        weight = rho / (n * p ** k)
        exact = sum(count * weight ** m for m, count in enumerate(answer))
        F = n * (-k * log(p) - (k - 1) * rho)
        det = (1 + (k - 1) * rho) * p ** (k - 1)
        approx = exp(F - (k - 1) * (k - 2) * rho ** 2 / 4) / sqrt(det)
        print(f"  rho={rho} Z/approx={exact/approx:.6f}")


if __name__ == "__main__":
    for k in (3, 4):
        for n in (5, 7, 9):
            test(n, k)
