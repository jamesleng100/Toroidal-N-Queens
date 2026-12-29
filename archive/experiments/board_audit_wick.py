#!/usr/bin/env python3
"""Exact arithmetic checks of the squarefree and Wick identities.

Run from the repository root with python3 experiments/board_audit_wick.py.
Only the Python standard library is used. Fractions avoid cutoffs for
near-zero coefficients. All tests are algebraic and do not assume that the
infinite Wick expansion converges.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, factorial, prod


def vectors(labels, total):
    """Yield all ordered weak compositions."""
    if labels == 1:
        yield (total,)
        return
    for value in range(total + 1):
        for tail in vectors(labels - 1, total - value):
            yield (value,) + tail


def moment(exponents):
    """Product of the centered one-letter moments."""
    return prod((1 - k) * (-1) ** k for k in exponents)


def u_m(n, j):
    return F(n**j * factorial(n-j), factorial(n))


def inverse_gamma_test():
    tests = 0
    for n in range(1, 26):
        h = [sum((-1)**(j-k) * comb(j, k) * u_m(n, k)
                 for k in range(j+1)) for j in range(n+1)]
        assert (h[0], h[1]) == (1, 0)
        for j in range(1, n):
            assert (n-j) * h[j+1] == j * (h[j-1] + 2*h[j])
            tests += 1
    print(f"{tests} inverse-Gamma recurrences checked")


def centered_block(labels):
    """E prod_{j} (1+t(z_{labels[j]}-mean(z))) times the Gamma moments."""
    n = len(labels)
    terms = {(0,) * n: F(1)}
    for index in labels:
        fresh = defaultdict(F, terms)
        for exponents, weight in terms.items():
            for letter in range(n):
                new = list(exponents)
                new[letter] += 1
                factor = (letter == index) - F(1, n)
                fresh[tuple(new)] += weight * factor
        terms = fresh
    result = [F()] * (n+1)
    for exponents, weight in terms.items():
        j = sum(exponents)
        result[j] += weight * moment(exponents) * u_m(n, j)
    return result


def squarefree_block(labels):
    """Independent squarefree extraction by subsets before centering."""
    n = len(labels)
    terms = {(0, 0): F(1)}
    for index in labels:
        fresh = defaultdict(F)
        for (support, degree), weight in terms.items():
            for letter in range(n):
                if (support >> letter) & 1:
                    continue
                new = support | (1 << letter)
                fresh[new, degree] += weight/n
                fresh[new, degree+1] += weight * ((letter == index) - F(1, n))
        terms = fresh
    full = (1 << n) - 1
    return [terms[full, j] * u_m(n, n) for j in range(n+1)]


def block_test():
    tests = 0
    for n in range(1, 7):
        for labels in combinations_with_replacement(range(n), n):
            if not labels or labels[0] != 0 or set(labels) != set(range(labels[-1]+1)):
                continue
            counts = [labels.count(i) for i in range(n)]
            if sorted(counts, reverse=True) != counts:
                continue
            direct = squarefree_block(labels)
            assert direct == centered_block(labels)
            expected = u_m(n, n) if len(set(labels)) == n else 0
            assert sum(direct) == expected
            tests += 1
    print(f"{tests} orbits of complete block monomials checked")


def dot(A, B):
    return [[sum(a*b for a, b in zip(row, column)) for column in zip(*B)]
            for row in A]


def times(coefficients, multiplier):
    return tuple(multiplier*c for c in coefficients)


def add(left, right):
    return tuple(a+b for a,b in zip(left, right))


def multiply(left, right):
    return tuple(sum(left[i]*right[j-i] for i in range(j+1) if left[i])
                 for j in range(len(left)))


def test_wick(matrix, max_order, max_derivative):
    """Compare E z^h exp(t z^T K z/2) with the tilted Wick moments."""
    d = len(matrix)
    K = [[F(x) for x in row] for row in matrix]
    assert all(K[i][j] == K[j][i] for i in range(d) for j in range(d))
    zero_index = (0,)*d
    quadratic = defaultdict(F)
    for i in range(d):
        for j in range(d):
            pair = [0]*d
            pair[i] += 1
            pair[j] += 1
            quadratic[tuple(pair)] += K[i][j]/2
    powers = [{zero_index: F(1)}]
    for order in range(1, max_order+1):
        fresh = defaultdict(F)
        for terms, weight in powers[-1].items():
            for pair, weight2 in quadratic.items():
                if weight2:
                    fresh[add(terms, pair)] += weight * weight2 / order
        powers.append(fresh)

    # J(t) = sum_{r>=1} (-1)^(r-1) t^r K^r.
    # (log det(I+tK)^(-1/2))' = -tr J(t)/(2t).
    J = [[[F(0)] for _ in range(d)] for _ in range(d)]
    delta = [F(1)]
    traces = [F(0)]
    M = K
    for order in range(1, max_order+1):
        for i in range(d):
            for j in range(d):
                J[i][j].append(M[i][j])
        traces.append(sum(M[i][i] for i in range(d)))
        delta.append(-sum(delta[order-r]*traces[r] for r in range(1, order+1))
                     / (2*order))
        M = [[-x for x in row] for row in dot(K, M)]

    @lru_cache(maxsize=None)
    def wick(counts):
        if not any(counts):
            return (1,) + (0,) * max_order
        i = next(i for i, v in enumerate(counts) if v)
        left = list(counts)
        left[i] -= 1
        result = (0,) * (max_order+1)
        for j, count in enumerate(left):
            if count:
                left[j] -= 1
                term = multiply(J[i][j], wick(tuple(left)))
                result = add(result, times(term, count))
                left[j] += 1
        return result

    # The recurrence for e^{-g+g^2/2} comes from its first derivative.
    exponential = [F(1), F(-1)]
    for degree in range(2, 2*max_order+1):
        exponential.append((exponential[-2] - exponential[-1])/degree)
    Fh = [[(-1)**h * ((1-h)*exponential[j] + (exponential[j-1] if j else 0))
           for j in range(2*max_order+1)]
          for h in range(max_derivative+1)]
    power_list = [(b, wick(b)) for r in range(max_order+1)
                  for b in vectors(d, 2*r)]
    count = 0
    for order in range(max_derivative+1):
        for h in vectors(d, order):
            direct = tuple(sum(weight * moment(add(h, term))
                               for term, weight in terms.items()) for terms in powers)
            answer = (0,) * (max_order+1)
            for b, gaussian in power_list:
                factor = prod(Fh[h_i][b_i] for h_i, b_i in zip(h, b))
                if factor:
                    answer = add(answer, times(gaussian, factor))
            assert multiply(tuple(delta), answer) == direct, (h, matrix)
            count += max_order + 1
    print(f"{count} Wick coefficients checked in dimension {d}")


def optional_lines_test():
    # Two draws from a weighted 2-by-2 board with one diagonal class.
    # A third singleton draw fills its one unused label.
    cells = [(x, y, x+y, F(2+(x == y), 10))
             for x in range(2) for y in range(2)]
    unused = [F(2, 5), F(1, 5), F(2, 5)]
    for label in range(3):
        assert 2 * sum(p for _, _, h, p in cells if h == label) + unused[label] == 1
    degree = 7
    ratio = [F()] * (degree+1)
    direct = [F()] * (degree+1)
    for x1, y1, h1, p1 in cells:
        for x2, y2, h2, p2 in cells:
            for h3, p3 in enumerate(unused):
                for method, accumulator in ((centered_block, ratio), (squarefree_block, direct)):
                    term = (p1*p2*p3,) + (0,)*degree
                    for block in ((x1, x2), (y1, y2), (h1, h2, h3)):
                        term = multiply(term, method(block) + [0]*(degree-len(block)))
                    for j, coeff in enumerate(term):
                        accumulator[j] += coeff
    assert ratio == direct
    assert sum(ratio) == F(81, 125)
    print("Optional diagonal ratio polynomial", [str(x) for x in direct])


if __name__ == "__main__":
    inverse_gamma_test()
    block_test()
    optional_lines_test()
    test_wick([[2]], max_order=12, max_derivative=8)
    test_wick([[0, 3, -3], [3, -1, -2], [-3, -2, 5]],
              max_order=5, max_derivative=4)
    test_wick([[F(-1, 4), F(1, 4), F(2, 3), F(-2, 3)],
               [F(1, 4), F(-1, 4), F(-2, 3), F(2, 3)],
               [F(2, 3), F(-2, 3), 0, 0],
               [F(-2, 3), F(2, 3), 0, 0]], max_order=4, max_derivative=4)
