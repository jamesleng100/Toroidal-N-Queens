"""Independent finite checks of the moment and projection identities in proofs/holes.md.

Run with python3 experiments/audit_holes.py. Uses only integer and rational arithmetic.
"""

from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, gcd, isqrt, perm, prod


def vector_space(modulus, rank):
    """Index the elements of a power of a cyclic group and tabulate addition."""
    points = list(product(range(modulus), repeat=rank))
    index = {v: i for i, v in enumerate(points)}
    add = [[index[tuple((a + b) % modulus for a, b in zip(x, y))]
            for y in points] for x in points]
    return points, index, add


def compatibility_counter(modulus, rank):
    """Count labeled lists by histograms of their sums and quadratic moments."""
    points, _, add = vector_space(modulus, rank)
    pairs = list(combinations_with_replacement(range(rank), 2))
    _, index, plus = vector_space(modulus, len(pairs))
    moments = [index[tuple(v[i] * v[j] % modulus for i, j in pairs)] for v in points]
    total = reduce(lambda a, b: plus[a][b], moments, 0)
    neg = [row.index(0) for row in add]
    target = [plus[y][y] for y in plus[plus[total].index(0)]]
    n = len(points)
    empty = [Counter() for _ in points]
    empty[0][0] = 1

    def append(histogram, doubled=False):
        out = [Counter() for _ in points]
        for x, moment in enumerate(moments):
            if doubled:
                x, moment = add[x][x], plus[moment][moment]
            for s, row in enumerate(histogram):
                dest = out[add[s][x]]
                for q, count in row.items():
                    dest[plus[q][moment]] += count
        return out

    def convolve(a, b):
        result = [0] * len(plus)
        for x, ax in a.items():
            for y, by in b.items():
                result[plus[x][y]] += ax * by
        return result

    def count(first, second, third, fourth):
        # The two linear moments fix the opposite sums. Then match
        # q3 + q4 = 2(q1 + q2 - total) simultaneously in all coordinates.
        result = 0
        for x, y in product(range(n), repeat=2):
            left = convolve(first[x], second[y])
            right = convolve(third[add[x][y]], fourth[add[x][neg[y]]])
            result += sum(a * right[t] for a, t in zip(left, target))
        return result

    return empty, append, count


def cyclic_profile(n, ell):
    """Sum by individual quadratic coefficient instead of grouping by divisors."""
    theta = lam = beta = cubic = Fraction()
    for v in range(n):
        d = n // gcd(n, v)
        w = Fraction(-1, 2) if n % 3 == 0 and v % 3 else 1
        z = 0
        if isqrt(d) ** 2 == d:
            z = isqrt(d) * w
        elif isqrt(3 * d) ** 2 == 3 * d and n // d % 3:
            z = Fraction((1 if n // d % 3 == 2 else -1) * isqrt(3 * d), 2)
        weight = Fraction(1, d ** (2 * ell - 2))
        theta += weight * w
        lam += weight * z
        minus = 1 if d % 4 == 1 else -1
        two = 1 if d % 8 in (1, 7) else -1
        beta += weight * w * d * (2 * minus + 4 * two)
        cubic += weight * z * d * 4 * minus
    return theta, lam, beta, cubic


def check_moments(modulus, rank):
    empty, append, count = compatibility_counter(modulus, rank)
    n = modulus ** rank
    centers = n**2 * modulus ** comb(rank + 1, 2)
    hist = [empty]
    for ell in range(1, 6):
        hist.append(append(hist[-1]))
        full = hist[-1]
        factor = Fraction(centers, n ** (4 * ell))
        if rank == 1:
            theta, lam, beta, cubic = cyclic_profile(n, ell)
        else:
            # Symmetric 2 by 2 matrices over F_3 have ranks 0, 1, 2
            # with multiplicities 1, 8, 18. The global obstruction vanishes.
            assert (modulus, rank) == (3, 2)
            theta = 1 + Fraction(8, 3 ** (2 * ell - 2)) + Fraction(18, 9 ** (2 * ell - 2))
        assert factor * count(full, full, full, full) == theta, (modulus, rank, ell)
        if rank != 1 or ell == 1:
            continue
        tied = append(hist[-3], doubled=True)
        assert n * factor * count(tied, full, full, full) == lam, (n, ell)
        if ell == 2:
            for k, prediction in [(2, beta), (3, cubic), (4, n if n % 3 else 0)]:
                ways = sum(count(*(tied if col in tied_cols else full for col in range(4)))
                           for tied_cols in combinations(range(4), k))
                assert factor * n**k * ways == prediction, (n, k)


def projection_table(m, n, j):
    """Compute (m)_j times (39) on the alphabet of inactive, pinned and live labels."""
    result = {}
    for labels in product(range(-2, m), repeat=j):
        fibers = Counter(x for x in labels if x >= 0)
        poly = [(-1) ** (j - labels.count(-2) - len(fibers))]
        for size in fibers.values():
            poly = [size * a - b for a, b in zip([0] + poly, poly + [0])]
        result[labels] = sum(c * n**k * perm(m - k, j - k) for k, c in enumerate(poly))
    return result


def check_pins(n, holes):
    """Check (40) at all degrees by independently counting legal ordered placements."""
    m = n - len(holes[0])
    live = [{a: i for i, a in enumerate(sorted(set(range(n)) - d))} for d in holes]
    cells = [(x, y, (x + y) % n, (x - y) % n) for x, y in product(range(n), repeat=2)]
    allowed = [z for z in cells if all(a in col for a, col in zip(z, live))]
    ordered = [factorial(j) * sum(all(len(set(col)) == j for col in zip(*rows))
                                  for rows in combinations(allowed, j)) for j in range(m + 1)]
    law = Counter()
    pure = 0
    for cell in cells:
        row = tuple(col.get(a, -1) for col, a in zip(live, cell))
        hits = row.count(-1)
        pure += (hits == 4) - comb(hits, 3)
        for skip in range(5):
            active = tuple(-2 if i == skip else x for i, x in enumerate(row))
            if max(active) >= 0:
                law[active] += 1
    pin_weight = Fraction(pure, n**2)
    integrals = [Fraction(1)]
    normalized = Fraction(1)
    for j in range(1, m + 1):
        table = projection_table(m, n, j)
        value = 0
        for rows in combinations_with_replacement(law, j):
            multiplicity = factorial(j) // prod(factorial(k) for k in Counter(rows).values())
            value += multiplicity * prod(law[r] for r in rows) * prod(table[c] for c in zip(*rows))
        integrals.append(Fraction(value, n ** (2 * j) * perm(m, j) ** 4))
        recombined = sum(comb(j, k) * pin_weight ** (j - k) * integrals[k] for k in range(j + 1))
        signed = sum((-1) ** (j - k) * comb(j, k) * ordered[k] * n ** (2 * k)
                     * perm(m - k, j - k) ** 4 for k in range(j + 1))
        assert recombined == Fraction(signed, perm(m, j) ** 4), (n, holes, j)
        normalized += comb(m, j) * recombined
    assert normalized == Fraction(ordered[m] * n ** (2 * m), factorial(m) ** 4)


if __name__ == "__main__":
    orders = (3, 5, 7, 9, 15, 21, 25, 27)
    for order in orders:
        check_moments(order, 1)
    check_moments(3, 2)
    print("Verified compatibility for lengths 1 through 5 on eight cyclic groups and C3 x C3.")
    print("Verified cyclic single collisions and every two-hole collision degree.")
    check_pins(3, [{0}] * 4)
    check_pins(5, [{0, 1}, {0, 2}, {0, 3}, {0, 4}])
    check_pins(5, [{0, 1}, {0, 1}, {1, 2}, {0, 1}])
    print("Verified the pure pin convolution and prescribed normalization at every degree on three boards.")
