"""Small exact checks for proofs/holes.md. Run with python3 experiments/holes.py."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt
from random import Random


def totient(d):
    return sum(gcd(b, d) == 1 for b in range(d))


def two_missing_arithmetic(n):
    """Divisor formulas for Theta_2, Lambda_2, D_* and B_*."""
    theta = lam = d_star = b_star = 0
    for d in range(1, n + 1, 2):
        if n % d:
            continue
        w = Fraction(-1, 2) if n % 3 == 0 and n // d % 3 else 1
        if isqrt(d) ** 2 == d:
            z = w * isqrt(d)
        elif 3 * isqrt(d // 3) ** 2 == d and n // d % 3:
            sign = 1 if n // d % 3 == 1 else -1
            z = -sign * Fraction(isqrt(3 * d), 2)
        else:
            z = 0
        chi_minus_one = (-1) ** ((d - 1) // 2)
        chi_two = (-1) ** ((d * d - 1) // 8)
        weight = Fraction(totient(d), d * d)
        theta += w * weight
        lam += z * weight
        d_star += w * d * weight
        b_star += w * d * weight * (2 * chi_minus_one + 4 * chi_two)
    return theta, lam, d_star, b_star


def two_missing_direct(n):
    """Write each ordered pair as c+u,c-u. The two center sums fix c3,c4."""
    roots = defaultdict(list)
    for a in range(n):
        roots[a * a % n].append(a)
    s2 = sum(a * a for a in range(n))
    total = triple = double = 0
    singles = [0] * 4
    for a in range(n):
        for b in range(n):
            target = 2 * (a * a + b * b) - s2
            for c in range(n):
                for d in roots[(target - c * c) % n]:
                    total += 1
                    triple += (c - a - b) % n == 0
                    coords = (a, b, c, d)
                    zeros = coords.count(0)
                    if zeros:
                        double += comb(zeros, 2)
                        for i, x in enumerate(coords):
                            singles[i] += x == 0
    assert len(set(singles)) == 1, (n, singles)
    return (
        Fraction(total, n**3),
        Fraction(singles[0], n**2),
        Fraction(triple, n**2),
        Fraction(double, n),
    )


def cyclic_labels(n):
    return [(x, y, (x + y) % n, (x - y) % n) for x in range(n) for y in range(n)]


def compatible(p, q):
    return all(x != y for x, y in zip(p, q))


def prescribed_check(n, holes):
    """Compute C_1 and C_2 first by row-law expansion, then by tied slots."""
    size = len(holes[0])
    m = n - size
    labels = cyclic_labels(n)
    allowed = [p for p in labels if all(x not in h for x, h in zip(p, holes))]
    p = Fraction(len(allowed), n**2)
    h2 = Fraction(2 * sum(compatible(x, y) for x, y in combinations(allowed, 2)), n**4)
    a = Fraction(m, n)
    c1 = n * (p - a**4)
    c2 = n**2 * (h2 - 2 * p * Fraction(m - 1, n) ** 4
                 + Fraction(m * (m - 1), n**2) ** 4) - c1**2
    hit_counts = [sum(x in h for x, h in zip(row, holes)) for row in labels]
    j_holes = hit_counts.count(4) - sum(comb(k, 3) for k in hit_counts)
    assert p == 1 - Fraction(4 * size, n) + Fraction(6 * size**2 + j_holes, n**2)
    tied = 0
    for i, hole in enumerate(holes):
        for x in set(range(n)) - hole:
            b = Fraction(sum(row[i] == x for row in allowed), n)
            tied -= (b - a**3) ** 2
    for k in (2, 3, 4):
        tied += (-1) ** k * comb(4, k) * (
            p + Fraction(1, n ** (k - 2)) * (a ** (8 - k) - 2 * p * a ** (4 - k))
        )
    assert c2 == tied, (n, holes, c2, tied)


def line_deficits(n, holes):
    """Compare the isolated pinned-pair term with the line sum in (38)."""
    labels = cyclic_labels(n)
    deficits = defaultdict(int)
    active = []
    for cell in labels:
        pins = {i for i, x in enumerate(cell) if x in holes[i]}
        for i in set(range(4)) - pins:
            deficits[i, cell[i]] += max(0, len(pins) - 1)
        for size in (3, 4):
            for support in combinations(range(4), size):
                unpinned = set(support) - pins
                if len(unpinned) == 1:
                    i = unpinned.pop()
                    active.append((i, cell[i], (-1) ** (size - 1)))
    signed = -sum(
        left * right
        for i, x, left in active
        for j, y, right in active
        if i == j and x == y
    )
    assert signed == -sum(value**2 for value in deficits.values())
    for (i, x), deficit in deficits.items():
        count = sum(cell[i] == x and all(y not in d for y, d in zip(cell, holes))
                    for cell in labels)
        assert count == n - 3 * len(holes[0]) + deficit


def four_cells(labels, n, g_three):
    """Fix the first cell at zero by translation and count compatible triples."""
    rest = [p for p in labels if all(x != 0 for x in p)]
    pairs = [[q for q in rest[i + 1:] if compatible(p, q)] for i, p in enumerate(rest)]
    triples = sum(compatible(q, r) for adj in pairs for q, r in combinations(adj, 2))
    h4 = Fraction(6 * triples, n**6)
    u = Fraction(1, n)
    h3 = (1 - u) * (1 - 3 * u) * (1 - 8 * u + 18 * u**2)
    expected = (h3 * (1 - 12 * u + 45 * u**2)
                - 24 * u**3 * (1 - u) * (1 - 8 * u + 17 * u**2)
                + 48 * (g_three - 1) * u**6)
    assert h4 == expected, (n, g_three, h4, expected)


def main():
    orders = list(range(3, 46, 2)) + [49, 63, 75, 81]
    for n in orders:
        assert two_missing_direct(n) == two_missing_arithmetic(n), n
    print(f"Two-hole arithmetic verified at {len(orders)} odd orders through 81.")
    rng = Random(9473)
    count = 0
    for n in (5, 7, 9, 11, 15):
        for size in range(4):
            for _ in range(3):
                holes = [set(rng.sample(range(n), size)) for _ in range(4)]
                prescribed_check(n, holes)
                count += 1
    print(f"Prescribed first and second connected coefficients verified on {count} inputs.")
    for n in (5, 7, 9, 11):
        for size in range(1, 5):
            line_deficits(n, [set(rng.sample(range(n), size)) for _ in range(4)])
    print("Line deficits and signed isolated pairs verified on 16 inputs.")
    for n in (3, 5, 7, 9, 11):
        four_cells(cyclic_labels(n), n, gcd(n, 3))
    def combine(x, y, sign):
        return 3 * ((x // 3 + sign * (y // 3)) % 3) + (x + sign * y) % 3
    labels = [(x, y, combine(x, y, 1), combine(x, y, -1))
              for x in range(9) for y in range(9)]
    four_cells(labels, 9, 9)
    print("Four-cell probabilities verified on five cyclic groups and C3 x C3.")


if __name__ == "__main__":
    main()
