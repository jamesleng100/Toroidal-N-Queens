"""Exact, small quotient checks for the fixed-h board count.

Use Python's standard library. Run with python3 -B experiments/hfixed_lattice.py.
"""
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod


def lattice(generators, target):
    """Index of the difference lattice and order of target modulo it."""
    d = len(target)
    rows = sorted(set(generators))
    for j in range(d):
        p = min((k for k in range(j, len(rows)) if rows[k][j]),
                key=lambda k: abs(rows[k][j]))
        rows[j], rows[p] = rows[p], rows[j]
        for k in range(j + 1, len(rows)):
            while rows[k][j]:
                q = rows[k][j] // rows[j][j]
                rows[k] = [a - q*b for a, b in zip(rows[k], rows[j])]
                if rows[k][j]:
                    rows[j], rows[k] = rows[k], rows[j]
    index = prod(abs(rows[j][j]) for j in range(d))
    order = 1
    for j, row in enumerate(rows[:d]):
        q = Fraction(target[j], row[j])
        order = lcm(order, q.denominator)
        target = [a - q*b for a, b in zip(target, row)]
    assert not any(target)
    return index, order


def check(factors):
    values = list(product(*(range(t) for t in factors)))
    ids = {v: j for j, v in enumerate(values)}
    g = len(values)
    A = range(g)
    add = [[ids[tuple((x+y) % t for x, y, t in zip(a, b, factors))]
            for b in values] for a in values]
    sub = [[row.index(b) for a, row in enumerate(add)] for b in A]
    double = [add[i][i] for i in A]
    h = len(set(double))
    coset = [sorted({add[p][r] for r in double}) for p in A]
    dim = 2*(g-1)

    # For each p list the g endpoint choices, retaining q and the increments
    # of the two histograms with their zero coordinates deleted.
    cells = []
    canonical = {}
    moves = []
    for p in A:
        cells.append([])
        for i in A:
            j = sub[p][i]
            q = sub[i][j]
            assert q in coset[p] and add[i][j] == p
            ones = ([i-1] if i else []) + ([g+j-2] if j else [])
            cells[p].append((q, ones))
            w = [int(k in ones) for k in range(dim)]
            base = canonical.setdefault((p, q), w)
            moves.append(tuple(a-b for a, b in zip(w, base)))
    for p in A:
        c = coset[p][0]
        for q in coset[p]:
            # Swap two columns in the permutation of a coset. Rectangles based
            # at c generate all rectangles by subtraction.
            moves.append(tuple(a+b-x-y for a, b, x, y in zip(
                canonical[p, q], canonical[c, c],
                canonical[p, c], canonical[c, q])))
    index, period = lattice(moves, [0]*(g-1) + [-1]*(g-1))
    h_factors = [t // gcd(2, t) for t in factors]
    predicted = g*h*prod(gcd(t, u) for i, t in enumerate(h_factors)
                         for u in h_factors[i:])
    assert index == predicted
    cyclic_three = sum(t % 3 == 0 for t in factors) == 1
    assert (4 % period == 0) == (not cyclic_three)

    # Compute the covariance from pair probabilities, without diagonalizing.
    # The diagonal and two-pair laws have denominators g and g^2, except
    # distinct rows of one coset, with denominator g^2(h-1)/h.
    scale = g*g*max(h-1, 1)
    cov = [[-scale]*dim for _ in range(dim)]
    for p in A:
        for r in A:
            same = r in coset[p]
            for q, ij in cells[p]:
                if r == p:
                    choices = [(q, ij)]
                    weight = scale // g
                else:
                    choices = cells[r]
                    weight = h if same else scale // (g*g)
                for t, kl in choices:
                    if p != r and same and q == t:
                        continue
                    for a in ij:
                        for b in kl:
                            cov[a][b] += weight

    for a in range(dim):
        for b in range(dim):
            s, i = divmod(a, g-1)
            t, j = divmod(b, g-1)
            want = 0
            if s == t:
                want = scale*(i == j) - scale//g
                if h > 1:
                    want += g*(h*(double[i+1] == double[j+1]) - 1)
            assert want == cov[a][b], (factors, a, b, want, cov[a][b])
    print(f"A={str(factors):12} g={g:2} h={h:2} index={index:7} "
          f"period={period:2} covariance=OK")


if __name__ == "__main__":
    for group in [(), (2,), (4,), (5,), (8,), (3, 3), (4, 4), (8, 4),
                  (3,), (9,), (4, 3)]:
        check(group)
