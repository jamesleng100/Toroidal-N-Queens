#!/usr/bin/env python3
"""Read period_sign_pairs.cpp or period_sign_ten.cpp --emit output.
Check the unbalanced cases through k=12 by testing their modular closures and inverse contractions.
Color order X,S,D,Y, as in period_23.py.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
import sys
from period_23 import canonical, equations, weight
from period_sign_transfer import det


def unpack(values):
    """Point b*i+j has axis labels i,j. Merge the encoded diagonal edges."""
    prime, *a = map(int, values)
    base = 6 if prime in (59, 61) else 8
    assert len(a) == (27 if base == 6 else 30 if prime < 150 else 33)
    edges = list(zip(a[::3], a[1::3], a[2::3]))
    pts = sorted({i for u, v, _ in edges for i in (u, v)})
    assert len(pts) == (11 if base == 6 else 12 if prime < 150 else 13)
    rows = {i: [i//base, i, i, i%base] for i in pts}
    for u, v, c in edges:
        x, y = rows[u][1+c], rows[v][1+c]
        assert x != y
        for row in rows.values():
            if row[1+c] == x:
                row[1+c] = y
    return prime, tuple(map(tuple, rows.values()))


def full(stream):
    by_prime = defaultdict(dict)
    for line in stream:
        if line.startswith(("u ", "v ", "w ")):
            prime, pattern = unpack(line.split()[1:])
            key, order = canonical(pattern)
            by_prime[prime].setdefault(key, pattern)
    return by_prime


def reduce_row(row, basis, p):
    for i, a in basis.items():
        if row[i]:
            row = [(x-row[i]*y) % p for x, y in zip(row, a)]
    return row


FORMS = ((1, 0), (1, 1), (1, -1), (0, 1))


@lru_cache(None)
def solve(rows, modulus):
    """Unit elimination, right-kernel signatures and one left relation."""
    prime = 13 if modulus == 169 else modulus
    basis, pending = {}, []
    A = list(equations(rows))
    n = len(rows)
    excess = 10 if modulus < 90 else 11 if modulus < 150 else 12
    assert len(A) == n + excess - 1
    for j, eq in enumerate(A):
        row = eq + [int(i == j) for i in range(len(A))]
        row = reduce_row(row, basis, modulus)
        i = next((i for i, x in enumerate(row[:2*n]) if x % prime), None)
        if i is not None:
            inv = pow(row[i], -1, modulus)
            basis[i] = [x*inv % modulus for x in row]
        else:
            pending.append(row)
    assert len(pending) == 1
    last = reduce_row(pending[0], basis, modulus)
    if any(last[:2*n]):
        assert modulus == 169
        return None
    stress = last[2*n:]
    assert any(x % prime for x in stress)

    # Back substitution with an independent formal variable per free column.
    free = [i for i in range(2*n) if i not in basis]
    sig = [[int(i == j) for j in free] for i in range(2*n)]
    for i, row in reversed(basis.items()):
        for j, a in enumerate(row[:2*n]):
            if i != j and a:
                sig[i] = [(x-a*y) % modulus for x, y in zip(sig[i], sig[j])]

    # Stress coordinates in the direct sum of the color block spaces.
    z = [[0]*4 for _ in rows]
    for eq, w in zip(A, stress):
        for i in range(n):
            x, y = eq[2*i:2*i+2]
            if x or y:
                sign = x or y
                col = FORMS.index((x*sign, y*sign))
                z[i][col] += sign*w
    for point in z:
        assert all(sum(a*b for a, b in zip(point, coords)) % modulus == 0
                   for coords in zip(*FORMS))
    return sig, z


def extra(rows, modulus):
    """New comparisons between distinct blocks in the modular row span."""
    sig, _ = solve(rows, modulus)
    total = 0
    for c, (a, b) in enumerate(FORMS):
        values = [tuple((a*x+b*y) % modulus
                        for x, y in zip(sig[2*i], sig[2*i+1]))
                  for i in range(len(rows))]
        for i, x in enumerate(values):
            for j in range(i):
                if rows[i][c] == rows[j][c]:
                    assert x == values[j]
                elif x == values[j]:
                    total += 1
    return total


def stress_splits(rows, p):
    _, z = solve(rows, p)
    p = 13 if p == 169 else p
    for i, row in enumerate(rows):
        for color, (a, b) in enumerate(FORMS):
            tails = [(j, c) for j, other in enumerate(rows) if j != i
                     for c in range(4) if color != c and row[c] == other[c]]
            if len(tails) < 4:
                continue
            for bits in product((0, 1), repeat=len(tails)-1):
                takes = list(zip(tails, (0,)+bits))
                if any(len({c for (_, c), v in takes if v == side}) < 2 for side in (0, 1)):
                    continue
                part = [(j, c) for (j, c), v in takes if v]
                if sum((a*FORMS[c][1]-b*FORMS[c][0])*z[j][c] for j, c in part) % p:
                    continue
                out = list(map(list, rows))
                fresh = 100 + len(rows)
                out.append([row[c] if color == c else fresh for c in range(4)])
                for j, c in part:
                    out[j][c] = fresh
                yield tuple(map(tuple, out))


def next_size(patterns, p):
    """Split every vertex in every color. Verify all successes by modular rank."""
    out = {}
    for pattern in patterns.values():
        for lifted in stress_splits(pattern, p):
            if solve(lifted, p) is None:
                continue
            key, order = canonical(lifted)
            out[key] = lifted
    return out


def report(base, p):
    hist = Counter()
    for pattern in base.values():
        hist[(extra(pattern, p), canonical(pattern)[1], weight(pattern))] += 1
    print("patterns", len(base), sorted(hist.items()))
    return hist


if __name__ == "__main__":
    data = defaultdict(dict)
    for path in sys.argv[1:]:
        with open(path) as stream:
            data.update(full(stream))
    stats = {
        # Stationary counts without and with one extra comparison,
        # total weight without extras, number and weight per first lift.
        59: (44, 24, 168, 4, 2), 61: (48, 12, 176, 4, 2),
        97: (52, 32, 246, 0, 0), 101: (54, 12, 200, 4, 2),
        103: (12, 16, 48, 4, 2),
        157: (338, 128, 1872, 16, 4), 163: (60, 28, 272, 0, 0),
        167: (30, 20, 92, 0, 0), 169: (32, 8, 128, 0, 0),
        173: (12, 4, 48, 0, 0), 179: (16, 12, 56, 0, 0),
        181: (12, 8, 48, 0, 0), 191: (4, 0, 8, 0, 0),
        199: (8, 0, 16, 0, 0),
    }
    assert data and set(data) <= set(stats)
    for group in ({59, 61}, {97, 101, 103}, {k for k in stats if k > 150}):
        assert set(data).isdisjoint(group) or set(data) >= group
    for p, base in sorted(data.items()):
        print("divisor", p)
        for pattern in base.values():
            assert abs(det([r[2:] for r in equations(pattern)])) == p
        n0, n1, w, size, single = stats[p]
        hist = report(base, p)
        assert all(e in (0, 1) and order == 1 for e, order, _ in hist)
        assert len(base) == n0+n1
        assert sum(count for (e, _, _), count in hist.items() if e == 0) == n0
        assert sum(count*t for (e, _, t), count in hist.items() if e == 0) == w
        first = next_size(base, p)
        assert len(first) == size
        if first:
            assert report(first, p) == {(0, 1, single): size}
            assert not next_size(first, p)
        solve.cache_clear()

