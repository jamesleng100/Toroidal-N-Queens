#!/usr/bin/env python3
"""Assemble order six from the compact integer tables.

python3 experiments/six.py          # exact rational arithmetic, standard library
python3 experiments/six.py --sympy # also compare the independent Euler operators
"""
import csv
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import product
from math import factorial as fact
from pathlib import Path
import re
import sys

import lead12_fifth as transform
from lead14 import PRIMES, lagrange, read
from lead14_sixth import prepare
from six_collect import aggregate

ROOT = Path(__file__).parent


def rows(name):
    with (ROOT / name).open() as f:
        for row in list(csv.reader(f))[1:]:
            yield list(map(int, row))


def inputs():
    L = {p: lagrange(a) for p, a in read(ROOT/'lead14.csv').items()}
    # The double-torsion contributions are computed in two independent
    # implementations. See notes/lead14.md and notes/six.md.
    double = {int(m): int(value) for m, value in
              re.findall(r'm=(\d+) \[u\^7 g5\^2\] (-?\d+)',
                         (ROOT/'lead14_double.out').read_text())}
    assert double == {9: 307480320, 10: -958003200}
    sub12 = defaultdict(int)
    for m, excess, dim, count, nz, labels, w, loss in rows("sub12.csv"):
        assert 0 < count <= labels and 0 <= nz <= count and dim > 0
        sub12[m, excess//2] += w
        sub12[m, 1] -= loss

    data = defaultdict(dict)
    for m, d, dim, count, a, b, c in rows("six.csv"):
        assert (d, dim) not in data[m]
        data[m][d, dim] = (count, a, b, c)
    ordinary = {}
    for m in range(9, 13):
        assert L[0][m] == sub12[m, 0]
        if m <= 10:
            low, second, ordinary[m] = aggregate(data[m])
            assert (low, second) == (L[0][m], sub12[m, 1])
        else:
            ordinary[m] = sub12[m, 1]
    changes = {m: {} for m in (9, 10)}
    for m, p, low, high, leading, sub in rows("six_fields.csv"):
        assert L[p][m] == leading and low > 0 and high > 0
        # Recover [u^6 g_p] from the exceptional elementary-p-group
        # term at effective degree five, restoring the lost [u^5 g_p].
        delta = sub - sub12[m, 1] + leading - L[0][m]
        if p == 5:
            delta -= double[m]
        assert p not in changes[m]
        changes[m][p] = delta
    assert all(set(v) == set(PRIMES) for v in changes.values())
    return ordinary, changes


def coefficients(ordinary, changes):
    transform.ORDER = 6
    base, linear, _ = prepare()
    for m, val in ordinary.items():
        base[m][6] += val
    for m in changes:
        for p, val in changes[m].items():
            linear[p][m][6] += val

    def evaluate(x):
        c = [v[:] for v in base]
        for p, k in x.items():
            for m, vector in enumerate(linear[p]):
                for j, val in enumerate(vector):
                    c[m][j] += val * k
        return transform.normalized(c)

    a = evaluate({})
    assert a == [1, 2, Q(-19, 6), Q(-1411, 15), Q(-286201, 360),
                 Q(370481, 210), Q(10759085147, 32400)]
    # At ordinary order six, only the square of the arithmetic term of
    # order three can give a nonlinear dependence on the g_p - 1.
    shifts = {}
    for p in PRIMES:
        values = evaluate({p: p-1})
        assert values[:3] == a[:3]
        assert values[3]-a[3] == (8 if p == 5 else 0)
        assert values[4]-a[4] == {5: 576, 7: 164}.get(p, 0)
        assert values[5]-a[5] == {5: Q(-76, 3), 7: 12324, 11: 880, 13: 48}.get(p, 0)
        shifts[p] = values[6] - a[6]
    assert shifts == {5: Q(-12583228, 15), 7: Q(1207502, 3), 11: 272080,
                      13: 109968, 17: 9312, 19: 576}
    for subset in product((0, 1), repeat=len(PRIMES)):
        chosen = [p for p, b in zip(PRIMES, subset) if b]
        assert evaluate({p: p-1 for p in chosen})[6] == a[6] + sum(shifts[p] for p in chosen)
    return a, shifts


def operator_check(ordinary, changes, a, shifts):
    from sympy import Integer, Symbol, expand
    from asymptotic_coefficients import coefficients as compute, connected, read_H, t
    L = {p: lagrange(v) for p, v in read(ROOT/'lead14.csv').items()}
    x = {p: Symbol(f'g{p}') - 1 for p in PRIMES}
    with redirect_stdout(StringIO()):
        c = connected(read_H(ROOT/'partial.csv', 8, 14), 6)
        for m in range(9, 15):
            d = (m - 1)//2
            row = [Integer(0)] * 7
            row[d] = Integer(L[0][m])
            if d < 6:
                row[d+1] += sum(x[p]*(L[p][m] - L[0][m]) for p in PRIMES)
                row[6] += ordinary[m]
            if d == 4:
                row[5] += sum(w if e >= 2 else -h for i, e, dim, count, nz, labels, w, h
                              in rows("sub12.csv") if i == m)
                row[6] += sum(x[p]*changes[m][p] for p in PRIMES)
            c.append(row)
        P = compute(c, 6)
    expected = a[6] + sum(x[p]*(shifts[p] - 32*(p == 5))/(p-1) for p in PRIMES) + 2*x[5]**2
    assert expand(P[6].subs(t, 1) - expected) == 0
    assert P[6].coeff(x[5]+1, 2) == 2*t**10
    print("Euler-operator calculation agrees, including the quadratic term.")


if __name__ == "__main__":
    ordinary, changes = inputs()
    print('m C_m* at degree six, before and after division by m!')
    for m, val in ordinary.items():
        print(m, val, Q(val, fact(m)))
    print("p and [u^6 g_p] of C9 and C10")
    for p in PRIMES:
        print(p, changes[9][p], changes[10][p])
    a, shifts = coefficients(ordinary, changes)
    print("Generic", " ".join(map(str, a)))
    print("Sixth cyclic shifts", " ".join(f"{p}={v}" for p, v in shifts.items()))
    print("All 64 divisibility profiles checked.")
    if "--sympy" in sys.argv:
        operator_check(ordinary, changes, a, shifts)

