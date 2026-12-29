#!/usr/bin/env python3
"""Effective degree five on elementary groups, via direct characteristic-p ranks."""
from csv import DictReader
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import lead12_fifth
from lead14 import lagrange, read, PRIMES
from six import rows

ROOT = Path(__file__).parent


def field_series(p):
    # All nonconstant terms through eight points have only one nontrivial
    # invariant factor, of prime order. Work directly at the rank mod p.
    H = [[0]*15 for _ in range(9)]
    with open(ROOT / "partial.csv") as f:
        for row in DictReader(f):
            m, r, val, g = map(int, row.values())
            assert g in (1, *PRIMES)
            H[m][r - int(g == p)] += val

    W, C = [], []
    for m, h in enumerate(H):
        w = [0]*(m+6)
        for j in range(m+1):
            z = H[j][:m+6]
            for h0 in range(j, m):
                for _ in range(4):
                    z = [v-(h0*z[i-1] if i else 0) for i, v in enumerate(z)]
            for i in range(m+6):
                w[i] += comb(m, j) * (-1)**(m-j) * z[i]
        assert not any(w[:m])
        W.append(w[m:])
        c = W[-1][:]
        for k in range(1, m):
            for h0 in range(6):
                c[h0] -= comb(m-1, k-1)*sum(C[k][a]*W[m-k][h0-a] for a in range(h0+1))
        C.append(c)
    for m, prime, lo, hi, A, B in rows('six_fields.csv'):
        if prime == p:
            assert m == len(C)
            C.append([0]*4 + [A, B])
    L = lagrange(read(ROOT / "lead14.csv")[p])
    for m in (11, 12):
        C.append([0]*5 + [L[m]])
    lead12_fifth.ORDER = 5
    return lead12_fifth.normalized(C)


def expected(p):
    # Add the coefficients of (g_p - 1) u^i to a_i^*. The square at
    # i=6 and g_5^2 at i=7 have to be treated separately.
    result = [1, 2, Q(-19, 6), Q(-1411, 15), Q(-286201, 360), Q(370481, 210)]
    linear = {
        5: [2, 144, Q(-19, 3), Q(-3145927, 15)],
        7: [0, Q(82, 3), 2054, Q(603751, 9)],
        11: [0, 0, 88, 27208],
        13: [0, 0, 4, 9164],
        17: [0, 0, 0, 582],
        19: [0, 0, 0, 32],
    }
    for i, x in enumerate(linear[p], 3):
        result[i-1] += x
        if i < 6:
            result[i] -= x
    if p == 5:
        result[4] += 2
        result[5] += -4 + Q(3052, 3)
    return result


if __name__ == '__main__':
    for p in PRIMES:
        a = field_series(p)
        print(p, *a)
        assert a == expected(p), (p, a, expected(p))

