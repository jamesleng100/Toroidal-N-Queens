#!/usr/bin/env python3
"""Audit the degree-six connected inputs and the effective order-five assembly.

No imports from the production calculations. All polynomials have rational
coefficients in u, t and x_p = |G[p]|-1. See notes/referee_six.md.
"""
from collections import Counter, defaultdict
from csv import reader
from fractions import Fraction as F
from functools import cache
from math import comb, factorial as fac, prod
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
PRIMES = (5, 7, 11, 13, 17, 19)
ONE = {(0, 0, ()): F(1)}


def table(name):
    with (ROOT / (name + ".csv")).open() as f:
        r = reader(f)
        next(r)
        yield from r


def raw(folder):
    """Reconstitute both CSVs in memory from the individual closure files."""
    def index(base):
        system = []
        with (folder/(base+".txt")).open() as f:
            for line in f:
                m, b, orbit, *data = map(int, line.split())
                cols = [data[j:j+m] for j in range(0, 4*m, m)]
                e = sum(m-len(set(col)) for col in cols)
                shape = ""
                if any(len(set(col)) == 1 for col in cols):
                    blocks = [col for col in cols if len(set(col)) != 1]
                    assert len(blocks) == 3 and blocks[0] == blocks[1] == blocks[2]
                    shape = "".join(map(str, sorted((v.bit_count() for v in set(blocks[0])),
                                                  reverse=True)))
                system.append((e-(3*m+b-2)//2, b, orbit, shape))
        return sorted(system, key=lambda row: row[0])

    generic = []
    fields = []
    for m in (9, 10):
        by_rank = defaultdict(Counter)
        values = {}
        for part in ("low", "high"):
            with (folder/f"n{m}.{part}").open() as f:
                for row in f:
                    j, b, h, *v = map(int, row.split())
                    assert values.setdefault(j, (h, b, v)) == (h, b, v)
        for j, (h, b, orbit, shape) in enumerate(index(f"n{m}")):
            if shape:
                z = int((folder/("c"+shape)).read_text())*orbit
                if j not in values:
                    assert b == 14-m
                    values[j] = h, b, [z, 0, 0]
                assert z == values[j][2][0]
            rank, excess, v = values.pop(j)
            assert (rank, excess) == (h, b)
            assert len(v) == 3
            by_rank[b, h].update(dict(enumerate([1, *v])))
        assert not values
        for (b, h), record in sorted(by_rank.items()):
            generic.append([m, b, h, *(record[k] for k in range(4))])
        for p in PRIMES:
            base = f"p{p}-{m}"
            systems = index(base)
            sums = [0, 0]
            with (folder/(base+".eval")).open() as f:
                for j, line in enumerate(f):
                    i, b, a, loss = map(int, line.split())
                    assert i == j and b == systems[i][1]
                    assert b < 2 or not loss
                    sums[b//2] += a
                    sums[1] -= loss
            assert j+1 == len(systems)
            low = sum(row[1] < 2 for row in systems)
            fields.append([m, p, low, len(systems)-low, *sums])
    for name, data in (("six", generic), ("six_fields", fields)):
        assert data == [list(map(int, row)) for row in table(name)]
        print(name+".csv agrees with all raw records")


def plus(acc, b, scale=1, dt=0):
    for (i, m, x), v in b.items():
        key = i, m + dt, x
        acc[key] = acc.get(key, 0) + scale*v
        if not acc[key]:
            del acc[key]


def times(a, b, limit=7):
    out = defaultdict(F)
    for (i, m, x), v in a.items():
        for (j, k, y), w in b.items():
            if i+j <= limit:
                out[i+j, m+k, tuple(sorted(x+y))] += v*w
    return {key: v for key, v in out.items() if v}


def partitions(total, minimum=1, step=1):
    """Integer partitions into weakly increasing parts, with optional parity."""
    if not total:
        yield ()
    for i in range(minimum, total+1, step):
        for parts in partitions(total-i, i, step):
            yield (i,) + parts


def small():
    h = [defaultdict(F) for _ in range(9)]
    for m, d, a, factor in table("partial"):
        m, d, a, factor = map(int, (m, d, a, factor))
        assert factor == 1 or (factor in PRIMES and m >= 5)
        h[m][d, 0, ()] += a
        if factor > 1:
            h[m][d, 0, (factor,)] += a
    w = {}
    conn = {}
    for m in range(1, 9):
        numerator = {}
        for j in range(m+1):
            term = h[j]
            for r in range(j, m):
                f = {(d, 0, ()): comb(4, d)*(-r)**d for d in range(5)}
                term = times(term, f, m+7)
            plus(numerator, term, (-1)**(m-j)*comb(m, j))
        assert all(i >= m for i, k, x in numerator)
        w[m] = {(i-m, 0, x): v for (i, k, x), v in numerator.items()}
        # Bell polynomial for the logarithm of the EGF.
        c = {}
        for parts in partitions(m):
            k = len(parts)
            ways = F(fac(m), prod(fac(j) for j in parts) *
                     prod(fac(z) for z in Counter(parts).values()))
            assert ways.denominator == 1
            product = ONE
            for j in parts:
                product = times(product, w[j])
            plus(c, product, ways*(-1)**(k-1)*fac(k-1))
        assert all(i-len(x) >= (m-1)//2 and len(x) <= 1 for i, k, x in c)
        conn[m] = c
    return conn


def leading():
    atoms = defaultdict(int)
    for p, m, kind, weight in table("lead14"):
        if kind in {"even", "triple", "quartic", "graft"}:
            atoms[int(p), int(m)] += int(weight)
    out = {}
    for p in (0, *PRIMES):
        atoms[p, 2] = -3
        for m in range(2, 13 if p else 15):
            value = F(0)
            for s in (range(3, m+1, 2) if m % 2 else [0]):
                k = 4*m + int(s == 0)
                root = F(atoms[p, s], fac(s-1)) if s else F(-1, k)
                for parts in partitions(m-s, 2, 2):
                    ways = F(fac(k), fac(k-len(parts)) *
                             prod(fac(v) for v in Counter(parts).values()))
                    value += root*ways*prod(F(-atoms[p, j], fac(j-1)) for j in parts)
            out[p, m] = fac(m-1)*value
            assert out[p, m].denominator == 1
    return out


def connected():
    conn = small()
    lead = leading()
    for m in range(2, 9):
        k = (m-1)//2
        for p in (0, *PRIMES):
            v = conn[m].get((k, 0, ()), 0)
            if p:
                v += conn[m].get((k+1, 0, (p,)), 0)
            assert lead[p, m] == v

    generic = defaultdict(int)
    for row in table("six"):
        m, b, dim, n, *values = map(int, row)
        for j, v in enumerate(values):
            generic[m, (m+b-2)//2 + j] += v
    earlier = defaultdict(int)
    for row in table("sub12"):
        m, b, h, count, nz, labels, weight, loss = map(int, row)
        k = (m+b-2)//2
        earlier[m, k] += weight
        earlier[m, k+1] -= loss
    for m in (9, 10):
        assert all(earlier[m, k] == generic[m, k] for k in (4, 5))
    elementary = {}
    for row in table("six_fields"):
        m, p, n, k, high, low = map(int, row)
        assert high == lead[p, m]
        elementary[m, p] = low
    double = {9: 307480320, 10: -958003200}
    for m in range(9, 15):
        d = (m-1)//2
        source = generic if m <= 10 else earlier
        if m <= 12:
            assert lead[0, m] == source[m, d]
        c = {(d, 0, ()): lead[0, m]}
        for i in range(d+1, 7):
            c[i, 0, ()] = source[m, i]
        for p in PRIMES:
            if m > 12:
                continue
            rise = lead[p, m] - lead[0, m]
            if rise:
                c[d+1, 0, (p,)] = rise
            if m <= 10:
                # Solve using x_p = u^{-1}-1 in effective degrees 4 and 5.
                tail = elementary[m, p]-source[m, 5]+rise-(double[m] if p == 5 else 0)
                if tail:
                    c[6, 0, (p,)] = tail
        if m <= 10:
            c[7, 0, (5, 5)] = double[m]
        conn[m] = c
    return conn


def normalization(degree):
    # Power sums S_j(y) = sum_{0 <= i < y} i^j from telescoping
    # (i+1)^{j+1}-i^{j+1}. V is the gamma-ratio correction.
    S = [[F(0), F(1)]]
    V = [[F(1)]]
    for j in range(1, degree+1):
        values = [F(0)]*(j+1) + [F(1, j+1)]
        for r in range(j):
            for k, v in enumerate(S[r]):
                values[k] -= F(comb(j+1, r), j+1)*v
        S.append(values)
        u = [F(0)]*(2*j+1)
        for r in range(1, j+1):
            for a, x in enumerate(S[r]):
                for b, y in enumerate(V[j-r]):
                    u[a+b] += F(3, j)*x*y
        V.append(u)
    return V


@cache
def moment(m, r):
    # Moments of m+2X at formal Poisson parameter lambda=-3/2.
    # E[X f(X)] = lambda E[f(X+1)] as polynomial identities.
    if not r:
        return F(1)
    return m*moment(m, r-1) - 3*moment(m+2, r-1)


def finish(conn):
    P = {}
    for m, c in conn.items():
        plus(P, c, F(1, fac(m)), dt=m)
    assert P.pop((0, 2, ())) == F(-3, 2)
    assert all(i > 0 for i, m, x in P)
    terms, power = ONE.copy(), ONE
    for k in range(1, 8):
        power = times(power, P)
        plus(terms, power, F(1, fac(k)))
    V = normalization(7)
    result = defaultdict(F)
    for (i, m, x), v in terms.items():
        for d in range(8-i):
            result[i+d, x] += v*sum(a*moment(m, k) for k, a in enumerate(V[d]))
    through_six = {key: v for key, v in result.items() if key[0] <= 6 and v}
    # The linear and constant parts of x_5^2 - g_5^2 at degree seven
    # contribute only at effective degree six or higher.
    extra = {x: v for (i, x), v in result.items()
             if i == 7 and x and max(Counter(x).values()) >= 2 and v}
    return through_six, extra


if __name__ == "__main__":
    assert len(sys.argv) <= 2
    if len(sys.argv) == 2:
        raw(Path(sys.argv[1]))
    conn = connected()
    through_six, extra = finish(conn)
    expected = {(i, ()): v for i, v in enumerate(
        [1, 2, F(-19, 6), F(-1411, 15), F(-286201, 360),
         F(370481, 210), F(10759085147, 32400)])}
    expected.update({
        (3, (5,)): 2, (4, (5,)): 144, (4, (7,)): F(82, 3),
        (5, (5,)): F(-19, 3), (5, (7,)): 2054, (5, (11,)): 88, (5, (13,)): 4,
        (6, (5,)): F(-3145927, 15), (6, (7,)): F(603751, 9),
        (6, (11,)): 27208, (6, (13,)): 9164, (6, (17,)): 582,
        (6, (19,)): 32, (6, (5, 5)): 2,
    })
    assert through_six == expected
    assert extra == {(5, 5): F(3052, 3)}
    for (i, x), v in sorted(through_six.items()):
        print(i, x, v)
    print("Effective order five, ordinary degree seven", extra)

