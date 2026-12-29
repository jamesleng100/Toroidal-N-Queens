#!/usr/bin/env python3
"""Small exact certificates for the transfer construction in notes/period_sign.md.

Each output list consists entirely of equality comparisons at board points.
The first point is the origin. Colors X,Y,S,D mean x,y,x+y,x-y respectively.
The verifier uses unit elimination, exact determinants and primitive minors.
The small search below is for examples. The note uses a deterministic sieve
for the existence proof of a small terminal matrix U at every large size.
"""
import argparse
from itertools import combinations
from math import gcd, isqrt
from random import Random

DIRECTIONS = {"X": (1, 0), "Y": (0, 1), "S": (1, 1), "D": (1, -1)}


def det(A):
    """Fraction-free determinant."""
    n = len(A)
    if n == 0:
        return 1
    a = [list(r) for r in A]
    sign = prev = 1
    for j in range(n - 1):
        if a[j][j] == 0:
            i = next((i for i in range(j + 1, n) if a[i][j]), None)
            if i is None:
                return 0
            a[i], a[j] = a[j], a[i]
            sign = -sign
        for i in range(j + 1, n):
            for k in range(j + 1, n):
                num = a[j][j] * a[i][k] - a[i][j] * a[j][k]
                assert num % prev == 0
                a[i][k] = num // prev
        prev = a[j][j]
    return sign * a[-1][-1]


def trans(A):
    return list(zip(*A))


def dot(a, b):
    assert len(a) == len(b)
    return sum(x * y for x, y in zip(a, b))


def mul(A, B):
    cols = trans(B)
    return [[dot(row, col) for col in cols] for row in A]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def advance(v):
    L = len(v) // 2
    x, y = v[:L], v[L:]
    X = x[0] - y[1] + y[0]
    Y = X - x[-1] + y[0]
    return x[1:] + [X] + y[1:] + [Y]


def check_matrix(L):
    r = 2 * L
    A = trans([advance(t) for t in identity(r)])
    for z in range(r + 1):
        value = det([[z * (i == j) - A[i][j] for j in range(r)] for i in range(r)])
        assert value == (z**L - 1)**2 + (z - 1)**2 * z**(L - 1)
    return A


def last_cof(B):
    """Cofactors of a new column appended to B."""
    return [(-1)**(len(B) - i - 1) * det(B[:i] + B[i+1:]) for i in range(len(B))]


def bezout(values):
    h, old = [], 0
    for y in values:
        a, b, x, z, w, t = old, y, 1, 0, 0, 1
        while b:
            k = a // b
            a, b, x, z, w, t = b, a - k*b, z, x - k*z, t, w - k*t
        h = [x*i for i in h] + [w]
        old = a
    assert abs(old) == 1
    return [old*i for i in h]


def nearest(a, b):
    return (2*a + b) // (2*b)


def make_controls(d, L):
    """Find one terminal compression and then round an exact rational trajectory."""
    A, r, s = check_matrix(L), 2 * L, L - 1
    # The first s state positions are the initial columns W'.
    C = [row[:s] for row in identity(r)]
    # Maximal row minor used only to choose the example size.
    for m in range(1, 1025):
        C = mul(A, C)
        if max(abs(det(rows)) for rows in combinations(C, s)) >= d:
            break
    else:
        raise ValueError("example exceeds the iteration cutoff")
    rng = Random(7)
    for _ in range(2048):
        U = [[rng.randrange(-2, 3) for j in range(r)] for i in range(s)]
        V = mul(U, C)
        D = det(V)
        if abs(D) * 2 < d:
            continue
        B = [row[:-1] for row in V]
        a = last_cof(B)
        if gcd(*a) == 1:
            break
    else:
        raise ValueError("example search failed to compress the column lattice")
    h = [d*i for i in bezout(a)]
    G = trans(V)
    z = []
    for j in range(s - 1):
        zj = det(G[:j] + [h] + G[j+1:])
        q = nearest(zj, D)
        z.append(zj - D*q)
        h = [t - q*u for t, u in zip(h, G[j])]
    assert dot(a, h) == d
    z = z + [d] + [0]*(r-s)
    n = [nearest(x, D) for x in z]
    n0 = list(n)
    jumps = []
    step = max(1, isqrt(m).bit_length() // 2)
    for t in range(1, m + 1):
        n = advance(n)
        z = advance(z)
        if t % step == 0 or t == m:
            v = [nearest(x, D) for x in z]
            jumps.append((1 + (t - 1) % step, [x - y for x, y in zip(v, n)]))
            n = v
    assert sum(j for j, _ in jumps) == m
    assert all(dot(u, z) == D*b for u, b in zip(U, h))
    extra = [b - dot(u, n) for u, b in zip(U, h)]
    return m, n0, jumps, U, extra


class Certificate:
    """An equality system with a fixed origin, s parameters and unit pivots."""
    def __init__(self, s):
        self.s = s
        self.constraints = [[(0, "Y")] for _ in range(s)]
        self.xcopy, self.ycopy = {0: 0}, {0: 0}

    def point(self, a, i, b, j):
        self.constraints.append([(i, a), (j, b)])
        return len(self.constraints)

    def to_y(self, i):
        if i not in self.ycopy:
            self.ycopy[i] = self.point("X", i, "D", 0)
        return self.ycopy[i]

    def to_x(self, i):
        if i not in self.xcopy:
            self.xcopy[i] = self.point("Y", i, "D", 0)
        return self.xcopy[i]

    def add(self, i, j, subtract=False):
        if not j:
            return i
        if not i and not subtract:
            return j
        p = self.point("X", i, "Y", self.to_y(j))
        return self.point("D" if subtract else "S", p, "Y", 0)

    def multiple(self, i, k):
        if k < 0:
            return self.add(0, self.multiple(i, -k), True)
        res = 0
        for digit in bin(k)[2:]:
            res = self.add(res, res)
            if digit == "1":
                res = self.add(res, i)
        return res

    def construct(self, d):
        s = self.s
        m, n0, jumps, U, extra = make_controls(d, s + 1)
        table = {0: 0}

        def shift(state, v):
            for k in v:
                if k not in table:
                    table[k] = self.multiple(s, k)
            return [self.add(i, table[k]) for i, k in zip(state, v)]

        state = shift(list(range(1, s)) + [0]*(s + 3), n0)
        L = s + 1
        for count, jump in jumps:
            xs = state[:L]
            ys = [self.to_y(i) for i in state[L:]]
            pairs = [self.point("X", i, "Y", j) for i, j in zip(xs[:-1], ys[1:])]
            for _ in range(count):
                Q = self.point("Y", ys[0], "D", pairs[0])
                P = self.point("X", xs[-1], "S", Q)
                xs = xs[1:] + [Q]
                ys = ys[1:] + [P]
                pairs = pairs[1:] + [P]
            state = shift(xs + [self.to_x(j) for j in ys], jump)

        self.terminal = []
        for row, k in zip(U, extra):
            v = self.multiple(s, k)
            for point, coeff in zip(state, row):
                v = self.add(v, self.multiple(point, coeff))
            self.terminal.append(v)
        return m

    def verify(self, d):
        """Read only the emitted equations. Eliminate each auxiliary coordinate pair."""
        s = self.s
        zero = [0]*s
        pos = [(zero, zero)]
        for i, row in enumerate(self.constraints, 1):
            if i <= s:
                assert row == [(0, "Y")]
                pos.append((identity(s)[i-1], zero))
                continue
            assert len(row) == 2
            terms = []
            for j, color in row:
                assert 0 <= j < i
                a, b = DIRECTIONS[color]
                x, y = pos[j]
                terms.append((a, b, [a*v + b*w for v, w in zip(x, y)]))
            (a, b, p), (c, e, q) = terms
            piv = a*e - b*c
            assert abs(piv) == 1
            x = [(e*v - b*w)*piv for v, w in zip(p, q)]
            y = [(a*w - c*v)*piv for v, w in zip(p, q)]
            pos.append((x, y))
        A = [pos[i][0] for i in self.terminal]
        assert len(A) == s and det(A) == d
        assert gcd(*last_cof([row[:-1] for row in A])) == 1

    def emit(self, stream):
        print("# root 0, followed by equations  i j color", file=stream)
        for i, row in enumerate(self.constraints, 1):
            for j, color in row:
                print(i, j, color, file=stream)
        for i in self.terminal:
            print(i, 0, "X", file=stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("d", type=int, nargs="?")
    parser.add_argument("--L", type=int, default=4, choices=range(2, 6))
    parser.add_argument("--emit", help="write the comparison list for a single target")
    args = parser.parse_args()
    if args.d is None:
        if args.emit:
            parser.error("an explicit d is required with --emit")
        examples = [(d, L) for L in range(2, 6)
                    for d in (5, 23, 25, 37, 109, 20261229, 2**127 - 1)]
    else:
        examples = [(args.d, args.L)]
    print("index,L,steps,points")
    for d, L in examples:
        assert d >= 2
        cert = Certificate(L - 1)
        m = cert.construct(d)
        cert.verify(d)
        print(d, L, m, len(cert.constraints) + 1, sep=",")
        if args.emit:
            with open(args.emit, "w") as f:
                cert.emit(f)


if __name__ == "__main__":
    main()

