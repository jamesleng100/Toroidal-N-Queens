#!/usr/bin/env python3
"""Independent checks on the conversion from diagram tables to coefficients.

The connected interactions are explicit sums over set partitions. The
final calculation uses a finite support series and exact rational numbers.
"""
from collections import Counter, defaultdict
from csv import DictReader
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, prod
from pathlib import Path

root = Path(__file__).parent


def partitions(seq):
    if not seq:
        yield ()
        return
    x, rest = seq[0], seq[1:]
    for p in partitions(rest):
        yield ((x,),) + p
        for i, block in enumerate(p):
            yield p[:i] + ((x,) + block,) + p[i+1:]


@lru_cache(None)
def poly(size, counts):
    ret = [1, 0, 0, 0, 0]
    for count in counts:
        for j in range(count, size):
            for i in range(4, 0, -1):
                ret[i] -= j * ret[i-1]
    return ret


def interaction(components, order):
    """Connected part of R, by the partition formula for a joint cumulant."""
    if order < len(components)-1:
        return 0
    if len(components) == 1:
        return poly(components[0][0], tuple(sorted(components[0][2:6])))[order]
    ans = 0
    for blocks in partitions(components):
        c = [(-1)**(len(blocks)-1)*factorial(len(blocks)-1)] + [0]*order
        for block in blocks:
            size, _, *counts, _ = map(sum, zip(*block))
            p = poly(size, tuple(sorted(counts)))
            for i in range(order, 0, -1):
                c[i] += sum(c[i-j]*p[j] for j in range(1, i+1))
        ans += c[order]
    return ans


def direct(path, top):
    members = defaultdict(list)
    with open(path) as f:
        for row in DictReader(f):
            z = tuple(map(int, row.values()))
            members[z[0]].append(z)
    assert set(members) == set(range(2, top+1))

    def selections(remaining, excess, first=(2, 0)):
        if not remaining:
            yield ()
            return
        for s in range(first[0], remaining+1):
            if s == remaining-1:
                continue
            start = first[1] if s == first[0] else 0
            for i in range(start, len(members[s])):
                z = members[s][i]
                d = 2*z[1]-s+2
                if d <= excess:
                    for tail in selections(remaining-s, excess-d, (s, i)):
                        yield (z,) + tail

    result = {}
    for m in range(2, top+1):
        for order in range((m-1)//2, min(top//2-1, m//2)+1):
            value = 0
            for parts in selections(m, 2*order-m+2):
                denom = prod(factorial(x[0]) for x in parts)
                denom *= prod(factorial(k) for k in Counter(parts).values())
                assert factorial(m) % denom == 0
                add = factorial(m)//denom * prod(x[-1] for x in parts)
                value += add * interaction(parts, order-sum(x[1] for x in parts))
            result[m, order] = value
    return result


def direct_series(C):
    """Undo the connected logarithm, multiply by U_m^3, and divide by g."""
    W = [[1, 0, 0, 0, 0]]
    p = [[Fraction(0)]*21 for _ in range(5)]
    for m in range(1, 21):
        w = [0]*5
        for j in range(2, min(m, 10)+1):
            for d in range(5):
                for k in range(d+1):
                    w[d] += comb(m-1, j-1)*C.get((j, k), 0)*W[m-j][d-k]
        W.append(w)
    for m, w in enumerate(W):
        v = w[:]
        for j in range(1, m):
            for _ in range(3):
                for k in range(1, 5):
                    v[k] += j*v[k-1]
        for d in range(5):
            for i in range((20-m)//2+1):
                p[d][m+2*i] += Fraction(v[d]*3**i, factorial(m)*2**i*factorial(i))
    for d in range(5):
        assert not any(p[d][4*d+1:])
    return [sum(v) for v in p]


def check_small(path):
    """Brute-force the full partition product on at most four rows.

    Compute stress dimension from a primal matrix, with incidence
    hyperplane tests by deletion. The prime 101 exceeds 2^6.
    """
    prime = 101
    allowed = {}
    with open(path) as f:
        for row in DictReader(f):
            *z, weight = map(int, row.values())
            if z[0] <= 4:
                allowed[tuple(z)] = weight
    result = Counter()
    for n in (2, 3, 4):
        directions = ((1,0), (0,1), (1,1), (1,-1))

        @lru_cache(None)
        def dimension(blocks):
            pivots = {}
            equations = 0
            for c, block in blocks:
                for j in block[1:]:
                    diff = [int(i == j)-int(i == block[0]) for i in range(n)]
                    v = [d*a % prime for d in diff for a in directions[c]]
                    equations += 1
                    for k in range(2*n):
                        if v[k]:
                            if k not in pivots:
                                scale = pow(v[k], -1, prime)
                                pivots[k] = [scale*x % prime for x in v]
                                break
                            v = [(x-v[k]*y) % prime for x,y in zip(v,pivots[k])]
            return equations-len(pivots)

        def after(blocks, deleted):
            smaller = []
            for c, b in blocks:
                a = tuple(i for i in b if (c,i) not in deleted)
                if len(a)>1:
                    smaller.append((c,a))
            return dimension(tuple(smaller))

        def visit(blocks, counts, omitted, weight):
            if len(counts)<4:
                for p in parts:
                    missing = {b[0] for b in p if len(b)==1}
                    if not missing & omitted:
                        new = tuple((len(counts),b) for b in p if len(b)>1)
                        mul = prod((-1)**(len(b)-1)*factorial(len(b)-1) for b in p)
                        visit(blocks+new, counts+(n-len(missing),), omitted|missing, weight*mul)
                return
            vertices = {0}
            for _ in range(n):
                for _, b in blocks:
                    if vertices.intersection(b):
                        vertices.update(b)
            if len(vertices)!=n:
                return
            d = dimension(blocks)
            incidences = [(c,i) for c,b in blocks for i in b]
            if d == 0 or any(after(blocks,(x,))==d for x in incidences):
                return
            degree = sum(counts)-len(blocks)-d-n
            result[n, degree, *counts] += weight
            if degree+1<=n//2:
                reps = []
                for x in incidences:
                    if all(after(blocks,(x,y))==d-2 for y in reps):
                        reps.append(x)
                result[n, degree+1, *counts] -= weight*len(reps)

        parts = list(partitions(tuple(range(n))))
        visit((), (), set(), 1)
    assert {z:w for z,w in result.items() if w} == allowed


def main():
    check_small(root/"fast.csv")
    # Lower coefficients from the independent generic.csv calculation.
    C = direct(root/"fast.csv", 10)
    print("Direct partition expansion", C)
    C.update({(2, 2):-1, (3, 2):-240, (3, 3):352, (3, 4):-192,
              (4, 3):600, (4, 4):-31614, (5, 3):-450048, (5, 4):2662080,
              (6, 4):2154720, (7, 4):-1322596800})
    ordinary = direct_series(C)
    print("Generic final coefficients", *ordinary)
    assert ordinary[:3] == [1, 2, Fraction(-19, 6)]
    for prime in (5, 7):
        ar = direct(root/f"fast-char{prime}.csv", 8)
        result = C.copy()
        for (s, degree), val in ar.items():
            if val != C[s, degree]:
                assert (s, degree) in ((5,2), (6,3), (7,3), (8,3))
                result[s, degree+1] += (prime-1)*(val-C[s, degree])
        answer = direct_series(result)
        gaps = [x-y for x,y in zip(answer, ordinary)]
        print(f"Change on multiples of {prime}", *gaps)
        assert gaps == ([0, 0, 0, 8, 576] if prime==5 else [0, 0, 0, 0, 164])


if __name__ == "__main__":
    main()
