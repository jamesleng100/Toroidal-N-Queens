#!/usr/bin/env python3
"""Independent graph-clique check of the partial probability polynomials."""
from csv import DictReader
from math import factorial, gcd, prod
from pathlib import Path
from sys import argv


def counts(n, size):
    """Ordered compatible k-tuples with first point 0, for k through size."""
    def labels(x, y):
        return x, y, (x+y) % n, (x-y) % n

    pts = [(x, y) for x in range(n) for y in range(n) if 0 not in labels(x, y)]
    lines = [[0]*n for _ in range(4)]
    for i, p in enumerate(pts):
        for j, a in enumerate(labels(*p)):
            lines[j][a] |= 1 << i
    full = (1 << len(pts))-1
    edges = []
    for p in pts:
        m = full
        for j, a in enumerate(labels(*p)):
            m &= ~lines[j][a]
        edges.append(m)

    total = [0]*(size+1)
    total[1] = 1
    seen = set()
    units = [i for i in range(n) if gcd(i,n)==1]

    def visit(k, candidates, mult):
        total[k] += mult
        if k == size:
            return
        if k == size-1:
            total[k+1] += candidates.bit_count()*mult
            return
        while candidates:
            bit = candidates & -candidates
            candidates ^= bit
            visit(k+1,candidates & edges[bit.bit_length()-1],mult)

    # Scale, reflect, interchange coordinates, and apply the map
    # (x,y) -> (x+y,x-y). These all preserve compatibility with 0.
    for i,(x,y) in enumerate(pts):
        if (x,y) in seen:
            continue
        orbit = set()
        for a,b in [(x,y),(x+y,x-y)]:
            for c,d in [(a,b),(b,a),(a,-b),(-b,a)]:
                for u in units:
                    orbit.add(((u*c)%n,(u*d)%n))
        assert seen.isdisjoint(orbit)
        seen.update(orbit)
        visit(2,edges[i],len(orbit))
    assert seen == set(pts)
    # All rows after the two distinguished points were unordered.
    for k in range(2,size+1):
        total[k] *= factorial(k-2)
    return total


def polynomial_counts(path, n, size):
    total = [0]*(size+1)
    seen = set()
    with open(path, newline="") as f:
        for row in DictReader(f):
            k,r,c = (int(row[t]) for t in ("k","rank","coefficient"))
            if k == 0 or k > size:
                continue
            assert 0 <= r <= 2*k-2
            if row["gcd_factors"] == "1":
                seen.add((k,r))
            g = prod(gcd(n,int(x)) for x in row["gcd_factors"].split("*"))
            total[k] += c*g*n**(2*k-2-r)
    assert all((k,r) in seen for k in range(1,size+1) for r in range(2*k-1))
    return total


if __name__ == "__main__":
    csv = Path(argv[1])
    tests = [(5,6),(7,6),(11,6),(13,6),(17,6),(19,6),(23,5),(25,5),(35,5)]
    if len(argv) > 2:
        tests = [(int(x.split("/")[0]),int(x.split("/")[1])) for x in argv[2:]]
    for n,size in tests:
        a = counts(n,size)
        b = polynomial_counts(csv,n,size)
        print(f"n={n} k=1..{size}  ordered partial counts at origin", *a[1:], flush=True)
        assert a == b,(a,b)
    print("Every count agrees with the quasipolynomials.")

