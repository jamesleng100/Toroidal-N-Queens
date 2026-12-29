#!/usr/bin/env python3
"""Aggregate closure contributions and check the final series by direct moments.

With --collect /tmp/sub10- read rows 2 to 10 from /tmp/sub10-2.eval, etc.,
and write the small CSV on stdout. Otherwise use the stored CSV. The final
five coefficients use partial.csv and the leading values in lead12.out.
"""
from collections import Counter
from csv import DictReader
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
import re
import sys


ROOT = Path(__file__).parent
Q = 5


def collect(prefix):
    print("m,leading_closures,subleading_closures,leading,hyperplane_sum,upper_rank_sum,subleading")
    for m in range(2, 11):
        count, sums, losses = Counter(), Counter(), Counter()
        with open(f"{prefix}{m}.eval") as source:
            for index, row in enumerate(source):
                i, d, a, b = map(int, row.split())
                assert index == i and d in (m%2, m%2+2)
                count[d] += 1
                sums[d] += a
                losses[d] += b
        j = m%2
        assert count[j] and not losses[j+2]
        print(m, count[j], count[j+2], sums[j], losses[j], sums[j+2], sums[j+2]-losses[j], sep=",")


def upper_rows():
    values = {}
    with open(ROOT/"sub10.csv") as source:
        for row in DictReader(source):
            m = int(row["m"])
            assert int(row["subleading"]) == int(row["upper_rank_sum"])-int(row["hyperplane_sum"])
            values[m] = int(row["leading"]), int(row["subleading"])
    assert set(values) == set(range(2, 11))
    return values


def lower_moments(prime):
    """Use the signed row expansion of W on at most eight rows."""
    h = [[0]*14 for _ in range(9)]
    with open(ROOT/"partial.csv") as source:
        for row in DictReader(source):
            m, r = int(row["k"]), int(row["rank"])
            if m <= 8 and r <= 13:
                factor = 1
                for s in row["gcd_factors"].split("*"):
                    if int(s) == prime:
                        factor *= prime
                h[m][r] += factor*int(row["coefficient"])
    w = []
    for m in range(9):
        total = [0]*(m+Q+1)
        for j in range(m+1):
            g = h[j][:]
            for i in range(j, m):
                for _ in range(4):
                    for k in range(m+Q, 0, -1):
                        g[k] -= i*g[k-1]
            for k in range(m+Q+1):
                total[k] += (-1)**(m-j)*comb(m,j)*g[k]
        assert not any(total[:m])
        w.append(total[m:])
    return w


def other_leaders():
    """Separate inputs from lead12.out, checked by the generic overlaps."""
    leaders, shifts = {}, {}
    with open(ROOT/"lead12.out") as source:
        for line in source:
            hit = re.match(r"m=(\d+) leading=(-?\d+) ", line)
            if hit:
                leaders[int(hit[1])] = int(hit[2])
            hit = re.match(r"p=(\d+) L9=(-?\d+) L10=(-?\d+) shifts=(-?\d+),(-?\d+)", line)
            if hit:
                p, a, b, x, y = map(int, hit.groups())
                assert (a-x, b-y) == (leaders[9], leaders[10])
                shifts[p] = x,y
    assert all(p in shifts for p in (5,7,11,13))
    return leaders, shifts


def cross(m,c,w,s):
    return [sum(comb(m-1,s-1)*c[s][i]*w[m-s][d-i] for i in range(d+1)) for d in range(Q+1)]


def final(values, leaders, shifts, prime=1):
    w = lower_moments(prime)
    c = [[0]*(Q+1) for _ in range(13)]
    for m in range(2, 9):
        c[m] = w[m][:]
        for s in range(2,m):
            v = cross(m,c,w,s)
            for i in range(Q+1):
                c[m][i] -= v[i]
        if prime == 1:
            d = (m-1)//2
            assert tuple(c[m][d:d+2]) == values[m]
    for m in (9,10):
        c[m][4],c[m][5] = values[m]
        if prime != 1:
            c[m][5] += (prime-1)*shifts[prime][m-9]
    c[11][5],c[12][5] = leaders[11], leaders[12]
    if prime == 1:
        assert all(values[m][0] == leaders[m] for m in range(2,11))
    # Finite t-series. Use the explicit support factors and multiply by
    # the reciprocal Gaussian. Terms through t^20 suffice by the degree bound.
    limit = 4*Q+4
    for m in range(9,limit+1):
        w.append([0]*(Q+1))
        for s in range(2, min(m,12)+1):
            v = cross(m,c,w,s)
            for i in range(Q+1):
                w[m][i] += v[i]
    result = [[Fraction(0)]*(limit+1) for _ in range(Q+1)]
    for m,p in enumerate(w):
        for i in range(1,m):
            for _ in range(3):
                for k in range(1,Q+1):
                    p[k] += i*p[k-1]
        for i in range(Q+1):
            for j in range((limit-m)//2+1):
                result[i][m+2*j] += Fraction(p[i]*3**j,factorial(m)*factorial(j)*2**j)
    for i in range(Q+1):
        assert not any(result[i][4*i+1:])
    return [sum(p) for p in result]


def main():
    if len(sys.argv)==3 and sys.argv[1]=="--collect":
        collect(sys.argv[2])
        return
    values = upper_rows()
    leaders, shifts = other_leaders()
    generic = final(values, leaders, shifts)
    assert generic[:5] == [1,2,Fraction(-19,6),Fraction(-1411,15),Fraction(-286201,360)]
    print("Generic coefficients", *generic)
    for p in (5,7,11,13):
        a = final(values, leaders, shifts, p)
        delta = [x-y for x,y in zip(a,generic)]
        assert delta[:5] == [0,0,0,8 if p==5 else 0,{5:576,7:164}.get(p,0)]
        print("Change on multiples of",p,*delta)


if __name__ == "__main__":
    main()
