#!/usr/bin/env python3
"""Contribution through degree five with two optional generic connected inputs.

Usage: python3 experiments/lead12_fifth.py [C9_u5 C10_u5]
Without these integers the fifth constant is displayed as an affine expression.
All other inputs come from partial.csv, lead12.csv and lead12-fields.csv.
"""
from collections import defaultdict
from fractions import Fraction
from math import comb, factorial, gcd, prod
from pathlib import Path
import sys

from lead12 import compressed, read_table

ROOT = Path(__file__).parent
ORDER = 5


def leading(rows):
    even, odd = {}, []
    for row in rows:
        m = int(row['m'])
        w = int(row['coefficient'])
        if row['pattern'] == 'even':
            even[m] = w
        else:
            odd.append((m, row['pattern'], w))
    return compressed(even, odd, max(even), verbose=False)


def small_cumulants(n):
    """Obtain C_2,...,C_8 through degree five by the signed transform."""
    h = [[0]*15 for _ in range(9)]
    for row in read_table(ROOT/'partial.csv'):
        m, d = int(row['k']), int(row['rank'])
        factor = prod(gcd(n, int(t)) for t in row['gcd_factors'].split('*'))
        h[m][d] += factor*int(row['coefficient'])
    w = [[1]+[0]*ORDER]
    c = [[0]*(ORDER+1)]
    for m in range(1,9):
        r = m+ORDER
        z = [0]*(r+1)
        for j in range(m+1):
            part = h[j][:r+1]
            for k in range(j,m):
                for _ in range(4):
                    for i in range(r,0,-1):
                        part[i] -= k*part[i-1]
            mult = (-1)**(m-j)*comb(m,j)
            z = [x+mult*y for x,y in zip(z,part)]
        assert not any(z[:m])
        w.append(z[m:])
        row = w[m][:]
        for j in range(1,m):
            for i in range(ORDER+1):
                row[i] -= comb(m-1,j-1)*sum(c[j][k]*w[m-j][i-k] for k in range(i+1))
        assert not any(row[:(m-1)//2])
        c.append(row)
    return c


def normalized(c):
    """Exponentiate the cumulants, then multiply each row by U_m^3.

    Keep four extra powers of t as a check of the degree bound.
    """
    limit = 4*ORDER+4
    values = [[Fraction(0)]*(limit+1) for _ in range(ORDER+1)]
    w = [[1]+[0]*ORDER]
    for m in range(1,limit+1):
        row = [0]*(ORDER+1)
        for j in range(2,min(m+1,len(c))):
            for i in range(ORDER+1):
                row[i] += comb(m-1,j-1)*sum(c[j][k]*w[m-j][i-k] for k in range(i+1))
        w.append(row)
    for m,row in enumerate(w):
        v = row[:]
        for j in range(1,m):
            for _ in range(3):
                for k in range(1,ORDER+1):
                    v[k] += j*v[k-1]
        for i,x in enumerate(v):
            for j in range((limit-m)//2+1):
                values[i][m+2*j] += Fraction(x*3**j, factorial(m)*factorial(j)*2**j)
    for i,p in enumerate(values):
        assert not any(p[4*i+1:])
    return [sum(p) for p in values]


def run(inputs):
    base = leading(read_table(ROOT/'lead12.csv'))
    rows = defaultdict(list)
    for row in read_table(ROOT/'lead12-fields.csv'):
        rows[int(row['p'])].append(row)
    fields = {p:leading(t) for p,t in rows.items()}
    assert set(fields) == {5,7,11,13}

    def evaluate(n):
        c = small_cumulants(n)
        for m in range(9,13):
            d = (m-1)//2
            row = [0]*(ORDER+1)
            row[d] = base[m]
            if m in (9,10):
                shift = sum((gcd(n,p)-1)*(t[m]-base[m]) for p,t in fields.items())
                row[5] = (inputs[m-9] if inputs else 0) + shift
            c.append(row)
        return normalized(c)

    generic = evaluate(1)
    assert generic[:5] == [1,2,Fraction(-19,6),Fraction(-1411,15),Fraction(-286201,360)]
    print('Generic orders zero to four', *generic[:5])
    if inputs:
        print('Generic order five', generic[5])
    else:
        print('Generic order five', generic[5], '+ [u^5]C9*/9! + [u^5]C10*/10!')
    shifts = []
    for p in sorted(fields):
        change = [x-y for x,y in zip(evaluate(p),generic)]
        print(f'Changes on multiples of {p} from order three through five',*change[3:])
        shifts.append(change)
    assert evaluate(prod(fields)) == [x+sum(delta) for x,delta in zip(generic,zip(*shifts))]


if __name__ == '__main__':
    if len(sys.argv) not in (1,3):
        raise SystemExit(__doc__)
    run(tuple(map(int,sys.argv[1:])))
