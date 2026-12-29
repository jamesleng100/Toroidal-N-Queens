#!/usr/bin/env python3
"""Exact contribution to the sixth correction with four inputs left explicit.

python3 experiments/lead14_sixth.py [C9_u6 C10_u6 C11star_u6 C12star_u6]
C9_u6 and C10_u6 include their arithmetic parts at the group in question.
The final two inputs denote the generic subleading terms at these sizes.
"""
from csv import DictReader
from fractions import Fraction as Q
from math import factorial as fact, prod
from pathlib import Path
import sys

import lead12_fifth as transform
from lead14 import PRIMES, lagrange, read

ROOT = Path(__file__).parent


def prepare():
    # Through eight rows there are only first powers of single g_p.
    # Two nonconstant arithmetic factors would need at least ten rows.
    with open(ROOT/'partial.csv') as file:
        for row in DictReader(file):
            d = int(row['gcd_factors'])
            if d != 1:
                assert d in PRIMES and int(row['k']) >= 5
    atoms = read(ROOT/'lead14.csv')
    L = {p:lagrange(v) for p,v in atoms.items()}
    with open(ROOT/'sub10.csv') as file:
        sub = {}
        for row in DictReader(file):
            m = int(row['m'])
            assert L[0][m] == int(row['leading'])
            sub[m] = int(row['subleading'])

    def build(n):
        c = transform.small_cumulants(n)
        for m in range(9,15):
            d = (m-1)//2
            row = [0]*7
            row[d] = L[0][m]
            if d == 4:
                row[5] = sub[m]
            if d <= 5:
                row[d+1] += sum((p-1)*(L[p][m]-L[0][m]) for p in PRIMES if n%p==0)
            c.append(row)
        return c

    base = build(1)
    linear = {}
    for p in PRIMES:
        a = build(p)
        delta = [[x-y for x,y in zip(v,w)] for v,w in zip(a,base)]
        assert all(k%(p-1)==0 for v in delta for k in v)
        linear[p] = [[k//(p-1) for k in v] for v in delta]
    return base,linear,transform.normalized(build(prod(PRIMES)))


def compute(args):
    base,linear,combined = prepare()

    def value(x, extra=()):
        c = [row[:] for row in base]
        for p,a in x.items():
            for m,row in enumerate(linear[p]):
                for k,w in enumerate(row):
                    c[m][k] += a*w
        for m,b in enumerate(extra,9):
            c[m][6] += b
        return transform.normalized(c)

    generic = value({})
    assert generic[:6] == [1,2,Q(-19,6),Q(-1411,15),Q(-286201,360),Q(370481,210)]
    # All known connected inputs are affine. Only (2 x_5 t^5)^2/2
    # can enter at degree six as a product of arithmetic terms.
    terms = {(p,m,k):v for p in PRIMES for m,row in enumerate(linear[p])
             for k,v in enumerate(row[:4]) if v}
    assert terms == {(5,5,3):2*fact(5)}
    K = {}
    print('Known generic contribution', generic[6])
    for p in PRIMES:
        y = value({p:1})
        K[p] = y[6]-generic[6]-2*(p==5)
        z = value({p:p-1})
        shift = z[6]-generic[6]
        assert shift == (p-1)*K[p]+2*(p==5)*(p-1)**2
        assert z[5]-generic[5] == {5:Q(-76,3),7:12324,11:880,13:48}.get(p,0)
        print(f'g{p}-1 multiplier {K[p]}, cyclic shift {shift}')
    print('(g5-1)^2 multiplier 2')
    x = {p:p-1 for p in PRIMES}
    assert combined == value(x)
    for x in (x, {p:p**2-1 for p in PRIMES}, {p:-1 for p in PRIMES}):
        expected = generic[6]+sum(K[p]*v for p,v in x.items())+2*x[5]**2
        assert value(x)[6] == expected
    for m in range(9,13):
        extra = [int(i==m) for i in range(9,13)]
        assert value({},extra)[6] == generic[6]+Q(1,fact(m))
    if args:
        print('Including supplied inputs, before listed shifts',value({},args)[6])
    else:
        print('Add C9_u6/9! + C10_u6/10! + C11star_u6/11! + C12star_u6/12!')


if __name__=='__main__':
    if len(sys.argv) not in (1,5):
        raise SystemExit(__doc__)
    transform.ORDER = 6
    compute(tuple(map(int,sys.argv[1:])))
