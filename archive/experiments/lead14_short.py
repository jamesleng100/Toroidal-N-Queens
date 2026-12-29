#!/usr/bin/env python3
"""Closed formula for all the non-circuit odd atoms through thirteen rows.

This path uses the even inputs and a small independent enumeration of
three equal-color contacts. It bypasses the entire attachment search,
including closure, orbit canonicalization and refinement enumeration.
"""
from collections import Counter
from csv import DictReader
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import factorial as fact, gcd
from pathlib import Path

import sys

from lead14 import lagrange, mul, PRIMES, verify_earlier

ROOT = Path(__file__).parent
FIELDS = (0,*PRIMES)
D = ((1,0),(0,1),(1,1),(1,-1))


def det(x,y):
    return x[0]*y[1]-x[1]*y[0]


def relation(a,b,c):
    return det(D[b],D[c]),det(D[c],D[a]),det(D[a],D[b])


def works(err,p):
    return (err%p if p else err)==0


def skeletons():
    """Three quartic rows, four groups of distinct contact colors."""
    ids = tuple(range(4))
    counts = Counter()
    discrepancies = Counter()
    for y,z in product(permutations(ids),repeat=2):
        cols = list(zip(ids,y,z))
        if any(len(set(c))<3 for c in cols):
            continue
        matrix = []
        for c in cols:
            matrix.append([(v*D[i][0],v*D[i][1]) for i,v in zip(c,relation(*c))])
        # Two columns are independent on the first row alone.
        a,b = matrix[:2]
        err = 0
        for c in matrix[2:]:
            l,r,t = det(c[0],b[0]),det(a[0],c[0]),det(a[0],b[0])
            for i in (1,2):
                for j in (0,1):
                    err = gcd(err,l*a[i][j]+r*b[i][j]-t*c[i][j])
        discrepancies[err] += 1
        for p in FIELDS:
            if works(err,p):
                counts[p] += 24
    assert discrepancies == {0:6,2:4,3:12,4:2}
    assert all(counts[p]==144 for p in FIELDS)


@lru_cache(None)
def pairs(rows):
    if not rows:
        return ((),)
    return tuple(((rows[0],rows[i]),)+tail
                 for i in range(1,len(rows))
                 for tail in pairs(rows[1:i]+rows[i+1:]))


def equal_pins(t):
    """Color 0 at rows 0,1,2 as ordered pins. Match remaining incidences."""
    fields = (0,) if t>5 else FIELDS
    out = {p:Counter() for p in fields}
    for omit in product(*([range(1,4)]*3+[range(4)]*(t-3))):
        rows = [tuple(i for i in range(t) if omit[i]!=c and (c or i>=3))
                for c in range(4)]
        if any(len(s)%2 for s in rows):
            continue
        alpha = []
        for o in omit:
            colors = tuple(j for j in range(4) if j!=o)
            alpha.append(dict(zip(colors,relation(*colors))))
        for part in product(*(pairs(s) for s in rows)):
            if len(set().union(*part)) != (3*t-3)//2:
                continue
            graph = [[] for _ in range(t)]
            for c,edges in enumerate(part):
                for i,j in edges:
                    graph[i].append((j,c))
                    graph[j].append((i,c))
            queue = [0]
            scalar = [1<<t]+[0]*(t-1)
            err = 0
            for i in queue:
                for j,c in graph[i]:
                    value = -scalar[i]*alpha[i][c]
                    if not scalar[j]:
                        assert value%alpha[j][c]==0
                        scalar[j] = value//alpha[j][c]
                        queue.append(j)
                    else:
                        err = gcd(err,value-scalar[j]*alpha[j][c])
            if len(queue)!=t:
                continue
            active = [p for p in fields if works(err,p)]
            if not active:
                continue
            # Each cut has a side avoiding the artificial vertex.
            # Its cardinality is 3 times the row count minus twice
            # the number of internal edges.
            edges = [(1<<i)|(1<<j) for block in part for i,j in block]
            if any(3*mask.bit_count()-2*sum(mask&e==e for e in edges)<3
                   for mask in range(1,1<<t)):
                continue
            a,b,c = [scalar[i]*alpha[i][0] for i in range(3)]
            for p in active:
                assert works(a+b+c,p)
                key = (b*pow(a,-1,p))%p if p else Q(b,a)
                out[p][key] += t*(t-1)*(t-2)
    return out


def cube(v,d):
    return mul(mul(v,v,d),v,d)


def main(source):
    skeletons()
    tables = {m:equal_pins(m) for m in (3,5,7)}
    direct = {}
    expected = {}
    with open(source) as f:
        for row in DictReader(f):
            p,m,kind = int(row['p']),int(row['m']),row['kind']
            if kind=='graft':
                expected[p,m] = int(row['weight'])
            elif kind in ('triple','quartic','even'):
                assert (p,m,kind) not in direct
                direct[p,m,kind] = int(row['weight'])
    values = {}
    for p in FIELDS:
        top = 11 if p else 13
        a = {2:-3}
        for m in range(4,top+2,2):
            a[m] = direct[p,m,'even']
        # Signed EGF for a group with three specified distinct pin colors.
        r = [Q(0)]*(top+1)
        r[1] = Q(1)
        for t in range(3,top,2):
            r[t] = -Q(a[t+1],4*fact(t))
        r3 = cube(r,top)
        r4 = mul(r3,r,top)
        ss = {}
        for t in range(3,top-5,2):
            for key,c in tables[t][p].items():
                if key not in ss:
                    ss[key] = [Q(0)]*(top+1)
                ss[key][t] = Q(c*(-1)**((t-1)//2),fact(t))
        print('p',p,'skeletons',144,'signed coefficients by current ratio',
              {str(k):list(map(str,v[3:top-5:2])) for k,v in sorted(ss.items())})
        s3 = [cube(v,top) for v in ss.values()]
        for m in range(3,top+1,2):
            val = Q(16,3)*(r3[m]-(m==3))+8*r[m-2]+r4[m-3]
            val += Q(8,9)*sum(v[m] for v in s3)
            w = val*fact(m)
            assert w.denominator==1
            if expected:
                assert w == expected[p,m],(p,m,w,expected[p,m])
            a[m] = w.numerator + direct[p,m,'triple'] + direct[p,m,'quartic']
            print(f'p={p} m={m} weighted attachments={w}')
        values[p] = lagrange(a)
        print(f'p={p} L{top}={values[p][top]} L{top+1}={values[p][top+1]}')
    verify_earlier(values)


if __name__=='__main__':
    if len(sys.argv)>2:
        raise SystemExit('usage: python3 lead14_short.py [direct.csv]')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'lead14.csv')
