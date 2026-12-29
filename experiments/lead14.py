#!/usr/bin/env python3
"""Extract leading terms of odd and even sizes, with two exact series methods.

python3 experiments/lead14.py [input.csv]
The input is assembled by experiments/lead14.cpp as described in notes/lead14.md.
"""
from collections import defaultdict
from csv import DictReader
from fractions import Fraction as Q
from math import factorial as fact
from pathlib import Path
import re
import sys

ROOT = Path(__file__).parent
PRIMES = (5,7,11,13,17,19)


def read(path):
    data = defaultdict(dict)
    with open(path) as file:
        for row in DictReader(file):
            p, m, kind, w = row.values()
            p, m, w = int(p), int(m), int(w)
            assert (m,kind) not in data[p]
            data[p][m,kind] = w
    assert set(data)=={0,*PRIMES}
    by_field = {}
    for p, items in sorted(data.items()):
        limit = 12 if p else 14
        required = {(m,'even') for m in range(4,limit+1,2)}
        required |= {(m,k) for m in range(3,limit,2)
                     for k in ('triple','quartic','graft','double')}
        if p:
            required |= {(m,k) for m in range(3,limit,2)
                         for k in ('maximum_lift','lift0','lift1')}
        assert set(items)==required
        atom = {2:-3}
        for m in range(4,limit+1,2):
            atom[m] = items[m,'even']
            atom[m-1] = sum(items[m-1,k] for k in ('triple','quartic','graft'))
            assert items[m-1,'double']==0
            if p:
                assert items[m-1,'maximum_lift'] <= 1
                assert bool(items[m-1,'maximum_lift']) == bool(items[m-1,'lift1'])
                assert items[m-1,'lift0']>0
                if m==4:
                    assert items[m-1,'maximum_lift']==0
        by_field[p] = atom
    return by_field


def mul(a,b,d):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(d+1)]


def lagrange(atom):
    """Apply Lagrange inversion in y=z^2 to both parities."""
    h = max(atom)//2
    f = [Q(1)] + [-Q(atom[2*i],fact(2*i-1)) for i in range(1,h+1)]
    deriv = [Q(0)] + [Q(atom[2*i+1],fact(2*i)) for i in range(1,h)] + [Q(0)]
    out = {}
    a = [Q(1)] + [Q(0)]*h
    for exponent in range(1,8*h+2):
        a = mul(a,f,h)
        if exponent%8==1 and exponent>1:
            m = (exponent-1)//4
            out[m] = -fact(m-1)*a[m//2]/exponent
        elif exponent%8==4 and exponent>4:
            m = exponent//4
            out[m] = fact(m-1)*mul(a,deriv,m//2)[m//2]
    assert all(x.denominator==1 for x in out.values())
    return {m:x.numerator for m,x in out.items()}


def iterative(atom):
    """Independently form T(x)=1-sum b_s x^s T(x)^(4s)/(s-1)!."""
    top = max(atom)
    T = [Q(1)] + [Q(0)]*top
    values = {}
    for m in range(2,top+1):
        val = Q(0)
        for s in range(2+(m%2),m+1,2):
            d = m-s
            poly = [Q(1)] + [Q(0)]*d
            for _ in range(4*s):
                poly = mul(poly,T,d)
            val += Q(atom[s],fact(s-int(m%2==0)))*poly[d]
        if m%2==0:
            T[m] = -val
            val *= fact(m-1)
        else:
            val *= fact(m)
        assert val.denominator==1
        values[m] = val.numerator
    return values


def verify_earlier(values):
    reference = (ROOT/'lead12.out').read_text()
    for m,v in re.findall(r'm=(\d+) leading=(-?\d+)',reference):
        assert values[0][int(m)]==int(v)
    for p,x,y in re.findall(r'p=(\d+) L9=(-?\d+) L10=(-?\d+)',reference):
        assert (values[int(p)][9],values[int(p)][10])==(int(x),int(y))
    data = (ROOT/'lagrange.out').read_text()
    for m,p,x in re.findall(r'L_(\d+) in characteristic (\d+) = (-?\d+)',data):
        assert values[int(p)][int(m)]==int(x)
    for p in PRIMES:
        for m in range(2,11):
            if p>=11 or m<=4:
                assert values[p][m]==values[0][m]


def evaluate(path):
    atoms = read(path)
    values = {}
    for p,atom in sorted(atoms.items()):
        values[p] = lagrange(atom)
        assert values[p] == iterative(atom)
    verify_earlier(values)
    for m,v in sorted(values[0].items()):
        print(f"m={m} atom={atoms[0][m]} leading={v} normalized={Q(v,fact(m))}")
    total = sum(Q(values[0][m],fact(m)) for m in (13,14))
    print("Combined contribution at order six", total)
    for p in PRIMES:
        a,b = (values[p][m]-values[0][m] for m in (11,12))
        print(f"p={p} L11={values[p][11]} L12={values[p][12]}"
              f" differences={a},{b} normalized={Q(a,fact(11))},{Q(b,fact(12))}")
    return values


if __name__=='__main__':
    source = Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'lead14.csv'
    evaluate(source)
