#!/usr/bin/env python3
"""Optional SymPy cross-check of the order-six assembly, including t."""
from contextlib import redirect_stdout
from csv import DictReader
from io import StringIO
from math import factorial as fact
from pathlib import Path

from sympy import expand, Integer, Rational as Q, Symbol
from asymptotic_coefficients import coefficients, connected, read_H, t
from lead14 import lagrange, read, PRIMES

ROOT = Path(__file__).parent


def main():
    g = {p:Symbol(f'g{p}') for p in PRIMES}
    x = {p:v-1 for p,v in g.items()}
    e = {m:Symbol(f'E{m}'+('_generic' if m>10 else '')) for m in range(9,13)}
    L = {p:lagrange(a) for p,a in read(ROOT/'lead14.csv').items()}
    with open(ROOT/'sub10.csv') as file:
        sub = {int(row['m']):int(row['subleading']) for row in DictReader(file)}
    with redirect_stdout(StringIO()):
        c = connected(read_H(ROOT/'partial.csv',8,14),6)
        for m in range(9,15):
            d = (m-1)//2
            row = [Integer(0)]*7
            row[d] = Integer(L[0][m])
            if d==4:
                row[5] = Integer(sub[m])
            if d<6:
                row[d+1] += sum(x[p]*(L[p][m]-L[0][m]) for p in PRIMES)
                row[6] += e[m]
            c.append(row)
        polys = coefficients(c,6)
    expected = Q(8117749617347,32400) + sum(e[m]/fact(m) for m in e) + 2*x[5]**2
    multipliers = (Q(44018,15),Q(23515,9),26792,9900,582,32)
    expected += sum(x[p]*a for p,a in zip(PRIMES,multipliers))
    assert expand(polys[6].subs(t,1)-expected)==0
    assert polys[6].coeff(g[5],2)==2*t**10
    for m,v in e.items():
        assert polys[6].coeff(v)==t**m/fact(m)
    print('P_6(t) =',polys[6])
    print('P_6(1) =',expected)


if __name__=='__main__':
    main()
