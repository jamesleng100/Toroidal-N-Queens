#!/usr/bin/env python3
"""Cross-check independent tables and compute cyclic corrections.

python3 experiments/check_coefficients.py
python3 experiments/check_coefficients.py --fifth  # extra prime-field tables

The second invocation adds the fifth degree using four additional
connected inputs and elementary field runs. See notes/arithmetic.md.
"""
import contextlib
import csv
import io
from pathlib import Path
import re
import sys
from sympy import Integer, Symbol, Rational, expand
from asymptotic_coefficients import read_H, connected, coefficients, t
import fast

ROOT = Path(__file__).parent
PRIMES = (5,7,11,13)


def validate_partial(q):
    H = read_H(ROOT/"partial.csv",8,8+q)
    generic = {s:1 for row in H for f in row for s in f.free_symbols}
    with open(ROOT/"generic.csv", newline="") as table:
        count = 0
        for row in csv.DictReader(table):
            m,j,c = map(int,row.values())
            assert H[m][j].subs(generic)==c
            count += 1
    assert count==61
    print(f"All {count} generic coefficients agree with the independent line recurrence.")
    assert H[7][12].subs(generic)==21746211840
    assert H[8][12].subs(generic)==16330624564572
    C = connected(H,q)
    print("Comparison with the stress and orbit method")
    data = fast.connected(fast.read_active(ROOT/"fast.csv"),4)
    with contextlib.redirect_stdout(io.StringIO()):
        F = fast.check_and_combine(ROOT/"generic.csv",data)
        fast.arithmetic(F,ROOT)
    assert len(F)==11
    for m in range(2,9):
        assert all(expand(c-f)==0 for c,f in zip(C[m][:5], F[m],strict=True)),(m,C[m],F[m])
    print("C2 through C8 agree through ordinary degree four including torsion.")
    for m in (9,10):
        C.append(list(map(Integer,F[m])) + [Integer(0)]*(q-4))
    return C


def elementary_leading():
    pat = re.compile(r"L_(\d+) in characteristic (\d+) = (-?\d+)")
    return {(int(m),int(p)):int(c)
            for m,p,c in pat.findall((ROOT/"lagrange.out").read_text())}


def validate_even(C, even):
    for p in (0,5,7):
        for m in range(2,9,2):
            d = m//2-1
            c = C[m][d]
            assert c.is_Integer
            value = int(c) + (int(C[m][d+1].coeff(Symbol(f"g{p}"))) if p else 0)
            assert value == even[m,p],(m,p,value,even[m,p])
    assert C[10][4]==even[10,0]
    print("Even leading terms agree with the independent cubic graph computation.")


def extend_arithmetic(C, even):
    for p in (*PRIMES,524287):
        path = ROOT/f"rank9-char{p}.csv"
        data = fast.connected(fast.read_active(path),4)
        assert len(data)==10
        for s in range(2,10):
            # Each run retains only diagrams needed for the lowest degree.
            j = (s-1)//2
            v = data[s][j]
            assert C[s][j].is_Integer
            excess = v-int(C[s][j])
            if p == 524287:
                assert not excess
            elif s<=8:
                assert excess==C[s][j+1].coeff(Symbol(f"g{p}")),(s,p,j,excess)
        if p == 524287:
            print("Leading degrees 2..9 agree with the generic stress table.")
            continue
        c10 = even[10,p] - even[10,0]
        C[9][5] += excess*(Symbol(f"g{p}")-1)
        C[10][5] += c10*(Symbol(f"g{p}")-1)
        print(f"Degree-five shifts at p={p}, C9 and C10",excess,c10)


def extend_generic(C,even):
    with (ROOT/"sub10.csv").open(newline="") as source:
        for m,row in enumerate(csv.DictReader(source),2):
            assert m == int(row['m'])
            j = (m-1)//2
            assert int(row['leading']) == C[m][j]
            c = Integer(row['subleading'])
            assert c == int(row['upper_rank_sum'])-int(row['hyperplane_sum'])
            if m<=8:
                f = C[m][j+1]
                assert c == f.subs({v:1 for v in f.free_symbols})
            else:
                C[m][5] = c
    assert m==10
    pat = re.compile(r"m=(\d+) leading=(-?\d+)")
    data = {int(m):Integer(c) for m,c in pat.findall((ROOT/"lead12.out").read_text())}
    for m in range(2,11):
        assert data[m] == C[m][(m-1)//2]
    for m in (11,12):
        C.append([Integer(0)]*5+[data[m]])
    assert C[12][5]==even[12,0]
    for m in range(9,13):
        print(f"Generic degree five at C_{m}",C[m][5])


def main(q):
    assert q in (4,5)
    C = validate_partial(q)
    even = elementary_leading()
    validate_even(C,even)
    if q==5:
        extend_generic(C,even)
        extend_arithmetic(C,even)
    with contextlib.redirect_stdout(io.StringIO()):
        polys = coefficients(C,q)
    for j,p in enumerate(polys):
        print(f"P_{j}(t) =",p)
        print(f"P_{j}(1) =",expand(p.subs(t,1)))
    g5, g7 = Symbol("g5"), Symbol("g7")
    assert polys[1].subs(t,1) == 2
    assert polys[2].subs(t,1) == -Rational(19,6)
    assert polys[3].subs(t,1) == -Rational(1441,15)+2*g5
    assert polys[4].subs(t,1) == (-347881+51840*g5+9840*g7)/360
    if q==5:
        p = polys[5]
        ar = expand(p-p.subs({x:1 for x in p.free_symbols if x!=t}))
        value = expand(ar.subs(t,1))
        print("P_5(t) minus the generic P_5(t) =",ar)
        print("a_5 minus the generic a_5 =",value)
        shifts=[]
        for prime in PRIMES:
            g = Symbol(f"g{prime}")
            a = ar.coeff(g)
            shifts.append(a*(g-1))
            print(f"Additional a_5 on multiples of {prime} =", (prime-1)*a.subs(t,1))
        assert not expand(ar-sum(shifts))
        assert p.subs(t,1)-value == Rational(370481,210)
        assert not expand(value - sum(c*(Symbol(f"g{d}")-1) for d,c in
                                     [(5,-Rational(19,3)), (7,2054), (11,88), (13,4)]))


if __name__=="__main__":
    main(5 if "--fifth" in sys.argv else 4)
