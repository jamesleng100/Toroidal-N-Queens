#!/usr/bin/env python3
"""Leading even connected terms via the cancellation in proofs/even.md.

python3 experiments/lagrange.py experiments/cubic.csv
This also tests the bridge formula by direct enumeration and the full
answer against the independent sums over trees stored in even.out.
"""
from collections import Counter
from csv import DictReader
from fractions import Fraction
from math import factorial
from pathlib import Path
import re
import sys

from even import block


def test_blocks():
    for k in range(5):
        for s in range(9-2*k):
            if not k+s:
                continue
            value, remainder = divmod(2**k*factorial(2*k+s-1),factorial(k+1))
            assert not remainder
            assert dict(block(k,s)) == {
                mask: value if (s+mask.bit_count())%2 else -value
                for mask in range(2**k)
            }


def formula(D, m):
    # Use y=w^2. The series F(y) is 1-w B'(w).
    h = m//2
    F = [1,3]+[Fraction((-1)**(j+1)*D[2*j], factorial(2*j-1))
                   for j in range(2,h+1)]
    cur = [1]+[0]*h
    for _ in range(4*m+1):
        cur = [sum(cur[i]*F[z-i] for i in range(z+1)) for z in range(h+1)]
    L = -Fraction(factorial(m-1),4*m+1)*cur[-1]
    assert L.denominator == 1
    return L.numerator


def run(path):
    test_blocks()
    D = {}
    with open(path,newline='') as file:
        for row in DictReader(file):
            m = int(row["m"])
            p = int(row["characteristic"])
            D.setdefault(p,Counter())[m] += int(row["labelled"])
    maximum = max(D[0])
    table = {}
    for m in range(2,maximum+1,2):
        for p,counts in sorted(D.items()):
            assert m == 2 or counts[m] > 0
            v = formula(counts,m)
            table[m,p] = v
            print(f"L_{m} in characteristic {p} = {v}")
    existing = Path(__file__).with_name("even.out").read_text()
    checked = 0
    for m,p,result in re.findall(r"L_(\d+) in characteristic (\d+) = (-?\d+)",existing):
        if int(m)<=maximum:
            assert table[int(m),int(p)] == int(result)
            checked += 1
    assert checked >= 6*(min(maximum,10)//2)
    print(f"All {checked} common entries agree with explicit tree enumeration.")


if __name__ == "__main__":
    run(sys.argv[1])

