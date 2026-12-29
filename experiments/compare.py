#!/usr/bin/env python3
"""Small exact counts and signed relative discrepancies of the approximation.

python3 experiments/compare.py
The last two orders use https://oeis.org/A007705 as accessed 2026-12-29.
All earlier counts are local exact searches. The approximations use
coefficients fixed by connected equalities, with no fitting.
"""
from csv import DictReader
from decimal import Decimal, getcontext
from fractions import Fraction as F
from math import factorial
from pathlib import Path

from queens_resume import branches

ROOT = Path(__file__).parent
EXTERNAL = {29:605917055356,31:13404947681712}
getcontext().prec = 45


def exact():
    local = {}
    with open(ROOT/"counts.csv",newline="") as source:
        for row in DictReader(source):
            n,count,nodes = map(int,row.values())
            assert n not in local and n not in EXTERNAL
            local[n] = count
            if n==25:
                work = branches(n)
                visited = completions = 0
                with open(ROOT/"branches25.csv",newline="") as branches25:
                    for line in DictReader(branches25):
                        a,b,c,size,value,calls = map(int,line.values())
                        assert a==n and 0<=value<=calls and work.pop((a,b,c))==size
                        visited += calls
                        completions += size*value
                assert not work and nodes==visited and n*completions==count
    assert local[25] == 1957725000
    return local | EXTERNAL


def factor(n):
    return (1, 2, F(-19,6), F(-1411,15)+8*(n%5==0),
            F(-286201,360)+576*(n%5==0)+164*(n%7==0),
            F(370481,210)-F(76,3)*(n%5==0)+12324*(n%7==0)
            +880*(n%11==0)+48*(n%13==0),
            F(10759085147,32400)-F(12583228,15)*(n%5==0)+F(1207502,3)*(n%7==0)
            +272080*(n%11==0)+109968*(n%13==0)+9312*(n%17==0)+576*(n%19==0))


def main():
    print("n,source,T,T_over_main,err0,err1,err2,err3,err4,err5,err6")
    for n,count in sorted(exact().items()):
        if n == 1:
            continue
        assert count%n==0 and count%2==0
        mainterm = Decimal(n**3*factorial(n)**3)/n**(2*n)*Decimal("-1.5").exp()
        correction = F(0)
        errors = []
        for j,a in enumerate(factor(n)):
            correction += F(a,n**j)
            approx = mainterm*correction.numerator/correction.denominator
            errors.append(f"{approx/count-1:.8f}")
        print(n,"A007705" if n in EXTERNAL else "local",count,
              f"{count/mainterm:.8f}",*errors,sep=",")


if __name__ == "__main__":
    main()

