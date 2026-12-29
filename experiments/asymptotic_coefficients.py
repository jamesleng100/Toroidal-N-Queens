#!/usr/bin/env python3
"""Compute the expansion by connected systems from partial probabilities.

Usage: python experiments/asymptotic_coefficients.py path/to/partial.csv 2
Requires SymPy. All arithmetic is exact. g5 etc. stand for gcd(n,5), etc.
"""
from math import factorial, comb
from csv import DictReader
import sys
from pathlib import Path
from sympy import Symbol, Rational, expand, factor, diff, Integer, prod

t = Symbol("t")


def multiply(a, b, deg):
    c = [Integer(0)]*(deg+1)
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            if i+j > deg:
                break
            if y:
                c[i+j] += x*y
    return [expand(x) for x in c]


def falling(m, power, deg):
    """Coefficients of prod_{i=0}^{m-1}(1-i*z)^power."""
    a = [Integer(1)] + [Integer(0)]*deg
    for i in range(1, m):
        if power >= 0:
            b = [comb(power,j)*(-i)**j for j in range(min(power,deg)+1)]
        else:
            b = [comb(-power+j-1,j)*i**j for j in range(deg+1)]
        a = multiply(a,b,deg)
    return a


def read_H(path, kmax, depth):
    H = [[Integer(0)]*(depth+1) for _ in range(kmax+1)]
    read = set()
    with open(path, newline="") as file:
        for row in DictReader(file):
            k, r, c = (int(row[key]) for key in ("k", "rank", "coefficient"))
            if k > kmax or r > depth:
                continue
            fs = row["gcd_factors"].split("*")
            if fs == ["1"]:
                assert (k,r) not in read
                read.add((k,r))
            H[k][r] += Integer(c)*prod(Symbol("g"+x) for x in fs if x != "1")
    for k in range(kmax+1):
        for r in range(min(max(0,2*k-2),depth)+1):
            if (k,r) not in read:
                raise ValueError(f"Missing row k={k}, rank={r}")
        assert H[k][0] == 1
    return H


def connected(H, q):
    max_m = len(H)-1
    deg = max_m+q
    assert all(len(row) > deg for row in H)
    scaled = [multiply(H[j], falling(j,-4,deg), deg) for j in range(max_m+1)]
    W, C = [], []
    for m in range(max_m+1):
        diff_m = [sum((-1)**(m-j)*comb(m,j)*scaled[j][i] for j in range(m+1))
                  for i in range(deg+1)]
        assert all(expand(x) == 0 for x in diff_m[:m]), (m,diff_m)
        W.append(multiply(diff_m[m:],falling(m,4,q),q))
        c = list(W[m])
        for j in range(1,m):
            part = multiply(C[j], W[m-j], q)
            for l, x in enumerate(part):
                c[l] -= comb(m-1,j-1)*x
        c = [expand(x) for x in c]
        if m == 1:
            assert not any(c)
        if m >= 2:
            assert all(not c[i] for i in range((m-1)//2)), (m,c)
            print(f"C_{m}:", ", ".join(map(str,c)))
        C.append(c)
    return C


def apply_V(j, f):
    """V_j(t*d/dt) applied to exp(-3t^2/2) f, divided by that Gaussian.

    Newton expansion in the falling factorial basis. (D)_k=t^k d^k/dt^k.
    """
    vals = [falling(m,-3,j)[j] for m in range(2*j+1)]
    result = Integer(0)
    for k in range(2*j+1):
        result += vals[0]*t**k*f/factorial(k)
        vals = [v-u for u,v in zip(vals,vals[1:])]
        f = expand(diff(f,t)-3*t*f)
    return expand(result)


def coefficients(C, q):
    A = [sum(c[i]*t**k/factorial(k) for k,c in enumerate(C) if k>=2) for i in range(q+1)]
    assert A[0] == -Rational(3,2)*t**2
    B = [Integer(1)]
    for j in range(1,q+1):
        # Exponentiate the series after removing the constant coefficient.
        B.append(expand(sum(i*A[i]*B[j-i] for i in range(1,j+1))/j))
    out = []
    for d in range(q+1):
        p = expand(sum(apply_V(j,B[d-j]) for j in range(d+1)))
        assert p.as_poly(t).degree() <= 4*d
        out.append(p)
        print(f"P_{d}(t) = {p}")
        print(f"P_{d}(1) = {factor(p.subs(t,1))}")
    return out


def main(path, q):
    if q < 0:
        raise ValueError("order must be nonnegative")
    H = read_H(path,2*q+2,3*q+2)
    out = coefficients(connected(H,q),q)
    if q >= 1:
        assert 2*out[1] == -5*t**2 + 16*t**3 - 7*t**4
    return out


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]))

