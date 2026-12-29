"""Exact independent check of small-union Fourier arcs via partial queens counts.
Uses the partition-lattice inclusion-exclusion formula for ordered t-tuples
and exact elimination by units modulo all n coprime to 6.
"""
from itertools import product
from math import comb, factorial
from fractions import Fraction as Q
from collections import Counter


def partitions(m):
    if m == 0:
        yield ()
        return
    for p in partitions(m - 1):
        yield p + ((m - 1,),)
        for i in range(len(p)):
            yield p[:i] + (p[i] + (m - 1,),) + p[i + 1:]


def systems(m, a, b):
    for p in partitions(m):
        weight = 1
        rows = []
        for block in p:
            weight *= (-1) ** (len(block) - 1) * factorial(len(block) - 1)
            for v in block[1:]:
                row = [0] * (2*m)
                row[2*v:2*v+2] = a, b
                row[2*block[0]:2*block[0]+2] = -a, -b
                rows.append(row)
        yield (weight, rows)


def unit_over_admissible_integers(k):
    if not k:
        return False
    while k % 2 == 0:
        k //= 2
    while k % 3 == 0:
        k //= 3
    return abs(k) == 1


def rank(rows):
    """Return rank using only invertible operations modulo every admissible n."""
    basis = {}
    for row in rows:
        while True:
            col = next((k for k in basis if row[k]), None)
            if col is None:
                pivot = next((i for i,x in enumerate(row)
                              if unit_over_admissible_integers(x)), None)
                if pivot is None:
                    assert not any(row), "non-unit pivot"
                    break
                basis[pivot] = row
                break
            a,b = row[col], basis[col][col]
            row = [b*u-a*v for u,v in zip(row,basis[col])]
    return len(basis)


def partial_counts(m):
    coeff = Counter()
    factors = [systems(m,*ab) for ab in [(1,0),(0,1),(1,1),(1,-1)]]
    for term in product(*factors):
        weight, rows = 1, []
        for w, r in term:
            weight *= w
            rows.extend(r)
        coeff[rank(rows)] += weight
    return [coeff[j] for j in range(2*m+1)]


def multiply(a, b, size):
    result = [0]*size
    for i,x in enumerate(a):
        for j,y in enumerate(b[:size-i] if i<size else []):
            result[i+j] += x*y
    return result


def main(max_m=4):
    size = max_m+3
    normalized = []
    for m in range(max_m+1):
        coeff = partial_counts(m)
        print(f'm={m} partial nonattack probability coefficients in 1/n: {coeff}')
        poly = coeff
        for i in range(m):
            poly = multiply(poly, [comb(3+d,3)*i**d for d in range(size)], size)
        normalized.append(poly)
    for m in range(max_m+1):
        out = [0]*size
        for k in range(m+1):
            for j, c in enumerate(normalized[k][:size]):
                out[j] += (-1)**(m-k)*comb(m,k)*c
        for i in range(m):
            out = multiply(out,[1,-i],size)
        assert not any(out[:m])
        print(f'm={m} exact arc coefficients in 1/n: ' + ', '.join(str(Q(v,factorial(m))) for v in out[m:]))
        def bg(k):
            return Q(-3,2)**(k//2)/factorial(k//2) if k>=0 and k%2==0 else Q(0)
        assert Q(out[m],factorial(m)) == bg(m)
        assert Q(out[m+1],factorial(m)) == -Q(5,2)*bg(m-2)+8*bg(m-3)-Q(7,2)*bg(m-4)


if __name__ == '__main__':
    main()
