"""Weighted small moments for strong complete mappings. Run with Python 3.10+.

Exact arithmetic. u=1/n, v=1/h, d=|G[2]|, f=|(2G)[2]|, t=|G[3]|.
See notes/referee_largeh.md.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from math import comb, factorial, gcd, prod


def partitions(m):
    if m == 0:
        yield ()
        return
    for blocks in partitions(m - 1):
        yield blocks + ((m-1,),)
        for i in range(len(blocks)):
            yield blocks[:i] + (blocks[i] + (m-1,),) + blocks[i+1:]


def orbits(parts, m):
    """Ordered four partitions modulo row permutations and the two swaps."""
    weight = [prod((-1)**(len(b)-1)*factorial(len(b)-1) for b in p)
              for p in parts]
    index = {tuple(sorted(p)): j for j, p in enumerate(parts)}
    actions = [[index[tuple(sorted(tuple(sorted(perm[x] for x in b))
                                  for b in p))] for p in parts]
               for perm in permutations(range(m))]
    pairs = list(combinations_with_replacement(range(len(parts)), 2))
    seen = set()
    for i, j in pairs:
        for k, l in pairs:
            if (i, j, k, l) in seen:
                continue
            orbit = {tuple(sorted((a[i], a[j])) + sorted((a[k], a[l])))
                     for a in actions}
            seen.update(orbit)
            size = len(orbit) * (1+(i != j)) * (1+(k != l))
            yield (i, j, k, l), size, size*prod(weight[r] for r in (i, j, k, l))
    assert len(seen) == len(pairs)**2


def rows(part, m, dx, dy):
    """Fix the last point at zero by translation."""
    for block in part:
        for k in block[1:]:
            row = [0] * (2*m)
            row[2*block[0]:2*block[0]+2] = dx, dy
            row[2*k:2*k+2] = -dx, -dy
            yield row[:-2]


def diagonal(matrix):
    """Unimodular diagonalization. The diagonal need not be divisibility sorted."""
    while matrix and matrix[0]:
        try:
            i, j = next((i, j) for i, row in enumerate(matrix)
                        for j, x in enumerate(row) if x)
        except StopIteration:
            break
        matrix[0], matrix[i] = matrix[i], matrix[0]
        for row in matrix:
            row[0], row[j] = row[j], row[0]
        while True:
            for i, row in enumerate(matrix[1:], 1):
                if row[0]:
                    q = row[0] // matrix[0][0]
                    row[:] = [a-q*b for a, b in zip(row, matrix[0])]
                    if row[0]:
                        matrix[i], matrix[0] = matrix[0], matrix[i]
                        break
            else:
                j = next((j for j, x in enumerate(matrix[0])
                          if x % matrix[0][0]), None)
                if j is None:
                    # Column zero is cleared. Clear row zero by column operations
                    # and discard it together with column zero.
                    yield abs(matrix[0][0])
                    matrix = [row[1:] for row in matrix[1:]]
                    break
                q = matrix[0][j] // matrix[0][0]
                for row in matrix:
                    row[0], row[j] = row[j]-q*row[0], row[0]


def table(m):
    parts = list(partitions(m))
    forms = {(dx, dy): [list(rows(p, m, dx, dy)) for p in parts]
             for dx, dy in [(1, 0), (0, 1), (1, 1), (1, -1)]}
    data = Counter()
    order = 0
    for key, size, weight in orbits(parts, m):
        order += size
        attacks = [row for form, i in zip(forms.values(), key) for row in form[i]]
        for cp, comparisons in zip(parts, forms[1, 1]):
            ell = len(comparisons)
            matrix = [row+[0]*ell for row in attacks]
            matrix.extend(row+[2*(i == j) for j in range(ell)]
                          for i, row in enumerate(comparisons))
            diag = list(diagonal(matrix))
            assert set(diag) <= {1, 2, 3, 4, 6, 12}, (diag, key, cp)
            e, f, t = [sum(x % k == 0 for x in diag) for k in (2, 4, 3)]
            shape = ''.join(sorted(str(len(b)) for b in cp if len(b) > 1))
            data[shape, len(diag)-ell, e-ell, f, t] += weight
    assert order == len(parts)**4
    return {k: w for k, w in sorted(data.items()) if w}


def poly(*factors):
    """Coefficients of product (1-i*x)."""
    a = [1]
    for i in factors:
        a = [x-i*y for x, y in zip(a+[0], [0]+a)]
    return a


# Common denominator (1-v)^2 (1-2v)(1-3v), v = d u.
DEN = poly(1, 1, 2, 3)
NUM = {'': DEN, '2': [0]+poly(1, 2, 3),
       '22': [0, 0]+poly(2, 3),
       '3': [0, 0]+[4*x for x in poly(1, 3)],
       '4': [0, 0, 0, 30, -36]}


def connected(tables, m):
    """Numerator in variables u,v,f,t after clearing DEN."""
    result = Counter()
    for j in range(m+1):
        completion = poly(*(list(range(j, m))*3))
        for (shape, r, a, f, t), w in tables[j].items():
            weight = (-1)**(m-j)*comb(m, j)*w
            for i, x in enumerate(completion):
                for k, y in enumerate(NUM[shape]):
                    # u^(r+i-m) d^a v^k = u^(r+i-m-a) v^(k+a).
                    result[r+i-m-a, k+a, f, t] += weight*x*y
    if m == 4:
        # C_4 = W_4 - 3 W_2^2 and W_2 = -3+u.
        for i, x in enumerate((27, -18, 3)):
            for j, y in enumerate(DEN):
                result[i, j, 0, 0] -= x*y
    result = {k:w for k,w in sorted(result.items()) if w}
    assert all(min(k) >= 0 for k in result)
    return result


def direct(factors, tables):
    """Independent count of weighted nonattacking sets through size four."""
    group = list(product(*(range(j) for j in factors)))
    ids = {x: i for i, x in enumerate(group)}

    def add(x, y, sign=1):
        return ids[tuple((a+sign*b) % j for a, b, j in zip(x, y, factors))]

    n = len(group)
    d = prod(gcd(2, k) for k in factors)
    h = n//d
    t = prod(gcd(3, k) for k in factors)
    f = prod(gcd(4, k) for k in factors)//d
    assert h >= 4
    coset = [tuple(a % gcd(2, j) for a, j in zip(x, factors)) for x in group]
    points = []
    for i, x in enumerate(group):
        for j, y in enumerate(group):
            row = (i, j, add(x, y), add(x, y, -1))
            if all(row):  # compatible with the origin
                points.append(row)
    if not points:
        assert n == 4
    labels = [[0]*n for _ in range(4)]
    colors = [coset[p] for _, _, p, _ in points]
    masks = {c:0 for c in set(coset)}
    for i, row in enumerate(points):
        masks[colors[i]] |= 1 << i
        for j, x in enumerate(row):
            labels[j][x] |= 1 << i
    later = []
    for i, row in enumerate(points):
        suffix = (1 << len(points)) - (2 << i)
        for j, x in enumerate(row):
            suffix &= ~labels[j][x]
        later.append(suffix)
    counts = [Counter() for _ in range(5)]
    for i, c in enumerate(colors):
        counts[2][tuple(sorted(Counter((coset[0], c)).values()))] += 1
        js = later[i]
        while js:
            j = (js & -js).bit_length()-1
            js &= js-1
            before = (coset[0], c, colors[j])
            counts[3][tuple(sorted(Counter(before).values()))] += 1
            ks = later[i] & later[j]
            for q, mask in masks.items():
                num = (ks & mask).bit_count()
                if num:
                    counts[4][tuple(sorted(Counter(before+(q,)).values()))] += num
    v = Fraction(1, h)

    def at(poly):
        return sum(c*v**i for i, c in enumerate(poly))

    us = [Fraction(h**i, prod(range(h+1-i, h+1))) for i in range(5)]
    for m in (2, 3, 4):
        brute = sum(count*prod(us[k] for k in shape)
                    for shape, count in counts[m].items())
        brute *= Fraction(factorial(m-1), n**(2*m-2))
        pred = sum(w*Fraction(d)**a*f**b*t**c*at(NUM[shape])/n**r
                   for (shape, r, a, b, c), w in tables[m].items()) / at(DEN)
        assert brute == pred, (factors, m, brute, pred)
    print('direct check', factors, 'OK')


def show(tables, m):
    result = connected(tables, m)
    # Each row lists the coefficients in v for u^i f^k t^l.
    print('Numerator of C', m)
    print('  i k l | 1 v v^2 v^3 v^4')
    for i, k, l in sorted({(i,k,l) for i,j,k,l in result}):
        print(' ', i, k, l, '|', *(result.get((i,j,k,l), 0) for j in range(5)))
    assert all(j <= 4 for _,j,_,_ in result)
    if m == 2:
        assert result == {(i,j,0,0):x*y for i,x in enumerate((-3,1))
                           for j,y in enumerate(DEN)}
    if m == 3:
        assert result[1,0,0,0] == 48 and result[1,1,1,0] == 12
    if m == 4:
        assert result[0,1,0,0] == 12 and result[1,0,0,0] == -312
        assert result[2,0,0,1] == 48 and result[1,1,1,0] == -12


if __name__ == '__main__':
    tables = [table(j) for j in range(5)]
    for m in (2, 3, 4):
        show(tables, m)
    for group in [(5,), (8,), (3,3), (4,3), (8,2), (4,4), (5,2,2)]:
        direct(group, tables)
