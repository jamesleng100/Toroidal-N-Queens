#!/usr/bin/env python3
"""Small checks for x, y, x+y, x+A y in paper/slopes.tex."""
from itertools import combinations, product
from math import gcd, lcm, prod
from collections import Counter


def check(moduli, matrix, full=False):
    """The rows of the matrix are images of cyclic generators."""
    m = len(moduli)
    assert all((matrix[i][j] * moduli[i]) % moduli[j] == 0
               for i in range(m) for j in range(m))
    group = list(product(*(range(k) for k in moduli)))
    idx = {x: i for i, x in enumerate(group)}
    n = len(group)
    I = range(n)
    A = [idx[tuple(sum(matrix[i][j]*x[i] for i in range(m)) % moduli[j]
                   for j in range(m))] for x in group]
    if len(set(A)) < n or any(A[i] == i for i in range(1, n)):
        return None
    plus = [[idx[tuple((a+b) % k for a, b, k in zip(x, y, moduli, strict=True))]
             for x in group] for y in group]
    double = [plus[i][i] for i in I]
    sizes = (double.count(0), sum(plus[i][A[i]] == 0 for i in I),
             sum(double[i] == A[i] for i in I), sum(double[A[i]] == i for i in I))
    J = sum(sizes)
    # Directly count unordered three-cliques after fixing the first cell.
    cells = [(x, y, plus[x][y], plus[x][A[y]]) for x in I for y in I]
    assert all(len({(z[i], z[j]) for z in cells}) == n*n
               for i, j in combinations(range(4), 2))
    others = [z for z in cells if all(z)]
    mask = [[0]*n for _ in range(4)]
    for i, z in enumerate(others):
        for k, a in enumerate(z):
            mask[k][a] |= 1 << i
    q2 = (n-1)*(n-3)
    assert len(others) == q2
    later = []
    for i, (x, y, s, d) in enumerate(others):
        hit = mask[0][x] | mask[1][y] | mask[2][s] | mask[3][d]
        later.append(((1 << q2) - (1 << (i+1))) & ~hit)
    q3 = q2*(n*n-8*n+18)
    assert 2*sum(x.bit_count() for x in later) == q3
    triangles = 0
    for a in later:
        v = a
        while v:
            bit = v & -v
            v -= bit
            triangles += (a & later[bit.bit_length()-1]).bit_count()
    q4 = q3*(n*n-12*n+45)-24*((n-1)*(n-3)*(n-5)+3*n+1-J)
    assert 6*triangles == q4, (n, matrix, sizes, q4, 6*triangles)
    # Enumerate symmetric bicharacters by a common denominator.
    pairs = list(combinations(range(m), 2)) + [(i, i) for i in range(m)]
    periods = [gcd(moduli[i], moduli[j]) for i, j in pairs]
    N = lcm(*moduli)
    obstructions = Counter()
    grid = [range(0, N, N//p) for p in periods]
    for values in product(*grid):
        M = [[0]*m for _ in range(m)]
        for s, (i, j) in zip(values, pairs, strict=True):
            M[i][j] = M[j][i] = s
        if any(sum(matrix[i][k]*M[k][j] - matrix[j][k]*M[k][i]
                   for k in range(m)) % N for i, j in pairs):
            continue
        # q(e_i) = exp(-2 pi i M_ii (d_i-1)/(2N)) determines a refinement.
        residues = [sum(M[i][i]*u*(u-moduli[i]) for i, u in enumerate(x))
                    + sum(2*M[i][j]*x[i]*x[j] for i, j in combinations(range(m), 2))
                    for x in group]
        obstructions[sum(residues) % (2*N)] += 1
    blocked = sum(d % 3 == 0 for d in moduli) == 1
    assert set(obstructions) == ({0, 2*N//3, 4*N//3} if blocked else {0})
    boards = None
    if full:
        def visit(x, ymask, smask, dmask):
            if x == n:
                return 1
            subtotal = 0
            for y, s, d in by_x[x]:
                if (ymask & y) or (smask & s) or (dmask & d):
                    continue
                subtotal += visit(x+1, ymask | y, smask | s, dmask | d)
            return subtotal
        by_x = [[] for _ in I]
        for x, y, s, d in others:
            by_x[x].append((1 << y, 1 << s, 1 << d))
        boards = n*visit(1, 1, 1, 1)
        if blocked:
            assert boards == 0
    return sizes, sum(obstructions.values()), q4, boards


def main():
    cases = 0
    for n in range(3, 22, 2):
        summary = Counter()
        for a in range(n):
            result = check([n], [[a]], full=n <= 13)
            if result is None:
                continue
            sizes, number, q4, boards = result
            assert number == n
            summary[sum(sizes), q4, boards] += 1
            cases += 1
        assert sum(summary.values()) == sum(gcd(a*(1-a), n) == 1 for a in range(n))
        print("cyclic", n, "counts by (J,Q4,T)", dict(summary))
    for moduli in ([2, 2], [3, 3], [2, 2, 2], [4, 4]):
        m = len(moduli)
        summary = Counter()
        for entries in product(range(moduli[0]), repeat=m*m):
            matrix = [entries[m*j:m*j+m] for j in range(m)]
            result = check(moduli, matrix, full=prod(moduli) <= 9)
            if result is None:
                continue
            sizes, number, q4, boards = result
            summary[sum(sizes), number, q4, boards] += 1
            cases += 1
        print("group", moduli, "counts by (J,|B|,Q4,T)", dict(summary))
    for moduli, matrix in [
        ([2, 2, 3], [[0, 1, 0], [1, 1, 0], [0, 0, 2]]),
        ([3, 9], [[2, 0], [0, 8]]),
        ([3, 9], [[2, 3], [1, 8]]),
        ([3, 9], [[2, 0], [0, 2]]),
        ([5, 5], [[2, 1], [0, 2]]),
        ([5, 5], [[2, 0], [0, 4]]),
    ]:
        result = check(moduli, matrix, full=prod(moduli) <= 12)
        assert result
        print("group", moduli, "map", matrix, "(sizes, |B|, Q4, T)", result)
        cases += 1
    print("Verified", cases, "group and direction choices.")


if __name__ == "__main__":
    main()
