"""Check the surviving support patterns in the order-four rank test.

The analytical reductions in notes/referee_largeh.md are used first. This
small exhaustive calculation after the reductions is an independent check,
with binary row reduction and order-four lifting in place of Smith factors.
Run with python3 -B experiments/hgrow_rank.py.
"""
from collections import Counter
from itertools import combinations, permutations, product


def supports(m):
    """Yield equality blocks encoded as (column, tuple of positions)."""
    if m == 5:
        for a in combinations(range(5), 2):
            b = tuple(sorted(set(range(5))-set(a)))
            for i, j in product('xy', repeat=2):
                yield [(i, a), (j, b),
                       ('P', (0, 1)), ('Q', (0, 1)),
                       ('P', (2, 3, 4)), ('Q', (2, 3, 4))]

        # Position zero has both axes and one or both diagonals.
        for i, j in permutations(range(1, 5), 2):
            for z in 'xy':
                axes = [('x', (0, i)), ('y', (0, j)),
                        (z, tuple(sorted(set(range(1, 5))-{i,j})))]
                for a in combinations(range(5), 2):
                    b = tuple(sorted(set(range(5))-set(a)))
                    for active in (['PQ'] if 0 in a else ['PQ','P','Q']):
                        yield axes + [(c, tuple(k for k in block if k or c in active))
                                      for c in 'PQ' for block in (a, b)]
    else:
        assert m == 6
        diagonals = [(c, (i, i+1)) for c in 'PQ' for i in (0, 2, 4)]
        for a in range(1, 6):
            u, *rest = sorted(set(range(1, 6))-{a})
            for b in rest:
                pair = tuple(sorted(set(rest)-{b}))
                for x,y,z in product('xy', repeat=3):
                    yield diagonals + [(x, (0, a)), (y, (u, b)), (z, pair)]


def connected(m, blocks):
    seen = {0}
    for _ in range(m):
        for _, block in blocks:
            if seen.intersection(block):
                seen.update(block)
    return len(seen) == m


def span(columns):
    basis = {}
    for x in columns:
        while x:
            k = x.bit_length()-1
            if k not in basis:
                basis[k] = x
                break
            x ^= basis[k]
    return basis


def rank_test(m, blocks):
    # Translate the last vertex to zero and substitute each binary assignment.
    n = 2*(m-1)
    forms = {'x':(1, 0), 'y':(0, 1), 'P':(1, 1), 'Q':(1, -1)}
    matrix = []
    for label, block in blocks:
        for j in block[1:]:
            row = [0]*(n+2)
            for k, c in enumerate(forms[label]):
                row[2*block[0]+k] = c
                row[2*j+k] = -c
            matrix.append(row[:n])
    columns = [sum((a & 1) << i for i, a in enumerate(col)) for col in zip(*matrix)]
    basis = span(columns)
    r = len(basis)
    # For a solution w mod 2, count it as liftable iff (M w)/2 is in im M mod 2.
    lifts = 0
    for w in range(1 << n):
        residual = 0
        for j in range(n):
            if (w >> j) & 1:
                residual ^= columns[j]
        if residual:
            continue
        values = [sum(a for j, a in enumerate(row) if (w >> j) & 1) for row in matrix]
        target = sum(((v//2) & 1) << i for i,v in enumerate(values))
        while target and target.bit_length()-1 in basis:
            target ^= basis[target.bit_length()-1]
        lifts += target == 0
    assert lifts and not (lifts & (lifts - 1))
    return r, n+r-(lifts.bit_length()-1)


if __name__ == '__main__':
    for m in (5,6):
        counts = Counter(rank_test(m, b) for b in supports(m) if connected(m, b))
        print(m, 'rows, counts by (E(1), E(2))', sorted(counts.items()))
        assert counts
        assert all(r <= m or s >= 2*m+3 for r,s in counts)
