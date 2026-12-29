"""Direct checks of four-label obstructions and corrections on odd groups.

Computes the size of the phase group from the full set of n^2 edge
identities by elimination modulo prime powers. Counts intercalates on
any three labels and rectangles with separately colored diagonals.
"""
from itertools import product, combinations
from math import prod


def cayley(elements, mul):
    elements = list(elements)
    index = {x: i for i, x in enumerate(elements)}
    return [[index[mul(x, y)] for y in elements] for x in elements]


def cyclic(n):
    return cayley(range(n), lambda x, y: (x + y) % n)


def split(m, r, a):
    """C_m acted on by C_r by multiplication by a."""
    assert pow(a, r, m) == 1
    return cayley(product(range(m), range(r)),
                  lambda x, y: ((x[0] + pow(a, x[1], m) * y[0]) % m, (x[1] + y[1]) % r))


def unipotent(p, length, r):
    """Elementary abelian kernel, a single Jordan block as the action."""
    assert length <= r and r in (p, p**2)

    def mul(x, y):
        a = y[:-1]
        for _ in range(x[-1]):
            a = tuple((s + t) % p for s, t in zip(a, (*a[1:], 0)))
        return tuple((s + t) % p for s, t in zip(x, a)) + ((x[-1] + y[-1]) % r,)

    return cayley(product(*[range(p)] * length, range(r)), mul)


def primepowers(n):
    for p in range(3, n + 1, 2):
        q = 1
        while n % p == 0:
            q *= p
            n //= p
        if q > 1:
            yield p, q


def kernel(rows, width, p, q):
    """Kernel size over Z/q. Rows are unit-support lists or residue dictionaries."""
    basis = {}
    rest = []
    for row in rows:
        vec = dict.fromkeys(row, 1) if not isinstance(row, dict) else row.copy()
        # Insertion order makes the pivot part triangular, with unit diagonal.
        for j, base in basis.items():
            if not (a := vec.get(j, 0)):
                continue
            for k, x in base.items():
                b = (vec.get(k, 0) - a * x) % q
                if b:
                    vec[k] = b
                else:
                    vec.pop(k, None)
        j = next((i for i, x in vec.items() if x % p), None)
        if j is not None:
            inv = pow(vec[j], -1, q)
            basis[j] = {i: x * inv % q for i, x in vec.items()}
        elif vec:
            rest.append({i: x // p for i, x in vec.items()})

    lifts = p**(width - len(basis))
    if q == p:
        return lifts
    # A vector mod q/p must solve both the basis and the divided rows.
    # The latter then impose no condition on the final digit.
    prior = [{i: x % (q//p) for i, x in v.items() if x % (q//p)} for v in basis.values()]
    return lifts * kernel(prior + rest, width, p, q // p)


def phase_counts(cells, n):
    width = 4 * (n - 1)
    eqns = [[i * (n - 1) + x - 1 for i, x in enumerate(cell) if x]
            for cell in cells]
    size = prod(kernel(eqns, width, p, q) for p, q in primepowers(n))
    compatible_size = prod(kernel(eqns + [range(width)], width, p, q)
                           for p, q in primepowers(n))
    return size, size // compatible_size


def rectangle(cells, n, i, j, k, l):
    """Take sides i,j. Count (oriented, based) rectangles with diagonals k,l."""
    # Index cells by labels i,j and locate the opposite cell by labels i,k.
    box = [[None] * n for _ in range(n)]
    back = [[None] * n for _ in range(n)]
    for t in cells:
        box[t[i]][t[j]] = t
        back[t[i]][t[k]] = t[j]
    total = 0
    for a, r in enumerate(box):
        for b, t in enumerate(r):
            for c in range(n):
                d = back[c][t[k]]
                total += r[d][l] == box[c][b][l]
    return total - n**2


def check(name, table, expected=None, obstruction=1):
    n = len(table)
    g = range(n)
    assert all(table[0][x] == table[x][0] == x for x in g)
    inv = [row.index(0) for row in table]
    classes = {frozenset(table[table[b][a]][inv[b]] for b in g) for a in g}
    k = len(classes)
    k2 = sum(table[inv[a]][inv[a]] in c for c in classes for a in [next(iter(c))])
    f = sum(table[table[x][x]][x] == 0 for x in g)
    cells = [(x, y, table[x][y], table[x][inv[y]]) for x in g for y in g]
    for i, j in combinations(range(4), 2):
        assert len({(t[i], t[j]) for t in cells}) == n**2
    # All four triples and all six pairs of repeated directions.
    for i, j, h in combinations(range(4), 3):
        assert rectangle(cells, n, i, j, h, h) == 0
    rect = []
    for i, j in combinations(range(4), 2):
        h, l = sorted({0, 1, 2, 3} - {i, j})
        assert (z := rectangle(cells, n, i, j, h, l)) % n**2 == 0
        rect.append(z // n**2 + 1)
    assert rect == [k, k2, k2, k2, k2, k], (name, rect, k, f, k2)
    size, bad = phase_counts(cells, n)
    if expected is not None:
        assert size == expected, (name, size, expected)
    assert bad == obstruction, (name, bad)
    print(f"{name:20} {n:3} {k:3} {f:3} {k2:3} {1+k+2*k2:4} {size:14} {bad:3}", flush=True)


if __name__ == '__main__':
    print("group                  n   k  g3  k2    J         phases obs")
    for n in (5, 9, 15, 25):
        check(f"C{n}", cyclic(n), n**3, 3 if n % 3 == 0 else 1)
    check("C3 x C3", split(3, 3, 1), 3**7)
    check("C7 : C3", split(7, 3, 2), 3**3, 3)
    check("C13 : C3", split(13, 3, 3), 3**3, 3)
    check("C11 : C5", split(11, 5, 3), 5**3)
    check("C9 : C3", split(9, 3, 4))
    check("C27 : C3", split(27, 3, 10))
    check("Heisenberg 3", unipotent(3, 2, 3))
    check("F3^3 : C3", unipotent(3, 3, 3))
    check("Heisenberg 5", unipotent(5, 2, 5))

