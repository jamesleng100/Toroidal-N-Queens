"""An independent calculation of the second toroidal queens coefficient.

Run with Python 3.9+ and assertions enabled. No input files or packages needed.
See notes/referee_connected.md for the line-intersection recurrence and proof
of the cutoff. Polynomials in u = 1/n are stored in ascending degree order.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, gcd


DEPTH = 10


def remove_units(a):
    """Remove factors 2 and 3, which act invertibly on every board considered."""
    assert a > 0
    for p in (2, 3):
        while a % p == 0:
            a //= p
    return a


@lru_cache(None)
def normalize(row):
    a = gcd(*row)
    if not a:
        return row
    d = a // remove_units(a)
    if next(x for x in row if x) < 0:
        d = -d
    return tuple(x // d for x in row)


@lru_cache(None)
def project(v, w, i):
    """Express v on the hyperplane w = 0, dropping coordinate i."""
    return normalize(tuple(w[i]*x - v[i]*y
                           for j, (x, y) in enumerate(zip(v, w)) if j != i))


@lru_cache(None)
def avoid(rows, depth, g5):
    """Probability all forms are nonzero, through degree depth, g5 = gcd(n,5)."""
    if rows and not any(rows[0]):  # A zero row sorts first after normalization.
        return (0,) * (depth+1)
    out = [1] + [0] * depth
    if not depth:
        return tuple(out)
    if False:
        # Distinct rational directions meet in codimension at least two.
        # Within one direction the only kernels here are ker(v) and ker(5v).
        directions = {}
        for row in rows:
            a = gcd(*row)
            assert a in (1, 5)
            v = tuple(x // a for x in row)
            directions[v] = max(directions.get(v, 0), g5 if a == 5 else 1)
        out[1] = -sum(directions.values())
        return tuple(out)
    rows = sorted(rows, key=lambda rw:any(x and remove_units(abs(x)) == 1 for x in rw))
    for k, w in enumerate(rows):
        # Count points whose first vanishing form is w.
        i = next((j for j, x in enumerate(w) if x and remove_units(abs(x)) == 1), None)
        if i is None:
            unusual.add((depth,tuple(rows[:k+1])))
            continue
        earlier = tuple(sorted({project(v, w, i) for v in rows[:k]}))
        for j, c in enumerate(avoid(earlier, depth-1, g5)):
            out[j+1] -= c
    return tuple(out)


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b))


def pinned(r, ell, g5):
    """First ell queens lie on different prescribed lines through the origin."""
    d = 2*r - ell
    basis = [tuple(int(i == j) for j in range(d)) for i in range(d)]
    zero = (0,) * d
    points = [(zero, basis[0]), (basis[1], zero), (basis[2], subtract(zero, basis[2]))]
    if ell == 4:
        points.append((basis[3], basis[3]))
    points.extend((basis[i], basis[i+1]) for i in range(ell, d, 2))
    forms = set()
    for (a, b), (c, e) in combinations(points, 2):
        x, y = subtract(a, c), subtract(b, e)
        forms.update(map(normalize, (x, y, subtract(x, y), tuple(i+j for i, j in zip(x, y)))))
    return avoid(tuple(sorted(forms)), DEPTH-ell, g5)


def product(a, b):
    out = [0] * (DEPTH+1)
    for i, x in enumerate(a):
        for j, y in enumerate(b[:DEPTH+1-i]):
            out[i+j] += x*y
    return out


def probabilities(g5):
    h = [[1] + [0] * DEPTH]
    for r in range(6):
        nxt = product(h[r], [1, -4*r, 6*r*r-3*r])
        for ell, factor in ((3, -4), (4, 1)):
            if ell <= r:
                p = pinned(r, ell, g5)
                print(f"  F({r},{ell}) = {p}")
                for j, c in enumerate(p):
                    nxt[j+ell] += factor * comb(r, ell) * factorial(ell) * c
        h.append(nxt)
    return h


def normalized_support(h):
    """Compute b_m directly through u^2 by triangular series division."""
    falling = [1] + [0] * DEPTH
    scaled, b = [], []
    for m, row in enumerate(h):
        if m:
            falling = product(falling, [1, 1-m])
        sq = product(falling, falling)
        fourth = product(sq, sq)
        quotient = []
        for i, c in enumerate(row):
            quotient.append(c - sum(fourth[j]*quotient[i-j] for j in range(1, i+1)))
        scaled.append(quotient)
        delta = [sum((-1)**(m-j)*comb(m, j)*scaled[j][i] for j in range(m+1))
                 for i in range(DEPTH+1)]
        assert not any(delta[:m])
        b.append([Q(c, factorial(m)) for c in product(falling, delta)[m:m+3]])
    return b


def correction(b, j):
    # Divide by exp(-3t^2/2) through t^6.
    p = []
    for m, row in enumerate(b):
        p.append(row[j] - sum(Q(-3, 2)**i * p[m-2*i] / factorial(i)
                              for i in range(1, m//2+1)))
    return p


def check(g5):
    print(f"gcd(n,5) = {g5}")
    h = probabilities(g5)
    for m, row in enumerate(h):
        print(f"  H_{m} = {row}")
    b = normalized_support(h)
    assert correction(b, 0) == [1, 0, 0, 0, 0, 0, 0]
    p1, p2 = correction(b, 1), correction(b, 2)
    assert not any(p1[5:])
    # The degree of P_2 - P_1^2/2 is at most six.
    p2.extend(x/2 for x in product(p1, p1)[7:9])
    for i, p in enumerate((p1, p2), start=1):
        print(f"  P_{i} = [{', '.join(map(str, p))}],  P_{i}(1) = {sum(p)}")
    assert sum(p1) == 2 and sum(p2) == Q(-19, 6)
    return p1, p2



unusual=set()
for n in [4,5]:
 for ell in [3,4]:
    print(n,ell,pinned(n,ell,5),avoid.cache_info(),len(unusual))
print(sorted(unusual)[:100])
