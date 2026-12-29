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
def avoid(rows):
    """Probability all forms are nonzero, affine in g5=|G[5]| and g7=|G[7]|.

    Return three polynomials, the coefficients of 1, g5, g7 respectively.
    """
    if not rows:
        return ((1,), (0,), (0,))
    if not any(rows[0]):  # A zero row sorts first after normalization.
        return ((0,), (0,), (0,))
    d = len(rows[0])
    out = [[0]*(d+1) for _ in range(3)]
    out[0][0] = 1
    # Place the forms without a unit pivot first.
    exceptional, regular = [], []
    for w in rows:
        i = next((j for j, x in enumerate(w) if x and remove_units(abs(x)) == 1), None)
        if i is None:
            exceptional.append(w)
        else:
            regular.append((w, i))
    if len(exceptional) == 1:
        w = exceptional[0]
        p = gcd(*w)
        assert p in (5, 7)
        # The primitive linear form is surjective.
        out[1 if p == 5 else 2][1] -= 1
    elif exceptional:
        # ker(5) and ker(7) intersect only at zero.
        assert exceptional == [(5,), (7,)]
        out[0][1], out[1][1], out[2][1] = 1, -1, -1
    earlier = exceptional.copy()
    for w, i in regular:
        # Count points whose first vanishing form is w.
        projected = tuple(sorted({project(v, w, i) for v in earlier}))
        for coeffs, child in zip(out, avoid(projected)):
            for j, c in enumerate(child):
                coeffs[j+1] -= c
        earlier.append(w)
    return tuple(map(tuple, out))


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b))


def pinned(r, ell):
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
    return avoid(tuple(sorted(forms)))


def product(a, b):
    out = [0] * (DEPTH+1)
    for i, x in enumerate(a):
        for j, y in enumerate(b[:DEPTH+1-i]):
            out[i+j] += x*y
    return out


def probabilities():
    # Each of the three components is linear throughout this recurrence.
    h = [[[1] + [0] * DEPTH], [[0] * (DEPTH+1)], [[0] * (DEPTH+1)]]
    for r in range(6):
        for component in h:
            component.append(product(component[r], [1, -4*r, 6*r*r-3*r]))
        for ell, factor in ((3, -4), (4, 1)):
            if ell <= r:
                p = pinned(r, ell)
                print(f"F({r},{ell}) = {p}")
                for component, coeffs in zip(h, p):
                    for j, c in enumerate(coeffs):
                        component[-1][j+ell] += factor * comb(r, ell) * factorial(ell) * c
    return h


def normalized_support(h, order=2):
    """Compute b_m directly through the requested order by triangular division."""
    assert len(h)-1+order <= DEPTH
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
        b.append([Q(c, factorial(m)) for c in product(falling, delta)[m:m+order+1]])
    return b


def correction(b, j):
    # Divide by exp(-3t^2/2) through t^6.
    p = []
    for m, row in enumerate(b):
        p.append(row[j] - sum(Q(-3, 2)**i * p[m-2*i] / factorial(i)
                              for i in range(1, m//2+1)))
    return p


def check():
    plain, g5, g7 = probabilities()
    for m in range(7):
        print(f"H_{m} = {plain[m]} + g5 * {g5[m]} + g7 * {g7[m]}")
    # g5, g7 are bounded on cyclic boards, and at most n on general boards.
    # Their sole contribution through effective order two is 2*g5*u^3*t^5.
    for component, p in ((g5, 5), (g7, 7)):
        assert not any(any(row) for row in component[:5])
        for m, row in enumerate(normalized_support(component, 3)):
            assert row == [0, 0, 0, 2 if (p, m) == (5, 5) else 0]
    b = normalized_support(plain)
    assert correction(b, 0) == [1, 0, 0, 0, 0, 0, 0]
    p1, p2 = correction(b, 1), correction(b, 2)
    assert not any(p1[5:])
    # The degree of P_2 - P_1^2/2 is at most six.
    p2.extend(x/2 for x in product(p1, p1)[7:9])
    for i, p in enumerate((p1, p2), start=1):
        print(f"P_{i} = [{', '.join(map(str, p))}],  P_{i}(1) = {sum(p)}")
    assert sum(p1) == 2 and sum(p2) == Q(-19, 6)
    return p1, p2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
