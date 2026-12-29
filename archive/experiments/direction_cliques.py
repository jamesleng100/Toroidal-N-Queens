"""Tests of the four-cell correction in paper/directions-first.tex.

Run python3 experiments/direction_cliques.py.  Requires SymPy for the symbolic
part.  No external data.  All comparisons are exact.
"""
from collections import defaultdict
from itertools import combinations, permutations, product
from math import comb, gcd


def symbolic():
    import sympy as s

    u, k, R, t = s.symbols("u k R t")
    r = (k-1)*(k-2)/2
    M = (k-2)**2-(k-3)
    H = [s.S.One, s.S.One, (1-u)*(1-(k-1)*u)]
    H.append(H[-1]*(1-2*k*u+(k-1)*(k+2)*u**2))
    H.append(H[-1]*(1-3*k*u+3*(k-1)*(k+1)*u**2)
             - k*(k-1)*(k-2)*u**3*((1-u)*(1-(k-1)*u)*(1-(2*k-3)*u)
                                   + u**2*(M*(1-u)-R)))

    def truncate(f):
        return sum(u**a*v for (a,), v in s.Poly(f, u).terms() if a <= 5)

    def U(i):
        return sum((-i*u)**a*s.ff(k, a)/s.factorial(a) for a in range(6))

    Cs = []
    for m in range(5):
        f = 0
        for j in range(m+1):
            if j:
                f = truncate(f * U(j-1))
            f += (-1)**(m-j)*comb(m, j)*H[j]
        assert not any(s.expand(f).coeff(u, q) for q in range(m))
        W = sum(s.expand(f).coeff(u, q)*u**(q-m) for q in range(m, m+2))
        if m == 4:
            W -= 3 * Cs[2]**2
        W = s.factor(s.expand(W).coeff(u, 1))*u+s.factor(s.expand(W).coeff(u, 0))
        if m >= 2:
            print("C[%d] through degree one =" % m, W)
        Cs.append(W)
    expected = [
        -r+k*(k-1)*(k-2)*u/6,
        (k-1)*(k-2)*(3*k**2-5*k+4)*u/4,
        k*(k-1)*(k-2)*(R-3*(k-1)*(k-2))*u
    ]
    assert all(s.expand(x-y) == 0 for x, y in zip(Cs[2:], expected))
    P = sum(s.expand(Cs[m]).coeff(u, 1)*t**m/s.factorial(m) for m in range(2, 5))
    P += (k-1)*(r**2*t**4-r*t**2)/2
    print("First relative coefficient =", s.factor(P.subs(t, 1)))
    assert s.expand(P.subs(t, 1)-(k-1)*(k-2)*(k*R+4)/24) == 0


def bits(mask):
    while mask:
        i = mask & -mask
        yield i.bit_length()-1
        mask ^= i


def stats(rows, transitive):
    """Count via the attack graph.  With transitivity use a fixed first point."""
    v = len(rows)
    k = len(rows[0])
    n = len({row[0] for row in rows})
    assert v == n*n and all(len(row) == k for row in rows)
    assert all(len({(row[i], row[j]) for row in rows}) == v
               for i, j in combinations(range(k), 2))
    lines = defaultdict(int)
    for a, row in enumerate(rows):
        for i, x in enumerate(row):
            lines[i, x] |= 1 << a
    assert len(lines) == n*k and all(L.bit_count() == n for L in lines.values())
    cross = []
    for row in rows:
        X = 0
        for i, x in enumerate(row):
            X |= lines[i, x]
        cross.append(X)
    all_bits = (1 << v)-1
    good = [all_bits ^ X for X in cross]
    adj = [X ^ (1 << i) for i, X in enumerate(cross)]

    def common_line(a, b):
        return next(lines[i, x] for i, x in enumerate(rows[a]) if x == rows[b][i])

    two = three = four = proper = 0
    for o in range(1 if transitive else v):
        two += good[o].bit_count()
        for a in bits(good[o]):
            after_a = good[o] & good[a] & ~((1 << (a+1))-1)
            three += 2*after_a.bit_count()
            for b in bits(after_a):
                four += 6*((after_a & good[b]) >> (b+1)).bit_count()
        for a in bits(adj[o]):
            candidates = adj[o] & adj[a] & ~common_line(o, a)
            candidates &= ~((1 << (a+1))-1)
            for b in bits(candidates):
                thirds = candidates & adj[b] & ~common_line(o, b) & ~common_line(a, b)
                proper += (thirds >> (b+1)).bit_count()
    f = v if transitive else 1
    assert f*proper % 4 == 0
    return (f*two, f*three, f*four, f*proper//4)


def cyclic_arithmetic(n, forms):
    """Integer determinant form of the modular coloring test."""
    k = len(forms)
    D = [[b*c-a*d for c, d in forms] for a, b in forms]
    assert all(gcd(n, D[i][j]) == 1 for i, j in combinations(range(k), 2))
    total = resonant = 0
    for i, j, h in permutations(range(k), 3):
        for p, q, r in product(range(k), repeat=3):
            if (p in (i, j) or q in (i, h, p) or r in (j, h, p, q)):
                continue
            delta = D[r][j]*D[p][i]*D[q][h] - D[r][h]*D[q][i]*D[p][j]
            resonant += int(delta == 0)
            total += gcd(n, delta)-1
    assert total*n*n % 24 == 0
    return total*n*n//24, resonant


def verify(n, k, rows, title, transitive=True, expected=None):
    a, b, c, R4 = stats(rows, transitive)
    if expected is not None:
        assert R4 == expected
    assert a == n*n*(n-1)*(n-k+1)
    assert b == a*(n*n-2*k*n+(k-1)*(k+2))
    M = (k-2)**2-(k-3)
    assert c == (b*(n*n-3*k*n+3*(k-1)*(k+1))
                 - n*n*k*(k-1)*(k-2)*((n-1)*(n-k+1)*(n-2*k+3)+M*(n-1))
                 + 24*R4)
    print(f"{title:15} {n:2} {k:2} {a:9} {b:12} {c:15} {R4:9}")


def run():
    symbolic()
    print("array            n  k        H2           H3              H4        R4")
    print("(H_j columns are unnormalized ordered counts.)")
    for n, k, slopes in [
            (2, 3, [1]), (3, 4, [1, -1]), (5, 6, [1, 2, 3, 4]),
            (7, 5, [1, 2, 3]), (11, 4, [1, 3]), (11, 4, [1, -1]),
            (11, 7, [1, 2, 3, 4, 5]), (17, 5, [1, 4, 7]),
            (25, 4, [1, 4]), (25, 6, [1, -1, 2, -2]),
            (35, 4, [1, 13]), (35, 5, [1, 2, 3])]:
        forms = [(1, 0), (0, 1)] + [(1, d) for d in slopes]
        rows = [tuple((a*x+b*y) % n for a, b in forms)
                for x, y in product(range(n), repeat=2)]
        R4, _ = cyclic_arithmetic(n, forms)
        if k == 4:
            d = slopes[-1]
            J = sum(gcd(n, z) for z in (2, 1+d, 2-d, 1-2*d))
            assert R4 == n*n*(J-4)
        verify(n, k, rows, f"cyclic {slopes}" if k <= 5 else "cyclic",
               expected=R4)
    for n in (4, 8):
        rows = [(i, j, i ^ j) for i, j in product(range(n), repeat=2)]
        verify(n, 3, rows, "XOR", expected=n*n*(n-1)//4)
    for n in (6, 10):
        rows = [(i, j, (j+(2-i if i in (0, 2) and j % 2 == 0 else i)) % n)
                for i, j in product(range(n), repeat=2)]
        verify(n, 3, rows, "edited Latin", transitive=False)
    V = list(product(range(3), repeat=2))
    rows = [(x, y, tuple((a+b) % 3 for a, b in zip(x, y)),
             tuple((a-b) % 3 for a, b in zip(x, y)))
            for x, y in product(V, repeat=2)]
    verify(9, 4, rows, "F_3^2", expected=3*9*9*8)
    print("Fixed slopes after axes and the limiting first relative coefficient")
    from fractions import Fraction
    for slopes in ([1], [1, -1], [1, 3], [1, 2, 3], [1, 4, 7],
                   [1, 2, 4, 9], [1, -1, 2, -2], [1, 2, 3, 4, 5]):
        forms = [(1, 0), (0, 1)] + [(1, d) for d in slopes]
        k = len(forms)
        _, resonant = cyclic_arithmetic(1009, forms)
        for n in (1009, 1013):
            assert cyclic_arithmetic(n, forms)[0]*24 == resonant*n*n*(n-1)
        print(slopes, Fraction((k-1)*(k-2), 6)+Fraction(resonant, 24))
    print("All tests passed.")


if __name__ == "__main__":
    run()
