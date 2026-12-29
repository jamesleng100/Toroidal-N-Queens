"""Exact arithmetic for notes/explicit_queens.md with the Python 3.8+ standard library."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from math import comb, factorial, prod


def restricted_growth(m):
    """List set partitions in restricted-growth notation."""
    if m == 1:
        yield (0,)
    else:
        for p in restricted_growth(m - 1):
            for k in range(2 + max(p)):
                yield p + (k,)


def diagonal_factors(rows, left):
    """Return nonunit diagonal entries away from 2,3 when rank equals left."""
    factors = []
    while rows:
        v = rows.pop()
        if not any(v):
            continue
        if left == 0:
            return None
        j = next(k for k, x in enumerate(v) if x)
        while True:
            # Clear the pivot row and column by the Euclidean algorithm.
            a = v[j]
            if abs(a) == 1:
                break
            k = next((k for k, x in enumerate(v) if x % a), None)
            if k is not None:
                q = v[k] // a
                v[k] -= q * a
                for w in rows:
                    w[k] -= q * w[j]
                j = k
                continue
            k = next((k for k, w in enumerate(rows) if w[j] % a), None)
            if k is None:
                break
            q = rows[k][j] // a
            rows[k], v = v, [x - q * y for x, y in zip(rows[k], v)]
        for i, w in enumerate(rows):
            if w[j]:
                q = w[j] // a
                rows[i] = [x - q * y for x, y in zip(w, v)]
        # Clearing the rest of v by column operations now affects no other row.
        left -= 1
        a = abs(a)
        for p in (2, 3):
            while a % p == 0:
                a //= p
        if a != 1:
            factors.append(a)
    if left == 0:
        return tuple(sorted(factors))
    return None


def orbit_sums(m, ranks):
    """Sum attack inclusion-exclusion by rank and diagonal factors."""
    parts = list(restricted_growth(m))
    index = {p: i for i, p in enumerate(parts)}
    types = [tuple(sorted(Counter(p).values())) for p in parts]
    groups = defaultdict(list)
    for i, shape in enumerate(types):
        groups[shape].append(i)
    shapes = sorted(groups, key=lambda p: (len(p), p))
    block_rank = [m - len(p) for p in types]
    weight = [prod((-1)**(s - 1) * factorial(s - 1) for s in p) for p in types]
    # A star in each block generates exactly its equality constraints.
    stars = [[(j, p.index(b)) for j, b in enumerate(p) if p.index(b) < j]
             for p in parts]

    def image(p, sigma):
        labels = {}
        return index[tuple(labels.setdefault(p[i], len(labels)) for i in sigma)]

    action = tuple(tuple(image(p, s) for p in parts) for s in permutations(range(m)))

    def representatives(stabilizer, lower):
        # Sort shapes. Within each shape retain one partition per current orbit.
        for pos in range(lower, len(shapes)):
            seen = set()
            for i in groups[shapes[pos]]:
                if i in seen:
                    continue
                seen.update(g[i] for g in stabilizer)
                yield i, pos, tuple(g for g in stabilizer if g[i] == i)

    totals = {r: Counter() for r in ranks}
    counts = Counter()
    covered = Counter()
    for a, x, ga in representatives(action, 0):
        for b, y, gb in representatives(ga, x):
            base = block_rank[a] + block_rank[b]
            if base > max(ranks) or base + 2 * block_rank[b] < min(ranks):
                continue
            # Quotient by the first two sets of equalities, fixing translations.
            p, q = parts[a], parts[b]
            ncols = max(p) + max(q)

            def constraints(part, slope):
                result = []
                for i, j in stars[part]:
                    v = [0] * ncols
                    if p[i]:
                        v[p[i] - 1] += 1
                    if p[j]:
                        v[p[j] - 1] -= 1
                    if q[i]:
                        v[max(p) + q[i] - 1] += slope
                    if q[j]:
                        v[max(p) + q[j] - 1] -= slope
                    result.append(v)
                return result

            for c, z, gc in representatives(gb, y):
                if base + 2 * block_rank[c] < min(ranks):
                    continue
                for d, w, gd in representatives(gc, z):
                    high = base + block_rank[c] + block_rank[d]
                    if high < min(ranks):
                        continue
                    counts['orbits'] += 1
                    covered[x, y, z, w] += factorial(m) // len(gd)
                    divisors = prod(factorial(k) for k in Counter((x, y, z, w)).values())
                    multiplicity = F(8 * factorial(m), len(gd) * divisors)
                    coeff = multiplicity * weight[a] * weight[b] * weight[c] * weight[d]
                    for first, second in ((1, -1), (1, 2), (2, 1)):
                        matrix = constraints(c, first) + constraints(d, second)
                        for r in ranks:
                            if base <= r <= high:
                                data = matrix if len(ranks) == 1 else [v.copy() for v in matrix]
                                key = diagonal_factors(data, r - base)
                                if key is not None:
                                    totals[r][key] += coeff
    # Check that the stabilizer weights recover the full number of ordered
    # partition tuples for every retained list of shapes.
    expected = Counter()
    for shape_ids in combinations_with_replacement(range(len(shapes)), 4):
        rs = [m-len(shapes[i]) for i in shape_ids]
        if rs[0]+rs[1] <= max(ranks) and sum(rs) >= min(ranks):
            expected[shape_ids] = prod(len(groups[shapes[i]]) for i in shape_ids)
    assert covered == expected
    return totals, counts['orbits']


def exp_bounds(x):
    """Rational lower and upper bounds by a partial sum and a geometric tail."""
    x = F(x)
    assert 0 <= x <= 11
    term = total = F(1)
    for k in range(1, 41):
        term *= x / k
        total += term
    return total, total + term * x / 41 / (1 - x / 42)


def check_inequalities():
    """Verify the numerical inequalities used in the proof at the stated threshold."""
    n = 10**54
    eps, t, d, tau = F(1, 4000), 145, 24_000_000, F(26, 10**12)
    delta, r = F(1, 3400), F('1.01')
    e_lo, e_hi = exp_bounds(1)
    assert exp_bounds(F(120, 54))[1] < 10 < exp_bounds(F(125, 54))[0]
    assert exp_bounds(3)[0] > 16
    assert 2 * (4 + F(3, 120))**2 < F('5.8')**2
    assert 64 * F(125, n) < F('0.1')**2
    assert ((1 + eps)*d*6/(2*eps*tau))**2 * F(125, n) < F('.000125')**2

    # Bounds on sqrt(2k), sqrt(2), and fourth moments in (4).
    k = F(1, 1400)
    assert 2*k < F('.038')**2 and 2 < F('1.415')**2
    q = F(4, 25)
    assert F('.038') + F('1.415')/12 < q
    for low, p in (((1-2*q*q)**4, F(17, 18)**2), ((1-q*q/2)**8, F(31, 32)**2)):
        assert low > p*p + (1-p)**2
    assert q+F('1.415')/2 < 1
    assert F('.95')*(F('.95')-eps*t)*F('1.1')**2 > 1
    assert F('.038')+F('1.1')*eps*t < F(1, 12)

    table = [
        (F(0), F('.8'), F('.14'), 2_830_000),
        (F('.8'), F('1.2'), F('.47'), 2_100_000),
        (F('1.2'), F('1.5'), F('.76'), 1_420_000),
        (F('1.5'), F('1.95'), F('.998'), 960_000),
        (F('1.95'), F(2), F(1), 450_000),
    ]
    assert 2*(tau+F(10,d)) < 1
    assert F('2.4')**3*e_hi**2/2 < 100
    for low, high, h, big in table:
        assert (high/2)**4 * exp_bounds(2-high**2/2)[1] <= h
        if low:
            assert (low+t)**4/(8*t)*exp_bounds(2-low**2/2)[1] < big
        else:
            assert exp_bounds(2+F(8,t**2))[1]*t**3/8 < big
        c = 20*big+2100
        if h < 1:
            x = h+c*tau
            assert x < 1 and F(c, d) < e_lo*(1-x)+x
            assert h+(big+200)*tau < 1-F('.00064')
        else:
            assert c < d and c*tau < F('.000235')
            assert 1-F('.00075')+(big+200)*tau < 1-F('.00064')
    assert (1+41*2_830_000*(tau+F(10,d)))/exp_bounds(10)[0] < F('.01')
    assert F(10, 24)+F(21, 16*24**2) < F(1, 2)
    assert exp_bounds(F('2.99'))[1] < 20
    assert F('2.99')*delta-F('.000235') > F('.00064')
    for x, y in ((F(1, 24), F(1, 8)), (F(1, 8), F(7, 12))):
        assert x*x*(F(1, 2)-y/2-y*y/8) > F('.00075')
    assert F(2_830_200, d) < F('.12')
    assert 1/exp_bounds(F(1, 32))[0] + 2_830_000*tau < F('.97')
    assert 2+2*2_830_000*tau < 3
    assert 3*e_hi/delta < exp_bounds(11)[0]
    assert 11*delta-(1-delta)*F('.03') < -F('.02')
    assert 450_000*tau < F('.000012')
    assert k-F('.000012') > F('.00064')
    assert 1/exp_bounds(F('.00125'))[0]+F('.000012') < 1-F('.00064')
    assert (1-eps/2)**(-4) < exp_bounds(F('.000501'))[0]
    assert (1-eps/2-2/(eps*t**2))**(-4) < exp_bounds(F('1.95'))[0]
    assert F('.00064')-F('.000501')-F('.000125')-F('.000004') >= F('.00001')
    assert F(2+3*125, n) < F('.000004')

    # The fourth power of the constant in (11) has no square roots.
    c = F('57.2')
    assert (2*e_hi)**4 * F(16**2, 27) * (4*e_hi)**3 < c**4
    assert 6**6 * factorial(6)**4 * 5**6 < 10**21
    for m, bound in ((5, 43_000_000), (6, 3_170_000_000)):
        rank = (3*m-1)//2
        rhs = comb(2*m*(m-1), rank)*comb(2*m-2, rank)*(3*m)**rank
        assert 4**m*rhs < (factorial(m)*bound)**2
    assert (c*r)**2 * delta < F('.995')**2
    assert 12*3400**4*200**4+5*r**6*10**21 < 10**25
    assert exp_bounds(F(3, 2)*r*r)[1] < 5
    assert 2*r**2+8*r**3+17*r**4 < 30
    assert (r**2/2+40*r**3+F(389, 4)*r**4+43_000_000*r**5
            +3_170_000_000*r**6 < 4*10**9)
    assert 30+F(4*10**9,n)+F(10**25,n*n) < 31
    assert 5*(10**25+F(5*10**9*61,2)+F(31**3,3)) < 10**26
    assert 5*(1+30+4*10**9+30**2//2) < 4*10**10
    assert 3*delta/(2*(1-delta)) < F(1, 2000)
    assert 3/(2*(1-delta)) < 2 and 3/(1-delta)**2 < 4 and 6/(1-delta)**3 < 7
    assert F(1, 101)-F(1, 2000) > F(1, 125)
    assert 8*factorial(6)*125**6 < 10**17
    assert 9*3400**3 < 10**12 and 10**12*factorial(6)*110**6 < 10**50
    assert 5*(1+10**26+4*10**27) < 10**30
    assert F(215,2)+43_000_000+3_170_000_000+F(10**30,n) < 3_220_000_000
    print('All rational bounds hold for n >= 10^54.')


def check_ratios():
    """The last two slopes relative to each ordered pair of first directions."""
    def det(a, b):
        return a[0]*b[1]-a[1]*b[0]

    ratios = Counter()
    for a, b, c, d in permutations(((1,0), (0,1), (1,1), (1,-1))):
        ratios[F(det(a,c)*det(d,b), det(c,b)*det(a,d))] += 1
    assert ratios == {-1: 8, 2: 8, F(1,2): 8}


def multiply(a, b):
    """Multiply two polynomials in ascending degree."""
    result = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


def verify_corrections(h5, h6_rank8):
    """Evaluate the signed moments, connected terms and final normalized sum."""
    h2 = [1, -4, 3]
    h3 = multiply(h2, [1, -8, 18])
    h4 = multiply(h3, [1, -12, 45])
    for k, x in enumerate(multiply([1,-1], [1,-8,17])):
        h4[3+k] -= 24*x
    # Only entry 8 in the last polynomial is accessed.
    h = [[1], [1], h2, h3, h4, h5, [None]*8+[h6_rank8]]

    def signed(m, degree):
        total = 0
        for j in range(m+1):
            extend = [1]
            for i in range(j, m):
                for _ in range(4):
                    extend = multiply(extend, [1, -i])
            target = m+degree
            val = sum(h[j][target-k]*v for k, v in enumerate(extend)
                      if 0 <= target-k < len(h[j]))
            total += (-1)**(m-j)*comb(m,j)*val
        return total

    w2, w3, w4 = [[signed(m, k) for k in range(3)] for m in (2,3,4)]
    c2, c3 = w2, w3
    c4 = [v-3*x for v, x in zip(w4, multiply(c2,c2))]
    assert c2 == [-3, 4, -1] and c3 == [0, 48, -240] and c4 == [0, -408, 2334]
    w5, w6 = signed(5,2), signed(6,2)
    assert (w5,w6) == (40_800,-378_795)
    c5 = w5-10*multiply(c3,c2)[2]
    c6 = (w6-15*multiply(c4,c2)[2]-10*multiply(c3,c3)[2]
          -15*multiply(multiply(c2,c2),c2)[2])
    assert (c5,c6) == (31_680,-269_760)
    b5, b6 = F(c5, factorial(5)), F(c6, factorial(6))
    assert (b5,b6) == (264,-F(1124,3))

    # A polynomial times exp(-3t^2/2) differentiated at 1, divided by exp(-3/2).
    def derivative(p, order):
        for _ in range(order):
            deriv = [k*x for k, x in enumerate(p) if k]+[0,0]
            p = [v-3*x for v,x in zip(deriv,[0]+p)]
        return sum(p)

    a = [0,0,2,8,-17]
    b = [0,0,-F(1,2),-40,F(389,4),b5,b6]
    linear = sum(a)+F(3,2)*derivative([1],2)
    parts = (sum(b)+F(1,2)*sum(a)**2, F(3,2)*derivative(a,2),
             F(9,8)*derivative([1],4)+5*derivative([1],3)+3*derivative([1],2))
    assert parts == (F(325,4)+b5+b6,69,-F(171,4))
    assert linear == 2 and sum(parts) == -F(19,6)


def main():
    if not __debug__:
        raise RuntimeError('Run without -O to keep the exact checks enabled.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--quick', action='store_true',
                        help='Use the stated orbit totals without recomputing them.')
    args = parser.parse_args()
    check_inequalities()
    check_ratios()
    common = [1,-40,710,-7280,46911,-192720,484050,-652320,320448]
    if not args.quick:
        five, count5 = orbit_sums(5, range(9))
        assert count5 == 8722
        for r, coeff in enumerate(common):
            expected = Counter({(): coeff})
            if r == 8:
                expected[(5,)] = 240
            assert five[r] == expected
        print('H_5 verified on 8,722 ordered orbits.', flush=True)
        six, count6 = orbit_sums(6, (8,))
        assert count6 == 275199
        assert six[8] == Counter({(): 102_636_798, (5,): 1440})
        print('Rank 8 of H_6 verified on 275,199 ordered orbits.')
    else:
        print('Using the stated orbit totals.')
    for gcd5 in (1, 5):
        h5 = common.copy()
        h5[8] += 240*gcd5
        verify_corrections(h5, 102_636_798+1440*gcd5)
    print('Both cases of gcd(n,5) give linear term 2 and quadratic term -19/6.')


if __name__ == '__main__':
    main()
