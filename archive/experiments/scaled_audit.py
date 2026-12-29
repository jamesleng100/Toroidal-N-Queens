"""Independent determinant check for completion.tex, using exact arithmetic.

Take G = F_7 x F_p with p > 256 prime. Draw a uniform F_p cell. In F_7
draw a uniform cell with probability 1 - 6b, or a uniform point of one
of the three lines below with probabilities b, 2b and 3b. The law has
uniform one-label marginals. The computation is symbolic in b and
u = 1/(7p), and visits all coincidence partitions up to four draws.
It never uses the paper's estimates on projections or on sparse graphs.
"""

from itertools import permutations, product
from math import comb, factorial


Q = 4
FORMS = ((1, 0), (0, 1), (1, 1), (1, -1))
# y = slope * x + shift, with probability weight * b.
LINES = ((2, 0, 1), (3, 0, 2), (4, 1, 3))
WEIGHT = sum(weight for _, _, weight in LINES)


def partitions(n):
    if n == 0:
        yield ()
        return
    for prev in partitions(n - 1):
        yield prev + ((n - 1,),)
        for j, block in enumerate(prev):
            yield prev[:j] + (block + (n - 1,),) + prev[j + 1:]


def patterns(n):
    """Quotient only by simultaneous permutations of the n draw indices."""
    parts = list(partitions(n))
    index = {part: i for i, part in enumerate(parts)}
    actions = []
    for perm in permutations(range(n)):
        def permute(part):
            return tuple(sorted(tuple(sorted(perm[x] for x in b)) for b in part))
        actions.append([index[permute(part)] for part in parts])
    seen = set()
    for ids in product(range(len(parts)), repeat=4):
        if ids in seen:
            continue
        orbit = {tuple(perm[i] for i in ids) for perm in actions}
        seen.update(orbit)
        coeff, equations = len(orbit), []
        for i, (a, b) in zip(ids, FORMS):
            for block in parts[i]:
                coeff *= (-1)**(len(block) - 1) * factorial(len(block) - 1)
                for x in block[1:]:
                    y = block[0]
                    row = [0] * (2 * n + 1)
                    row[2*x:2*x+2] = a, b
                    row[2*y:2*y+2] = -a, -b
                    equations.append(row)
        yield coeff, equations


def insert(basis, row, p):
    """A pivot in the augmented column signals an inconsistent system."""
    for i, x in enumerate(row):
        if x % p == 0:
            continue
        if i not in basis:
            if i == len(row) - 1:
                return False
            inv = pow(x, -1, p)
            basis[i] = [inv * a % p for a in row]
            return True
        row[i] = 0
        for j in range(i + 1, len(row)):
            row[j] = (row[j] - x * basis[i][j]) % p
    return True


def collision_polynomial(n):
    """H_n, the distinctness probability, up to u^Q. Axis order is u,b."""
    line_rows = []
    for i in range(n):
        choices = []
        for slope, shift, weight in LINES:
            row = [0] * (2 * n + 1)
            row[2*i:2*i+2] = -slope, 1
            row[-1] = shift
            choices.append((row, weight))
        line_rows.append(choices)

    def classify(i, count, basis, multiplicity):
        if i == n:
            # r is the rank on the p part. Each conditional draw on
            # a line reduces the denominator on the 7 part by a factor 7.
            counts[count] += multiplicity * 7**(r + count - len(basis))
            return
        classify(i + 1, count, basis, multiplicity)
        for row, weight in line_rows[i]:
            extended = basis.copy()
            if insert(extended, row.copy(), 7):
                classify(i + 1, count + 1, extended, multiplicity * weight)

    result = [[0] * (Q+1) for _ in range(Q+1)]
    for coeff, equations in patterns(n):
        # Every row has Euclidean norm <= 2 and there are <= 8 variables.
        # Thus every nonzero minor stays nonzero mod every prime > 256.
        large, small = {}, {}
        for row in equations:
            insert(large, row.copy(), 257)
            insert(small, row.copy(), 7)
        r = len(large)
        if r > Q:
            continue
        counts = [0] * (n + 1)
        classify(0, 0, small, coeff)
        for k, c in enumerate(counts):
            # Expand the remaining (1 - WEIGHT * b)^(n-k).
            for j in range(n - k + 1):
                result[r][k+j] += c * comb(n-k, j) * (-WEIGHT)**j
    return result


def normalized(n):
    # Four independent permutation completions give the factor U_n^4.
    poly = collision_polynomial(n)
    for i in range(1, n):
        for _ in range(4):
            for j in range(1, Q + 1):
                for k in range(Q + 1):
                    poly[j][k] += i * poly[j-1][k]
    return poly


def traces():
    # Nonzero action of K/b is on the 28 residue-class coordinates.
    def block(i, j, x, y):
        if i == j:
            return 0
        points = 0
        for slope, shift, weight in LINES:
            a, b = FORMS[i]
            c, d = FORMS[j]
            if ((x-b*shift)*(c+d*slope) - (y-d*shift)*(a+b*slope)) % 7 == 0:
                points += weight
        return 7*points - WEIGHT

    ids = list(product(range(4), range(7)))
    mat = [[block(i, j, x, y) for j, y in ids] for i, x in ids]
    assert mat == list(map(list, zip(*mat)))
    out, power = {}, mat
    for ell in range(2, Q+1):
        power = [[sum(a*b for a, b in zip(row, col)) for col in mat] for row in power]
        tr = sum(row[i] for i, row in enumerate(power))
        out[ell], rem = divmod(tr, 7**ell)
        assert rem == 0
    return out


def check():
    # Factorial-scaled predictions from the exponential through t^4.
    tr = traces()
    variance = 6 * sum(weight**2 for _, _, weight in LINES)
    assert tr[2] == 12 * variance
    c = 3 * variance
    expected = [
        [1, 0, 0, 0, 0],
        [0, 0, 0, 0, 0],
        [-3, 0, c, 0, 0],
        [0, 0, 0, -tr[3], 0],
        [27, 0, -18*c, 0, 3*c*c + 3*tr[4]],
    ]
    print("tr((K/b)^ell)", tr)
    h = [normalized(n) for n in range(Q + 1)]
    for q in range(Q + 1):
        for j in range(q + 1):
            observed = [
                sum((-1)**(q-n) * comb(q, n) * h[n][j][k] for n in range(q+1))
                for k in range(Q+1)
            ]
            assert observed == (expected[q] if j == q else [0]*5), (q, j, observed)
        print(f"limit of {q}! times b_{q}, in ascending powers of b", observed)


if __name__ == "__main__":
    check()
