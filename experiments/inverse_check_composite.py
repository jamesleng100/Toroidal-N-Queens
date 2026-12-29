"""Check the affine Gauss support and the pair projection at n = 25 and 35.

Both tests use the two-coordinate polynomial 5(x-y)^2 + 7(x+y)^2. These
coordinates are free on the zero-sum hyperplane. All arithmetic is integral.
"""

from itertools import product
from math import gcd


def assert_zero_at_root(c):
    """Verify vanishing by expressing the counts as sums of shorter periods."""
    if len(c) == 25:
        assert all(c[k] == c[k % 5] for k in range(25))
    else:
        assert len(c) == 35
        # 21k depends only on k mod 5, and 15k depends only on k mod 7.
        assert all(c[k] == c[21*k % 35] + c[15*k % 35] - c[0] for k in range(35))


def check(n):
    rows = [(x, y, (5*(x-y)**2 + 7*(x+y)**2) % n)
            for x, y in product(range(n), repeat=2)]
    image = {((5*(x-y) + 7*(x+y)) % n, (-5*(x-y) + 7*(x+y)) % n)
             for x, y, _ in rows}
    assert len(image) == (n // gcd(n, 5)) * (n // gcd(n, 7))
    line = {}
    for u, v, _ in rows:
        counts = [0] * n
        for x, y, q in rows:
            counts[(q-u*x-v*y) % n] += 1
        squared = [sum(a * counts[j-k] for j, a in enumerate(counts)) for k in range(n)]
        if (u, v) in image:
            squared[0] -= n**4 // len(image)
        assert_zero_at_root(squared)
        if (u + v) % n == 0:
            line[u] = counts

    # Add t(x-y). Its Fourier transform is a translate of the preceding one.
    for t in range(n):
        distinct = [0] * n
        for x, y, q in rows:
            if x != y:
                distinct[(q + t*(x-y)) % n] += 1
        assert_zero_at_root([n * (distinct[k] - line[-t % n][k]) +
                             sum(row[k] for row in line.values()) for k in range(n)])
    print(f"n={n}, image size {len(image)}, {n*n} Fourier and {n} distinct-pair checks passed")


if __name__ == "__main__":
    check(25)
    check(35)
