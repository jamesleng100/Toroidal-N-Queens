"""Exact checks of short quadratic tests by enumerating distinct tuples.

Each ordered m-tuple of distinct entries has (p-m)! permutation extensions.
Count phase residues using integer arithmetic. For prime p, equality at a
primitive pth root of unity means the difference of the counts is constant.
"""

from itertools import permutations


def check(p):
    def counts(arity, phase):
        result = [0] * p
        for point in permutations(range(p), arity):
            result[phase(*point) % p] += 1
        return result

    def assert_equal(name, observed, expected):
        differences = {x - y for x, y in zip(observed, expected, strict=True)}
        assert len(differences) == 1, (p, name, differences)

    def chi(t):
        sign = pow(t, (p - 1) // 2, p)
        return -1 if sign == p - 1 else sign

    one = [1] + [0] * (p - 1)
    g = counts(1, lambda x: x * x)
    g_minus = counts(1, lambda x: -x * x)

    # The unrestricted square sum G(1)^2 equals chi(-1) p.
    assert_equal(
        "two positive squares",
        counts(2, lambda x, y: x*x + y*y),
        [p * chi(-1) * u - chi(2) * v for u, v in zip(one, g)],
    )
    assert_equal(
        "mixed, zero leading coefficient",
        counts(3, lambda x, y, z: (x-y)*z),
        [0] * p,
    )
    assert_equal(
        "mixed, nonconstant linear restriction",
        counts(3, lambda x, y, z: (x-y+1)*z),
        [p * (p - 2) * u for u in one],
    )
    assert_equal(
        "zero Fourier coefficient at the origin",
        counts(3, lambda x, y, z: x*x + y - z),
        [(2 - p) * v for v in g],
    )
    if p > 5:
        t = 3 * pow(5, -1, p) % p
        assert chi(1+t) == chi(1-t) != 0
        assert_equal(
            "cancellation with nonzero secondary term",
            counts(3, lambda x, y, z: x*x - y*y + t*z*z),
            [-2 * p * chi(1-t) * u + 2 * chi(t) * v for u, v in zip(one, g)],
        )
    assert_equal(
        "four squares, signed leading coefficient",
        counts(4, lambda x, y, z, w: x*x + y*y - z*z - w*w),
        [p * ((3 - p) * u - chi(2) * (v + w)) for u, v, w in zip(one, g, g_minus)],
    )


if __name__ == "__main__":
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    for prime in primes:
        check(prime)
    print(f"{6 * len(primes) - 1} exact checks passed over {primes}")
