"""Independent quadrature check of the graph deformation in two complex dimensions.

Use n = 2, k = 1 and a rotated asymmetric real box. The projection in real
coordinates mixes x_1 and y_2 so the complex Jacobian has off-diagonal terms.
The deformation identity itself works for every such convex polytope.
The diagnostic requires only NumPy. It checks an identity at fixed dimension.
"""

import numpy as np


def rule(lo, hi, order, eps):
    x, w = np.polynomial.legendre.leggauss(order)
    intervals = [(-5.5, lo), (lo, hi), (hi, 5.5)]
    t = np.concatenate([(a + b + (b - a) * x) / 2 for a, b in intervals])
    weights = np.concatenate([(b - a) * w / 2 for a, b in intervals])
    s = t - (1 - eps) * t.clip(lo, hi)
    ds = np.where((t > lo) & (t < hi), eps, 1)
    return t, s, ds, weights


def check(order):
    eps = 0.42
    boxes = [(-0.42, 1.12), (-0.80, 0.54), (-1.11, 0.62), (-0.75, 0.34)]
    rules = [rule(*box, order, eps) for box in boxes]
    b, v, db, wb = [row[:, None, None] for row in rules[1]]
    c, w, dc, wc = [row[None, :, None] for row in rules[2]]
    d, x, dd, wd = [row[None, None, :] for row in rules[3]]
    total = np.zeros(3, complex)
    for a, u, da, wa in zip(*rules[0]):
        z1, z2 = (3 * a - 4 * d) / 5 + 1j * c, b + 1j * (4 * a + 3 * d) / 5
        W1, W2 = (3 * u - 4 * x) / 5 - 1j * w, v - 1j * (4 * u + 3 * x) / 5
        # W1, W2 stand for the conjugated output coordinates.
        j11, j22 = (9 * da + 16 * dd) / 25 + dc, (16 * da + 9 * dd) / 25 + db
        jac = (j11 * j22 - (12 * (da - dd) / 25) ** 2) / 4
        # eps^2 det_R(Dv) is an upper bound on the true Jacobian.
        upper = da * db * dc * dd / eps**2
        assert np.all(jac > 0) and np.all(jac <= upper + 1e-13)
        p = z1 * z2 + 0.7 * z1**2 - 0.4j * z2**2 + z1**2 * z2 + 1.6
        integrand = wa * wb * wc * wd * p * W1 * W2 * np.exp(-2 * (z1 * W1 + z2 * W2))
        total += [(jac * integrand).sum(), integrand.sum(), (upper * integrand).sum()]
    return total * (2 / np.pi) ** 2 * 2


if __name__ == "__main__":
    for order in (8, 12, 18):
        actual, missing, substituted = check(order)
        print(f"{order:2d}  true J {actual:.12f}  no J {missing:.8f}  upper bound {substituted:.8f}")
    assert abs(actual - 0.5) < 1e-8
