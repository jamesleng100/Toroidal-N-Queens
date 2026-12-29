"""Exact enclosure of the ordinary-queens exponential constant.

Usage: python3 experiments/square_audit.py [trial.json]
Requires plain Python 3.10+ with assertions on.  All arithmetic for the
proof uses integers and fractions.  See notes/referee_square.md.
"""

from fractions import Fraction as Q
from functools import cache
import json
from math import comb, factorial, lcm
from pathlib import Path
import sys


def mul(a, b):
    """Ascending power basis, integer coefficients."""
    z = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            z[i+j] += ai * bj
    return z


def interpolate(values):
    """Numerators for the power basis on [0,1], denominator m!."""
    m = len(values) - 1
    fac = factorial(m)
    coeff, basis = [0] * (m + 1), [1]
    for j in range(m + 1):
        # Newton forward difference term: delta^j v_0 binom(m z,j).
        a = (fac // factorial(j)) * values[0]
        for i, b in enumerate(basis):
            coeff[i] += a * b
        values = [b-a for a, b in zip(values, values[1:])]
        basis = mul(basis, [-j, m])
    return coeff


def cheb_sup(c):
    """Upper bound on |sum c_j z^j| for 0 <= z <= 1.

    Expand z^j in T_k(2z-1) using 4^j z^j = (2 cos(theta/2))^(2j).
    """
    m = len(c) - 1
    s = [0] * (m + 1)
    for j, a in enumerate(c):
        b = a * 4**(m-j)
        for k in range(j + 1):
            s[k] += b * comb(2*j, j+k)
    return Q(abs(s[0]) + 2 * sum(map(abs, s[1:])), 4**m)


def residuals(p, d, den, axis, slack):
    """Exact piecewise integration and interpolation of the line errors."""
    # For x,d >= 0 the line residuals have degree <= 4d+1 on each
    # interval of length 1/(2p).  All knots in the inner variable are
    # integral in units 1/T at the outer sample points X/T below.
    m = 4*d + 3
    T = 4*p*m
    F = den * (2*m)**d
    L = lcm(*range(1, m + 2))
    common = T * L * F**4
    knots = range(-T, T + 1, 4*m)

    @cache
    def shift(is_slack, patch, a, b):
        """F times profile on patch in the argument u=(a + b z)/(2m)."""
        cs = (slack if is_slack else axis)[patch]
        coeff = [cs[-1]]
        for j in range(1, d + 1):
            coeff = mul(coeff, [a, b])
            coeff[0] += cs[-1-j] * (2*m)**j
        return coeff

    def residual(diag, j, k):
        X = 2 * (j*m + k)
        # Use outer patch j//2 also at its endpoints (one-sided values).
        outer = shift(diag, j//2, X - (2*(j//2) + 1)*2*m, 0)[0]
        lo, hi = (X if diag else 0) - T//2, T//2
        if diag:
            factors = [(False, 1, 0), (False, 1, -X), (True, 2, -X)]
        else:
            factors = [(False, 1, 0), (True, 1, -X), (True, 1, X)]
        cuts = {lo, hi}
        for _, slope, delta in factors:
            for t in knots:
                assert (t - delta) % slope == 0
                cut = (t - delta) // slope
                if lo < cut < hi:
                    cuts.add(cut)
        cuts = sorted(cuts)
        # The additive slack term in the diagonal residual, after the
        # outer factor S(X/T) is taken out, is one.
        acc = T * L * F**3 if diag else 0
        for left, right in zip(cuts, cuts[1:]):
            c = [1]
            for is_slack, slope, delta in factors:
                t0, t1 = slope*left + delta, slope*right + delta
                assert t0*t1 >= 0
                patch = abs(t0 + t1) // (8*m)
                assert 0 <= patch < (p if is_slack else p//2)
                a = abs(t0) - (2*patch + 1)*2*m
                b = slope if t0 + t1 > 0 else -slope
                assert max(abs(a), abs(a + (right - left)*b)) <= 2*m
                c = mul(c, shift(is_slack, patch, a, b))
            # L times the integral of the integer polynomial on [0,H].
            y = 0
            for i in reversed(range(len(c))):
                y = (y + c[i] * (L // (i+1))) * (right - left)
            acc += y
        return outer * acc - common

    peaks, masses = [], []
    for diag in (False, True):
        peak = mass = 0
        for j in range(2*p if diag else p):
            c = interpolate([residual(diag, j, k) for k in range(m+1)])
            assert c[-2:] == [0, 0]
            peak = max(peak, cheb_sup(c))
            mass += sum(v * (L // (i+1)) for i, v in enumerate(c))
        peaks.append(peak / Q(common * factorial(m)))
        # Even extension gives weight 1/p for each [0,1] mean.
        masses.append(Q(mass, p * L * common * factorial(m)))
    return (*peaks, *masses)


def mean(coeff):
    """Exact mean of an integer polynomial over [-1,1]."""
    L = lcm(*range(1, len(coeff)+1, 2))
    return Q(sum(coeff[i] * (L // (i+1)) for i in range(0, len(coeff), 2)), L)


def logseries(z):
    """Partial sum for log z, 1 <= z <= 2, and absolute error bound."""
    n = 60
    assert isinstance(z, Q) and 1 <= z <= 2
    t = (z-1)/(z+1)
    return (2 * sum(t**j / j for j in range(1, 2*n, 2)),
            2 * t**(2*n+1) / ((2*n+1) * (1 - t*t)))


def logmean(c, den):
    """Interval for the mean of log(P/den) on a patch. P has coefficients c."""
    unit = 10**45
    z, power = Q(c[0], den), 0
    assert z > 0
    while z >= 2:
        z /= 2
        power += 1
    while z < 1:
        z *= 2
        power -= 1
    y, err = logseries(z)
    y2, err2 = logseries(Q(2))
    y += power*y2
    err += abs(power)*err2
    # For the nonconstant part expand log(1+u) with |u| <= R < 1.
    variation = [0, *c[1:]]
    R = Q(sum(map(abs, variation)), c[0])
    assert R < 1
    term, k = [1], 0
    while (tail := R**(k+1) / ((k+1)*(1-R))) > Q(1, unit):
        k += 1
        term = mul(term, variation)
        y += (-1)**(k+1) * mean(term) / (k * c[0]**k)
    # Round out to keep denominators small across patches.
    return Q((y - err - tail)*unit // 1, unit), -Q((-y - err - tail)*unit // 1, unit)


def decimal(value, digits, up=False):
    scale = 10**digits
    n = -((-value*scale) // 1) if up else value*scale // 1
    sign = "-" if n < 0 else ""
    i, j = divmod(abs(n), scale)
    return f"{sign}{i}.{j:0{digits}}"


def verify(path):
    if not __debug__:
        raise SystemExit("Please run with assertions enabled")
    data = json.loads(Path(path).read_text())
    p, d, den = data['p'], data['degree'], data['denominator']
    axis, slack = data['axis'], data['slack']
    assert all(type(t) is int and t > 0 for t in (p, d, den))
    assert p % 2 == 0 and len(axis) == p//2 and len(slack) == p
    assert all(len(c) == d+1 and all(type(t) is int for t in c) for c in axis + slack)
    print("patches per unit", p, "degree", d, "denominator", den)

    def min_value(profile):
        return min(Q(c[0]-sum(map(abs, c[1:])), den) for c in profile)

    a0, s0 = min_value(axis), min_value(slack)
    assert a0 > 0 and s0 > 0
    w0 = (a0*s0)**2
    print("A >=", decimal(a0, 8), "S >=", decimal(s0, 8), "W >=", decimal(w0, 8))
    rho, sigma, rbar, tbar = residuals(p, d, den, axis, slack)
    integral_s = sum(mean(c) for c in slack) * 2 / (p * den)
    assert tbar - rbar == integral_s - 1
    assert abs(rbar) <= rho and abs(tbar) <= 2*sigma
    print("row sup <=", decimal(rho, 24, True))
    print("diag sup <=", decimal(sigma, 24, True))
    assert w0 > 3*rho and s0 > 3*rho + sigma
    gap = 9*rho**2 / w0 + 4*(3*rho + sigma)**2 / s0
    print("duality gap <=", decimal(gap, 40, True))

    lower = upper = 6 - (1 + rbar) - 2*integral_s
    for c in axis + slack:
        lo, hi = logmean(c, den)
        assert lo <= hi
        lower += 4*lo / p
        upper += 4*hi / p
    upper += gap
    print("alpha >=", decimal(lower, 38))
    print("alpha <=", decimal(upper, 38, True))
    print("width <=", decimal(upper-lower, 40, True))
    return lower, upper


if __name__ == "__main__":
    verify(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("square_audit_data.json"))
