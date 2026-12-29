#!/usr/bin/env python3
"""Rational certificates for the sharpened two-graph constant."""
from fractions import Fraction as F


def exp_upper(x):
    assert 0 <= x <= 1
    term = F(1)
    value = term
    for j in range(1, 16):
        term *= x/j
        value += term
    return value+term*x/16/(1-x/17)


def log_bounds(x):
    assert 1 <= x <= 4
    z = (x-1)/(x+1)
    lower = sum(2*z**(2*j+1)/(2*j+1) for j in range(32))
    return lower, lower + 2*z**65/65/(1-z*z)


def log_low(x):
    return log_bounds(x)[0]


def log_high(x):
    return log_bounds(x)[1]


# Tangent at mixed endpoints and the slope check at y=2/5.
assert log_low(F(3))-F(1,2) > F(1,12)+F(9,20)
assert exp_upper(F(2,3))*(exp_upper(F(6,25))-F(16,15)) < F(2,5)

H, a = F(8,3), F(6,5)
rho_high = log_high(F(27,8))/2
beta_sq_low = F(27,8)/exp_upper(F(1,64))
for d, upper in enumerate((3,6,10,20,35,52,83),3):
    assert upper**2 < beta_sq_low**(d-1)

for d in (10,40):
    corr = 1-log_low(F(2))-F(d,2)*log_low(1+H/(d+2))
    assert corr + rho_high + F(d-1,128) < 0

v, g = F(1,4), F(1)
for _ in range(3):
    nxt = 1/(4-3*v)
    v, g = nxt, 1+3*v*nxt*g
assert g < F(721,500)
for lo, hi, L, J in (
    (41, 69, F(7,500), F(1,400)),
    (70, 109, F(19,1250), F(39,10000)),
    (110, None, F(1,64), F(1,200)),
):
    lam = a*H/(F(19,50)*lo)
    v = 1/(4+lam)
    for _ in range(3):
        v = 1/(4+lam-3*v)
    assert 2*J <= L <= F(1,64)
    assert 2*L <= 2*v**3 and L+J <= 2*v**4 and J <= 2*v**5
    assert (L-J)+F(721,500)*L < F(1,30)
    assert F(12,25)*lo/60 >= (lo+2)*L/2
    for d in ((lo,hi) if hi else (lo,)):
        corr = -1-log_low(a)+a*exp_upper(F(2,15))
        corr -= F(d,2)*log_low(1+a*H/(2*(d+2)))
        slack = F(1,15)+(d+2)*L/2-corr-rho_high-F(d-1,128)
        assert slack > 0
        print("d", d, "slack exceeds", int(100000*slack)/100000)

# A constant per component and the two decimal motion bounds.
for b in range(2, 60):
    for r in range(1, b+1):
        if b >= 16 and 5*r >= 2*b:
            continue
        assert (F(2*b,r)**r/(r+1))**2 <= 4*F(27,8)**(b-2)
assert log_high(H) < 1 and log_low(H) > F(49,50)
loss = F(2,5)*H/(1+(F(5,2)+H/2)/16)
assert 2+2*rho_high-log_low(4)-log_low(H) < loss

# Alternating series and Machin's formula, using upper and lower bounds.
g_low = sum(F((-1)**j,(2*j+1)**2) for j in range(100))
def atan_inv(m, length):
    return sum(F((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(length))

pi_up = 16*atan_inv(5,9)-4*atan_inv(239,4)
alpha_low = 2*g_low/pi_up
assert 4*(rho_high-alpha_low)/log_low(F(27,16)) < F(96,500)
assert 2*(1-alpha_low/(rho_high-F(1,128))) < F(29,500)

# Planar specialization.
assert rho_high < F(61,100)
assert log_low(F(27,8))/2 - F(1,128) > 269*(F(1,100)-F(1,128))
a = F(7,10)
assert -1+log_high(1/a)+a*exp_upper(F(2,15)) - 135*log_low(1+a*H/544) < 0
assert a*H / (F(7,20)*270) < F(1,50)
t = 1/(4+F(1,50))
for _ in range(3):
    t = 1/(4+F(1,50)-3*t)
assert t > F(131,400)
for ell in range(2,6):
    for k in range(ell+1):
        assert 2*F(131,400)**ell/2**k+F(k,100) >= F(1,50)+F(4-ell,80)

assert (rho_high-F(1,128))/alpha_low-1 < F(297,10000)

