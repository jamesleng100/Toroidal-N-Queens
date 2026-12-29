"""A small numerical diagnostic of the smooth contour in the cyclic proof.

Use two complex coordinates, a nonseparable gradient and a test polynomial
with complex coefficients.  Check individual monomials before combining them.
Compare with integration after mistakenly using the Jacobian at t=0.
Run python3 experiments/smooth_integral.py with NumPy.
"""
from itertools import product
from math import pi
import numpy as np


def hessian(samples, dirs, L, D):
    values = L*(samples @ dirs.T)
    probs = np.exp(values - values.max(axis=1, keepdims=True))
    probs /= probs.sum(axis=1, keepdims=True)
    mean = probs @ dirs
    H = (probs @ (dirs[:, :, None]*dirs[:, None, :]).reshape(len(dirs), -1))
    H = D*L*(H.reshape(len(samples), 4, 4) - mean[:, :, None]*mean[:, None, :])
    return D*mean, H


def integrate(order, eps, L, D):
    n = d = 2
    base = np.array([[1, -1, -2, 3], [2, 2, 0, -1], [4, -1, 2, 0],
                     [2, 2, 2, -3], [0, 0, -1, -2]], float)
    base /= np.linalg.norm(base, axis=1, keepdims=True)
    dirs = np.vstack((base, -base))
    eye = np.eye(d)
    U = np.block([[eye, 1j*eye], [eye, -1j*eye]])/np.sqrt(2)
    B = np.diag([1]*d+[eps]*d)
    exponents = list(product(range(4), repeat=2))
    actual = np.zeros(len(exponents), complex)
    wrong = actual.copy()
    x, weight = np.polynomial.hermite.hermgauss(order)
    x /= np.sqrt(n*eps)
    weight /= np.sqrt(pi)
    # Use blocks of tensor quadrature points. Each pair (x1,x2)
    # receives the same independent imaginary displacement rule.
    x1, x2 = map(np.ravel, np.meshgrid(x, x))
    w1 = np.outer(weight, weight).ravel()
    check = False
    for i0 in range(0, len(x1), 16):
        I = slice(i0, i0+16)
        length = len(x1[I])
        r = np.column_stack([np.repeat(x1[I], len(x1)), np.repeat(x2[I], len(x2)),
                             np.tile(x1, length), np.tile(x2, length)])
        w = np.outer(w1[I], w1).ravel()
        y, H = hessian(r, dirs, L, D)
        R = r[:, :d]+1j*r[:, d:]
        Y = y[:, :d]+1j*y[:, d:]
        z = R + Y
        Wbar = (eps*R + Y).conj()
        J = np.linalg.det(B + (U @ H) @ U.conj().T)
        assert abs(J.imag).max() < 1e-12
        J = J.real
        assert J.min() >= eps**d - 1e-12
        assert np.max(np.log(J/eps**d)-np.trace(H, axis1=1, axis2=2)/eps) < 1e-12
        if not check:
            # Directly differentiate (z, Wbar) in four real coordinates,
            # divide by the undeformed (r, rbar) coordinate determinant.
            sl = slice(len(r)//2, len(r)//2 + 13)
            coords = r[sl]
            def image(A):
                Y0, _ = hessian(A, dirs, L, D)
                a = A[:, :d]+1j*A[:, d:]
                b = Y0[:, :d]+1j*Y0[:, d:]
                return np.hstack((a + b, (eps*a + b).conj()))
            h = 0.00005
            diff = np.array([(image(coords+h*v)-image(coords-h*v))/(2*h)
                             for v in np.eye(4)]).transpose(1, 2, 0)
            numerical = np.linalg.det(diff)/np.linalg.det(np.sqrt(2)*U)
            assert np.max(abs(numerical-J[sl])) < 1e-8
            check = True
        integrand = w*n*Wbar.prod(axis=1)*np.exp(
            -n*((z*Wbar).sum(axis=1)-eps*(r*r).sum(axis=1)))
        for j, (a, b) in enumerate(exponents):
            f = integrand * z[:, 0]**a * z[:, 1]**b
            actual[j] += np.sum(f*(J/eps**d))
            wrong[j] += np.sum(f)
    target = np.array([0.5 if e == (1, 1) else 0 for e in exponents])
    coeffs = np.array([complex(1-0.2*b, -0.11*a) for a, b in exponents])
    err = max(abs(actual-target).max(), abs(coeffs @ (actual-target)))
    return err, abs(wrong-target).max()


if __name__ == "__main__":
    print("rule order   max error   error with constant Jacobian")
    for order in [6, 10, 14, 18, 22, 34]:
        err, control = integrate(order=order, eps=0.57, L=1.2, D=0.48)
        print("%10d  %10.3g  %10.3g" % (order, err, control))
    assert err < 2e-8 and control > 0.005
