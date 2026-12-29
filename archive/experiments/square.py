"""Classical queens. Evaluate the finite formula and compare the observed counts.

Uses the reported counts in https://oeis.org/A000170 as of 2026-12-29.
These data do not enter either numerical prediction. All other calculations
in this file are floating point and have no role in proving an asymptotic.
"""
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import argparse
import math
import numpy as np


REPORTED = (
    1, 1, 0, 0, 2, 10, 4, 40, 92, 352, 724, 2680, 14200, 73712,
    365596, 2279184, 14772512, 95815104, 666090624, 4968057848,
    39029188884, 314666222712, 2691008701644, 24233937684440,
    227514171973736, 2207893435808352, 22317699616364044,
    234907967154122528, 2564269152506723832, 28898919943828158328,
    337398182595093939472,
)


def balance(n):
    """Damped multiplicative iteration, checking both stationarity equations."""
    i, j = np.indices((n, n), dtype=np.int32)
    d, t = i - j + (n - 1), i + j
    a = np.full(n, 2.0)
    s = np.full(2*n-1, 0.5)
    for _ in range(4000):
        w = a[:, None] * a[None, :] * s[d] * s[t] / n
        row = w.sum(axis=1)
        diag = np.bincount(d.ravel(), weights=w.ravel()) + s
        err = max(abs(row-1).max(), abs(diag-1).max())
        if err < 2e-14:
            assert abs(w.sum(axis=0)-1).max() < 1e-13
            assert abs(np.bincount(t.ravel(),weights=w.ravel())+s-1).max() < 1e-13
            return a, s, w, (i, j, d, t)
        a /= row**0.38
        s /= diag**0.38
        a = (a+a[::-1])/2
        s = (s+s[::-1])/2
    raise ValueError("Balancing stopped with residual %g" % err)


def square(n):
    a, s, w, labels = balance(n)
    sizes = [n,n,2*n-1,2*n-1]
    starts = np.cumsum([0]+sizes)
    mat = np.eye(starts[-1])
    for k, x in enumerate(labels):
        for l, y in enumerate(labels):
            if k != l:
                mat[starts[k]+x, starts[l]+y] = w
        sub = slice(starts[k], starts[k+1])
        mat[sub,sub] += 1/sizes[k]
        if k>=2:
            mat[sub,sub] -= np.outer(s, s)/(n-1)
    b = np.concatenate((np.ones(2*n), 1-s, 1-s))
    mat -= np.outer(b,b)/n
    for i in range(4):
        sub = slice(starts[i], starts[i+1])
        res = mat[:,sub].sum(axis=1)
        res[sub] -= 1
        assert abs(res).max() < 2e-12
    logdet = 2*np.log(np.diag(np.linalg.cholesky(mat))).sum()
    second = (w*w).sum()
    alpha = 3+2*(np.log(a).sum()+np.log(s).sum())/n
    C = 2*math.exp(-1.5*second-logdet/2)
    return alpha, C, second, logdet, a.min(), a.max(), s.min(), s.max()


def pi_log(n):
    return math.lgamma(n+1) - n*math.log(n)


def predicted(n, alpha, C):
    # n! (pi_{2n-1} / pi_{n-1})^2 exp(-(alpha_n-3)n) C_n / 2
    return (math.lgamma(n+1)+2*(pi_log(2*n-1)-pi_log(n-1))
            -(alpha-3)*n+math.log(C/2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scale', type=int, default=48,
                   help='finest grid has 4 times this many rows')
    args = p.parse_args()
    grids = [square(i*args.scale) for i in (1,2,4)]
    print("n alpha_n C_n D2_n logdet_n min(a) max(a) min(s) max(s)")
    for i, grid in zip((1,2,4), grids):
        print(i*args.scale, *(f"{v:.11f}" for v in grid))
    # Illustrative extrapolations only. The two mesh sizes are used to
    # remove a 1/n^2 term for alpha and a possible 1/n term for C.
    alpha = (4*grids[2][0]-grids[1][0])/3
    C = 2*grids[2][1]-grids[1][1]
    print(f"estimated alpha {alpha:.12f} C {C:.10f}")
    print("n observed finite_ratio limit_ratio observed_C")
    for n, obs in enumerate(REPORTED):
        if n<4:
            continue
        logq = math.log(obs)
        approx = predicted(n, *square(n)[:2])
        ratio = math.exp(logq-math.lgamma(n+1)+(alpha-1)*n)
        print(n,obs,f"{math.exp(logq-approx):.9f}",f"{ratio/C:.9f}",f"{ratio:.9f}")


if __name__ == "__main__":
    main()
