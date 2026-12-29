"""Optional NumPy search for a trial profile, independent of the exact verifier.

Print candidate JSON to stdout.  See notes/referee_square.md.  To try a
different mesh use the command line arguments and send the new JSON to
square_audit.py.  Floating point differences across libraries are harmless.
"""

import argparse
import json
import os
import sys
for name in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np


def trial(p, d):
    """Fit positive profiles on the p/2 axis and p diagonal patches."""
    assert p > 0 and not p % 2 and d > 0
    # Interpolation in the local coordinate u at the roots of T_(d+1).
    angle = np.pi * (np.arange(d + 1) + 0.5) / (d + 1)
    theta = np.cos(angle)
    interp = 2 * np.cos(np.outer(angle, np.arange(d + 1))) / (d + 1)
    interp[:, 0] /= 2
    basis = np.eye(d + 1)
    for j in range(2, d + 1):
        basis[j] = np.roll(2 * basis[j - 1], 1) - basis[j - 2]

    def powers(values):
        # Subtract a patch mean before changing to the power basis.
        u = values.reshape(-1, d + 1)
        poly = ((u - u[:, :1]) @ interp) @ basis
        poly[:, 0] += u[:, 0]
        return poly

    # On each line the integration variable has polynomial degree <= 3d
    # between consecutive profile breaks.  Sample the outer factor once.
    z, w = np.polynomial.legendre.leggauss((3 * d + 2) // 2)
    profile_knots = np.arange(-p, p + 1) / p
    samples, weights, offsets, is_diag = [], [], [], []
    length = 0
    for diag in (False, True):
        for j in range(p if diag else p // 2):
            for x in (j + 0.5 + theta / 2) / p:
                lo = x - 0.5 if diag else -0.5
                cuts = np.unique(np.clip(np.r_[
                    lo, 0.5, profile_knots, x + profile_knots,
                    (x + profile_knots) / 2 if diag else profile_knots - x
                ], lo, 0.5))
                radii = np.diff(cuts)[:, None] / 2
                y = (cuts[:-1, None] + radii * (1 + z)).ravel()
                coords = (y, y - x, 2 * y - x if diag else y + x)
                v = np.abs(np.array(coords)) * p
                patch = np.floor(v).astype(int)
                local = 2 * (v - patch) - 1
                patch[2 if diag else 1:] += p // 2
                samples.append((patch, local))
                weights.append((w * radii).ravel())
                offsets.append(length)
                is_diag.append(diag)
                length += len(y)

    patch = np.hstack([it[0] for it in samples])
    local = np.hstack([it[1] for it in samples])
    weights = np.concatenate(weights)
    base = np.array(is_diag, dtype=float)
    # Damped multiplicative update for the two balance equations.
    values = np.where(base == 1, 0.5, 2.0)
    residuals, updates = [], []
    for k in range(100):
        poly = powers(values)
        factors = poly[:, -1][patch]
        for order in range(d - 1, -1, -1):
            factors *= local
            factors += poly[:, order][patch]
        cells = weights * np.prod(factors, axis=0)
        rhs = values * (base + np.add.reduceat(cells, offsets))
        error = np.max(np.abs(rhs - 1))
        if k % 25 == 0:
            print(k, f"max collocation error {error:.3g}", file=sys.stderr)
        if error < 1.2e-15:
            break
        residual = np.log(rhs)
        update = np.log(values) - 0.42 * residual
        # Anderson acceleration over at most six previous iterates.
        if residuals:
            ds = residual - np.array(residuals)
            coeff = np.linalg.lstsq(ds.T, residual, rcond=1e-11)[0]
            values = np.exp(update + coeff @ (np.array(updates) - update))
        else:
            values = np.exp(update)
        residuals = residuals[-5:] + [residual]
        updates = updates[-5:] + [update]
    print(k, f"max collocation error {error:.3g}", file=sys.stderr)
    den = 1 << 80
    num = [[round(float(x) * den) for x in patch] for patch in poly]
    return dict(p=p, degree=d, denominator=den, axis=num[:p//2], slack=num[p//2:])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=int, default=16)
    parser.add_argument("--degree", type=int, default=14)
    args = parser.parse_args()
    print(json.dumps(trial(args.p, args.degree), indent=1))
