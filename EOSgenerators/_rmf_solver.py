"""Shared solver control for fixed-composition RMF field equations."""

import numpy as np
from scipy import optimize


def solve_fields_alpha(fields, initial, parameters, tol=None):
    if parameters[-2] == 0.5:
        # Isospin symmetry fixes rho_03 to zero. Solving its squared zero
        # residual as a third variable makes MINPACK's covariance singular.
        def symmetric_fields(x):
            return np.asarray(fields(np.array([x[0], x[1], 0.]), parameters))[:2]

        solution = optimize.root(symmetric_fields, initial[:2], method="lm", tol=tol)
        return np.array([*solution.x, 0.])
    return optimize.root(fields, initial, args=(parameters,), method="lm", tol=tol).x
