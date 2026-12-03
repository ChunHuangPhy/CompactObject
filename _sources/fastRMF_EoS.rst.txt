.. _Fast_RMF_EOS:

RMF EOS solver (numba speed up version)
========================================

Functions to compute RMF Equation of state from given parameters. (numba speed up)

This module uses SciPy's Levenberg–Marquardt solver with Numba-compiled
residual and thermodynamic calculations. SciPy and Numba are included in the
standard installation; no additional solver package is required. See
:ref:`fastrmf-installation` for an import check and first-call timing notes.
