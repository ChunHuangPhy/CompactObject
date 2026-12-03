"""Locate a maximum-mass point on a bounded stellar sequence."""

import numpy as np

from TOVsolver import unit
from TOVsolver.main import OutputMR


def maximum_central_density(energy_density, pressure,
                            rho_lo=10**14.3 * unit.g_cm_3,
                            rho_up=10**15.6 * unit.g_cm_3,
                            tol_for_mass=1e-3, tol_for_rho=1e-7,
                            threshold_R=40 * unit.km):
    """Refine a five-point logarithmic density bracket around its largest mass.

    EOS arrays and input density bounds use the package's natural units.
    Return ``(central_density [g/cm^3], mass [Msun], radius [km])`` for
    the same stellar solution. The search stops when the local mass variation
    or relative density bracket width reaches its requested tolerance.

    The initial five-point scan selects the bracket to refine; this is not an
    exhaustive search for arbitrarily narrow or disconnected stable branches.
    ``threshold_R`` retains the early exit for an unphysically large radius.
    Invalid bounds, tolerances, or stellar solutions raise ``ValueError``.
    """
    settings = np.array([rho_lo, rho_up, tol_for_mass, tol_for_rho, threshold_R])
    if not np.all(np.isfinite(settings)) or np.any(settings <= 0) or rho_lo >= rho_up:
        raise ValueError("Density bounds must be positive and ordered; tolerances and radius must be positive")

    solutions = {}

    def solve(rho):
        if rho not in solutions:
            sequence = np.asarray(OutputMR("", energy_density, pressure, [rho]), dtype=float)
            if sequence.ndim != 2 or sequence.shape[0] == 0 or sequence.shape[1] < 2:
                raise ValueError("No stellar solution at the requested central density")
            mass, radius = sequence[0, :2]
            if not np.all(np.isfinite([mass, radius])) or mass <= 0 or radius <= 0:
                raise ValueError("Stellar mass and radius must be finite and positive")
            solutions[rho] = (mass, radius)
        return solutions[rho]

    rhos = np.geomspace(rho_lo, rho_up, 5)
    # Each refinement at least halves the logarithmic bracket. The cap also
    # bounds work for tolerances smaller than floating-point resolution.
    for _ in range(128):
        masses = np.array([solve(rho)[0] for rho in rhos])
        best = int(np.argmax(masses))
        density = rhos[best]
        mass, radius = solve(density)
        left, right = max(0, best - 1), min(len(rhos) - 1, best + 1)
        local_masses = masses[left:right + 1]
        if (radius > threshold_R
                or np.ptp(local_masses) <= tol_for_mass * mass
                or rhos[right] - rhos[left] <= tol_for_rho * rhos[left]):
            break
        refined = np.geomspace(rhos[left], rhos[right], 5)
        if np.array_equal(refined, rhos):
            break
        rhos = refined

    return density / unit.g_cm_3, mass / unit.Msun, radius / unit.km
