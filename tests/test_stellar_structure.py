"""Analytic and independently integrated reference solutions for stellar structure."""

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from TOVsolver import main, solver_code as solver, unit


@pytest.mark.parametrize("pressure_ratio", [0.05, 0.2, 0.5])
def test_uniform_density_star_matches_schwarzschild_interior_solution(pressure_ratio):
    # For uniform energy density, Pc/e = (1-s)/(3s-1), s=sqrt(1-2M/R).
    energy = 1e15 * 6.67428e-8 / (3e10)**2 / unit.cm**2
    compactness = 0.5 * (1 - ((1 + pressure_ratio) / (1 + 3 * pressure_ratio))**2)
    radius = np.sqrt(3 * compactness / (4 * np.pi * energy))
    mass = compactness * radius / unit.G
    central_pressure = pressure_ratio * energy
    actual_mass, actual_radius = solver.solveTOV(
        energy, central_pressure * 1e-8,
        lambda density: central_pressure, lambda pressure: energy,
    )
    assert actual_mass == pytest.approx(mass, rel=1e-4)
    assert actual_radius == pytest.approx(radius, rel=1e-4)


def _polytrope_reference(central_density, surface_pressure):
    """Integrate in dimensionless cgs scales with DOP853 and a surface event."""
    grav, light, length = 6.67428e-8, 3e10, 1e6
    scale = grav / light**4 * length**2
    pc = 1e5 * central_density**2 * scale
    p_surface = surface_pressure * scale

    def density_from_pressure(p):
        return np.sqrt(max(p, p_surface) / scale / 1e5) * grav / light**2 * length**2

    def equations(r, state):
        p, mass = state
        energy = density_from_pressure(p)
        return [-(energy + p) * (mass + 4 * np.pi * r**3 * p) / (r * (r - 2 * mass)),
                4 * np.pi * r**2 * energy]

    def surface(r, state):
        return state[0] - p_surface

    surface.terminal = True
    surface.direction = -1
    r0 = 1e-6
    initial_mass = 4 * np.pi * density_from_pressure(pc) * r0**3 / 3
    result = solve_ivp(equations, [r0, 3], [pc, initial_mass], method="DOP853",
                       events=surface, rtol=1e-10, atol=1e-12, max_step=0.02)
    assert result.success and result.t_events[0].size == 1
    radius = result.t_events[0][0] * length
    mass = result.y_events[0][0, 1] * length * light**2 / grav
    return mass * unit.g, radius * unit.cm


@pytest.mark.parametrize("central_density", [5e14, 1e15, 2e15])
def test_tidal_tov_mass_radius_matches_independent_integrator(polytropic_eos, central_density):
    density, pressure = polytropic_eos
    expected_mass, expected_radius = _polytrope_reference(
        central_density, pressure[20] / unit.dyn_cm_2)
    mass, radius, tidal = solver.solveTOV_tidal(central_density * unit.g_cm_3, density, pressure)
    assert mass == pytest.approx(expected_mass, rel=0.003)
    assert radius == pytest.approx(expected_radius, rel=0.003)
    assert np.isfinite(tidal) and tidal > 0


def test_outputmr_integrates_a_real_eos_in_the_documented_units(polytropic_eos):
    density, pressure = polytropic_eos
    central = np.array([5e14, 1e15, 2e15])
    actual = main.OutputMR("", density, pressure, central * unit.g_cm_3)
    expected = [_polytrope_reference(rho, pressure[20] / unit.dyn_cm_2) for rho in central]
    np.testing.assert_allclose(actual, expected, rtol=0.003)


@pytest.mark.parametrize("p", [0.1, 1.5, 32.0])
def test_adiabatic_index_uses_correct_interpolation_and_extrapolation(p):
    energy = np.array([1., 2., 4.])
    pressure = energy**2
    if p < pressure[0]:
        interpolated_energy = energy[0] * (p / pressure[0])**(3 / 5)
        gamma = 5 / 3
    elif p > pressure[-1]:
        interpolated_energy = energy[-1] * (p / pressure[-1])**(3 / 5)
        gamma = 5 / 3
    else:
        interpolated_energy = np.sqrt(p)
        gamma = 2
    assert solver.pressure_adind(p, energy, pressure) == pytest.approx(
        gamma * (interpolated_energy + p) / interpolated_energy)


def test_chirp_mass_inversion_recovers_both_component_masses():
    m1 = np.array([1.1, 1.4, 2.0])
    m2 = np.array([1.3, 1.4, 1.2])
    chirp = (m1 * m2)**(3 / 5) / (m1 + m2)**(1 / 5)
    np.testing.assert_allclose(solver.m1_from_mc_m2(chirp, m2), m1, rtol=1e-12)


def test_tidal_equations_share_the_mass_and_pressure_derivatives():
    inverse = lambda pressure: 2e-4
    y = [1e-5, 0.1, 2., 0.3]
    derivatives = solver.TOV_def(2., y, inverse, 2.)
    np.testing.assert_allclose(derivatives[:2], solver.TOV(2., y[:2], inverse))
    assert derivatives[2] == y[3]
    assert np.all(np.isfinite(derivatives))
    deformability = solver.tidal_deformability(0.8, 0.2, 2.)
    assert deformability > 0
    assert solver.tidal_deformability(0.8, 2., 20.) == pytest.approx(deformability)
