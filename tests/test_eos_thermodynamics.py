import numpy as np
import pytest
from scipy.interpolate import CubicSpline

from EOSgenerators import MITbag_EOS, RMF_EOS, Strangeon_EOS, fastRMF_EoS
from TOVsolver import main, unit


@pytest.mark.parametrize("bag", [50., 80.])
def test_mit_bag_eos_has_zero_surface_pressure_and_conformal_sound_speed(bag):
    energy, pressure = MITbag_EOS.MITbag_compute_EOS(bag)
    assert energy[0] == pytest.approx(4 * bag * unit.MeV / unit.fm**3)
    assert pressure[0] == pytest.approx(0, abs=1e-12)
    np.testing.assert_allclose(3 * pressure, energy - energy[0], rtol=1e-12, atol=1e-12)
    assert np.all(np.diff(energy) > 0)


@pytest.mark.parametrize("quarks", [9, 18, 24])
def test_strangeon_pressure_matches_energy_derivative_and_surface_condition(quarks):
    theta = [quarks, 50., .24]
    surface_density = 3 * theta[2] / quarks
    density = np.linspace(surface_density, 3 * surface_density, 20)
    step = density * 1e-5
    energy, pressure = Strangeon_EOS.compute_EOS(density, theta)
    upper, _ = Strangeon_EOS.compute_EOS(density + step, theta)
    lower, _ = Strangeon_EOS.compute_EOS(density - step, theta)
    expected = density * (upper - lower) / (2 * step) - energy
    np.testing.assert_allclose(pressure[1:], expected[1:], rtol=1e-7)
    assert pressure[0] == pytest.approx(0, abs=1e-10)
    assert np.all(energy > 0) and np.all(np.diff(pressure) > 0)


@pytest.mark.parametrize("fraction", [0., .5])
@pytest.mark.parametrize("solver", [RMF_EOS, fastRMF_EoS], ids=["standard", "numba"])
def test_rmf_fixed_composition_table_obeys_zero_temperature_thermodynamics(rmf_theta, fraction, solver):
    rho, energy, pressure = solver.get_eos_alpha(np.append(rmf_theta, fraction))
    assert len(rho) == len(energy) == len(pressure) == 125
    assert np.all(np.isfinite([rho, energy, pressure]))
    expected = rho * CubicSpline(rho, energy).derivative()(rho) - energy
    # Allow the legacy rounded cgs conversion factors; cubic differentiation
    # avoids the larger truncation error of a two-point finite difference.
    mask = (rho > .2) & (rho < .7)
    np.testing.assert_allclose(pressure[mask], expected[mask], rtol=.003)


@pytest.mark.parametrize("solver", [RMF_EOS, fastRMF_EoS], ids=["standard", "numba"])
def test_beta_equilibrium_rows_obey_thermodynamics_at_the_reported_density(rmf_theta, solver):
    table = solver.compute_EOS(np.array([1e14]) * unit.g_cm_3,
                               np.array([1e31]) * unit.dyn_cm_2,
                               rmf_theta, return_tag=True)
    rho, energy, pressure = table[:3]
    expected = rho * CubicSpline(rho, energy).derivative()(rho) - energy
    mask = (rho > .3) & (rho < .8)
    np.testing.assert_allclose(pressure[mask], expected[mask], rtol=.005)


def test_speed_of_sound_for_a_linear_relativistic_eos():
    energy = np.geomspace(1e15, 1e16, 50) * unit.g_cm_3
    pressure = energy / 3
    cs2, density = main.OutputC_s("", energy, pressure)
    assert len(cs2) == len(density) == 49
    # c=3e10 is used by the natural-unit definitions, versus the measured c in
    # the cgs constants; the resulting conversion difference is below 0.2%.
    np.testing.assert_allclose(cs2, 1 / 3, rtol=.002)


@pytest.mark.parametrize("theta", [np.ones(9), np.ones(11), np.ones((2, 5))])
def test_rmf_rejects_parameter_vectors_with_wrong_shape(theta):
    with pytest.raises(TypeError, match="length-10 numeric RMF theta"):
        RMF_EOS.compute_EOS(np.array([0.]), np.array([0.]), theta)
