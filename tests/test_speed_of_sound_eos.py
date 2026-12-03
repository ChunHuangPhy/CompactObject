import numpy as np
import pytest
from scipy.integrate import quad

from EOSgenerators.SpeedofSound_EOS import compute_EOS


def test_constant_sound_speed_integrates_to_a_linear_pressure_law():
    model = compute_EOS(.55, .01, 1 / 3)
    parameters = [0., 1., 1., 1., 1., 1 / 3]
    energy = np.geomspace(model.x_last, 60., 1000)
    pressure = model.cal_core_p(energy, parameters)
    np.testing.assert_allclose(pressure, model.y_last + (energy - model.x_last) / 3,
                               rtol=1e-13)


def test_clipped_sound_speed_has_monotone_pressure_and_matches_reference_quadrature():
    model = compute_EOS(.55, .01, .02)
    parameters = model.gen_a([.2, .2, .3, .4, .5])
    energy = np.geomspace(model.x_last, 60., 1000)
    cs2 = model.cs2(energy, parameters)
    pressure = model.cal_core_p(energy, parameters)
    assert cs2[0] == pytest.approx(model.dydx_last)
    assert np.all((cs2 >= 0) & (cs2 <= 1))
    assert np.all(np.diff(pressure) >= 0)
    expected, _ = quad(lambda x: float(model.cs2(x, parameters)),
                        model.x_last, energy[-1], epsabs=1e-8, limit=300)
    assert pressure[-1] == pytest.approx(model.y_last + expected, rel=2e-4)
    assert model.check_a(parameters)


def test_parameter_checks_reject_invalid_low_density_and_phase_transition_limits():
    model = compute_EOS(.55, .01, .02)
    assert not model.check_a([0., 1., 1., 1., 1., 1 / 3])
    model.enablePTcheck = True
    assert not model.check_a([0., 1., 1., 1., 1., .1])
