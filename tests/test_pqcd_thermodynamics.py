import numpy as np
import pytest

from InferenceWorkflow import pQCD as qcd
from InferenceWorkflow.Likelihood import ln_pQCD


@pytest.mark.parametrize("scale", [1., 2., 4.])
def test_pressure_density_energy_and_sound_speed_obey_thermodynamic_identities(scale):
    mu, step = 2.6, 1e-4
    pressure = qcd.pressure.py_func
    density = qcd.number_density.py_func
    dp_dmu = (pressure(mu + step, scale) - pressure(mu - step, scale)) / (2 * step)
    dn_dmu = (density(mu + step, scale) - density(mu - step, scale)) / (2 * step)
    number = density(mu, scale)
    assert number == pytest.approx(dp_dmu, rel=1e-4)
    assert qcd.n_dens_QCD.py_func(mu, scale) == pytest.approx(number)
    assert qcd.pressure_QCD.py_func(mu, scale) == pytest.approx(1000 * pressure(mu, scale))
    assert qcd.edens.py_func(mu, scale) == pytest.approx(mu * number - pressure(mu, scale))
    assert qcd.edens(mu, scale) == pytest.approx(qcd.edens.py_func(mu, scale))
    sound_speed = number / (mu * dn_dmu)
    assert 0 < sound_speed < 1
    assert qcd.speed2.py_func(mu, scale) == pytest.approx(sound_speed, rel=1e-4)
    assert qcd.speed2(mu, scale) == pytest.approx(sound_speed, rel=1e-4)
    assert qcd.speed2_QCD.py_func(mu, scale) == pytest.approx(sound_speed, rel=1e-4)
    assert qcd.number_density(mu, scale) == pytest.approx(number)
    assert qcd.pressure(mu, scale) == pytest.approx(pressure(mu, scale))
    assert qcd.edens(mu) == pytest.approx(qcd.edens(mu, 1.))


@pytest.mark.parametrize("scale", [1., 2., 4.])
def test_running_coupling_derivatives_match_finite_differences(scale):
    mu, step = 2.6, 1e-4
    derivative = (qcd.alpha_s.py_func(mu + step, scale) - qcd.alpha_s.py_func(mu - step, scale)) / (2 * step)
    second = (qcd.das_dmu.py_func(mu + step, scale) - qcd.das_dmu.py_func(mu - step, scale)) / (2 * step)
    assert qcd.das_dmu.py_func(mu, scale) == pytest.approx(derivative, rel=1e-4)
    assert qcd.d2as_dmu2.py_func(mu, scale) == pytest.approx(second, rel=1e-4)
    alpha = qcd.alpha_s(mu, scale)
    correction = lambda a: qcd.PNLO.py_func(a) + qcd.PNNLO.py_func(a, scale) + qcd.PN3LO.py_func(a)
    dp = (correction(alpha + step) - correction(alpha - step)) / (2 * step)
    d2p = (qcd.dp_das.py_func(alpha + step, scale) - qcd.dp_das.py_func(alpha - step, scale)) / (2 * step)
    assert qcd.dp_das.py_func(alpha, scale) == pytest.approx(dp, rel=1e-4)
    assert qcd.d2p_das2.py_func(alpha, scale) == pytest.approx(d2p, rel=1e-4)
    # Free massless quarks: P is proportional to mu^4.
    assert qcd.dpFD.py_func(mu) == pytest.approx(4 * qcd.pFD.py_func(mu) / mu)
    assert qcd.d2pFD.py_func(mu) == pytest.approx(12 * qcd.pFD.py_func(mu) / mu**2)


def test_causal_constraints_accept_a_qcd_segment_and_reject_excess_density():
    mu, scale = 1.8, 2.
    energy, pressure, density = qcd.edens(mu, scale), qcd.pressure(mu, scale), qcd.number_density(mu, scale)
    assert qcd.constraints.py_func(scale, energy, pressure, density)
    assert qcd.constraints(scale, energy, pressure, density)
    assert not qcd.constraints.py_func(scale, energy, pressure, 100 * density)
    eos = np.array([[density * .99, density * 1.01], [energy, energy], [pressure, pressure]])
    first = ln_pQCD(eos, rho_list=[density], points=64)
    assert np.isfinite(first) and first <= 0
    assert first == ln_pQCD(eos, rho_list=[density], points=64)
    rejected = eos.copy()
    rejected[1] = 1e4
    assert ln_pQCD(rejected, rho_list=[density], points=32) == -np.inf
