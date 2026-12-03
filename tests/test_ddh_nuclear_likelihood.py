import numpy as np
import pytest
from scipy.stats import norm

from InferenceWorkflow import DDH_Likelihood as module
from TOVsolver import unit


def test_nuclear_properties_match_an_analytic_energy_curve(ddh_theta, monkeypatch):
    rho0 = ddh_theta[-1]
    rho = np.linspace(.04, .45, 100)
    energy_snm = -16 + 230 / (18 * rho0**2) * (rho - rho0)**2
    symmetry = 32.5 + 60 / (3 * rho0) * (rho - rho0) - 100 / (18 * rho0**2) * (rho - rho0)**2

    def analytic_eos(theta):
        energy = energy_snm + (symmetry if theta[-1] == 0 else 0)
        return np.array([rho, rho * (939 + energy) / module.oneoverfm_MeV, np.zeros_like(rho)])

    monkeypatch.setattr(module.DDH, "compute_eos_alpha", analytic_eos)
    model = module.Likelihood(ddh_theta)
    expected_properties = {"de0": 0., "e0": -16., "k0": 230., "jsym0": 32.5, "lsym0": 60., "ksym0": -100.}
    for key, value in expected_properties.items():
        model.update_quantities(key, True)
        model.update_base(key, [value, 2., "g"])
    expected = len(expected_properties) * norm.logpdf(0., 0., 2.)
    assert model.compute_NMP() == pytest.approx(expected, abs=1e-7)
    model.update_base("e0", [-16., 2., "sg"])
    assert np.isfinite(model.compute_NMP())


def test_real_ddh_nuclear_properties_and_core_eos_are_finite(ddh_theta):
    model = module.Likelihood(ddh_theta)
    assert np.isfinite(model.compute_NMP())
    model.compute_eos()
    assert len(model.EoS[0]) == len(model.EoS[1])
    assert np.all(np.isfinite(model.EoS))
    assert np.all(np.diff(model.EoS[0]) > 0)


def test_mass_likelihood_caches_sequence_and_uses_solar_mass_and_km(ddh_theta, monkeypatch):
    model = module.Likelihood(ddh_theta)
    calls = []
    monkeypatch.setattr(model, "compute_eos", lambda: setattr(model, "EoS", [[1, 2], [1, 2]]))
    sequence = np.array([[1.5 * unit.Msun, 13 * unit.km], [2.1 * unit.Msun, 11 * unit.km]])
    monkeypatch.setattr(module.tov, "OutputMR", lambda *args: calls.append(args) or sequence)
    assert model.compute_MR() == pytest.approx(-np.logaddexp(0., -100.))
    assert model.compute_MR() == pytest.approx(-np.logaddexp(0., -100.))
    assert len(calls) == 1
    assert model.M_max == pytest.approx(2.1)
    assert model.R_max == pytest.approx(11.)


def test_empty_sequence_and_far_likelihood_tails_remain_finite(ddh_theta, monkeypatch):
    model = module.Likelihood(ddh_theta)
    monkeypatch.setattr(model, "compute_eos", lambda: setattr(model, "EoS", [[1, 2], [1, 2]]))
    monkeypatch.setattr(module.tov, "OutputMR", lambda *args: np.empty((0, 2)))
    assert model.compute_MR() == pytest.approx(-2000.)
    assert model.M_max == model.R_max == 0
    assert np.isfinite(model.super_gaussian("e0", 1e6))
    assert model.gaussian("e0", -16) == pytest.approx(norm.logpdf(-16, -16, .2))


def test_nonphysical_prior_draw_is_rejected_without_aborting_sampling(ddh_theta, monkeypatch):
    model = module.Likelihood(ddh_theta)
    monkeypatch.setattr(model, "compute_eos", lambda: setattr(model, "EoS", [[1, 2], [-1, 2]]))
    def unexpected(*args):
        pytest.fail("A nonphysical prior draw must not reach stellar integration")
    monkeypatch.setattr(module.tov, "OutputMR", unexpected)
    assert model.compute_MR() == -np.inf
    assert model.compute_MR() == -np.inf
