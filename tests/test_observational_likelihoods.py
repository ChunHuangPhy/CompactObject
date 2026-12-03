from types import SimpleNamespace

import numpy as np
import pytest
from scipy.stats import gaussian_kde, norm

from InferenceWorkflow import Likelihood as likelihood
from TOVsolver import unit


@pytest.fixture
def mr(monkeypatch):
    point = np.array([[1.4 * unit.Msun, 12 * unit.km]])
    monkeypatch.setattr(likelihood.main, "OutputMR", lambda *args: point)
    return point


def test_mass_radius_gaussian_matches_independent_normal_densities(mr):
    observation = [1.5, 11., 0.2, 0.7]
    expected = norm.logpdf(1.4, 1.5, 0.2) + norm.logpdf(12., 11., 0.7)
    assert likelihood.MRlikihood_Gaussian([1, 2], [1, 2], observation, 15.) == pytest.approx(expected)


def test_poor_mass_radius_fit_stays_finite_in_log_space(mr):
    actual = likelihood.MRlikihood_Gaussian([1, 2], [1, 2], [100., 100., .01, .01], 15.)
    assert np.isfinite(actual) and actual < -1e6


def test_mass_only_likelihood_checks_lower_bound_and_gaussian_normalization(mr):
    assert likelihood.Masslikihood_Gaussian([1, 2], [1, 2], [1.3, .1], 15.) == 0
    assert likelihood.Masslikihood_Gaussian([1, 2], [1, 2], [2., .1], 15.) == pytest.approx(norm.logpdf(1.4, 2., .1))


def test_mr_kernel_uses_radius_km_mass_msun_and_stable_logpdf(mr):
    rng = np.random.default_rng(117)
    kernel = gaussian_kde(np.vstack([rng.normal(12, 1, 100), rng.normal(1.4, .2, 100)]))
    assert likelihood.MRlikihood_kernel([1, 2], [1, 2], kernel, 15.) == pytest.approx(kernel.logpdf([12, 1.4]).item())
    tail = gaussian_kde(np.vstack([rng.normal(1000, 1, 100), rng.normal(100, .2, 100)]))
    assert np.isfinite(likelihood.MRlikihood_kernel([1, 2], [1, 2], tail, 15.))


@pytest.mark.parametrize("density,energy,pressure", [
    (0., [1, 2], [1, 2]), (15., [2, 1], [1, 2]), (15., [1, 2], [2, 1]),
])
def test_invalid_samples_are_rejected_before_stellar_integration(monkeypatch, density, energy, pressure):
    def unexpected(*args):
        pytest.fail("Invalid EOS samples must not reach the TOV solver")
    monkeypatch.setattr(likelihood.main, "OutputMR", unexpected)
    assert likelihood.MRlikihood_Gaussian(energy, pressure, [1.4, 12, .1, 1], density) == -1e101
    assert likelihood.Masslikihood_Gaussian(energy, pressure, [1.4, .1], density) == -1e101
    assert likelihood.MRlikihood_kernel(energy, pressure, None, density) == -1e101
    assert likelihood.TidalLikihood_kernel(energy, pressure, None, density) == -1e101


def test_empty_stellar_sequences_and_zero_kernel_density_are_rejected(monkeypatch):
    monkeypatch.setattr(likelihood.main, "OutputMR", lambda *args: np.empty((0, 2)))
    assert likelihood.MRlikihood_Gaussian([1, 2], [1, 2], [1.4, 12, .1, 1], 15.) == -1e101
    monkeypatch.setattr(likelihood.main, "OutputMR", lambda *args: np.array([[unit.Msun, 12 * unit.km]]))
    for density, expected in [(0., -1e101), (.25, np.log(.25))]:
        kernel = SimpleNamespace(evaluate=lambda point: np.array([density]))
        assert likelihood.MRlikihood_kernel([1, 2], [1, 2], kernel, 15.) == pytest.approx(expected)


def test_tidal_kernel_uses_consistent_component_mass_units(monkeypatch):
    chirp_mass = 1.4 / 2**.2
    chirp = SimpleNamespace(resample=lambda n: np.array([[chirp_mass]]))
    monkeypatch.setattr(likelihood.main, "OutputMRTpoint", lambda *args: np.array([[12 * unit.km, 1.4 * unit.Msun, 400.]]))
    line = np.column_stack([np.ones(3) * 12 * unit.km,
                            np.array([1.2, 1.4, 1.6]) * unit.Msun, [600., 400., 250.]])
    monkeypatch.setattr(likelihood.main, "OutputMRT", lambda *args: line)
    points = []
    kernel = SimpleNamespace(logpdf=lambda point: points.append(point) or np.array([-3.]))
    assert likelihood.TidalLikihood_kernel([1, 2], [1, 2], (kernel, chirp), 15.) == -3.
    np.testing.assert_allclose(points[0], [chirp_mass, 1., 400., 400.], rtol=1e-12)
    monkeypatch.setattr(likelihood.main, "OutputMRTpoint", lambda *args: np.empty((0, 3)))
    assert likelihood.TidalLikihood_kernel([1, 2], [1, 2], (kernel, chirp), 15.) == -1e101


@pytest.mark.parametrize("chirp_mass", [0., 3.])
def test_tidal_kernel_rejects_invalid_or_unavailable_companion_mass(monkeypatch, chirp_mass):
    chirp = SimpleNamespace(resample=lambda n: np.array([[chirp_mass]]))
    monkeypatch.setattr(likelihood.main, "OutputMRTpoint", lambda *args: np.array([[12 * unit.km, 1.4 * unit.Msun, 400.]]))
    monkeypatch.setattr(likelihood.main, "OutputMRT", lambda *args: np.array([
        [12 * unit.km, 1.2 * unit.Msun, 600.], [11 * unit.km, 1.6 * unit.Msun, 250.]]))
    assert likelihood.TidalLikihood_kernel([1, 2], [1, 2], (None, chirp), 15.) == -1e101


def test_chieft_gaussian_energy_and_pressure_match_reference_normal_densities():
    rho = np.array([.08, .12, .16])
    energy = np.array([8.90713476783698, 12.3640996602492, 16.1183465458664])
    energy_sigma = np.array([1.64779161947911, 2.36976217440553, 3.98357870894679])
    pressure = np.array([.505714285714279, 1.24142857142857, 2.4857142857143])
    pressure_sigma = np.array([.097142857142855, .304285714285714, .691428571428572])
    eos = np.array([rho, rho * (939 + energy), pressure])
    assert likelihood.chiEFT_PNM(eos) == pytest.approx(np.sum(norm.logpdf(energy, energy, energy_sigma)))
    assert likelihood.chiEFT_PNM(eos, contraint_quantity="p") == pytest.approx(np.sum(norm.logpdf(pressure, pressure, pressure_sigma)))
    eos[1] *= 100
    assert np.isfinite(likelihood.chiEFT_PNM(eos, type="Super Gaussian"))
