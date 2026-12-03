import importlib

import numpy as np
import pytest

from TOVsolver import unit


module = importlib.import_module("TOVsolver.maximum_central_density")


@pytest.mark.parametrize("peak", [14.0, 14.08, 14.6, 15.45, 15.92, 16.0])
def test_peak_search_finds_known_maximum_and_matching_radius(monkeypatch, peak):
    evaluations = []

    def sequence(filename, energy, pressure, central):
        assert len(evaluations) < 120, "The peak search must converge"
        log_rho = np.log10(central[0] / unit.g_cm_3)
        evaluations.append(log_rho)
        mass = 2.5 - (log_rho - peak)**2 / 4
        radius = 12.0 - (log_rho - 14)
        return np.array([[mass * unit.Msun, radius * unit.km]])

    monkeypatch.setattr(module, "OutputMR", sequence)
    density, mass, radius = module.maximum_central_density(
        [1, 2], [1, 2], rho_lo=1e14 * unit.g_cm_3, rho_up=1e16 * unit.g_cm_3,
        tol_for_mass=1e-8, tol_for_rho=1e-8,
    )
    assert np.log10(density) == pytest.approx(peak, abs=0.001)
    assert mass == pytest.approx(2.5, abs=1e-6)
    assert radius == pytest.approx(12 - (np.log10(density) - 14), abs=1e-9)


def test_misspelled_import_is_only_a_compatibility_alias():
    legacy = importlib.import_module("TOVsolver.maxium_central_density")
    assert legacy.maxium_central_density is module.maximum_central_density
    assert legacy.maximum_central_density is module.maximum_central_density


@pytest.mark.parametrize("bounds", [(0., 1.), (2., 1.), (1., np.inf)])
def test_invalid_bounds_fail_before_integration(bounds):
    with pytest.raises(ValueError, match="bounds"):
        module.maximum_central_density([1, 2], [1, 2], rho_lo=bounds[0], rho_up=bounds[1])


def test_empty_sequence_gives_a_clear_error(monkeypatch):
    monkeypatch.setattr(module, "OutputMR", lambda *args: np.empty((0, 2)))
    with pytest.raises(ValueError, match="No stellar solution"):
        module.maximum_central_density([1, 2], [1, 2])


def test_nonfinite_stellar_solution_is_rejected(monkeypatch):
    monkeypatch.setattr(module, "OutputMR", lambda *args: np.array([[np.nan, unit.km]]))
    with pytest.raises(ValueError, match="finite and positive"):
        module.maximum_central_density([1, 2], [1, 2])


def test_search_agrees_with_a_real_stellar_sequence(polytropic_eos):
    density, pressure = polytropic_eos
    central_grid = np.geomspace(5e14, 4e15, 15) * unit.g_cm_3
    reference = module.OutputMR("", density, pressure, central_grid)
    rho, mass, radius = module.maximum_central_density(
        density, pressure, rho_lo=central_grid[0], rho_up=central_grid[-1], tol_for_mass=1e-4)
    assert mass >= np.max(reference[:, 0] / unit.Msun) * .999
    point = module.OutputMR("", density, pressure, [rho * unit.g_cm_3])[0]
    np.testing.assert_allclose([mass, radius], point / [unit.Msun, unit.km], rtol=1e-12)
