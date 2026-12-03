"""Check the accelerated solver against the independent Python RMF path."""

import numpy as np
import pytest

from EOSgenerators import RMF_EOS as RMF
from EOSgenerators import fastRMF_EoS as FastRMF
from TOVsolver.unit import dyn_cm_2, g_cm_3


@pytest.fixture
def theta():
    # Parameters used in the EOS example notebook.
    return np.array(
        [
            495.0 / 197.33, 3.96544, 3.86662,
            np.sqrt(107.5751), np.sqrt(182.3949), np.sqrt(206.4260),
            3.09114168 / 197.33, -0.00168015405, 0.024, 0.045,
        ]
    )


@pytest.mark.parametrize("rho", [0.08, 0.16, 0.48])
def test_compiled_residuals_match_standard_rmf(theta, rho):
    x = np.array(RMF.initial_values(0.01, theta))
    args = np.append(theta, rho)
    residuals = FastRMF.myfunc(x, args)

    assert np.all(np.isfinite(residuals))
    np.testing.assert_allclose(residuals, RMF.functie(x, args), rtol=1e-12)


@pytest.mark.parametrize("return_tag", [False, True])
def test_eos_matches_standard_rmf(theta, return_tag):
    eps_crust = np.array([1e14]) * g_cm_3
    pres_crust = np.array([1e31]) * dyn_cm_2
    expected = RMF.compute_EOS(eps_crust, pres_crust, theta, return_tag)
    actual = FastRMF.compute_EOS(eps_crust, pres_crust, theta, return_tag)

    assert np.all(np.isfinite(actual))
    assert np.shape(actual) == (8 if return_tag else 2, 103)
    # Finite-difference LM trajectories differ slightly with compiled arithmetic.
    np.testing.assert_allclose(actual, expected, rtol=1e-4, atol=1e-9)
    if return_tag:
        energy, pressure = FastRMF.compute_EOS(eps_crust, pres_crust, theta)
        np.testing.assert_allclose(actual[1], energy)
        np.testing.assert_allclose(actual[2], pressure)
        assert np.all((actual[7] >= 0) & (actual[7] <= 1))


@pytest.mark.parametrize("alpha", [0.0, 0.5])
def test_fixed_proton_fraction_matches_standard_rmf(theta, alpha):
    parameters = np.append(theta, alpha)
    expected = RMF.get_eos_alpha(parameters, single_point=0.16)
    actual = FastRMF.get_eos_alpha(parameters, single_point=0.16)

    assert np.all(np.isfinite(actual))
    np.testing.assert_allclose(actual, expected, rtol=1e-6, atol=1e-10)


def test_ddh_parameters_are_rejected(theta):
    invalid_theta = theta.astype(object)
    invalid_theta[3] = lambda rho: rho
    with pytest.raises(TypeError, match="length-10 numeric RMF theta"):
        FastRMF.compute_EOS(np.array([0.0]), np.array([0.0]), invalid_theta)
