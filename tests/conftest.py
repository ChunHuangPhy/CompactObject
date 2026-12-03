import numpy as np
import pytest

from TOVsolver import unit


@pytest.fixture
def rmf_theta():
    return np.array([495 / 197.33, 3.96544, 3.86662,
                     np.sqrt(107.5751), np.sqrt(182.3949), np.sqrt(206.4260),
                     3.09114168 / 197.33, -.00168015405, .024, .045])


@pytest.fixture
def polytropic_eos():
    """P = K rho^2, tabulated in the package's natural units."""
    density = np.geomspace(1e6, 1e16, 300) * unit.g_cm_3
    pressure = 1e5 * (density / unit.g_cm_3) ** 2 * unit.dyn_cm_2
    return density, pressure


@pytest.fixture
def ddh_theta():
    from EOSgenerators import RMF_DDH as DDH

    couplings = DDH.Function(type="Typel99")
    return np.array([550 / 197.33, 783 / 197.33, 763 / 197.33,
                     *couplings, 0.153], dtype=object)
