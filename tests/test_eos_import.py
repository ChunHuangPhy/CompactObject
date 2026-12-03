import numpy as np
import pytest

from TOVsolver import EoS_import as eos
from TOVsolver import constant, unit


def test_array_import_preserves_natural_units(polytropic_eos):
    density, pressure = polytropic_eos
    actual = eos.EOS_import(density=density, pressure=pressure)
    np.testing.assert_array_equal(actual, [density, pressure])


def test_csv_import_converts_geometric_units_and_matches_array_input(tmp_path, polytropic_eos):
    density, pressure = polytropic_eos
    geometric = np.column_stack([
        density / unit.g_cm_3 * constant.G / constant.c**2,
        pressure / unit.dyn_cm_2 * constant.G / constant.c**4,
    ])
    path = tmp_path / "eos.csv"
    np.savetxt(path, geometric, delimiter=",")
    np.testing.assert_allclose(eos.file_read(path), geometric.T)
    np.testing.assert_allclose(eos.EOS_import(path), [density, pressure], rtol=1e-14)


@pytest.mark.parametrize("density,pressure", [
    ([1, 1, 2], [1, 2, 3]),
    ([1, 3, 2], [1, 2, 3]),
    ([1, 2, 3], [1, 3, 2]),
    ([1, 2], [1]),
    ([1, np.nan], [1, 2]),
    ([1, 2], [1, np.inf]),
    ([1], [1]),
    ([[1, 2]], [[1, 2]]),
    ([-1, 1], [1, 2]),
    ([1, 2], [-1, 2]),
])
def test_invalid_eos_is_rejected_without_divide_by_zero(density, pressure):
    with pytest.raises(ValueError):
        eos.EOS_import(density=density, pressure=pressure)


def test_constant_pressure_segment_is_allowed():
    # A first-order phase transition can have increasing density at fixed pressure.
    density, pressure = eos.EOS_check([1, 2, 3], [1, 1, 2])
    np.testing.assert_array_equal(density, [1, 2, 3])
    np.testing.assert_array_equal(pressure, [1, 1, 2])
