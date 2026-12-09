"""Unit tests of :mod:`laueorient.crystal`.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import numpy as np
import pytest

from conftest import data
from laueorient.crystal import Crystal, to_three_index

CELLS = {
    "cubic": ((5.43, 5.43, 5.43, 90, 90, 90), "F d -3 m"),
    "tetragonal": ((8.96, 8.96, 15.8, 90, 90, 90), "P 4/m n c"),
    "orthorhombic": ((4.1, 5.2, 7.3, 90, 90, 90), "P n m a"),
    "hexagonal": ((3.2, 3.2, 5.2, 90, 90, 120), "P 63/m m c"),
    "trigonal": ((4.9, 4.9, 13.9, 90, 90, 120), "R -3 m"),
    "monoclinic": ((5.1, 6.2, 7.3, 90, 104.5, 90), "P 1 21/c 1"),
    "triclinic": ((5.1, 6.2, 7.3, 81.0, 95.5, 102.0), "P -1"),
}


@pytest.mark.parametrize("system", sorted(CELLS))
def test_metric(system):
    cell, sg = CELLS[system]
    cr = Crystal.from_parameters(cell, sg)
    assert cr.crystal_system == system
    np.testing.assert_allclose(cr.A.T @ cr.B, np.eye(3), atol=1e-12)
    rng = np.random.default_rng(0)
    hkl = rng.integers(-6, 7, size=(50, 3))
    hkl = hkl[np.any(hkl != 0, axis=1)]
    d_gemmi = [cr.cell.calculate_d(list(map(int, x))) for x in hkl]
    np.testing.assert_allclose(cr.d_spacing(hkl), d_gemmi, rtol=1e-10)
    # direct lengths
    np.testing.assert_allclose(np.linalg.norm(cr.A, axis=0), cell[:3], rtol=1e-10)
    # hkl <-> cartesian round trip
    for kind in ("hkl", "uvw"):
        v = np.array([1.0, -2.0, 3.0])
        np.testing.assert_allclose(cr.from_cartesian(cr.to_cartesian(v, kind), kind), v)


def test_reciprocal_direct_duality():
    cr = Crystal.from_parameters(CELLS["triclinic"][0])
    # (hkl) plane normal is perpendicular to the lattice directions lying in the plane
    q = cr.to_cartesian([1, 1, 0], "hkl")
    assert abs(q @ cr.to_cartesian([1, -1, 0], "uvw")) < 1e-12
    assert abs(q @ cr.to_cartesian([0, 0, 1], "uvw")) < 1e-12


def test_miller_bravais():
    np.testing.assert_allclose(to_three_index([1, 0, -1, 0], "hkl"), [1, 0, 0])
    np.testing.assert_allclose(to_three_index([1, 1, -2, 3], "hkl"), [1, 1, 3])
    # [2 -1 -1 0] = a1 direction = [1 0 0]*3
    np.testing.assert_allclose(to_three_index([2, -1, -1, 0], "uvw"), [3, 0, 0])
    with pytest.raises(ValueError):
        to_three_index([1, 0, 0, 1], "hkl")
    with pytest.raises(ValueError):
        to_three_index([1, 0], "hkl")


def test_cif_reading_and_absences():
    si = Crystal.from_cif(data("Silicon_Si_9011998_Fd-3m_227.cif"))
    assert si.crystal_system == "cubic" and si.has_structure
    absent = si.systematically_absent(np.array([[2, 0, 0], [1, 1, 1], [2, 2, 0], [2, 2, 2]]))
    np.testing.assert_array_equal(absent, [True, False, False, False])
    f2 = si.structure_factor_squared(np.array([[1, 1, 1], [2, 2, 2], [2, 2, 0]]))
    assert f2[1] < 1e-10 * f2[0]            # (222): site extinction of the diamond structure
    assert f2[2] > 0.1 * f2[0]


def test_tetragonal_cif():
    apo = Crystal.from_cif(data("apophyllite-9000245.cif"))
    assert apo.crystal_system == "tetragonal"
    assert apo.spacegroup.number == 128


def test_bad_inputs():
    with pytest.raises(ValueError):
        Crystal.from_cif(data("HH-apo.cif"))           # malformed CIF
    with pytest.raises(FileNotFoundError):
        Crystal.from_cif(data("does-not-exist.cif"))
    with pytest.raises(ValueError):
        Crystal.from_parameters((1, 2, 3))
    with pytest.raises(ValueError):
        Crystal.from_parameters((1, 1, 1, 90, 90, 90), "not a group")
    with pytest.raises(RuntimeError):
        Crystal.from_parameters((1, 1, 1, 90, 90, 90)).structure_factor_squared([[1, 0, 0]])
