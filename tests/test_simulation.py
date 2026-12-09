"""Unit tests of :mod:`laueorient.simulation`.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import numpy as np
import pytest
from scipy.spatial import cKDTree

from conftest import data
from laueorient.crystal import Crystal
from laueorient.simulation import LaueSimulator, nearest_integer_direction

YBGG = data("icsd_YbGG_23851.cif")


def _rotated(spots, angle_deg):
    c, s = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
    return np.column_stack((c * spots.x - s * spots.y, s * spots.x + c * spots.y))


def assert_symmetric(spots, angle_deg, tol=1e-6):
    """Pattern invariant under a rotation about the beam (spots and intensities)."""
    xy = np.column_stack((spots.x, spots.y))
    dist, idx = cKDTree(xy).query(_rotated(spots, angle_deg))
    inner = np.hypot(spots.x, spots.y) < 80     # away from the detector edges
    assert inner.sum() > 10
    assert dist[inner].max() < tol
    np.testing.assert_allclose(spots.intensity[idx][inner], spots.intensity[inner], rtol=1e-6)


# --------------------------------------------------------------- regression v0
@pytest.mark.parametrize("tag,U,W,rot,d", [
    ("a", [1, -1, 0], [1, 1, 1], (0.4, 0.4, 0.4), 45.53),
    ("b", [1, 1, -2], [1, 1, 1], (1.6, -0.2, 0.2), 42.3),
    ("c", [1, 1, -2], [1, 1, 1], (10.0, -7.0, 13.0), 45.0)])
def test_regression_against_version_0(tag, U, W, rot, d):
    """Same spot positions as the validated cubic version 0 (eulerrotationslib)."""
    base = np.load(data("baseline_v0_YbGG.npz"))
    old_xy, old_I = base[tag + "_xy"].T, base[tag + "_I"]
    sim = LaueSimulator(Crystal.from_cif(YBGG), U, W)
    sp = sim.spots(rot, d)
    new_xy = np.column_stack((sp.x, sp.y))
    d_new, _ = cKDTree(old_xy).query(new_xy)
    assert d_new.max() < 1e-8                       # every new spot existed in v0
    d_old, _ = cKDTree(new_xy).query(old_xy[old_I > 0])
    assert d_old.max() < 1e-8                       # every positive v0 spot is kept


def test_central_spot_and_axes():
    sim = LaueSimulator(Crystal.from_cif(YBGG), [1, -1, 0], [1, 1, 1])
    sp = sim.spots((0, 0, 0), 45)
    # U along +k_i: the planes reflecting back are -U
    np.testing.assert_array_equal(sp.central["hkl"], [-1, 1, 0])
    assert sp.central["angle"] < 1e-6 and abs(sp.central["x"]) < 1e-9
    axes = sim.lab_axes((0, 0, 0))
    np.testing.assert_array_equal(axes["beam"]["nearest"], [1, -1, 0])
    np.testing.assert_array_equal(axes["vertical"]["nearest"], [1, 1, 1])
    np.testing.assert_array_equal(np.abs(axes["horizontal"]["nearest"]), [1, 1, 2])
    # a small rotation is reported as such
    axes = sim.lab_axes((0, 0, 1.5))
    np.testing.assert_array_equal(axes["beam"]["nearest"], [1, -1, 0])
    assert abs(axes["beam"]["angle"] - 1.5) < 1e-6


def test_theta_rotates_pattern_about_beam():
    sim = LaueSimulator(Crystal.from_cif(YBGG), [1, 1, -2], [1, 1, 1])
    a = sim.spots((0, 0, 0), 45, detector_size=(1e4, 1e4))
    b = sim.spots((30, 0, 0), 45, detector_size=(1e4, 1e4))
    d, _ = cKDTree(np.column_stack((b.x, b.y))).query(_rotated(a, 30))
    assert d.max() < 1e-6


# --------------------------------------------------------------- crystal classes
def test_cubic_111_threefold():
    sim = LaueSimulator(Crystal.from_cif(YBGG), [1, 1, 1], [1, -1, 0])
    sp = sim.spots((0, 0, 0), 45)
    assert_symmetric(sp, 120)
    assert_symmetric(sp, 240)


@pytest.mark.parametrize("intensity", ["structure", "uniform"])
def test_tetragonal_fourfold(intensity):
    cr = Crystal.from_cif(data("apophyllite-9000245.cif"))
    sim = LaueSimulator(cr, [0, 0, 1], [1, 0, 0], intensity=intensity)
    sp = sim.spots((0, 0, 0), 45)
    assert_symmetric(sp, 90)
    # along a (not c) the pattern is only 2-fold (mmm along [100] of 4/mmm)
    sp = LaueSimulator(cr, [1, 0, 0], [0, 0, 1], intensity=intensity).spots((0, 0, 0), 45)
    assert_symmetric(sp, 180)
    with pytest.raises(AssertionError):
        assert_symmetric(sp, 90)


def test_hexagonal_sixfold_and_miller_bravais():
    cr = Crystal.from_parameters((3.2, 3.2, 5.2, 90, 90, 120), "P 63/m m c")
    sim = LaueSimulator(cr, [0, 0, 1], [1, 0, 0])
    sp = sim.spots((0, 0, 0), 45)
    assert_symmetric(sp, 60)
    sim4 = LaueSimulator(cr, [0, 0, 0, 1], [1, 0, -1, 0])
    np.testing.assert_allclose(sim4.R0, sim.R0)


def test_trigonal_threefold_only():
    cr = Crystal.from_parameters((4.9, 4.9, 13.9, 90, 90, 120), "R -3 m")
    sp = LaueSimulator(cr, [0, 0, 1], [1, 0, 0]).spots((0, 0, 0), 45)
    assert_symmetric(sp, 120)
    with pytest.raises(AssertionError):
        assert_symmetric(sp, 60)


def test_monoclinic_twofold_and_axes_type():
    cr = Crystal.from_parameters((5.1, 6.2, 7.3, 90, 104.5, 90), "P 1 21/c 1")
    sp = LaueSimulator(cr, [0, 1, 0], [0, 0, 1]).spots((0, 0, 0), 45)
    assert_symmetric(sp, 180)
    # (001) plane normal and [001] direction differ by beta - 90 in monoclinic
    s_hkl = LaueSimulator(cr, [0, 0, 1], [0, 1, 0], axes_type="hkl")
    s_uvw = LaueSimulator(cr, [0, 0, 1], [0, 1, 0], axes_type="uvw")
    c_dir = cr.A[:, 2] / np.linalg.norm(cr.A[:, 2])
    np.testing.assert_allclose(s_uvw.R0 @ c_dir, [1, 0, 0], atol=1e-12)
    ang = np.degrees(np.arccos((s_hkl.R0 @ c_dir)[0]))
    assert abs(ang - 14.5) < 1e-9


def test_triclinic_ub():
    cr = Crystal.from_parameters((5.1, 6.2, 7.3, 81.0, 95.5, 102.0), "P -1")
    sim = LaueSimulator(cr, [1, 2, 3], [1, -1, 0], axes_type="uvw")
    assert abs(sim.uw_angle - 90) > 1                      # not perpendicular: Gram-Schmidt
    UB = sim.ub_matrix((3, -4, 5))
    hkl = np.array([[1, 0, 0], [2, -1, 3], [0, 1, 1]])
    np.testing.assert_allclose(np.linalg.norm(hkl @ UB.T, axis=1), 1 / cr.d_spacing(hkl))
    # U is exactly along the beam at zero rotation
    u = sim.rotation_matrix() @ cr.to_cartesian([1, 2, 3], "uvw")
    np.testing.assert_allclose(u / np.linalg.norm(u), [1, 0, 0], atol=1e-12)


# --------------------------------------------------------------- intensities
def test_extinctions_from_symmetry_and_structure():
    # Ia-3d: h00 needs h = 4n -> the (100) spot starts with (400)
    for cif in ("icsd_YbGG_23851.cif", "Y3Ga5O12_mp-5444_conventional_standard.cif"):
        sim = LaueSimulator(Crystal.from_cif(data(cif)), [1, 0, 0], [0, 0, 1])
        t = sim.table
        row = np.flatnonzero((t.primitive == [1, 0, 0]).all(axis=1))[0]
        assert t.lowest_order[row] == 4, cif     # the P 1 CIF relies on |F|^2 = 0
    # silicon: (222) is absent in 'structure' mode, present in 'uniform' mode from symmetry only
    si_cif = Crystal.from_cif(data("Silicon_Si_9011998_Fd-3m_227.cif"))
    t = LaueSimulator(si_cif, [1, 1, 1], [1, -1, 0], d_min=0.7).table
    row = np.flatnonzero((t.primitive == [1, 1, 1]).all(axis=1))[0]
    assert 2 not in t.order[row]
    si_par = Crystal.from_parameters((5.43, 5.43, 5.43, 90, 90, 90), "F d -3 m")
    t = LaueSimulator(si_par, [1, 1, 1], [1, -1, 0], d_min=0.7).table
    row = np.flatnonzero((t.primitive == [1, 1, 1]).all(axis=1))[0]
    assert 2 in t.order[row]


def test_uniform_intensity_is_multiplicity():
    cr = Crystal.from_parameters((5.0, 5.0, 5.0, 90, 90, 90), "P m -3 m")
    sim = LaueSimulator(cr, [1, 0, 0], [0, 0, 1], d_min=1.0, obliquity=False)
    sp = sim.spots((5, 3, 2), 45)
    # (1,0,0)-type direction has harmonics n = 1..5 (d = 5/n >= 1)
    i = np.flatnonzero((np.abs(sp.hkl) == [1, 0, 0]).all(axis=1) |
                       (np.abs(sp.hkl).sum(axis=1) == 1))
    ref = sim.table.reference_intensity
    assert ref == 5
    for j in i:
        assert np.isclose(sp.intensity[j] * ref, 5)


def test_wavelength_band():
    cr = Crystal.from_cif(YBGG)
    full = LaueSimulator(cr, [1, 1, -2], [1, 1, 1], intensity="uniform", obliquity=False)
    band = LaueSimulator(cr, [1, 1, -2], [1, 1, 1], intensity="uniform", obliquity=False,
                         wavelength_band=(0.8, 3.2))
    a, b = full.spots((3, 2, 1), 45), band.spots((3, 2, 1), 45)
    assert len(b) <= len(a)
    # every reflection that diffracts lies in the band
    lam = 2 * cr.d_spacing(b.reflection) * np.cos(np.radians(b.two_sigma / 2))
    assert lam.min() >= 0.8 - 1e-9 and lam.max() <= 3.2 + 1e-9


def test_n_spots_and_sorting():
    sim = LaueSimulator(Crystal.from_cif(YBGG), [1, -1, 0], [1, 1, 1])
    sp = sim.spots((0, 0, 0), 45, n_spots=20)
    assert len(sp) == 20
    assert np.all(np.diff(sp.intensity) >= 0)


def test_bad_parameters():
    cr = Crystal.from_parameters((5, 5, 5, 90, 90, 90))
    with pytest.raises(ValueError):
        LaueSimulator(cr, [1, 0, 0], [2, 0, 0])
    with pytest.raises(ValueError):
        LaueSimulator(cr, intensity="structure")
    with pytest.raises(ValueError):
        LaueSimulator(cr, axes_type="xyz")
    with pytest.raises(ValueError):
        LaueSimulator(cr, wavelength_band=(3, 1))
    with pytest.raises(ValueError):
        LaueSimulator(cr, d_min=-1)


def test_nearest_integer_direction():
    cr = Crystal.from_parameters((5, 5, 5, 90, 90, 90))
    v, a = nearest_integer_direction([0.99, 1.0, 1.01], cr)
    np.testing.assert_array_equal(v, [1, 1, 1])
    assert a < 1
    v, a = nearest_integer_direction([1, 0.5, -0.5], cr)
    np.testing.assert_array_equal(v, [2, 1, -1])
    assert a < 1e-9


def test_gamma_has_the_sense_of_omega():
    """Runs 9105 (omega = 6) and 9106 (omega = -84) of the same mounted YbGG crystal:
    (1,-1,0) // k_i becomes (1,1,-2) // k_i for Gamma = -90 = delta omega."""
    cr = Crystal.from_cif(YBGG)
    a = LaueSimulator(cr, [1, -1, 0], [1, 1, 1]).spots((0, 0, -90), 45)
    b = LaueSimulator(cr, [1, 1, -2], [1, 1, 1]).spots((0, 0, 0), 45)
    d, _ = cKDTree(np.column_stack((b.x, b.y))).query(np.column_stack((a.x, a.y)))
    assert len(a) == len(b) and d.max() < 1e-8
