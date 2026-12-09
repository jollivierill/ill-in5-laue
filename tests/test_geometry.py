"""Unit tests of :mod:`laueorient.geometry`.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from laueorient.geometry import (euler_matrix, orientation_matrix,
                                 project_backscattering)


@pytest.mark.parametrize("angles", [(0, 0, 0), (10, -7, 13), (-80, 45, 170), (0.4, 0.4, 0.4)])
def test_euler_matches_scipy(angles):
    ref = Rotation.from_euler("xyz", angles, degrees=True).as_matrix()
    np.testing.assert_allclose(euler_matrix(*angles), ref, atol=1e-14)


def test_orientation_matrix():
    u, w = np.array([1.0, 2.0, 0.5]), np.array([-2.0, 1.0, 0.3])
    R0, angle = orientation_matrix(u, w)
    np.testing.assert_allclose(R0 @ R0.T, np.eye(3), atol=1e-14)
    assert np.isclose(np.linalg.det(R0), 1.0)
    ul, wl = R0 @ u, R0 @ w
    np.testing.assert_allclose(ul / np.linalg.norm(ul), [1, 0, 0], atol=1e-14)
    assert abs(wl[1]) < 1e-14 and wl[2] > 0
    assert 0 < angle < 180
    with pytest.raises(ValueError):
        orientation_matrix([1, 0, 0], [2, 0, 0.001])
    with pytest.raises(ValueError):
        orientation_matrix([0, 0, 0], [0, 0, 1])


def test_projection_is_specular_reflection():
    rng = np.random.default_rng(1)
    g = rng.normal(size=(200, 3))
    g[:, 0] = -np.abs(g[:, 0]) * 3          # mostly backwards
    g /= np.linalg.norm(g, axis=1, keepdims=True)
    D = 45.0
    X, Y, cs = project_backscattering(g, D)
    x = np.array([1.0, 0, 0])
    kf = x - 2 * (g @ x)[:, None] * g       # reflected ray
    ok = np.isfinite(X)
    assert ok.sum() > 50
    assert np.all(kf[ok, 0] < 0)            # goes back towards the detector
    t = -D / kf[ok, 0]
    hit = kf[ok] * t[:, None]               # intersection with the plane x = -D
    np.testing.assert_allclose(X[ok], -hit[:, 1], atol=1e-9)
    np.testing.assert_allclose(Y[ok], -hit[:, 2], atol=1e-9)
    np.testing.assert_allclose(cs, -g[:, 0])
