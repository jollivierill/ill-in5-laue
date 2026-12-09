"""
Laboratory geometry of a back-scattering Laue camera (OrientExpress-like).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Laboratory frame
----------------
x  along the incident beam k_i (from the source to the sample),
z  vertical (up),
y  = z x x, horizontal, perpendicular to the beam.

The flat detector is upstream of the sample, perpendicular to the beam, at
``x = -distance``; the beam passes through a hole at its centre.

Orientation
-----------
``R0 = orientation_matrix(...)`` takes Cartesian crystal vectors to the
laboratory frame so that the user axis U is along +x (the beam) and W is in
the (x, z) plane, pointing up. The interactive corrections are then applied
in the laboratory frame::

    g_lab = R(theta, phi, gamma) @ R0 @ g_cart
    R(theta, phi, gamma) = Rz(gamma) @ Ry(phi) @ Rx(theta)

theta: rotation about x (beam), phi: about y (horizontal, perpendicular to
the beam), gamma: about z (vertical). Angles are in degrees, right-handed.
This is ``scipy.spatial.transform.Rotation.from_euler('xyz', ...)``.

Projection
----------
For a reciprocal-lattice direction g (unit vector), let sigma be the angle
between g and -x (back towards the source). The reflected ray makes the angle
2*sigma with -x and hits the detector at the radius ``distance * tan(2 sigma)``,
in the direction of the (y, z) components of g. Only 2*sigma < 90 deg can hit
the detector.

Display coordinates
-------------------
The image read from the OrientExpress NeXus file is shown such that a point
of laboratory coordinates (y, z) on the detector is displayed at
``(X, Y) = (-y, -z)`` (millimetres, origin on the beam axis). This convention
was validated against measured patterns (see the user manual).
"""
from __future__ import annotations

from typing import Optional, Sequence, Tuple

import numpy as np

__all__ = ["rotation_x", "rotation_y", "rotation_z", "euler_matrix",
           "orientation_matrix", "project_backscattering", "angle_between"]

BEAM = np.array([1.0, 0.0, 0.0])
VERTICAL = np.array([0.0, 0.0, 1.0])


def rotation_x(angle_deg: float) -> np.ndarray:
    c, s = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])


def rotation_y(angle_deg: float) -> np.ndarray:
    c, s = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


def rotation_z(angle_deg: float) -> np.ndarray:
    c, s = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def euler_matrix(theta: float = 0.0, phi: float = 0.0, gamma: float = 0.0) -> np.ndarray:
    """``Rz(gamma) @ Ry(phi) @ Rx(theta)`` (degrees, laboratory axes)."""
    return rotation_z(gamma) @ rotation_y(phi) @ rotation_x(theta)


def angle_between(u: np.ndarray, v: np.ndarray) -> float:
    """Angle in degrees between two vectors."""
    u, v = np.asarray(u, float), np.asarray(v, float)
    c = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return float(np.degrees(np.arccos(np.clip(c, -1.0, 1.0))))


def orientation_matrix(u_cart: Sequence[float], w_cart: Sequence[float],
                       tolerance_deg: float = 1e-3) -> Tuple[np.ndarray, float]:
    """
    Rotation taking Cartesian crystal vectors to the laboratory frame.

    U is put exactly along +x (beam). W is put in the (x, z) plane with a
    positive z component; if W is not perpendicular to U only its component
    perpendicular to U is used (Gram-Schmidt).

    Returns
    -------
    R0 : (3, 3) ndarray
        Rows are the crystal-frame Cartesian unit vectors that end up along
        the laboratory x, y and z axes.
    angle : float
        Angle between U and W in degrees (90 when they are perpendicular).
    """
    u = np.asarray(u_cart, dtype=float)
    w = np.asarray(w_cart, dtype=float)
    nu, nw = np.linalg.norm(u), np.linalg.norm(w)
    if nu == 0 or nw == 0:
        raise ValueError("crystal axes U and W must be non-zero")
    angle = angle_between(u, w)
    if min(angle, 180.0 - angle) < 1.0:
        raise ValueError(f"crystal axes U and W are (almost) parallel ({angle:.2f} deg)")
    ex = u / nu
    wp = w - np.dot(w, ex) * ex
    ez = wp / np.linalg.norm(wp)
    ey = np.cross(ez, ex)
    return np.vstack((ex, ey, ez)), angle


def project_backscattering(g_lab: np.ndarray, distance: float,
                           max_two_sigma_deg: float = 89.0):
    """
    Project unit reciprocal-lattice directions onto the back-reflection detector.

    Parameters
    ----------
    g_lab : (N, 3) ndarray
        Unit vectors in the laboratory frame.
    distance : float
        Sample-to-detector distance (mm).
    max_two_sigma_deg : float
        Largest accepted angle between the reflected ray and -x.

    Returns
    -------
    X, Y : ndarray
        Display coordinates (mm, origin on the beam axis), NaN when the ray
        does not reach the detector plane.
    cos_sigma : ndarray
        cos of the angle between g and -x (``lambda = 2 d cos_sigma``).
    """
    g = np.asarray(g_lab, dtype=float)
    cos_sigma = -g[:, 0]
    # reflected ray is accepted if 2*sigma < max -> sigma < max/2
    ok = cos_sigma > np.cos(np.radians(0.5 * max_two_sigma_deg))
    sin_sigma = np.sqrt(np.clip(1.0 - cos_sigma ** 2, 0.0, None))
    with np.errstate(divide="ignore", invalid="ignore"):
        cos2s = 2.0 * cos_sigma ** 2 - 1.0
        radius = distance * 2.0 * sin_sigma * cos_sigma / cos2s       # D tan(2 sigma)
        scale = np.where(sin_sigma > 1e-12, radius / sin_sigma, 0.0)
    X = np.where(ok, -g[:, 1] * scale, np.nan)
    Y = np.where(ok, -g[:, 2] * scale, np.nan)
    return X, Y, cos_sigma
