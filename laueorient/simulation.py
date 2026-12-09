"""
Laue pattern simulation (no graphics).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

A Laue *spot* corresponds to a *direction* of the reciprocal lattice: all the
harmonics n*(h, k, l) of a primitive (coprime) triplet (h, k, l) are reflected
in the same direction (by different wavelengths lambda/n) and superpose.

The expensive part (reciprocal lattice, extinctions, structure factors) is done
once in :class:`LaueSimulator`. Each call of :meth:`LaueSimulator.spots` only
rotates the unit directions and projects them, which is fast enough for
interactive sliders.

Spot intensity
--------------
``I_spot = obliquity * sum_n  w(lambda_n) * I_n``

* ``I_n = |F(n h, n k, n l)|^2`` (``intensity='structure'``, needs a CIF with
  atoms) or ``I_n = 1`` (``intensity='uniform'``: all allowed reflections have
  the same intensity, so a spot is weighted by its multiplicity, i.e. by the
  number of allowed harmonics that superpose on it).
* Reflections that are systematically absent (space group) are removed. With
  a structure, reflections whose ``|F|^2`` is numerically zero (site-specific
  extinctions, e.g. (222) of silicon, or CIF given in P 1) are removed too.
* ``w(lambda_n) = 1`` if the wavelength ``lambda_n = 2 d_n cos(sigma)``
  lies in ``wavelength_band``, 0 otherwise (always 1 when no band is given).
* ``obliquity = cos^3(2 sigma)`` (flat-detector solid angle), optional.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import reduce
from typing import Dict, Optional, Sequence, Tuple

import numpy as np

from .crystal import Crystal, to_three_index
from .geometry import (angle_between, euler_matrix, orientation_matrix,
                       project_backscattering)

__all__ = ["LaueSimulator", "SpotSet", "ReflectionTable", "nearest_integer_direction"]

# Relative |F|^2 threshold under which a reflection is considered extinct.
_ZERO_F2 = 1e-10


# --------------------------------------------------------------------------- data
@dataclass
class ReflectionTable:
    """Reflections grouped by direction (one row per possible spot)."""

    primitive: np.ndarray       # (N, 3) int, coprime indices of the direction
    unit_cart: np.ndarray       # (N, 3) unit vectors in the Cartesian crystal frame
    d: np.ndarray               # (N, M) d-spacing of the harmonics present (0 = padding)
    weight: np.ndarray          # (N, M) intensity of each harmonic (0 = padding)
    order: np.ndarray           # (N, M) int, harmonic order n (0 = padding)
    reference_intensity: float  # max over spots of the summed harmonic intensities
    geometric: np.ndarray       # (G, 3) int, all directions, extinctions ignored
    geometric_unit: np.ndarray  # (G, 3) their unit vectors (Cartesian crystal frame)

    def __len__(self) -> int:
        return len(self.primitive)

    @property
    def lowest_order(self) -> np.ndarray:
        """(N,) lowest harmonic order present for each direction."""
        return self.order[:, 0]


@dataclass
class SpotSet:
    """Spots visible on the detector for one orientation, sorted by increasing intensity."""

    x: np.ndarray               # display coordinates (mm), beam centre included
    y: np.ndarray
    intensity: np.ndarray       # relative intensity (1 = strongest possible spot)
    hkl: np.ndarray             # (N, 3) primitive indices (spot direction)
    reflection: np.ndarray      # (N, 3) lowest-order allowed reflection on the spot
    two_sigma: np.ndarray       # angle (deg) between the reflected ray and -k_i
    central: Dict               # direction closest to the back-scattered beam

    def __len__(self) -> int:
        return len(self.x)


# --------------------------------------------------------------------------- helpers
def _gcd3(hkl: np.ndarray) -> np.ndarray:
    a = np.abs(hkl)
    return np.gcd(np.gcd(a[:, 0], a[:, 1]), a[:, 2])


def nearest_integer_direction(vector: np.ndarray, crystal: Crystal, kind: str = "hkl",
                              max_index: int = 6, tolerance_deg: float = 2.0):
    """
    Small-integer indices close to a (real) index vector.

    Candidates are ``round(m * v / max|v|)`` for m = 1 ... ``max_index``. The
    first one (smallest indices) within ``tolerance_deg`` of ``vector`` is
    returned, otherwise the closest candidate. Angles use the crystal metric.
    Result: (indices, angle_deg).
    """
    v = np.asarray(vector, dtype=float)
    v = v / np.abs(v).max()
    target = crystal.to_cartesian(v, kind)
    best, best_angle = None, 180.0
    for m in range(1, max_index + 1):
        cand = np.rint(v * m).astype(int)
        if not cand.any():
            continue
        cand //= reduce(np.gcd, np.abs(cand))
        ang = angle_between(crystal.to_cartesian(cand, kind), target)
        if ang < best_angle - 1e-9:
            best, best_angle = cand, ang
        if ang <= tolerance_deg:
            return cand, ang
    return best, best_angle


# --------------------------------------------------------------------------- simulator
class LaueSimulator:
    """
    Back-scattering Laue simulator.

    Parameters
    ----------
    crystal
        :class:`~laueorient.crystal.Crystal`.
    u, w
        Crystal axes expected along the beam (U) and vertical (W).
        3 indices, or 4 Miller-Bravais indices for hexagonal/trigonal cells.
    axes_type
        ``'hkl'``: U, W are reciprocal-lattice vectors (plane normals, default);
        ``'uvw'``: U, W are direct-lattice directions.
        Identical for cubic crystals.
    intensity
        ``'structure'`` (neutron |F|^2 from the CIF) or ``'uniform'``.
        Default: ``'structure'`` if the crystal has atoms, else ``'uniform'``.
    hkl_max
        Sets the default ``d_min = V**(1/3) / hkl_max`` (V: cell volume),
        i.e. |h|,|k|,|l| up to about ``hkl_max``; for a cubic cell this is the
        sphere h^2 + k^2 + l^2 <= hkl_max^2 of the previous versions.
    d_min
        Smallest d-spacing (Angstrom) of the reflections, overrides ``hkl_max``.
    wavelength_band
        ``(lambda_min, lambda_max)`` in Angstrom, or ``None`` (no restriction).
    obliquity
        Multiply by the flat-detector factor cos^3(2 sigma).
    """

    def __init__(self, crystal: Crystal, u: Sequence[float] = (1, 0, 0),
                 w: Sequence[float] = (0, 0, 1), axes_type: str = "hkl",
                 intensity: Optional[str] = None, hkl_max: float = 10,
                 d_min: Optional[float] = None,
                 wavelength_band: Optional[Tuple[float, float]] = None,
                 obliquity: bool = True):
        self.crystal = crystal
        if axes_type not in ("hkl", "uvw"):
            raise ValueError("axes_type must be 'hkl' or 'uvw'")
        self.axes_type = axes_type
        self.u = to_three_index(u, axes_type)
        self.w = to_three_index(w, axes_type)
        self.R0, self.uw_angle = orientation_matrix(crystal.to_cartesian(self.u, axes_type),
                                                    crystal.to_cartesian(self.w, axes_type))

        if intensity is None:
            intensity = "structure" if crystal.has_structure else "uniform"
        if intensity not in ("structure", "uniform"):
            raise ValueError("intensity must be 'structure' or 'uniform'")
        if intensity == "structure" and not crystal.has_structure:
            raise ValueError("intensity='structure' needs a CIF file with atomic positions")
        self.intensity_mode = intensity

        if d_min is None:
            if hkl_max <= 0:
                raise ValueError("hkl_max must be > 0")
            d_min = crystal.cell.volume ** (1.0 / 3.0) / float(hkl_max)
        if d_min <= 0:
            raise ValueError("d_min must be > 0")
        self.d_min = float(d_min)

        if wavelength_band is not None:
            lo, hi = map(float, wavelength_band)
            if not 0 <= lo < hi:
                raise ValueError("wavelength_band must be (lambda_min, lambda_max), 0 <= min < max")
            wavelength_band = (lo, hi)
        self.wavelength_band = wavelength_band
        self.obliquity = bool(obliquity)
        self.table = self._build_table()

    # ------------------------------------------------------------ table
    def _build_table(self) -> ReflectionTable:
        cr = self.crystal
        # exact index box: |h| = |q . a| <= |a| / d_min
        hmax = np.floor(np.linalg.norm(cr.A, axis=0) / self.d_min).astype(int)
        h, k, l = np.meshgrid(*(np.arange(-m, m + 1) for m in hmax), indexing="ij")
        hkl = np.column_stack((h.ravel(), k.ravel(), l.ravel()))
        hkl = hkl[np.any(hkl != 0, axis=1)]
        d = cr.d_spacing(hkl)
        keep = d >= self.d_min * (1 - 1e-9)
        hkl, d = hkl[keep], d[keep]

        geometric = np.unique(hkl // _gcd3(hkl)[:, None], axis=0)
        gq = cr.reciprocal_to_cartesian(geometric)

        present = ~cr.systematically_absent(hkl)
        hkl, d = hkl[present], d[present]

        if self.intensity_mode == "structure":
            weight = cr.structure_factor_squared(hkl)
            nonzero = weight > _ZERO_F2 * weight.max()
            hkl, d, weight = hkl[nonzero], d[nonzero], weight[nonzero]
        else:
            weight = np.ones(len(hkl))
        if len(hkl) == 0:
            raise ValueError("No allowed reflection: decrease d_min / increase hkl_max")

        order = _gcd3(hkl)
        prim = hkl // order[:, None]
        directions, inverse = np.unique(prim, axis=0, return_inverse=True)
        inverse = np.asarray(inverse).ravel()

        # sort reflections by (direction, harmonic order), then pad per direction
        idx = np.lexsort((order, inverse))
        inverse, order, d, weight = inverse[idx], order[idx], d[idx], weight[idx]
        counts = np.bincount(inverse, minlength=len(directions))
        start = np.concatenate(([0], np.cumsum(counts)[:-1]))
        col = np.arange(len(inverse)) - start[inverse]
        shape = (len(directions), int(counts.max()))
        D, Wt, O = np.zeros(shape), np.zeros(shape), np.zeros(shape, dtype=int)
        D[inverse, col], Wt[inverse, col], O[inverse, col] = d, weight, order

        q = cr.reciprocal_to_cartesian(directions)
        unit = q / np.linalg.norm(q, axis=1, keepdims=True)
        return ReflectionTable(primitive=directions.astype(int), unit_cart=unit, d=D,
                               weight=Wt, order=O,
                               reference_intensity=float(Wt.sum(axis=1).max()),
                               geometric=geometric.astype(int),
                               geometric_unit=gq / np.linalg.norm(gq, axis=1, keepdims=True))

    # ------------------------------------------------------------ orientation
    def rotation_matrix(self, rotation: Sequence[float] = (0.0, 0.0, 0.0)) -> np.ndarray:
        """Full matrix crystal-Cartesian -> laboratory: ``R(theta,phi,gamma) @ R0``."""
        return euler_matrix(*rotation) @ self.R0

    def ub_matrix(self, rotation: Sequence[float] = (0.0, 0.0, 0.0)) -> np.ndarray:
        """UB matrix (laboratory frame, 1/Angstrom, no 2*pi): ``q_lab = UB @ hkl``."""
        return self.rotation_matrix(rotation) @ self.crystal.B

    def lab_axes(self, rotation: Sequence[float] = (0.0, 0.0, 0.0), kind: Optional[str] = None,
                 max_index: int = 6, tolerance_deg: float = 2.0) -> Dict[str, Dict]:
        """
        Crystal indices currently along the laboratory axes.

        Returns ``{'beam': ..., 'horizontal': ..., 'vertical': ...}`` where each
        entry holds the real indices, the nearest small-integer indices and the
        angle between them (deg). ``kind`` defaults to ``axes_type``.
        """
        kind = kind or self.axes_type
        M = self.rotation_matrix(rotation)
        out = {}
        for name, axis in (("beam", 0), ("horizontal", 1), ("vertical", 2)):
            cart = M[axis]                      # lab axis expressed in crystal Cartesian
            real = self.crystal.from_cartesian(cart, kind)
            real = real / np.abs(real).max()
            integer, ang = nearest_integer_direction(real, self.crystal, kind, max_index,
                                                     tolerance_deg)
            out[name] = dict(indices=real, nearest=integer, angle=ang)
        return out

    # ------------------------------------------------------------ pattern
    def central_spot(self, rotation: Sequence[float] = (0.0, 0.0, 0.0), distance: float = 45.0,
                     beam_center: Tuple[float, float] = (0.0, 0.0)) -> Dict:
        """
        Lattice direction closest to the back-scattered beam (-k_i).

        Chosen among all directions of the reflection range, extinctions ignored
        (it tells which axis is near the beam). Ties: smallest indices.
        Returns ``dict(hkl, x, y, angle)``, angle in degrees from -k_i.
        """
        t = self.table
        g = t.geometric_unit @ self.rotation_matrix(rotation).T
        cos_sigma = -g[:, 0]
        best = np.flatnonzero(cos_sigma >= cos_sigma.max() - 1e-9)
        ic = best[np.argmin(np.abs(t.geometric[best]).sum(axis=1))]
        X, Y, _ = project_backscattering(g[ic:ic + 1], distance)
        return dict(hkl=t.geometric[ic], x=float(X[0]) + beam_center[0],
                    y=float(Y[0]) + beam_center[1],
                    angle=float(np.degrees(np.arccos(np.clip(cos_sigma[ic], -1, 1)))))

    def spots(self, rotation: Sequence[float] = (0.0, 0.0, 0.0), distance: float = 45.0,
              detector_size: Tuple[float, float] = (252.0, 198.0),
              beam_center: Tuple[float, float] = (0.0, 0.0),
              n_spots: Optional[int] = None) -> SpotSet:
        """
        Spots on the detector for the orientation ``rotation = (theta, phi, gamma)``.

        Parameters
        ----------
        distance
            Sample-detector distance (mm).
        detector_size
            (width, height) of the detector (mm), centred on the beam centre.
        beam_center
            Display coordinates (mm) of the beam axis on the detector.
        n_spots
            Keep only the ``n_spots`` most intense spots (``None``: all).
        """
        t = self.table
        g_lab = t.unit_cart @ self.rotation_matrix(rotation).T
        X, Y, cos_sigma = project_backscattering(g_lab, distance)

        central = self.central_spot(rotation, distance, beam_center)

        half_w, half_h = 0.5 * detector_size[0], 0.5 * detector_size[1]
        on = np.isfinite(X) & (np.abs(X) <= half_w) & (np.abs(Y) <= half_h)
        idx = np.flatnonzero(on)
        cs = cos_sigma[idx]

        weight = t.weight[idx]
        if self.wavelength_band is not None:
            lam = 2.0 * t.d[idx] * cs[:, None]
            lo, hi = self.wavelength_band
            band = (lam >= lo) & (lam <= hi)
            weight = weight * band
        else:
            band = weight > 0
        intensity = weight.sum(axis=1)
        if self.obliquity:
            intensity = intensity * (2.0 * cs ** 2 - 1.0) ** 3
        intensity = intensity / t.reference_intensity

        # lowest allowed harmonic actually diffracting
        first = np.argmax(band, axis=1)
        order = t.order[idx, first]

        visible = intensity > 0
        idx, intensity, order, cs = idx[visible], intensity[visible], order[visible], cs[visible]
        sort = np.argsort(intensity, kind="stable")
        if n_spots is not None:
            sort = sort[-int(n_spots):]
        idx, intensity, order, cs = idx[sort], intensity[sort], order[sort], cs[sort]

        prim = t.primitive[idx]
        return SpotSet(x=X[idx] + beam_center[0], y=Y[idx] + beam_center[1],
                       intensity=intensity, hkl=prim, reflection=prim * order[:, None],
                       two_sigma=2.0 * np.degrees(np.arccos(np.clip(cs, -1, 1))),
                       central=central)
