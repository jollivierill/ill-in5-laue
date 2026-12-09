"""
Crystal description: unit cell, space group and (optionally) atomic structure.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Everything crystallographic goes through `gemmi`, so that every crystal system
(triclinic ... cubic, including rhombohedral and hexagonal settings) is handled
the same way.

Conventions
-----------
Cartesian crystal frame
    The orthogonalisation of `gemmi` (PDB/IUCr convention): a // x, b in the
    (x, y) plane, c completes the right-handed set.
Direct basis  ``A``
    3x3 matrix whose columns are a, b, c in the Cartesian frame (Angstrom):
    ``r_cart = A @ [u, v, w]``.
Reciprocal basis  ``B``
    3x3 matrix whose columns are a*, b*, c* in the same Cartesian frame
    (1/Angstrom, crystallographer's convention without 2*pi):
    ``q_cart = B @ [h, k, l]`` and ``|q_cart| = 1/d_hkl``.
    ``B = inv(A).T`` so that ``A.T @ B = identity``.
"""
from __future__ import annotations

import os
import warnings
from dataclasses import dataclass, field
from typing import Optional, Sequence, Tuple, Union

import numpy as np
import gemmi

ArrayLike = Union[Sequence[float], np.ndarray]

__all__ = ["Crystal", "to_three_index"]


def to_three_index(vector: ArrayLike, kind: str = "hkl") -> np.ndarray:
    """
    Return a 3-index vector; convert 4-index Miller-Bravais notation if needed.

    Parameters
    ----------
    vector
        3 or 4 integers (or floats).
    kind
        ``'hkl'`` for plane normals (reciprocal lattice vectors),
        ``'uvw'`` for lattice directions.

    Notes
    -----
    Planes  (h k i l) -> (h k l), with the check i = -(h + k).
    Directions [u v t w] -> [u - t, v - t, w], with the check t = -(u + v).
    """
    v = np.asarray(vector, dtype=float).ravel()
    if v.size == 3:
        return v
    if v.size != 4:
        raise ValueError(f"Expected 3 or 4 indices, got {vector!r}")
    if not np.isclose(v[2], -(v[0] + v[1])):
        raise ValueError(
            f"Inconsistent Miller-Bravais indices {vector!r}: third index must be "
            f"-(first + second) = {-(v[0] + v[1]):g}")
    if kind == "hkl":
        return np.array([v[0], v[1], v[3]])
    if kind == "uvw":
        return np.array([v[0] - v[2], v[1] - v[2], v[3]])
    raise ValueError(f"kind must be 'hkl' or 'uvw', got {kind!r}")


def _as_spacegroup(spacegroup) -> Optional[gemmi.SpaceGroup]:
    if spacegroup is None or isinstance(spacegroup, gemmi.SpaceGroup):
        return spacegroup
    if isinstance(spacegroup, (int, np.integer)):
        return gemmi.find_spacegroup_by_number(int(spacegroup))
    sg = gemmi.find_spacegroup_by_name(str(spacegroup))
    if sg is None:
        raise ValueError(f"Unknown space group {spacegroup!r}")
    return sg


@dataclass
class Crystal:
    """
    Unit cell + space group + optional atomic structure (for intensities).

    Build it with :meth:`from_cif` (recommended: gives symmetry *and*
    neutron intensities) or :meth:`from_parameters` (symmetry only).
    """

    cell: gemmi.UnitCell
    spacegroup: Optional[gemmi.SpaceGroup] = None
    structure: Optional[gemmi.SmallStructure] = None
    name: str = "crystal"
    A: np.ndarray = field(init=False, repr=False)
    B: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        self.A = np.array(self.cell.orth.mat.tolist(), dtype=float)
        self.B = np.array(self.cell.frac.mat.tolist(), dtype=float).T

    # ------------------------------------------------------------------ build
    @classmethod
    def from_cif(cls, path: str) -> "Crystal":
        """Read a CIF file (cell, space group, atoms) with `gemmi`."""
        if not os.path.isfile(path):
            raise FileNotFoundError(f"CIF file not found: {path}")
        try:
            small = gemmi.read_small_structure(str(path))
        except (ValueError, RuntimeError) as err:
            raise ValueError(f"Cannot parse CIF file {path}: {err}") from err
        small.change_occupancies_to_crystallographic()

        sg = small.spacegroup
        if sg is None:
            try:
                small.determine_and_set_spacegroup("S.H.N")
                sg = small.spacegroup
            except Exception:  # pragma: no cover - depends on gemmi version
                sg = None
        if sg is None:
            warnings.warn(f"No space group found in {path}: assuming P 1 "
                          "(extinctions will only come from structure factors).")
            sg = gemmi.SpaceGroup("P 1")

        structure = small if len(small.sites) > 0 else None
        name = small.name or os.path.splitext(os.path.basename(path))[0]
        return cls(cell=small.cell, spacegroup=sg, structure=structure, name=name)

    @classmethod
    def from_parameters(cls, cell: Sequence[float], spacegroup=None,
                        name: str = "crystal") -> "Crystal":
        """
        Build from lattice parameters only (no intensities).

        Parameters
        ----------
        cell
            ``(a, b, c, alpha, beta, gamma)`` in Angstrom and degrees.
        spacegroup
            Hermann-Mauguin symbol (``'P 63/m m c'``), number, or
            ``gemmi.SpaceGroup``. ``None`` means P 1 (no extinction).
        """
        if len(cell) != 6:
            raise ValueError("cell must be (a, b, c, alpha, beta, gamma)")
        sg = _as_spacegroup(spacegroup) or gemmi.SpaceGroup("P 1")
        return cls(cell=gemmi.UnitCell(*map(float, cell)), spacegroup=sg, name=name)

    @classmethod
    def default(cls) -> "Crystal":
        """Primitive cubic cell, a = 1 Angstrom: geometry only (legacy behaviour)."""
        return cls.from_parameters((1, 1, 1, 90, 90, 90), "P 1", name="cubic P (no CIF)")

    # ------------------------------------------------------------ properties
    @property
    def crystal_system(self) -> str:
        return self.spacegroup.crystal_system_str() if self.spacegroup else "triclinic"

    @property
    def has_structure(self) -> bool:
        return self.structure is not None

    def __str__(self) -> str:
        c = self.cell
        sg = self.spacegroup.xhm() if self.spacegroup else "?"
        return (f"{self.name}: {sg} ({self.crystal_system}), a={c.a:.4f} b={c.b:.4f} "
                f"c={c.c:.4f} A, alpha={c.alpha:.2f} beta={c.beta:.2f} gamma={c.gamma:.2f} deg")

    # ------------------------------------------------------------- geometry
    def reciprocal_to_cartesian(self, hkl: ArrayLike) -> np.ndarray:
        """``q = B @ hkl`` (1/Angstrom); accepts (3,) or (N, 3)."""
        return np.asarray(hkl, dtype=float) @ self.B.T

    def direct_to_cartesian(self, uvw: ArrayLike) -> np.ndarray:
        """``r = A @ uvw`` (Angstrom); accepts (3,) or (N, 3)."""
        return np.asarray(uvw, dtype=float) @ self.A.T

    def to_cartesian(self, vector: ArrayLike, kind: str = "hkl") -> np.ndarray:
        """Cartesian vector of a plane normal (``'hkl'``) or a direction (``'uvw'``).

        Accepts 4-index Miller-Bravais notation for hexagonal/trigonal cells."""
        v = to_three_index(vector, kind)
        if kind == "hkl":
            return self.reciprocal_to_cartesian(v)
        if kind == "uvw":
            return self.direct_to_cartesian(v)
        raise ValueError(f"kind must be 'hkl' or 'uvw', got {kind!r}")

    def from_cartesian(self, vector: ArrayLike, kind: str = "hkl") -> np.ndarray:
        """Inverse of :meth:`to_cartesian` (3-index result)."""
        v = np.asarray(vector, dtype=float)
        if kind == "hkl":
            return v @ self.A        # hkl = A.T @ q   (since A.T @ B = 1)
        if kind == "uvw":
            return v @ self.B        # uvw = B.T @ r
        raise ValueError(f"kind must be 'hkl' or 'uvw', got {kind!r}")

    def d_spacing(self, hkl: ArrayLike) -> np.ndarray:
        """d-spacing(s) in Angstrom."""
        q = self.reciprocal_to_cartesian(hkl)
        with np.errstate(divide="ignore"):
            return 1.0 / np.linalg.norm(q, axis=-1)

    # ------------------------------------------------------------- symmetry
    def systematically_absent(self, hkl: np.ndarray) -> np.ndarray:
        """Boolean mask of space-group extinctions for an (N, 3) integer array."""
        hkl = np.asarray(hkl, dtype=int).reshape(-1, 3)
        if self.spacegroup is None:
            return np.zeros(len(hkl), dtype=bool)
        ops = self.spacegroup.operations()
        return np.fromiter((ops.is_systematically_absent(tuple(map(int, x))) for x in hkl),
                           dtype=bool, count=len(hkl))

    # ----------------------------------------------------------- intensities
    def structure_factor_squared(self, hkl: np.ndarray) -> np.ndarray:
        """Neutron |F(hkl)|^2 (fm^2) for an (N, 3) integer array (needs a CIF structure)."""
        if self.structure is None:
            raise RuntimeError("No atomic structure: build the crystal from a CIF file.")
        hkl = np.asarray(hkl, dtype=int).reshape(-1, 3)
        calc = gemmi.StructureFactorCalculatorN(self.structure.cell)
        small = self.structure
        F = np.fromiter((abs(calc.calculate_sf_from_small_structure(small, tuple(map(int, x))))
                         for x in hkl), dtype=float, count=len(hkl))
        return F * F
