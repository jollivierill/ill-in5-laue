# laueorient — Laue crystal alignment for OrientExpress

A Python tool to align single crystals from **back-scattering Laue images**,
typically neutron images from the ILL **OrientExpress** camera. The tool reads the
detector image, overlays the calculated Laue spots and lets you rotate the
crystal with sliders until they match. You then read off the corrections to
apply on the goniometers, or which crystal axes lie along the beam and the
vertical. The accuracy is good enough to prepare crystals for triple-axis
(TAS) and time-of-flight (ToF) spectrometers.

* **All crystal systems**: triclinic, monoclinic, orthorhombic, tetragonal,
  trigonal (rhombohedral or hexagonal axes), hexagonal and cubic. 4-index
  Miller–Bravais notation is accepted.
* **Symmetry and intensities from a CIF file** (via [`gemmi`](https://gemmi.readthedocs.io)):
  space-group extinctions, neutron structure factors |F|², harmonics summed on each spot.
  You can switch to *uniform* intensities: every allowed reflection then has
  the same intensity, so a spot is weighted by the number of superposed harmonics.
* **Fast and interactive**: reflections are computed once, and slider updates only
  rotate and project them (< 1 ms).
* Rotation sliders Θ (about the beam), Φ (horizontal axis ⟂ beam), Γ (vertical), detector distance,
  draggable beam centre, **Report** button (axes along beam/vertical, UB matrix).
  Intensities are shown by marker size, or with equal-size markers by their
  opacity (`marker_style='alpha'`, ideal with `hkl_max=20` to see the lines of
  Bragg spots) or colour (`'color'`).
* Reads OrientExpress NeXus files (both camera layouts), other HDF5 files and ordinary pictures.
* Works from the **Mantid workbench**, a Python script, Jupyter or the command line.
  Scripts written for version 0 (`import laue as lib; lib.Laue(...)`) keep working.

<img src="docs/images/ybgg_9106_11-2.png" alt="YbGG with (1,1,-2) along the beam" style="zoom:60%;" />

*Yb₃Ga₅O₁₂ (Ia-3d) on OrientExpress with (1,1,−2) along the beam and (1,1,1) vertical:
the calculated spots (blue, area ∝ neutron intensity) sit on the measured ones after small corrections.*

## Installation

Requirements: Python ≥ 3.9, `numpy`, `scipy`, `matplotlib`, `gemmi`, `h5py`.

```bash
git clone https://github.com/jollivierill/ill-in5-laue.git
cd ill-in5-laue
pip install -e .            # or: conda install -c conda-forge gemmi h5py scipy matplotlib
```

Installing is optional: adding the repository folder to `sys.path` is enough (Mantid).

## Quick start

```python
from laueorient import Laue

tool = Laue(cif_file="icsd_YbGG_23851.cif",      # symmetry + neutron intensities
            data_file="rawdata/009105.nxs",       # OrientExpress image
            crystal_axes=([1, -1, 0], [1, 1, 1]))  # U expected // beam, W expected vertical
```

Move the sliders until the blue spots match the image. Drag the brown disk if
the beam centre is off. Then click **Report** (or call `print(tool.report())`):

```
U (// beam) = (1,-1,0)  W (vertical) = (1,1,1)  [hkl], angle(U, W) = 90.000 deg
Theta = 0.40  Phi = 0.40  Gamma = 0.40 deg
  beam       // [hkl] (+1.000, -0.997, +0.014) ~ (1,-1,0)  (0.57 deg off)
  vertical   // [hkl] (+0.983, +1.000, +0.977) ~ (1,1,1)  (0.57 deg off)
UB (lab frame, 1/A, q = UB.hkl): ...
```

From the **Mantid workbench**, version-0 scripts work unchanged:

```python
import sys
sys.path.append("/path/to/ill-in5-laue")
import laue as lib
aa = lib.Laue(cif_file="icsd_YbGG_23851.cif", data_file="../rawdata/009104.nxs",
              crystal_axes=([1, -1, 0], [1, 1, 1]))
```

From the **command line**:

```bash
laue-orient rawdata/009105.nxs --cif icsd_YbGG_23851.cif -U 1 -1 0 -W 1 1 1
laue-orient rawdata/009105.nxs --cif icsd_YbGG_23851.cif -U 1 -1 0 -W 1 1 1 --marker-style alpha --hkl-max 20
python -m laueorient image.nxs --cell 3.21 3.21 5.21 90 90 120 --spacegroup "P 63/m m c" -U 0 0 0 1 -W 1 0 -1 0
```

## Non-cubic crystals

```python
# tetragonal, from a CIF: c* along the beam, a* vertical
Laue(cif_file="apophyllite-9000245.cif", crystal_axes=([0, 0, 1], [1, 0, 0]))

# hexagonal, no CIF: lattice parameters + space group, Miller-Bravais indices
Laue(cell=(3.21, 3.21, 5.21, 90, 90, 120), spacegroup="P 63/m m c",
     crystal_axes=([0, 0, 0, 1], [1, 0, -1, 0]))

# monoclinic: the b axis given as a lattice direction [010]
Laue(cell=(5.1, 6.2, 7.3, 90, 104.5, 90), spacegroup="P 1 21/c 1",
     crystal_axes=([0, 1, 0], [0, 0, 1]), axes_type="uvw")
```

| tetragonal (001) | hexagonal (0001) | monoclinic [010] |
|---|---|---|
| <img src="docs/images/apophyllite_001.png" width="260"> | <img src="docs/images/hexagonal_0001.png" width="260"> | <img src="docs/images/monoclinic_010.png" width="260"> |

By default `U` and `W` are **reciprocal-lattice vectors (hkl)**, i.e. plane
normals. Use `axes_type="uvw"` for **lattice directions [uvw]**; the two are
identical only for cubic crystals. If `W` is not perpendicular to `U`, only its
component perpendicular to `U` is used (with a warning).

## Documentation

* [User manual](docs/user_manual.md): geometry and conventions, alignment
  workflow, every parameter, intensity models, API, validation, troubleshooting.
* [Changelog](CHANGELOG.md)
* [Examples](examples/)

## Repository layout

```
laueorient/        the package
  crystal.py       cell, space group, B matrix, structure factors (gemmi)
  geometry.py      laboratory frame, rotations, back-scattering projection
  simulation.py    reflections grouped by spot, intensities, LaueSimulator
  io.py            NeXus / HDF5 / picture readers
  gui.py           interactive matplotlib tool (class Laue)
  cli.py           command line (laue-orient)
laue.py            version-0 compatible entry point
examples/          scripts (OrientExpress YbGG, non-cubic, Mantid, doc figures)
tests/             pytest suite + test data (CIF files; images not in git)
docs/              user manual and figures
legacy/            version 0 code (kept for reference)
LICENSE            MIT license
```

## Tests

```bash
pip install -e .[test]
pytest
```

The tests check the following:
* The metric against `gemmi` for all seven crystal systems.
* The rotational symmetry of the patterns (3-, 4-, 6- and 2-fold axes along the beam).
* The projection against an explicit specular reflection.
* Extinctions from symmetry and from structure.
* Exact agreement of the spot positions with the validated version 0.
* The readers and the GUI (headless), including the marker styles.

The OrientExpress images used by some tests are not in the repository (size).
Without them those tests are skipped; see [tests/data/README.md](tests/data/README.md).

## License

[MIT](LICENSE), © 2026 Institut Laue-Langevin (ILL).

## Credits

J. Ollivier, Institut Laue-Langevin (ILL). Version 0 was validated on OrientExpress
during experiment 4-05-915 (Yb₃Ga₅O₁₂). Structure factors and symmetry come from
[gemmi](https://github.com/project-gemmi/gemmi).

---

<sub>This version was written with the help of Claude Opus 5.5 (Anthropic), an AI assistant.</sub>
