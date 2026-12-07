# laueorient — User manual

Version 1.0.0 — J. Ollivier (ILL)

1. [Principle](#1-principle)
2. [Installation and start-up](#2-installation-and-start-up)
3. [Geometry and conventions](#3-geometry-and-conventions)
4. [Describing the crystal](#4-describing-the-crystal)
5. [Reflections and intensities](#5-reflections-and-intensities)
6. [The interactive window](#6-the-interactive-window)
7. [Alignment workflow and worked example](#7-alignment-workflow-and-worked-example)
8. [Parameter reference](#8-parameter-reference)
9. [Python API](#9-python-api)
10. [Command line](#10-command-line)
11. [Validation](#11-validation)
12. [Troubleshooting](#12-troubleshooting)
13. [Limitations](#13-limitations)

---

## 1. Principle

In a Laue experiment a fixed crystal is illuminated by a *white* beam. Every
lattice plane family (hkl) picks the wavelength λ that satisfies Bragg's law,
λ = 2 d<sub>hkl</sub> sin θ<sub>B</sub>, and reflects it specularly. All
harmonics n(h k l) are reflected in the same direction (with λ/n), so a
**Laue spot corresponds to a direction of the reciprocal lattice**, not to a
single reflection. The spot positions depend only on the crystal *orientation*
and on the detector geometry, which is what makes Laue the standard tool to
align crystals.

OrientExpress works in **back-scattering**: the flat detector sits upstream of
the sample, perpendicular to the beam, and the beam passes through a hole in its
centre. The tool computes where the spots of a crystal of given orientation land
on that detector. You then change the orientation until the calculated spots
coincide with the measured ones.

## 2. Installation and start-up

Python ≥ 3.9 with `numpy`, `scipy`, `matplotlib`, `gemmi` and `h5py`.

```bash
pip install -e /path/to/ill-in5-laue          # provides the package and `laue-orient`
```

Without installation, add the repository folder to `sys.path`. This is the usual way in Mantid:

```python
import sys
sys.path.append("/path/to/ill-in5-laue")
import laue as lib                     # version-0 entry point, same as laueorient
tool = lib.Laue(cif_file=..., data_file=..., crystal_axes=(U, W))
```

or

```python
from laueorient import Laue
tool = Laue(cif_file=..., data_file=..., crystal_axes=(U, W))
```

Keep a reference to the returned object (`tool = ...`), otherwise Python may
garbage-collect the sliders and the window stops responding.
`Laue(...)` calls `plt.show()` at the end. In a plain Python script this blocks
until the window is closed. In the Mantid workbench, IPython or Jupyter
it returns at once. Use `show=False` to build the figure without showing it
(e.g. to save it).

## 3. Geometry and conventions

### 3.1 Laboratory frame

| axis | direction |
|---|---|
| **x** | along the incident beam **k**<sub>i</sub> (source → sample) |
| **z** | vertical, up |
| **y** | z × x, horizontal, perpendicular to the beam |

The detector is the plane x = −D (D = *detector distance*, mm), centred on the beam.

### 3.2 Crystal frame, B matrix

The Cartesian crystal frame is the `gemmi` orthogonalisation: **a** along x,
**b** in the (x, y) plane. The tool uses the following matrices:

* **A**: its columns are **a**, **b**, **c** (Å). A direction [uvw] is **r** = A·(u, v, w).
* **B** = (A<sup>−1</sup>)<sup>T</sup>: its columns are **a\***, **b\***, **c\*** (Å<sup>−1</sup>, without 2π). A reciprocal vector (hkl) is
  **q** = B·(h, k, l), with |**q**| = 1/d<sub>hkl</sub>.

This is valid for every crystal system. Version 0 used (h, k, l) directly as a
Cartesian vector, which is correct for cubic crystals only.

### 3.3 Crystal axes U and W

`crystal_axes=(U, W)` gives the orientation before any correction:

* **U** is the crystal axis expected **along the beam** (+x);
* **W** is the crystal axis expected **vertical** (+z).

The orientation matrix R<sub>0</sub> puts U exactly along +x and W in the
(x, z) plane with a positive z component. If W is not perpendicular to U, only
its component perpendicular to U is used (Gram–Schmidt) and a warning gives
the angle (U, W). The status line and the report then show what is actually
vertical.

`axes_type` selects what U and W mean:

* `'hkl'` (default): **reciprocal-lattice vectors**, i.e. the normals to the
  (hkl) planes. This is the natural choice when you think in terms of
  reflections, e.g. "the (1 −1 0) planes reflect back into the detector hole".
* `'uvw'`: **lattice directions** [uvw], e.g. "the c axis is vertical".

For cubic crystals both are the same. They differ otherwise: in a monoclinic
crystal (001) and [001] are β − 90° apart.

**Hexagonal and trigonal cells (hexagonal axes)**: 4-index Miller–Bravais
notation is accepted and converted:

* planes (h k i l) → (h k l), with the check i = −(h + k);
* directions [u v t w] → [u − t, v − t, w], with the check t = −(u + v).

### 3.4 Corrections Θ, Φ, Γ

The sliders apply a rotation in the **laboratory frame** after R<sub>0</sub>:

**g**<sub>lab</sub> = R<sub>z</sub>(Γ) R<sub>y</sub>(Φ) R<sub>x</sub>(Θ) R<sub>0</sub> B (h k l)

* **Θ**: about x, the beam;
* **Φ**: about y, horizontal and perpendicular to the beam;
* **Γ**: about z, the vertical.

The angles are in degrees and the rotations right-handed. This is
`scipy.spatial.transform.Rotation.from_euler('xyz', (Θ, Φ, Γ), degrees=True)`,
the same as version 0. Θ and Φ play the role of the two goniometer tilts, and Γ
the role of the rotation about the vertical (the OrientExpress ω axis, see §3.6).

The product R(Θ,Φ,Γ) R<sub>0</sub> B is the **UB matrix in the laboratory
frame** (`tool.ub_matrix`, q<sub>lab</sub> = UB·hkl, Å<sup>−1</sup>, no 2π).

### 3.5 Projection on the detector

Let σ be the angle between the unit vector **ĝ** and −x (back towards the
source). The specularly reflected ray **k̂**<sub>f</sub> = **x̂** − 2(**x̂**·**ĝ**)**ĝ**
makes the angle 2σ with −x. It hits the detector at the radius
**D tan 2σ**, in the direction of the (y, z) components of **ĝ**. Only
2σ < 90° can reach the detector (89° is used). The wavelength reflected by
the harmonic of spacing d is **λ = 2 d cos σ**.

### 3.6 Display coordinates and signs

The image is displayed in millimetres, origin on the beam axis. A point of
laboratory coordinates (y, z) on the detector is displayed at

**(X, Y) = (−y, −z)**

that is, the view from the sample towards the detector rotated by 180°. This
is the convention of version 0, validated against measured images, and it is
combined with the orientation in which the NeXus image is read (`io.py`). Two
consequences:

* The back-reflection spot in the beam hole is **−U**. With U = (1 −1 0) along
  **k**<sub>i</sub>, the central label reads (−1, 1, 0).
* **Γ has the same sense as the OrientExpress ω**. Runs 9105 (ω = 6°) and
  9106 (ω = −84°) of the same mounted YbGG crystal show (1 −1 0) and (1 1 −2)
  along the beam. The calculation reproduces this exactly with Γ = −90° = Δω
  (see `tests/test_simulation.py::test_gamma_has_the_sense_of_omega`).

The sense of Θ and Φ with respect to the tilt goniometers of a given sample
holder has not been calibrated. Check it once by moving a tilt by a known
amount (see §13).

## 4. Describing the crystal

Three possibilities, in order of preference:

1. **CIF file** (`cif_file=`): cell, space group and atoms. The CIF gives
   exact extinctions *and* neutron intensities. ICSD files work well. A CIF
   written in P 1 (e.g. from the Materials Project) also works: the extinctions
   then come from the vanishing structure factors.
2. **Lattice parameters** (`cell=(a, b, c, α, β, γ)`, `spacegroup="P 63/m m c"`
   or a space-group number). This gives geometry and space-group extinctions,
   with uniform intensities.
3. **Nothing**: a primitive cubic cell of 1 Å, without extinctions. This is the
   version-0 behaviour without CIF and is only useful for cubic crystals. A warning is issued.

A malformed CIF raises a `ValueError` naming the file and the line.

## 5. Reflections and intensities

### 5.1 Which reflections

All (h k l) with d ≥ **d_min** are generated with the exact index bound
|h| ≤ |**a**|/d<sub>min</sub>, and so on for k and l. By default
d<sub>min</sub> = V<sup>1/3</sup>/**hkl_max** (V: cell volume,
`hkl_max = 10`). For a cubic cell this is the sphere h² + k² + l² ≤ 100 of
version 0. Give `d_min` (Å) explicitly to control it directly.

The reflections are then **grouped by direction**: (h k l) = n·(h' k' l'), with
(h' k' l') coprime. Each group is one possible spot, which carries all its
allowed harmonics n.

### 5.2 Extinctions

* **Space group**: systematic absences (centring, screw axes, glide planes) via `gemmi`.
* **Structure** (with a CIF): reflections with |F|² < 10<sup>−10</sup> max|F|²
  are removed too. These are site-specific absences, e.g. (2 2 2) of silicon
  (diamond structure), or all absences when the CIF is in P 1.

A direction whose fundamental is extinct still gives a spot if a harmonic is
allowed. In YbGG (Ia-3d), (1 0 0) only exists through (4 0 0).

### 5.3 Intensity models

The relative intensity of a spot is

I<sub>spot</sub> = cos³(2σ) · Σ<sub>n</sub> w(λ<sub>n</sub>) I<sub>n</sub>

* `intensity='structure'` (default when the CIF has atoms):
  I<sub>n</sub> = |F(n h, n k, n l)|², neutron scattering lengths from `gemmi`.
* `intensity='uniform'`: I<sub>n</sub> = 1 for every allowed reflection. A spot
  is then weighted by its **multiplicity**, the number of allowed harmonics
  that superpose on it. This is useful when the structure is unknown or
  uncertain, or when you only want to judge the geometry.
* w(λ<sub>n</sub>) = 1 if λ<sub>n</sub> = 2 d<sub>n</sub> cos σ lies in
  `wavelength_band=(λmin, λmax)`, else 0. Without a band every harmonic counts
  (default, as in version 0). A band such as `(0.8, 3.2)` Å suppresses spots
  that the white beam cannot excite, mainly near the beam axis.
* cos³(2σ) is the solid angle of a flat-detector pixel (`obliquity=False` removes it).

Intensities are normalised by the strongest possible spot, so marker sizes stay
stable while you rotate. Marker area = `marker_scale` × 150 × (0.05 + f(I)),
with f set by `size_scale`: `'log'` (default, compresses the dynamic range),
`'sqrt'` or `'linear'`.

When many spots crowd along a zone line, large markers merge. Two other
styles draw all markers with the same small size (the **Markers** button
cycles size → alpha → color):

* `marker_style='alpha'`: one colour (`spot_color`, default `'tab:blue'`),
  opacity = 0.06 + 0.94 f(I). Weak spots stay faint, so you can draw many
  more of them, e.g. with `hkl_max=20` (about 1200 spots on the YbGG image
  instead of 140). The zone lines (the lines of Bragg spots) then appear
  clearly, which helps to recognise the pattern. Building the reflections
  takes 0.3 s for `hkl_max=20` and 1 s for 30; slider updates stay at a few ms.
* `marker_style='color'`: the intensity f(I) is shown by the colour, from
  weak (yellow) to strong (dark purple) with the default `spot_cmap='plasma_r'`.
  A small colour bar appears in the top-right corner.

```python
Laue(cif_file=..., data_file=..., crystal_axes=(U, W), marker_style="alpha", hkl_max=20)
```

| `marker_style='alpha'`, `hkl_max=20` | `marker_style='color'` |
|---|---|
| <img src="images/ybgg_9106_alpha.png" width="380"> | <img src="images/ybgg_9106_color.png" width="380"> |

<img src="images/ybgg_9106_uniform.png" alt="uniform intensities" style="zoom:45%;" />

*The same image as in the README with `intensity='uniform'`.*

## 6. The interactive window

* **Image**: grey scale clipped between the `image_clip` percentiles (1, 99.8).
  Add `despeckle=True` for cameras with many hot pixels (3×3 median filter).
* **Blue disks**: calculated spots, area ∝ intensity (§5.3). The `n_spots`
  most intense are drawn. With `marker_style='alpha'` or `'color'` all markers
  have the same size and the intensity is shown by opacity or colour (§5.3).
* **Labels**: indices of the `n_labels` most intense spots, in
  `label_fontsize` points (default 8). Labels that would overlap are skipped. `label='direction'` (default) shows the coprime
  direction indices. `label='reflection'` shows the lowest-order reflection
  actually diffracting, e.g. (4 0 0) instead of (1 0 0).
  `label_max_index` restricts the labels to low indices.
* **Brown label**: the lattice direction closest to the back-scattered beam,
  extinctions ignored. It tells which axis is near the beam.
* **Brown disk and cross**: the beam centre. Drag the disk with the left mouse
  button to move the whole calculated pattern. Dragging is disabled while the
  zoom or pan tool is active.
* **Status line**: the small-integer indices along the beam and the vertical,
  and their angular deviation. For example, `beam ~ (1,1,-2) (0.3 deg)` means
  the beam is 0.3° away from (1 1 −2).
* **Sliders**: Θ, Φ, Γ (± `angle_range`, 0.01° steps) and d
  (`distance_range`, by default ±20 mm around the initial distance).
* **Buttons**: **Reset** returns to the initial state. **Labels** shows or
  hides the labels. **Markers** cycles the marker style: size → alpha
  (opacity) → color. **Report** prints the orientation report in the console.

Programmatic control: `tool.set_rotation(theta=..., phi=..., gamma=...)`,
`tool.set_distance(d)`, `tool.set_beam_center(x, y)`, `tool.reset()`,
`tool.toggle_labels()`, `tool.set_marker_style("alpha")`, `tool.toggle_marker_style()`,
`tool.save("fig.png")`, `tool.report()`. Values outside a slider range extend
the range.

**Detector distance.** If `detector_distance` is not given, the value of the
OrientExpress `horizontal` motor stored in the NeXus file is used when it is
plausible (10–200 mm); otherwise 45 mm. It is a starting value. Refine it with
the d slider: the distance scales the pattern radially.

## 7. Alignment workflow and worked example

### 7.1 Workflow

1. Take a Laue image of the mounted crystal.
2. Choose U, the axis you believe is along the beam, and W, the axis you
   believe is vertical. If they are not perpendicular, you get a warning.
3. Start the tool. If the pattern looks nothing like the image, try other
   candidate U, or −W, or use the status line to see what the calculation
   currently puts along the beam.
4. Adjust **Γ** first. It corrects the misalignment of the crystal axes with
   respect to the goniometer axes, about the vertical. Near the centre, the
   pattern shifts horizontally.
5. Adjust **Θ** (rotation about the beam: the pattern turns rigidly about the
   centre) and **Φ** (near the centre, the pattern shifts vertically).
6. Adjust **d** and the beam centre if needed. Spots far from the centre are the
   most sensitive to d.
7. Click **Report**. Θ and Φ are the tilts to apply on the sample support. The
   report also lists the actual crystal directions along the beam, horizontal
   and vertical, in both (hkl) and [uvw] notation, with their deviation from
   the nearest low-index axes, and the UB matrix.
8. Correct the support, take a new image and iterate.

### 7.2 Worked example: Yb₃Ga₅O₁₂ (experiment 4-05-915)

The garnet YbGG is cubic (Ia-3d). With the cube diagonal (1 1 1) roughly
vertical, (1 −1 0) and (1 1 −2) are orthogonal axes in the horizontal plane.
If (1 −1 0) is expected along the beam:

```python
tool = Laue(cif_file="icsd_YbGG_23851.cif", data_file="../rawdata/009067.nxs",
            crystal_axes=([1, -1, 0], [1, 1, 1]))
```

Because OrientExpress works in back-scattering, the planes that reflect into
the detector hole are −U: the central label reads (−1, 1, 0).

The first image, supposed to have (1 −1 1) along **k**<sub>i</sub>, looked
far off:

<img src="../README.assets/90067_before_corrections.png" alt="before" style="zoom:30%;" />

The expected axis was nevertheless found by rotating about the three axes.
After the corrections, the calculated neutron intensities match the
OrientExpress image:

<img src="../README.assets/90067_after_corrections.png" alt="after" style="zoom:30%;" />

The goniometers were off by 3° and 9°. The first thing to remove, however, was
the −13.3° misalignment (Γ) of the crystal axes with respect to the
goniometer axes.

After the crystal was remounted on its support, the second axis in the plane
was examined with `crystal_axes=([1, 1, -2], [1, 1, 1])`:

<img src="../README.assets/90079_all-1773858557767-2.png" alt="90079" style="zoom:33%;" />

Left: before corrections; right: after. The crystal axes are now along the
goniometer axes of the instrument (Γ ≃ 0) and, more importantly, along those of
the crystal support. The tilts Θ (about the beam) and Φ (perpendicular to
the beam) give the corrections to apply on the support. After these
corrections the orientation is good enough for a ToF or TAS spectrometer
(runs 9105 and 9106; see `tests/data/README.md` for these files):

<img src="images/ybgg_9105_1-10.png" alt="9105" style="zoom:45%;" />

## 8. Parameter reference

`Laue(...)` keywords (`laueorient.gui.Laue`):

| keyword | default | meaning |
|---|---|---|
| `cif_file` | `None` | CIF file (cell, space group, atoms) |
| `data_file` | `None` | detector image: `.nxs`/HDF5 or picture; `None` = simulation only |
| `crystal_axes` | `([1,0,0],[0,0,1])` | (U // beam, W vertical), 3 or 4 indices |
| `axes_type` | `'hkl'` | `'hkl'` plane normals or `'uvw'` lattice directions |
| `rotation` | `(0,0,0)` | initial (Θ, Φ, Γ), degrees |
| `detector_distance` | from file, else 45 | sample–detector distance, mm |
| `detector_size` | `(252, 198)` | detector width, height, mm (OrientExpress) |
| `beam_center` | `(0, 0)` | beam position on the display, mm |
| `cell` | `None` | (a, b, c, α, β, γ) when there is no CIF |
| `spacegroup` | `None` | symbol or number when there is no CIF (P 1 if omitted) |
| `intensity` | auto | `'structure'` (CIF with atoms) or `'uniform'` |
| `hkl_max` | `10` | d_min = V<sup>1/3</sup>/hkl_max |
| `d_min` | `None` | smallest d-spacing, Å (overrides `hkl_max`) |
| `wavelength_band` | `None` | (λmin, λmax), Å |
| `obliquity` | `True` | cos³(2σ) flat-detector factor |
| `n_spots` | `5000` | maximum number of spots drawn |
| `n_labels` | `30` | number of labelled spots |
| `label_max_index` | `None` | label only spots with √(h²+k²+l²) ≤ value |
| `label` | `'direction'` | or `'reflection'` |
| `label_fontsize` | `8` | label font size, points (central label +2) |
| `marker_scale` | `1.0` | marker area factor |
| `size_scale` | `'log'` | `'log'`, `'sqrt'`, `'linear'` (intensity → area or colour) |
| `marker_style` | `'size'` | `'size'` (area ∝ f(I)), `'alpha'` (same size, opacity ∝ f(I)) or `'color'` (same size, colour ∝ f(I)) |
| `spot_color` | `'tab:blue'` | marker colour in `'size'` and `'alpha'` styles |
| `spot_cmap` | `'plasma_r'` | marker colour map in `'color'` style |
| `angle_range` | `90` | ± range of the angle sliders, degrees |
| `distance_range` | d ± 20 | (min, max) of the distance slider, mm |
| `image_clip` | `(1, 99.8)` | grey-scale percentiles |
| `cmap` | `'gray_r'` | image colour map |
| `despeckle` | `False` | 3×3 median filter on the image |
| `show` | `True` | call `plt.show()` |

Version-0 keywords still accepted: `Kint` → `marker_scale`; `max_hkl`
(threshold on h²+k²+l² for labels) → `label_max_index = √max_hkl`;
`n_keep` → `n_spots`; `nb_hkl` (ignored).

## 9. Python API

The core has no graphics and can be used in scripts, notebooks or fits.

```python
from laueorient import Crystal, LaueSimulator, read_image

cr = Crystal.from_cif("icsd_YbGG_23851.cif")      # or Crystal.from_parameters(cell, sg)
cr.B, cr.A                                        # reciprocal / direct bases (columns)
cr.d_spacing([[4, 0, 0]])                         # Å
cr.systematically_absent([[1, 0, 0]])             # space-group extinctions
cr.structure_factor_squared([[4, 0, 0]])          # neutron |F|², fm²

sim = LaueSimulator(cr, u=[1, -1, 0], w=[1, 1, 1], axes_type="hkl",
                    intensity="structure", hkl_max=10, wavelength_band=None)
spots = sim.spots(rotation=(0.4, 0.4, 0.4), distance=45.5,
                  detector_size=(252, 198), beam_center=(0, 0), n_spots=None)
spots.x, spots.y          # display coordinates, mm (sorted by increasing intensity)
spots.intensity           # relative intensity
spots.hkl                 # coprime direction indices
spots.reflection          # lowest-order reflection diffracting on each spot
spots.two_sigma           # angle between reflected ray and -k_i, degrees
spots.central             # dict(hkl, x, y, angle) of the direction nearest -k_i

sim.ub_matrix((0.4, 0.4, 0.4))           # q_lab = UB @ hkl
sim.lab_axes((0.4, 0.4, 0.4), kind="uvw")  # crystal axes along beam / horizontal / vertical

image, metadata = read_image("009105.nxs")  # 2D array (row 0 on top) + run, title, motors
```

`Laue` exposes `crystal`, `sim`, `spots` (the last `SpotSet`), `image`,
`metadata`, `fig`, `ax`, `rotation`, `distance`, `beam_center`, `ub_matrix`,
and the methods of §6.

## 10. Command line

```
laue-orient [data_file] [--cif FILE | --cell a b c al be ga [--spacegroup SG]]
            [-U h k l] [-W h k l] [--uvw] [--rotation TH PHI GA] [-d D]
            [--beam-center X Y] [--uniform] [--hkl-max N] [--d-min D]
            [--band LMIN LMAX] [--marker-scale S] [--marker-style {size,alpha,color}]
            [--size-scale {log,sqrt,linear}] [--spot-color C] [--spot-cmap CMAP]
            [--label-fontsize PT]
            [--despeckle] [--save FILE]
```

`python -m laueorient ...` is equivalent. With `--save` the figure is written
and the program exits (no window). The orientation report is always printed.

## 11. Validation

The test suite (`pytest`, 47 tests) checks the following:

* **Metric**: d-spacings against `gemmi` and Aᵀ B = 1 for the seven crystal
  systems; (hkl) normals are perpendicular to the directions lying in the plane.
* **Projection**: positions against an explicit specular reflection and ray–plane intersection.
* **Symmetry**: the spot pattern (positions *and* intensities) is invariant
  under the expected rotation about the beam:
  * 3-fold for cubic (1 1 1);
  * 4-fold for tetragonal (0 0 1);
  * 2-fold (and not 4-fold) for tetragonal (1 0 0);
  * 6-fold for hexagonal (0 0 0 1);
  * 3-fold (and not 6-fold) for R−3m;
  * 2-fold for the monoclinic unique axis.
  Any error in the B matrix or in R<sub>0</sub> breaks these symmetries.
* **Regression**: for YbGG, the spot positions are identical (to 10<sup>−8</sup> mm)
  to those of version 0, which was validated on OrientExpress images. All spots
  that version 0 drew with positive intensity are still drawn.
* **Extinctions**: Ia-3d (h00: h = 4n) from both the ICSD CIF and a P 1
  Materials Project CIF; the (2 2 2) site extinction of silicon.
* **Conventions**: Γ reproduces the ω rotation between runs 9105 and 9106.
* **Readers and GUI**: both NeXus layouts, generic HDF5, pictures; sliders,
  dragging, reset, labels, marker styles, report, command line (headless).

## 12. Troubleshooting

| symptom | what to do |
|---|---|
| Window frozen / sliders do nothing | keep a reference: `tool = Laue(...)` |
| No window from a script | `show=True` (default) needs a GUI backend; with `MPLBACKEND=Agg` use `tool.save()` |
| Pattern looks right but slightly too large/small | adjust d (slider or `detector_distance`) |
| Pattern shifted as a whole | drag the beam centre, or `beam_center=(x, y)` |
| Pattern mirrored / upside down | try −W (or −U); check `axes_type` for non-cubic crystals |
| Warning "U and W are not perpendicular" | intended for non-cubic crystals; W is orthogonalised, the status line shows what is really vertical |
| Too many / too few spots | `hkl_max` or `d_min`, `n_spots`, `wavelength_band` |
| Spots merge along zone lines | `marker_style='alpha'` (with `hkl_max=20` to see the lines) or `'color'` |
| Spots without counterpart near the centre | add a wavelength band, e.g. `(0.8, 3.2)` |
| Many black dots on the image | `despeckle=True`, or narrower `image_clip` |
| `ValueError: Cannot parse CIF file` | the CIF is malformed; `gemmi` gives the line |
| `intensity='structure' needs a CIF...` | give a CIF with atoms or use `intensity='uniform'` |

## 13. Limitations

* **Sign of the tilts**: the display convention (§3.6) reproduces the
  measured images and the sense of ω. The sense of Θ and Φ relative to the
  tilt goniometers of a particular sample holder must be checked once on the
  instrument: apply a known tilt and see which way the pattern moves.
* The intensity model is meant for **recognising spots**, not for
  quantitative work. It ignores the source spectrum, absorption,
  extinction and the λ<sup>4</sup>/sin²θ Laue–Lorentz factor; Debye–Waller
  factors are those given in the CIF.
* Flat detector perpendicular to the beam, centred on the beam; no detector
  tilt; no magnetic reflections.
* The detector size defines the image extent. The pixel size stored in the
  NeXus files (1 × 1) is not used.
