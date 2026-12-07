# Changelog

## Unreleased

### New
* New marker styles, chosen with `marker_style` (CLI `--marker-style`, with
  `--size-scale`, `--spot-color` and `--spot-cmap`). The
  **Markers** button cycles through them, and `set_marker_style()` /
  `toggle_marker_style()` do the same from a script. Both draw all
  calculated spots with the same size, which keeps crowded zone lines readable:
  * `'alpha'`: one colour (`spot_color`), opacity grows with the intensity.
    Weak spots stay faint, so many more spots can be drawn (`hkl_max=20`)
    and the lines of Bragg spots appear.
  * `'color'`: intensity shown by the colour (`spot_cmap`, default
    `'plasma_r'`), with a small colour bar.

### Changed
* Spot labels larger (8 pt instead of 6, central label 10 pt), set by the new
  `label_fontsize` parameter (CLI `--label-fontsize`); the overlap test scales with it.
* Default `n_spots` raised from 1000 to 5000, so that `hkl_max=20` is not truncated.

## 1.0.0 — 2026-12-07

Complete refactoring of version 0 (`laue.py` + `libs/eulerrotationslib.py`, now in `legacy/`).

### New
* **All crystal systems.** U and W are converted to Cartesian vectors with the
  B matrix (reciprocal, `axes_type='hkl'`, default) or the A matrix (direct,
  `axes_type='uvw'`). If W is not perpendicular to U, it is orthogonalised
  (Gram–Schmidt) with a warning. 4-index Miller–Bravais notation is accepted.
* Crystal from lattice parameters + space group when no CIF is available (`cell=`, `spacegroup=`).
* Exact space-group extinctions (`gemmi`) plus extinctions from vanishing |F|²
  (site-specific absences, CIF in P 1).
* Spots grouped by reciprocal-lattice direction, with all harmonics summed.
  `intensity='uniform'` (all allowed reflections equal, so a spot is weighted
  by its multiplicity) or `'structure'` (neutron |F|²).
* Optional wavelength band and flat-detector obliquity factor cos³(2σ).
* Reflection range set by `d_min` (or `hkl_max`, which matches version 0 for cubic cells).
* Status line with the crystal axes along the beam and the vertical; **Report**
  button (orientation, axes in hkl and uvw, UB matrix); **Reset** and **Labels** buttons.
* Programmatic control: `set_rotation`, `set_distance`, `set_beam_center`,
  `reset`, `save`, `report`, `ub_matrix`.
* Detector distance read from the NeXus `horizontal` motor when not given.
* Readers for both OrientExpress camera layouts, generic HDF5 files and pictures (png/jpg/tif).
  `silx` is no longer needed.
* Optional median despeckle, percentile grey-scale clipping.
* Command line `laue-orient` / `python -m laueorient`.
* `pyproject.toml`, pytest suite (45 tests), README, user manual, examples.

### Changed
* Much faster: reflections and structure factors are computed once.
  Version 0 recomputed them, one `gemmi` call per reflection in Python, at
  every slider move.
* Spot intensities use |F|² (version 0: log|F| times an X-ray polarisation
  term). Marker sizes are normalised once, so they no longer rescale while rotating.
* Labels: the most intense spots, overlaps skipped (version 0 merged spots with an O(N²) loop).
* The central label is the lattice direction closest to the back-scattered beam.

### Fixed
* Moving the beam centre now redraws the pattern immediately.
* `crystal_axes` stored as a one-element tuple (typo); unused `nb_hkl`/`n_keep`.

### Compatibility
* `import laue as lib; lib.Laue(...)` still works with the same keywords
  (`Kint`, `max_hkl`, `n_keep`, `nb_hkl` accepted).
* Spot positions are identical to version 0 (regression test).
