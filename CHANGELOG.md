# Changelog

## Unreleased

### Changed
* `help()` texts (and `laue-orient --help`) point to the documentation site
  https://jollivierill.github.io/ill-in5-libs-docs/.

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
* Marker styles (`marker_style`, CLI `--marker-style`, **Markers** button):
  `'size'` (area grows with the intensity, default), `'alpha'` (same size,
  opacity grows with the intensity: with `hkl_max=20` the lines of Bragg spots
  appear) and `'color'` (same size, colour map `spot_cmap`, with a colour bar).
  `spot_color`, `size_scale`; `set_marker_style()`, `toggle_marker_style()`.
* Label font size `label_fontsize` (default 8 pt, CLI `--label-fontsize`).
* Optional median despeckle, percentile grey-scale clipping.
* Command line `laue-orient` / `python -m laueorient`.
* `pyproject.toml`, pytest suite (47 tests), README, user manual, examples, MIT license.
  The experimental test images are not in the repository; the tests that need
  them are skipped when they are missing (`tests/data/README.md`).

### Changed
* Much faster: reflections and structure factors are computed once.
  Version 0 recomputed them, one `gemmi` call per reflection in Python, at
  every slider move.
* Spot intensities use |F|² (version 0: log|F| times an X-ray polarisation
  term). Marker sizes are normalised once, so they no longer rescale while rotating.
* Labels: the most intense spots, overlaps skipped (version 0 merged spots with
  an O(N²) loop); 8 pt instead of 6.
* The central label is the lattice direction closest to the back-scattered beam.

### Fixed
* Moving the beam centre now redraws the pattern immediately.
* `crystal_axes` stored as a one-element tuple (typo); unused `nb_hkl`/`n_keep`.

### Compatibility
* `import laue as lib; lib.Laue(...)` still works with the same keywords
  (`Kint`, `max_hkl`, `n_keep`, `nb_hkl` accepted).
* Spot positions are identical to version 0 (regression test).
