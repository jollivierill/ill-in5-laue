# Test data

The CIF files and `baseline_v0_YbGG.npz` (reference spot positions from
version 0) are part of the repository.

The experimental images are **not** in the git repository because of their size:

| file | content |
|---|---|
| `009105.nxs` | OrientExpress, Yb₃Ga₅O₁₂, ω = 6°, (1 −1 0) along the beam (ILL experiment 4-05-915) |
| `009106.nxs` | same crystal, ω = −84°, (1 1 −2) along the beam |
| `Silicon_crystal.jpg` | a picture, used to test the image reader |

Copy them into this folder, or set `LAUE_TEST_DATA` to the folder that
contains them. Without them, the tests that need them are skipped and the
YbGG examples (`examples/ybgg_orientexpress.py`, `examples/make_doc_figures.py`)
cannot run.
