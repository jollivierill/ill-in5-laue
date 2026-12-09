"""
YbGG (Yb3Ga5O12, Ia-3d, cubic) on OrientExpress, experiment 4-05-915 (cycle 251).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Run from the repository root:   python examples/ybgg_orientexpress.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from laueorient import Laue  # noqa: E402

DATA = os.path.join(ROOT, "tests", "data")
cif = os.path.join(DATA, "icsd_YbGG_23851.cif")

# (1,-1,0) along the beam, (1,1,1) vertical
tool = Laue(cif_file=cif,
            data_file=os.path.join(DATA, "009105.nxs"),
            crystal_axes=([1, -1, 0], [1, 1, 1]),
            rotation=(0.4, 0.4, 0.4),          # corrections found with the sliders
            detector_distance=45.5)

# second image, (1,1,-2) along the beam:
# tool = Laue(cif_file=cif, data_file=os.path.join(DATA, "009106.nxs"),
#             crystal_axes=([1, 1, -2], [1, 1, 1]), rotation=(1.6, -0.2, 0.2),
#             detector_distance=42.3)

print(tool.report())
