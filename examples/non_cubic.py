"""
Non-cubic crystals: tetragonal from a CIF, hexagonal and monoclinic from parameters.
Simulation only (no image). Run from the repository root.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

import matplotlib.pyplot as plt  # noqa: E402
from laueorient import Laue  # noqa: E402

DATA = os.path.join(ROOT, "tests", "data")

# Tetragonal apophyllite (P4/mnc): c* along the beam, a* vertical -> 4-fold pattern
apo = Laue(cif_file=os.path.join(DATA, "apophyllite-9000245.cif"),
           crystal_axes=([0, 0, 1], [1, 0, 0]), show=False)

# Hexagonal (P63/mmc), Miller-Bravais indices accepted: (0001) along the beam
hexa = Laue(cell=(3.21, 3.21, 5.21, 90, 90, 120), spacegroup="P 63/m m c",
            crystal_axes=([0, 0, 0, 1], [1, 0, -1, 0]), show=False)

# Monoclinic (P21/c): the unique axis b along the beam, given as a direction [010]
mono = Laue(cell=(5.1, 6.2, 7.3, 90, 104.5, 90), spacegroup="P 1 21/c 1",
            crystal_axes=([0, 1, 0], [0, 0, 1]), axes_type="uvw", show=False)

for t in (apo, hexa, mono):
    print(t.report(), "\n")
plt.show()
