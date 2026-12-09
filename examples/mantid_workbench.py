"""
Typical use from the Mantid workbench script editor (the figure stays interactive).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Adapt the paths; the experiment raw data are read-only.
"""
import os
import sys

sys.path.append("/path/to/ill-in5-laue")       # <- this repository
import laue as lib                              # version-0 compatible entry point
from importlib import reload
reload(lib)

raw = "/path/to/exp_x-xx-xxx/rawdata/"          # OrientExpress NeXus files
cif = "icsd_YbGG_23851.cif"

tool = lib.Laue(cif_file=cif,
                data_file=os.path.join(raw, "009104.nxs"),
                crystal_axes=([1, -1, 0], [1, 1, 1]))   # U // beam, W vertical

# After adjusting the sliders: tool.report() prints the orientation and UB matrix
