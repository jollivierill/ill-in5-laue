"""
Backward-compatible entry point (version 0 scripts keep working)::

    import sys
    sys.path.append("/path/to/ill-in5-laue")
    import laue as lib
    aa = lib.Laue(cif_file="crystal.cif", data_file="009104.nxs",
                  crystal_axes=([1, -1, 0], [1, 1, 1]))

The implementation lives in the :mod:`laueorient` package.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
if _here not in sys.path:
    sys.path.insert(0, _here)

from laueorient import Crystal, LaueSimulator, read_image, __version__  # noqa: E402,F401
from laueorient.gui import Laue  # noqa: E402,F401
