"""
laueorient: crystal alignment from back-scattering Laue images (ILL OrientExpress).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

>>> from laueorient import Laue
>>> tool = Laue(cif_file="crystal.cif", data_file="009105.nxs",
...             crystal_axes=([1, -1, 0], [1, 1, 1]))
"""
from .crystal import Crystal, to_three_index
from .simulation import LaueSimulator, SpotSet
from .io import read_image

__version__ = "1.0.0"
__all__ = ["Laue", "Crystal", "LaueSimulator", "SpotSet", "read_image", "to_three_index",
           "__version__"]


def __getattr__(name):
    # import the matplotlib GUI lazily (the core does not need a display)
    if name == "Laue":
        from .gui import Laue
        return Laue
    raise AttributeError(f"module 'laueorient' has no attribute {name!r}")
