"""Regenerate the figures of docs/images (run from the repository root).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from laueorient import Laue  # noqa: E402

DATA = os.path.join(ROOT, "tests", "data")
OUT = os.path.join(ROOT, "docs", "images")
os.makedirs(OUT, exist_ok=True)
ybgg = os.path.join(DATA, "icsd_YbGG_23851.cif")

cases = {
    "ybgg_9105_1-10.png": dict(cif_file=ybgg, data_file=os.path.join(DATA, "009105.nxs"),
                               crystal_axes=([1, -1, 0], [1, 1, 1]),
                               rotation=(0.4, 0.4, 0.4), detector_distance=45.53),
    "ybgg_9106_11-2.png": dict(cif_file=ybgg, data_file=os.path.join(DATA, "009106.nxs"),
                               crystal_axes=([1, 1, -2], [1, 1, 1]),
                               rotation=(1.6, -0.2, 0.2), detector_distance=42.3),
    "ybgg_9106_uniform.png": dict(cif_file=ybgg, data_file=os.path.join(DATA, "009106.nxs"),
                                  crystal_axes=([1, 1, -2], [1, 1, 1]), intensity="uniform",
                                  rotation=(1.6, -0.2, 0.2), detector_distance=42.3),
    "ybgg_9106_color.png": dict(cif_file=ybgg, data_file=os.path.join(DATA, "009106.nxs"),
                                crystal_axes=([1, 1, -2], [1, 1, 1]), marker_style="color",
                                rotation=(1.6, -0.2, 0.2), detector_distance=42.3),
    "ybgg_9106_alpha.png": dict(cif_file=ybgg, data_file=os.path.join(DATA, "009106.nxs"),
                                crystal_axes=([1, 1, -2], [1, 1, 1]), marker_style="alpha",
                                hkl_max=20, rotation=(1.6, -0.2, 0.2), detector_distance=42.3),
    "apophyllite_001.png": dict(cif_file=os.path.join(DATA, "apophyllite-9000245.cif"),
                                crystal_axes=([0, 0, 1], [1, 0, 0])),
    "hexagonal_0001.png": dict(cell=(3.21, 3.21, 5.21, 90, 90, 120), spacegroup="P 63/m m c",
                               crystal_axes=([0, 0, 0, 1], [1, 0, -1, 0])),
    "monoclinic_010.png": dict(cell=(5.1, 6.2, 7.3, 90, 104.5, 90), spacegroup="P 1 21/c 1",
                               crystal_axes=([0, 1, 0], [0, 0, 1]), axes_type="uvw",
                               rotation=(0, 5, 0)),
}
for name, kw in cases.items():
    Laue(show=False, **kw).save(os.path.join(OUT, name), dpi=90)
    print("wrote", name)
