"""Command line: ``laue-orient image.nxs --cif crystal.cif -U 1 -1 0 -W 1 1 1``.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
from __future__ import annotations

import argparse
from typing import List, Optional


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="laue-orient",
                                description="Interactive Laue crystal alignment (OrientExpress).",
                                epilog="Documentation: https://jollivierill.github.io/ill-in5-libs-docs/")
    p.add_argument("data_file", nargs="?", help="detector image (.nxs, .png, .jpg, ...)")
    p.add_argument("--cif", dest="cif_file", help="CIF file of the crystal")
    p.add_argument("--cell", type=float, nargs=6, metavar=("a", "b", "c", "al", "be", "ga"),
                   help="lattice parameters if no CIF (Angstrom, degrees)")
    p.add_argument("--spacegroup", help="space group if no CIF, e.g. 'P 63/m m c'")
    p.add_argument("-U", type=float, nargs="+", default=[1, 0, 0],
                   help="axis along the beam (3 or 4 indices)")
    p.add_argument("-W", type=float, nargs="+", default=[0, 0, 1],
                   help="vertical axis (3 or 4 indices)")
    p.add_argument("--uvw", action="store_true", help="U, W are lattice directions [uvw]")
    p.add_argument("--rotation", type=float, nargs=3, default=(0, 0, 0),
                   metavar=("THETA", "PHI", "GAMMA"), help="initial rotations (deg)")
    p.add_argument("-d", "--distance", type=float, help="sample-detector distance (mm)")
    p.add_argument("--beam-center", type=float, nargs=2, default=(0, 0), metavar=("X", "Y"))
    p.add_argument("--uniform", action="store_true",
                   help="same intensity for all allowed reflections")
    p.add_argument("--hkl-max", type=float, default=10)
    p.add_argument("--d-min", type=float)
    p.add_argument("--band", type=float, nargs=2, metavar=("LMIN", "LMAX"),
                   help="wavelength band (Angstrom)")
    p.add_argument("--marker-scale", type=float, default=1.0)
    p.add_argument("--label-fontsize", type=float, default=8.0,
                   help="font size of the spot labels (points)")
    p.add_argument("--marker-style", choices=("size", "alpha", "color"), default="size",
                   help="intensity shown by marker size (default), opacity or colour")
    p.add_argument("--size-scale", choices=("log", "sqrt", "linear"), default="log",
                   help="mapping from intensity to marker size, opacity or colour")
    p.add_argument("--spot-color", default="tab:blue",
                   help="marker colour in the 'size' and 'alpha' styles")
    p.add_argument("--spot-cmap", default="plasma_r",
                   help="marker colour map in the 'color' style")
    p.add_argument("--despeckle", action="store_true", help="3x3 median filter on the image")
    p.add_argument("--save", help="save the figure to this file and exit")
    return p


def main(argv: Optional[List[float]] = None):
    args = build_parser().parse_args(argv)
    if args.save:
        import matplotlib
        matplotlib.use("Agg")
    from .gui import Laue
    tool = Laue(cif_file=args.cif_file, data_file=args.data_file,
                crystal_axes=(args.U, args.W), axes_type="uvw" if args.uvw else "hkl",
                rotation=args.rotation, detector_distance=args.distance,
                beam_center=tuple(args.beam_center), cell=args.cell,
                spacegroup=args.spacegroup, intensity="uniform" if args.uniform else None,
                hkl_max=args.hkl_max, d_min=args.d_min, wavelength_band=args.band,
                marker_scale=args.marker_scale, marker_style=args.marker_style,
                size_scale=args.size_scale, spot_color=args.spot_color,
                spot_cmap=args.spot_cmap, label_fontsize=args.label_fontsize,
                despeckle=args.despeckle,
                show=not args.save)
    print(tool.report())
    if args.save:
        tool.save(args.save)
    return tool


if __name__ == "__main__":
    main()
