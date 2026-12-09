"""
Reading Laue detector images.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

* OrientExpress NeXus files (``.nxs``, HDF5) written at the ILL. Two layouts are
  known: ``entry0/data/CameraDetector_data`` (Psl camera) and
  ``entry0/instrument/detector/data1`` (Zwo camera). Other HDF5 files are
  searched for the largest 2D (or 2D x 1) dataset.
* Ordinary pictures (png, jpg, tif, ...), read with matplotlib, converted to grey.

The returned array is oriented for ``imshow(..., origin='upper')``.
"""
from __future__ import annotations

import os
from typing import Dict, Optional, Tuple

import numpy as np

__all__ = ["read_image", "NEXUS_IMAGE_PATHS"]

NEXUS_IMAGE_PATHS = ("entry0/data/CameraDetector_data",
                     "entry0/instrument/detector/data1")

_METADATA = {
    "run_number": "entry0/run_number",
    "title": "entry0/title",
    "experiment_identifier": "entry0/experiment_identifier",
    "start_time": "entry0/start_time",
    "horizontal": "entry0/instrument/horizontal/value",
    "omega": "entry0/instrument/omega/value",
    "tilt1": "entry0/instrument/tilt1/value",
    "tilt2": "entry0/instrument/tilt2/value",
}

_HDF5_EXT = (".nxs", ".h5", ".hdf", ".hdf5", ".nx5")


def _scalar(value):
    value = np.asarray(value).ravel()
    if value.size == 0:
        return None
    v = value[0]
    if isinstance(v, bytes):
        return v.decode(errors="replace").strip()
    if isinstance(v, np.generic):
        return v.item()
    return v


def _find_image_dataset(h5):
    import h5py
    best = []

    def visit(name, obj):
        if isinstance(obj, h5py.Dataset):
            shape = tuple(s for s in obj.shape if s != 1)
            if len(shape) == 2 and min(shape) > 16:
                best.append((obj.size, name))
    h5.visititems(visit)
    if not best:
        raise KeyError("no 2D image dataset found")
    return max(best)[1]


def _read_nexus(path: str) -> Tuple[np.ndarray, Dict]:
    import h5py
    with h5py.File(path, "r") as h5:
        for key in NEXUS_IMAGE_PATHS:
            if key in h5:
                break
        else:
            key = _find_image_dataset(h5)
        raw = np.asarray(h5[key][()], dtype=float)
        meta = {"dataset": key}
        for name, p in _METADATA.items():
            if p in h5:
                meta[name] = _scalar(h5[p][()])
    raw = np.squeeze(raw)
    if raw.ndim != 2:
        raise ValueError(f"{path}:{key} is not a 2D image (shape {raw.shape})")
    # OrientExpress stores (horizontal, vertical); flip so that row 0 is the top
    return np.flipud(raw.T), meta


def _read_picture(path: str) -> Tuple[np.ndarray, Dict]:
    from matplotlib.image import imread
    img = np.asarray(imread(path), dtype=float)
    if img.ndim == 3:
        img = img[..., :3].mean(axis=2)           # grey, alpha dropped
    return img, {"dataset": os.path.basename(path)}


def read_image(path: str) -> Tuple[np.ndarray, Dict]:
    """
    Read a detector image.

    Returns
    -------
    image : 2D float ndarray, row 0 at the top of the display.
    metadata : dict (``run_number``, ``title``, ``horizontal`` ... when available).
    """
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Image file not found: {path}")
    ext = os.path.splitext(path)[1].lower()
    if ext in _HDF5_EXT:
        img, meta = _read_nexus(path)
    else:
        img, meta = _read_picture(path)
    meta["file"] = path
    return img, meta


def distance_from_metadata(meta: Dict, valid: Tuple[float, float] = (10.0, 200.0)) -> Optional[float]:
    """Detector distance guess (mm) from the OrientExpress ``horizontal`` motor, if plausible."""
    value = meta.get("horizontal")
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if valid[0] <= value <= valid[1] else None
