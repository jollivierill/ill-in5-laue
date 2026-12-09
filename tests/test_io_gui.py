"""Unit tests of :mod:`laueorient.io` and of the window (:mod:`laueorient.gui`).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import os

import h5py
import numpy as np
import pytest

from conftest import data
from laueorient.io import distance_from_metadata, read_image

YBGG = data("icsd_YbGG_23851.cif")


def test_read_orientexpress_nexus():
    img, meta = read_image(data("009105.nxs"))
    assert img.shape == (1320, 1726)
    assert meta["run_number"] == 9105
    assert meta["dataset"] == "entry0/data/CameraDetector_data"
    assert abs(distance_from_metadata(meta) - 45.2) < 1e-3


def test_read_other_layouts(tmp_path):
    raw = np.arange(40 * 30, dtype=np.uint16).reshape(40, 30, 1)
    f = tmp_path / "zwo.nxs"
    with h5py.File(f, "w") as h:
        h["entry0/instrument/detector/data1"] = raw
        h["entry0/instrument/horizontal/value"] = np.array([57.8], dtype=np.float32)
    img, meta = read_image(str(f))
    np.testing.assert_array_equal(img, np.flipud(raw[..., 0].T))
    assert abs(distance_from_metadata(meta) - 57.8) < 1e-4
    g = tmp_path / "other.h5"
    with h5py.File(g, "w") as h:
        h["some/where/image"] = raw[..., 0]
        h["small"] = np.zeros(3)
    img, meta = read_image(str(g))
    assert meta["dataset"] == "some/where/image" and img.shape == (30, 40)


def test_read_picture():
    img, meta = read_image(data("Silicon_crystal.jpg"))
    assert img.ndim == 2 and img.size > 0
    with pytest.raises(FileNotFoundError):
        read_image(data("missing.nxs"))


def test_gui_smoke(tmp_path):
    from laueorient import Laue
    tool = Laue(cif_file=YBGG, data_file=data("009105.nxs"),
                crystal_axes=([1, -1, 0], [1, 1, 1]), rotation=(0.4, 0.4, 0.4), show=False)
    assert tool.distance == pytest.approx(45.2, abs=1e-3)   # from the NeXus file
    n0 = len(tool.spots)
    assert n0 > 50 and len(tool.labels) > 5
    tool.set_rotation(gamma=95.0)                              # outside the slider range
    assert tool.rotation == (0.4, 0.4, 95.0)
    tool.set_distance(50.0)
    assert tool.distance == 50.0
    tool.set_beam_center(2.0, -1.0)
    assert np.isclose(tool.spots.central["x"] - 2.0,
                      tool.sim.spots(tool.rotation, 50.0).central["x"])
    tool.toggle_labels()
    assert tool.labels == []
    tool.reset()
    assert tool.rotation == (0.4, 0.4, 0.4) and tool.beam_center == (0.0, 0.0)
    assert len(tool.spots) == n0
    assert "UB" in tool.report()
    out = tmp_path / "fig.png"
    tool.save(str(out))
    assert out.stat().st_size > 1000


def test_gui_drag_beam_center():
    from matplotlib.backend_bases import MouseEvent
    from laueorient import Laue
    tool = Laue(cif_file=YBGG, crystal_axes=([1, -1, 0], [1, 1, 1]), show=False)
    tool.fig.canvas.draw()

    def event(name, x, y):
        px, py = tool.ax.transData.transform((x, y))
        return MouseEvent(name, tool.fig.canvas, px, py, button=1)

    tool._on_press(event("button_press_event", 0.5, 0.5))
    tool._on_motion(event("motion_notify_event", 10.5, -4.5))
    tool._on_release(event("button_release_event", 10.5, -4.5))
    np.testing.assert_allclose(tool.beam_center, (10.0, -5.0), atol=0.05)
    tool._on_motion(event("motion_notify_event", 30, 30))   # released: no more drag
    np.testing.assert_allclose(tool.beam_center, (10.0, -5.0), atol=0.05)


def test_gui_legacy_keywords_and_no_cif():
    import laue as lib                       # version-0 entry point
    with pytest.warns(UserWarning):
        tool = lib.Laue(data_file=data("009106.nxs"), crystal_axes=([1, 1, -2], [1, 1, 1]),
                        Kint=2.0, max_hkl=50, nb_hkl=20, n_keep=100, show=False)
    assert tool.marker_scale == 2.0 and tool.n_spots == 100
    assert tool.label_max_index == pytest.approx(np.sqrt(50))
    assert tool.sim.intensity_mode == "uniform"
    with pytest.raises(TypeError):
        lib.Laue(foo=1, show=False)


def test_gui_cell_without_cif():
    from laueorient import Laue
    tool = Laue(cell=(3.2, 3.2, 5.2, 90, 90, 120), spacegroup="P 63/m m c",
                crystal_axes=([0, 0, 0, 1], [1, 0, -1, 0]), show=False)
    assert tool.crystal.crystal_system == "hexagonal" and len(tool.spots) > 10


def test_cli(tmp_path):
    from laueorient.cli import main
    out = tmp_path / "cli.png"
    tool = main([data("009105.nxs"), "--cif", YBGG, "-U", "1", "-1", "0", "-W", "1", "1", "1",
                 "--rotation", "0.4", "0.4", "0.4", "--save", str(out)])
    assert out.exists() and tool.rotation == (0.4, 0.4, 0.4)


def test_gui_marker_style():
    from laueorient import Laue
    tool = Laue(cif_file=data("icsd_YbGG_23851.cif"), data_file=data("009106.nxs"),
                crystal_axes=([1, 1, -2], [1, 1, 1]), marker_style="color", show=False)
    sizes = tool.scatter.get_sizes()
    assert len(sizes) == len(tool.spots) and np.ptp(sizes) == 0       # all the same size
    colours = tool.scatter.get_facecolors()
    assert len(colours) == len(tool.spots) and len(np.unique(colours, axis=0)) > 1
    assert tool.colorbar_ax.get_visible()
    tool.toggle_marker_style()                                       # color -> size
    assert tool.marker_style == "size" and np.ptp(tool.scatter.get_sizes()) > 0
    assert not tool.colorbar_ax.get_visible()
    tool.toggle_marker_style()                                       # size -> alpha
    assert tool.marker_style == "alpha" and np.ptp(tool.scatter.get_sizes()) == 0
    rgba = tool.scatter.get_facecolors()
    assert len(np.unique(rgba[:, :3], axis=0)) == 1                  # one colour ...
    assert rgba[:, 3].min() < 0.1 and rgba[:, 3].max() > 0.7          # ... opacity ~ intensity
    with pytest.raises(ValueError):
        tool.set_marker_style("shape")
    with pytest.raises(ValueError):
        Laue(marker_style="shape", show=False)


def test_cli_label_fontsize(tmp_path):
    from laueorient.cli import main
    out = tmp_path / "fig.png"
    tool = main([data("009105.nxs"), "--cif", data("icsd_YbGG_23851.cif"),
                 "--label-fontsize", "11", "--marker-style", "alpha", "--spot-color", "red",
                 "--size-scale", "sqrt", "--save", str(out)])
    assert tool.label_fontsize == 11 and tool.marker_style == "alpha" and out.is_file()
    assert np.allclose(tool.scatter.get_facecolors()[:, :3], (1, 0, 0))
    assert all(t.get_fontsize() == 11 for t in tool.labels)
