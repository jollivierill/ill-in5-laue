"""
Interactive matplotlib tool: detector image + calculated Laue spots.

Sliders rotate the crystal about the laboratory axes (Theta about the beam,
Phi about the horizontal axis perpendicular to the beam, Gamma about the
vertical) and change the detector distance. The brown disk marks the beam
centre and can be dragged with the mouse.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
from __future__ import annotations

import math
import warnings
from typing import Optional, Sequence, Tuple

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, to_rgba
from matplotlib.patches import Circle
from matplotlib.widgets import Button, Slider

from .crystal import Crystal
from .io import distance_from_metadata, read_image
from .simulation import LaueSimulator

__all__ = ["Laue"]

DEFAULT_DETECTOR_SIZE = (252.0, 198.0)     # OrientExpress, mm
DEFAULT_DISTANCE = 45.0                    # mm

_MARKER_STYLES = ("size", "alpha", "color")
ALPHA_MIN = 0.06                           # opacity of the weakest spots, 'alpha' style
_SIZE_FUNCTIONS = {
    "linear": lambda x: x,
    "sqrt": np.sqrt,
    "log": lambda x: np.log10(1.0 + 1000.0 * x) / 3.0,
}


def _fmt_indices(v) -> str:
    return "(" + ",".join(str(int(i)) for i in v) + ")"


class Laue:
    """
    Interactive Laue orientation tool.

    Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

    Parameters
    ----------
    cif_file : str, optional
        CIF file: lattice, space group (extinctions) and atoms (intensities).
    data_file : str, optional
        Detector image: OrientExpress NeXus file or picture (png, jpg, tif).
        Without it, only the calculated pattern is shown.
    crystal_axes : (U, W)
        U expected along the beam k_i, W expected vertical (3 indices, or 4
        Miller-Bravais indices for hexagonal cells).
    axes_type : {'hkl', 'uvw'}
        U, W given as plane normals (reciprocal lattice, default) or lattice
        directions. Identical for cubic crystals.
    rotation : (theta, phi, gamma)
        Initial corrections (degrees) about the beam, the horizontal axis
        perpendicular to the beam, and the vertical axis.
    detector_distance : float, optional
        Sample-detector distance (mm). Default: ``horizontal`` motor value of
        the NeXus file if present, otherwise 45 mm.
    detector_size : (width, height)
        Detector size in mm (OrientExpress: 252 x 198).
    beam_center : (x, y)
        Beam position on the detector, display coordinates (mm).
    cell, spacegroup
        Lattice parameters ``(a, b, c, alpha, beta, gamma)`` and space group
        when no CIF file is given (geometry and extinctions only).
    intensity : {'structure', 'uniform'}, optional
        Neutron |F|^2 from the CIF, or the same intensity for every allowed
        reflection (spot weight = number of superposed harmonics).
        Default: 'structure' with a CIF containing atoms, else 'uniform'.
    hkl_max, d_min, wavelength_band, obliquity
        Reflection range and intensity model, see
        :class:`~laueorient.simulation.LaueSimulator`.
    n_spots : int
        Maximum number of (most intense) spots drawn.
    n_labels : int
        Number of (most intense) spots labelled with their indices.
    label_max_index : float, optional
        Only label spots with sqrt(h^2+k^2+l^2) <= label_max_index.
    label : {'direction', 'reflection'}
        Label with the primitive direction indices (default) or with the
        lowest-order reflection actually diffracting.
    label_fontsize : float
        Font size (points) of the spot labels; the central spot label is 2 pt larger.
    marker_scale : float
        Multiplies the marker areas.
    size_scale : {'log', 'sqrt', 'linear'}
        Mapping f(I) from intensity to marker area, opacity or colour.
    marker_style : {'size', 'alpha', 'color'}
        ``'size'`` (default): marker area grows with the intensity.
        ``'alpha'``: all markers have the same size and colour (``spot_color``),
        their opacity grows with the intensity. Weak spots stay faint, so many
        spots (e.g. ``hkl_max=20``) can be drawn and the zone lines show up.
        ``'color'``: same size, intensity shown by the colour (``spot_cmap``).
        The **Markers** button cycles through the three.
    spot_color : str
        Marker colour in the ``'size'`` and ``'alpha'`` styles.
    spot_cmap : str
        Colour map of the markers in ``'color'`` style (weak -> strong).
    angle_range : float
        Slider range (+/- degrees) of the three rotations.
    distance_range : (min, max), optional
        Slider range of the distance (mm). Default: distance +/- 20 mm.
    image_clip : (low, high)
        Percentiles of the image used for the grey scale.
    despeckle : bool
        Apply a 3x3 median filter to the image (removes hot pixels).
    cmap : str
        Colour map of the image.
    show : bool
        Call ``plt.show()`` at the end of the construction.

    Legacy keywords (version 0) are still accepted: ``Kint`` (= marker_scale),
    ``max_hkl`` (label threshold on h^2+k^2+l^2), ``n_keep`` (= n_spots) and
    ``nb_hkl`` (ignored).
    """

    def __init__(self, cif_file: Optional[str] = None, data_file: Optional[str] = None,
                 crystal_axes: Tuple[Sequence[float], Sequence[float]] = ([1, 0, 0], [0, 0, 1]),
                 axes_type: str = "hkl",
                 rotation: Sequence[float] = (0.0, 0.0, 0.0),
                 detector_distance: Optional[float] = None,
                 detector_size: Optional[Tuple[float, float]] = None,
                 beam_center: Tuple[float, float] = (0.0, 0.0),
                 cell: Optional[Sequence[float]] = None, spacegroup=None,
                 intensity: Optional[str] = None, hkl_max: float = 10,
                 d_min: Optional[float] = None,
                 wavelength_band: Optional[Tuple[float, float]] = None,
                 obliquity: bool = True,
                 n_spots: int = 5000, n_labels: int = 30,
                 label_max_index: Optional[float] = None, label: str = "direction",
                 label_fontsize: float = 8.0,
                 marker_scale: float = 1.0, size_scale: str = "log",
                 marker_style: str = "size", spot_color: str = "tab:blue",
                 spot_cmap: str = "plasma_r",
                 angle_range: float = 90.0,
                 distance_range: Optional[Tuple[float, float]] = None,
                 image_clip: Tuple[float, float] = (1.0, 99.8), cmap: str = "gray_r",
                 despeckle: bool = False, show: bool = True, **legacy):

        # ---- legacy keywords of version 0
        if "Kint" in legacy:
            marker_scale = float(legacy.pop("Kint"))
        if "max_hkl" in legacy:
            label_max_index = math.sqrt(float(legacy.pop("max_hkl")))
        if "n_keep" in legacy:
            n_spots = int(legacy.pop("n_keep"))
        legacy.pop("nb_hkl", None)
        if legacy:
            raise TypeError(f"Unexpected keyword argument(s): {', '.join(legacy)}")
        if label not in ("direction", "reflection"):
            raise ValueError("label must be 'direction' or 'reflection'")
        if size_scale not in _SIZE_FUNCTIONS:
            raise ValueError(f"size_scale must be one of {sorted(_SIZE_FUNCTIONS)}")
        if marker_style not in _MARKER_STYLES:
            raise ValueError(f"marker_style must be one of {_MARKER_STYLES}")

        # ---- crystal
        if cif_file is not None:
            self.crystal = Crystal.from_cif(cif_file)
        elif cell is not None:
            self.crystal = Crystal.from_parameters(cell, spacegroup)
        else:
            warnings.warn("No CIF file nor cell given: cubic P cell, no extinction, "
                          "uniform intensities.")
            self.crystal = Crystal.default()

        U, W = crystal_axes
        self.sim = LaueSimulator(self.crystal, U, W, axes_type=axes_type, intensity=intensity,
                                 hkl_max=hkl_max, d_min=d_min,
                                 wavelength_band=wavelength_band, obliquity=obliquity)
        if abs(self.sim.uw_angle - 90.0) > 0.01:
            warnings.warn(f"U and W are not perpendicular ({self.sim.uw_angle:.3f} deg): "
                          "only the component of W perpendicular to U is used as vertical.")

        # ---- image
        self.image, self.metadata = (read_image(data_file) if data_file is not None
                                     else (None, {}))
        if despeckle and self.image is not None:
            from scipy.ndimage import median_filter
            self.image = median_filter(self.image, size=3)
        if detector_distance is None:
            detector_distance = distance_from_metadata(self.metadata) or DEFAULT_DISTANCE
        self.detector_size = tuple(map(float, detector_size or DEFAULT_DETECTOR_SIZE))

        # ---- state
        self._initial = dict(rotation=tuple(map(float, rotation)),
                             distance=float(detector_distance),
                             beam_center=tuple(map(float, beam_center)))
        self._rotation = list(self._initial["rotation"])
        self._distance = self._initial["distance"]
        self._beam_center = list(self._initial["beam_center"])
        self.n_spots, self.n_labels = int(n_spots), int(n_labels)
        self.label_max_index, self.label = label_max_index, label
        self.label_fontsize = float(label_fontsize)
        self.marker_scale, self._size_function = float(marker_scale), _SIZE_FUNCTIONS[size_scale]
        self.marker_style, self.spot_cmap = marker_style, plt.get_cmap(spot_cmap)
        self.spot_color = to_rgba(spot_color)
        self.show_labels = True
        self.spots = None
        self._hold = False
        self._drag = None

        self._build_figure(angle_range, distance_range, image_clip, cmap)
        self.update()
        if show:
            plt.show()

    # ================================================================ figure
    def _build_figure(self, angle_range, distance_range, image_clip, cmap):
        w, h = self.detector_size
        self.extent = (-w / 2, w / 2, -h / 2, h / 2)
        aspect = h / w
        self.fig = plt.figure(figsize=(9.0, 9.0 * aspect / 0.80 + 0.2))
        self.ax = self.fig.add_axes([0.0, 0.20, 1.0, 0.78])
        self.ax.set_axis_off()
        self.ax.set_aspect("equal")

        if self.image is not None:
            lo, hi = np.nanpercentile(self.image, image_clip)
            self.ax.imshow(self.image, cmap=cmap, extent=self.extent, origin="upper",
                           vmin=lo, vmax=hi, interpolation="nearest")
        else:
            self.ax.add_patch(plt.Rectangle(self.extent[::2], w, h, fc="0.97", ec="0.5"))
        self.ax.set_xlim(self.extent[:2])
        self.ax.set_ylim(self.extent[2:])

        self.scatter = self.ax.scatter([], [], s=[], color="tab:blue", alpha=0.35,
                                       linewidths=0, label="calculated spots", zorder=3)
        self.cross, = self.ax.plot([], [], marker="+", markersize=14, color="brown",
                                   alpha=0.6, linestyle="none", zorder=5)
        self.central_text = self.ax.text(0, 0, "", color="brown",
                                         fontsize=self.label_fontsize + 2, zorder=6)
        self.labels = []
        # colour scale of the 'color' marker style (hidden in 'size' style)
        self.colorbar_ax = self.ax.inset_axes([0.80, 0.955, 0.18, 0.018])
        self.colorbar = self.fig.colorbar(
            ScalarMappable(Normalize(0.0, 1.0), self.spot_cmap), cax=self.colorbar_ax,
            orientation="horizontal", ticks=[0.0, 1.0])
        self.colorbar_ax.set_xticklabels(["weak", "strong"], fontsize=6)
        self.colorbar_ax.tick_params(length=0, pad=1)
        self.beam_disk = Circle(tuple(self._beam_center), w / 35.0, fc="brown", alpha=0.25,
                                zorder=10)
        self.ax.add_patch(self.beam_disk)

        title = []
        for key in ("run_number", "experiment_identifier"):
            if self.metadata.get(key) not in (None, ""):
                title.append(str(self.metadata[key]))
        title.append(f"{self.crystal.name}  {self.crystal.spacegroup.xhm()}")
        self.ax.set_title("  |  ".join(title), fontsize=8)
        self.status = self.fig.text(0.01, 0.175, "", fontsize=7, family="monospace")

        # sliders
        a = float(angle_range)
        th, ph, ga = self._rotation
        d = self._distance
        dlo, dhi = distance_range or (max(1.0, d - 20.0), d + 20.0)
        specs = [(r"$\Theta$ // $\vec{k}_i$", -max(a, abs(th)), max(a, abs(th)), th),
                 (r"$\Phi \perp \vec{k}_i$", -max(a, abs(ph)), max(a, abs(ph)), ph),
                 (r"$\Gamma$ // $z$", -max(a, abs(ga)), max(a, abs(ga)), ga),
                 ("d (mm)", min(dlo, d), max(dhi, d), d)]
        self.sliders = []
        for i, (lab, lo, hi, v0) in enumerate(specs):
            sax = self.fig.add_axes([0.15, 0.125 - 0.035 * i, 0.55, 0.025])
            s = Slider(sax, lab, lo, hi, valinit=v0, valstep=0.01)
            s.on_changed(self._on_slider)
            self.sliders.append(s)

        # buttons
        self.buttons = {}
        for i, (name, cb) in enumerate((("Reset", lambda e: self.reset()),
                                        ("Labels", lambda e: self.toggle_labels()),
                                        ("Markers", lambda e: self.toggle_marker_style()),
                                        ("Report", lambda e: print(self.report())))):
            bax = self.fig.add_axes([0.84, 0.125 - 0.035 * i, 0.12, 0.029])
            b = Button(bax, name)
            b.on_clicked(cb)
            self.buttons[name] = b

        c = self.fig.canvas
        self._cids = [c.mpl_connect("button_press_event", self._on_press),
                      c.mpl_connect("motion_notify_event", self._on_motion),
                      c.mpl_connect("button_release_event", self._on_release)]

    # ================================================================ state
    @property
    def rotation(self) -> Tuple[float, float, float]:
        """Current (theta, phi, gamma) in degrees."""
        return tuple(self._rotation)

    @property
    def distance(self) -> float:
        return self._distance

    @property
    def beam_center(self) -> Tuple[float, float]:
        return tuple(self._beam_center)

    @property
    def ub_matrix(self) -> np.ndarray:
        """UB matrix in the laboratory frame (1/Angstrom, no 2 pi): q_lab = UB @ hkl."""
        return self.sim.ub_matrix(self._rotation)

    def set_rotation(self, theta: Optional[float] = None, phi: Optional[float] = None,
                     gamma: Optional[float] = None):
        """Set some or all of the rotation angles (degrees) and redraw."""
        self._hold = True
        for s, v in zip(self.sliders[:3], (theta, phi, gamma)):
            if v is not None:
                if not s.valmin <= v <= s.valmax:
                    s.valmin, s.valmax = min(s.valmin, v), max(s.valmax, v)
                    s.ax.set_xlim(s.valmin, s.valmax)
                s.set_val(v)
        self._hold = False
        self._on_slider(None)

    def set_distance(self, distance: float):
        """Set the sample-detector distance (mm) and redraw."""
        s = self.sliders[3]
        if not s.valmin <= distance <= s.valmax:
            s.valmin, s.valmax = min(s.valmin, distance), max(s.valmax, distance)
            s.ax.set_xlim(s.valmin, s.valmax)
        s.set_val(distance)

    def set_beam_center(self, x: float, y: float):
        """Set the beam centre (display mm) and redraw."""
        self._beam_center = [float(x), float(y)]
        self.beam_disk.center = (x, y)
        self.update()

    def reset(self):
        """Back to the initial rotation, distance and beam centre."""
        self._beam_center = list(self._initial["beam_center"])
        self.beam_disk.center = tuple(self._beam_center)
        self._hold = True
        for s, v in zip(self.sliders, (*self._initial["rotation"], self._initial["distance"])):
            s.set_val(v)
        self._hold = False
        self._on_slider(None)

    def toggle_labels(self):
        self.show_labels = not self.show_labels
        self.update()

    def set_marker_style(self, style: str):
        """``'size'``, ``'alpha'`` or ``'color'``: what shows the intensity of the spots."""
        if style not in _MARKER_STYLES:
            raise ValueError(f"marker_style must be one of {_MARKER_STYLES}")
        self.marker_style = style
        self.update()

    def toggle_marker_style(self):
        """Cycle size -> alpha -> color -> size."""
        i = _MARKER_STYLES.index(self.marker_style)
        self.set_marker_style(_MARKER_STYLES[(i + 1) % len(_MARKER_STYLES)])

    # ================================================================ drawing
    def _on_slider(self, _):
        if self._hold:
            return
        # valstep snapping leaves float noise: round to the slider resolution
        *self._rotation, self._distance = (round(float(s.val), 6) for s in self.sliders)
        self.update()

    def update(self):
        """Recompute and redraw the spots for the current state."""
        sp = self.sim.spots(self._rotation, self._distance, self.detector_size,
                            tuple(self._beam_center), n_spots=self.n_spots)
        self.spots = sp
        self.scatter.set_offsets(np.column_stack((sp.x, sp.y)) if len(sp) else np.empty((0, 2)))
        level = np.clip(self._size_function(sp.intensity), 0.0, 1.0)
        # spots are sorted by intensity: the strongest are drawn last, on top
        if self.marker_style == "size":
            self.scatter.set_sizes(self.marker_scale * 150.0 * (0.05 + level))
            self.scatter.set_facecolor(self.spot_color)
            self.scatter.set_linewidth(0)
            self.scatter.set_alpha(0.35)
        elif self.marker_style == "alpha":
            rgba = np.tile(self.spot_color, (len(sp), 1))
            rgba[:, 3] = ALPHA_MIN + (1.0 - ALPHA_MIN) * level
            self.scatter.set_alpha(None)                 # keep the per-marker alpha
            self.scatter.set_sizes(np.full(len(sp), self.marker_scale * 25.0))
            self.scatter.set_facecolor(rgba)
            self.scatter.set_linewidth(0)
        else:
            self.scatter.set_alpha(0.9)
            self.scatter.set_sizes(np.full(len(sp), self.marker_scale * 30.0))
            self.scatter.set_facecolor(self.spot_cmap(level))
            self.scatter.set_edgecolor("black")
            self.scatter.set_linewidth(0.3)
        self.colorbar_ax.set_visible(self.marker_style == "color")

        c = sp.central
        for t in self.labels:
            t.remove()
        self.labels = []
        if self.show_labels and self.n_labels > 0 and len(sp):
            self._draw_labels(sp, (c["x"], c["y"]))

        self.cross.set_data([self._beam_center[0]], [self._beam_center[1]])
        self.central_text.set_position((c["x"], c["y"]))
        self.central_text.set_text(_fmt_indices(c["hkl"]))
        self.status.set_text(self._status_line())
        self.fig.canvas.draw_idle()

    def _draw_labels(self, sp, central_xy):
        """Label the most intense spots, skipping labels that would overlap."""
        idx = np.arange(len(sp))[::-1]                       # most intense first
        if self.label_max_index is not None:
            idx = idx[np.linalg.norm(sp.hkl[idx], axis=1) <= self.label_max_index + 1e-9]
        indices = sp.reflection if self.label == "reflection" else sp.hkl
        # approximate label box (mm), scaled with the font size and the visible area
        x0, x1 = self.ax.get_xlim()
        span = abs(x1 - x0) / self.fig.get_figwidth()        # mm per inch
        scale = self.label_fontsize / 6.0                    # box sizes measured at 6 pt
        box_w, box_h = 0.55 * span * scale, 0.12 * span * scale
        placed = [central_xy]
        for i in idx:
            if len(self.labels) >= self.n_labels:
                break
            x, y = sp.x[i], sp.y[i]
            if any(abs(x - px) < box_w and abs(y - py) < box_h for px, py in placed):
                continue
            placed.append((x, y))
            self.labels.append(self.ax.text(x, y, _fmt_indices(indices[i]),
                                            fontsize=self.label_fontsize,
                                            zorder=4, clip_on=True))

    def _status_line(self) -> str:
        axes = self.sim.lab_axes(self._rotation)
        k = "hkl" if self.sim.axes_type == "hkl" else "uvw"
        parts = [f"{name} ~ {_fmt_indices(a['nearest'])} ({a['angle']:.1f} deg)"
                 for name, a in axes.items() if name != "horizontal"]
        return (f"[{k}]  " + "   ".join(parts) +
                f"   |  beam centre ({self._beam_center[0]:.1f}, {self._beam_center[1]:.1f}) mm")

    # ================================================================ beam centre drag
    def _toolbar_busy(self) -> bool:
        tb = getattr(self.fig.canvas, "toolbar", None)
        return bool(tb is not None and getattr(tb, "mode", ""))

    def _on_press(self, event):
        if event.inaxes is not self.ax or event.button != 1 or self._toolbar_busy():
            return
        if self.beam_disk.contains(event)[0]:
            self._drag = (event.xdata - self._beam_center[0], event.ydata - self._beam_center[1])

    def _on_motion(self, event):
        if self._drag is None or event.inaxes is not self.ax or event.xdata is None:
            return
        self.set_beam_center(event.xdata - self._drag[0], event.ydata - self._drag[1])

    def _on_release(self, event):
        self._drag = None

    # ================================================================ output
    def report(self) -> str:
        """Text summary of the current orientation (also printed by the Report button)."""
        k = self.sim.axes_type
        lines = [str(self.crystal),
                 f"U (// beam) = {_fmt_indices(self.sim.u)}  W (vertical) = "
                 f"{_fmt_indices(self.sim.w)}  [{k}], angle(U, W) = {self.sim.uw_angle:.3f} deg",
                 "Theta = {:.2f}  Phi = {:.2f}  Gamma = {:.2f} deg".format(*self._rotation),
                 f"distance = {self._distance:.2f} mm, beam centre = "
                 f"({self._beam_center[0]:.2f}, {self._beam_center[1]:.2f}) mm"]
        for kind in ("hkl", "uvw"):
            for name, a in self.sim.lab_axes(self._rotation, kind=kind).items():
                real = ", ".join(f"{x:+.3f}" for x in a["indices"])
                lines.append(f"  {name:<10s} // [{kind}] ({real}) ~ {_fmt_indices(a['nearest'])}"
                             f"  ({a['angle']:.2f} deg off)")
        ub = np.array2string(self.ub_matrix, precision=5, suppress_small=True)
        lines.append("UB (lab frame, 1/A, q = UB.hkl):\n" + ub)
        return "\n".join(lines)

    def save(self, path: str, **kwargs):
        """Save the figure (``fig.savefig`` keywords accepted)."""
        kwargs.setdefault("dpi", 150)
        self.fig.savefig(path, **kwargs)
