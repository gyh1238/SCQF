import matplotlib as mpl
import numpy as np
from matplotlib.collections import Collection
from matplotlib.colors import to_rgba, to_rgba_array
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text


def _on_white(rgba):
    r, g, b, a = rgba
    return (0, 0, 0, 0) if a == 0 else (1 - a + a * r, 1 - a + a * g,
                                        1 - a + a * b, 1.0)


def _flatten_patch(p):
    face, edge = _on_white(p.get_facecolor()), _on_white(p.get_edgecolor())
    p.set_alpha(None)
    p.set_facecolor(face)
    p.set_edgecolor(edge)


def flatten(fig):
    fig.canvas.draw()
    for a in fig.findobj():
        if isinstance(a, Line2D):
            if a.get_alpha() is not None:
                c = _on_white(to_rgba(a.get_color(), a.get_alpha()))
                a.set_alpha(None)
                a.set_color(c)
        elif isinstance(a, Patch):
            _flatten_patch(a)
        elif isinstance(a, Collection):
            face = [_on_white(c) for c in to_rgba_array(a.get_facecolor())]
            edge = [_on_white(c) for c in to_rgba_array(a.get_edgecolor())]
            a.set_alpha(None)
            a.set_facecolor(face or "none")
            a.set_edgecolor(edge or "none")
        elif isinstance(a, Text) and a.get_bbox_patch() is not None:
            _flatten_patch(a.get_bbox_patch())


def save_eps(fig, path, **kw):
    flatten(fig)
    with mpl.rc_context({"ps.fonttype": 42}):
        fig.savefig(path, format="eps", transparent=True, **kw)


def raster_dpi(fig, floor=200):
    need = float(floor)
    fig.canvas.draw()
    for ax in fig.axes:
        for im in ax.get_images():
            h, w = np.shape(im.get_array())[:2]
            box = ax.get_window_extent()
            need = max(need, w / (box.width / fig.dpi),
                       h / (box.height / fig.dpi))
    return need


def save_figure(fig, stem, formats=("pdf", "png"), **kw):
    vector_dpi = None
    for ext in formats:
        kw_ext = dict(kw)
        if ext == "pdf":
            if vector_dpi is None:
                vector_dpi = raster_dpi(fig, floor=kw.get("dpi", 200))
            kw_ext["dpi"] = vector_dpi
        fig.savefig(f"{stem}.{ext}", transparent=ext != "png", facecolor="white", **kw_ext)
