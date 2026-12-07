"""Save a matplotlib figure as EPS with its transparency baked in.

PostScript has no alpha: the backend draws every semi-transparent artist at
full strength, so a faint grid comes out dark.  Here each such colour is first
blended with the white page.  The figure is changed in place, so this has to
be the last save before it is closed.
"""

import matplotlib as mpl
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
    fig.canvas.draw()                  # ticks and gridlines exist only now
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
