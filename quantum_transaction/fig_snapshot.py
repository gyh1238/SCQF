"""
Snapshot figure: one region, partitioned and solved, opened up.
==============================================================
Panels, each carrying one checkable claim rather than an illustration:

 (a) the partition the budget produced -- APs coloured by zone, boundary UEs
     marked, and every zone labelled with its two-qubit gate count
     so the panel itself shows that the partitioner respected the budget;

 (b) per-zone accepted laws -- sampled histogram against the exact
     exp(lambda J_z) reference, plotted against utility rank so the panel
     stays readable at any zone size.  Ranks outside F_z carry exactly zero
     mass, which is strict feasibility made visible;

 (c) why the boundary report is a joint list rather than one marginal per
     UE.  The first two panels show what marginals lose: for the most
     dependent pair of boundary UEs in a zone, the product of marginals backs
     a combination the joint rules out entirely.  The third shows what that
     loss costs, by running the whole protocol both ways;

 (d) the order decimation fixed the boundary UEs: one point per UE.

The instance comes from the same generator as the scaling figure, but with
`GEO` set it is laid over a real campus rather than over a bare square: APs
stand on registered base stations read off the operators' map, UEs on open
ground, and panel (a) is drawn over the campus so the shape of a zone can be
read against the ground that produced it.  The region is the whole
campus, and `G` is how densely it is covered.  See `model_geo.py`.  The
scaling figure stays on the square, where a flat lattice states the bounded
density its claim rests on; both are the same protocol on the same
generator, differing only in where the points are allowed to fall.

Its seed is chosen for legibility -- compact zones, no one-UE zones,
boundary links that can be followed -- and the caption states where its
utility ratio falls among the candidate seeds so that a presentation choice
cannot pass for a quality one.  `preview_seeds.py` renders the candidates
side by side; on the campus some seeds have no centralized optimum at all
(UEs bunch onto open ground faster than the APs facing it can admit them)
and those are skipped by both scripts.

Usage:  python fig_snapshot.py
"""

import glob
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch
from matplotlib.patheffects import withStroke

from model_instance import make_instance, utility_scale
from model_partition import partition_aps
from proto_coordination import run_protocol
from model_reference import solve_centralized
from model_cost import BUDGET_DEFAULT

PANEL_DIR = "fig/panels"

G = 5
SEED = 176         # chosen for legibility; see pick_seed and preview_seeds.py
BETA = 1.5
K_ACCEPT = 200
SHOT_BUDGET = 10_000
# The composite is drawn at the two-column width it is printed at (IEEE,
# 7.16 in), so these are sizes on paper.  At the old 13.6 in canvas the same
# numbers printed at half size, 3-4 pt.
FIG_W = 7.16
FS_TITLE = 8       # one type scale for every panel, so nothing drifts
FS_LABEL = 7.5
FS_TICK = 7
FS_LEGEND = 6.8
FS_MAP_ZONE = 6.2  # zone labels inside the map
FS_MAP_KEY = 7     # the map's legend
COL_RATIO = "#1f6fb4"

GEO = True         # place the region on the campus rasters; see model_geo.py
BASEMAP_DESAT = 0.0    # how far the campus is pulled toward its own luminance

N_ZONE_PANELS = 2
ZONE_PANELS = (3, 5)    # (b): adjacent, three APs beside two
# (c): the same two UEs in both zones, contending for an RB in each
PAIRS = {3: (6, 25), 5: (6, 25)}
# map labels set by hand for SEED, as fractions of the map
LABEL_AT = {}
N_BND_PANELS = 2
ABLATION_CACHE = "ablation_data.npz"
ABLATION_G = (4, 5, 6, 7)
ABLATION_SEEDS = range(4)


def _tint(color, frac):
    """`color` blended `frac` of the way from white, returned opaque.

    Semi-transparent fills survive PDF and SVG but not every PNG viewer: a
    13%-alpha region is stored as full-saturation RGB with alpha 33, so a
    viewer that flattens or ignores the alpha channel shows the saturated
    colour instead of the tint.  Baking the blend keeps the figure background
    transparent while making the fills render identically everywhere.
    """
    r, g, b = to_rgb(color)
    return (1 - frac + frac * r, 1 - frac + frac * g, 1 - frac + frac * b)


def _shade(color, frac):
    """`color` darkened `frac` of the way to black.

    The counterpart of `_tint`, for the campus panel: a territory drawn as a
    line instead of a fill has far less area to carry its colour, and the
    paler half of `tab20` disappears against a map at full value.
    """
    r, g, b = to_rgb(color)
    return ((1 - frac) * r, (1 - frac) * g, (1 - frac) * b)


def _raster_dpi(fig, floor=200):
    """The dpi at which every image in `fig` embeds at its own resolution.

    `dpi` decides something in a vector file too, and it is easy to lose:
    matplotlib resamples an embedded raster to the *output* resolution before
    writing it.  The only raster these figures carry is the campus basemap,
    and at the 200 dpi the PNGs want it went into the composite at two thirds
    of the source density -- detail discarded for nothing, and soft beside
    text that stays sharp at any zoom.

    Asking the figure rather than naming a constant is what keeps that from
    coming back: the same basemap is drawn at about 3.4 in in the composite
    and 5 in on its own, so no single dpi is right for both -- either the
    small one loses detail or the large one pays for pixels it cannot show.
    Nothing else here is a raster, so the answer costs only the map.
    """
    need = float(floor)
    fig.canvas.draw()                        # an equal-aspect axes is only
    for ax in fig.axes:                      # sized to its content on draw
        for im in ax.get_images():
            h, w = np.shape(im.get_array())[:2]
            box = ax.get_window_extent()
            need = max(need, w / (box.width / fig.dpi),
                       h / (box.height / fig.dpi))
    return need


def _save(fig, stem, formats=("pdf", "svg", "png"), **kw):
    """Every output is written on a transparent background."""
    vector_dpi = None
    for ext in formats:
        kw_ext = dict(kw)
        if ext in ("pdf", "svg"):
            if vector_dpi is None:
                vector_dpi = _raster_dpi(fig, floor=kw.get("dpi", 200))
            kw_ext["dpi"] = vector_dpi
        fig.savefig(f"{stem}.{ext}", transparent=True, **kw_ext)


def build_instance(seed, g=None):
    """The instance every panel of this figure -- and `preview_seeds` -- uses.

    One place decides whether the region is the bare square or the campus,
    so the preview cannot end up choosing a seed on one geometry while the
    figure renders another.
    """
    return make_instance(g=G if g is None else g, seed=seed, geo=GEO)


def run_seed(seed):
    inst = build_instance(seed)
    opt, _, ok = solve_centralized(inst)
    if not ok:
        return None
    part = partition_aps(inst)
    res = run_protocol(inst, part, beta=BETA, ubar=utility_scale(inst),
                       k_accept=K_ACCEPT, shot_budget=SHOT_BUDGET,
                       rng=np.random.default_rng(1000 + seed), collect=True)
    return (100.0 * res["utility"] / opt, seed, inst, part, res, opt)


def pick_seed(seed=SEED, seeds=range(16)):
    """Build the chosen instance, and say where its quality sits among its peers.

    The seed is chosen for legibility -- compact zones, no degenerate one-UE
    zones, boundary links that can be followed -- which is a presentation
    choice.  To keep that from becoming a quality selection, the utility ratio
    of every candidate is returned as well, so the caption can state where the
    displayed one falls in that spread.  `preview_seeds.py` renders the
    candidates side by side.
    """
    chosen = run_seed(seed)
    peers = [r[0] for s in seeds if (r := run_seed(s))]
    return chosen, peers


def _tag(ax, letter):
    """Put the panel's letter in front of its title.

    Only (a) carried one, so the composite held four histograms and three bar
    charts that a caption -- or this repository's README -- could name as (b2)
    or (c3) while the reader could not.  Prefixing the title it already has
    keeps every panel self-labelling without spending layout on a corner tag,
    and setting the text on the title object instead of calling `set_title`
    again preserves the size that panel gave it.
    """
    ax.title.set_text(f"({letter}) {ax.title.get_text()}")


def _place_zone_labels(ax, inst, part, active, lo, hi, bset, zcol, mark=()):
    """Zone labels placed where they cover the fewest APs.

    A label used to sit just above its APs' centroid, and on the campus that
    point is often another zone's AP, so the box hid the very square it was
    naming.  Each label now tries a ring of positions around its own APs and
    takes the one that overlaps least with every AP square, then with labels
    already placed and boundary UEs, then with the frame, breaking ties by
    distance to its own zone.  Sizes are measured in the rendered axes, so
    the boxes are the ones that print.
    """
    span = float(hi[0] - lo[0])
    ax.apply_aspect()
    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    dpp = span / ax.get_window_extent(renderer).width       # data per pixel
    pt = fig.dpi / 72.0 * dpp                                # data per point

    def rect(cx, cy, w, h):
        return (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)

    def overlap(r1, r2):
        dx = min(r1[2], r2[2]) - max(r1[0], r2[0])
        dy = min(r1[3], r2[3]) - max(r1[1], r2[1])
        return dx * dy if dx > 0 and dy > 0 else 0.0

    ap_half = (np.sqrt(62) / 2 + 1.2) * pt                   # marker + halo
    ue_half = (np.sqrt(18) / 2 + 0.9) * pt
    aps = [rect(x, y, 2 * ap_half, 2 * ap_half) for x, y in inst.ap_xy]
    ues = [rect(*inst.ue_xy[i], 2 * ue_half, 2 * ue_half) for i in bset]

    at = LABEL_AT if mark else {}         # the seed previews pass no mark
    # number the UEs panel (c) discusses, first, so the zone labels keep clear
    angles = np.deg2rad(np.arange(0, 360, 22.5))
    for i in mark:
        kw = dict(fontsize=FS_MAP_ZONE, fontweight="bold", color="#c1440e",
                  ha="center", va="center", zorder=7,
                  path_effects=[withStroke(linewidth=1.8, foreground="white")])
        t = ax.text(*inst.ue_xy[i], str(i), **kw)
        ext = t.get_window_extent(renderer)
        w, h = ext.width * dpp, ext.height * dpp * 0.8
        best = None
        for a in angles:
            u = np.array([np.cos(a), np.sin(a)])
            p = inst.ue_xy[i] + u * (ue_half + 1.0 * pt) + u * np.array([w, h]) / 2
            box = rect(*p, w, h)
            cost = (sum(overlap(box, q) for q in aps)
                    + sum(overlap(box, q) for q in ues)) / (w * h)
            cost += 10 * (box[0] < lo[0] or box[1] < lo[1]
                          or box[2] > hi[0] or box[3] > hi[1])
            if best is None or cost < best[0] - 1e-9:
                best = (cost, p, box)
        if str(i) in at:
            p = lo + np.array(at[str(i)]) * (hi - lo)
            best = (0, p, rect(*p, w, h))
        t.set_position(best[1])
        aps.append(best[2])

    items = []
    for r in active:
        zone = r["zone"]
        st = part.stats[zone.idx]
        text = f"Z{zone.idx}\n{st['n2q']}"
        t = ax.text(0, 0, text, fontsize=FS_MAP_ZONE, linespacing=0.9)
        ext = t.get_window_extent(renderer)
        t.remove()
        pad = 2 * 0.15 * FS_MAP_ZONE * pt + 1.3 * pt
        items.append((text, inst.ap_xy[zone.aps], ext.width * dpp + pad,
                      ext.height * dpp + pad, zcol.get(zone.idx, "#999999")))

    placed = [None] * len(items)
    for _ in range(3):                    # greedy, then two passes of re-placing
        for k, (text, own, w, h, _) in enumerate(items):
            name = text.split()[0]
            if name in at:
                placed[k] = rect(*(lo + np.array(at[name]) * (hi - lo)), w, h)
                continue
            c = own.mean(axis=0)
            cands = [c]
            for rad in (0.5, 0.75, 1.0, 1.3, 1.7):
                d = rad * max(w, h)
                for base in [c] + list(own):
                    cands += [base + d * np.array([np.cos(t), np.sin(t)])
                              for t in angles]
            best = None
            for cx, cy in cands:
                cx = float(np.clip(cx, lo[0] + w / 2, hi[0] - w / 2))
                cy = float(np.clip(cy, lo[1] + h / 2, hi[1] - h / 2))
                box = rect(cx, cy, w, h)
                cost = 50 * sum(overlap(box, q) for q in aps)
                cost += 20 * sum(overlap(box, placed[j]) for j in range(len(items))
                                 if j != k and placed[j] is not None)
                cost += 5 * sum(overlap(box, q) for q in ues)
                cost /= w * h
                dist = np.min(np.hypot(own[:, 0] - cx, own[:, 1] - cy))
                cost += 0.15 * dist / span * 10
                if best is None or cost < best[0]:
                    best = (cost, box)
            placed[k] = best[1]

    # a label moved off its own APs is tied back to them by colour: the box
    # is outlined in the colour of its zone's AP squares
    for (text, *_, col), box in zip(items, placed):
        ax.annotate(text, ((box[0] + box[2]) / 2, (box[1] + box[3]) / 2),
                    fontsize=FS_MAP_ZONE, ha="center", va="center", zorder=6,
                    linespacing=0.9,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=col,
                              lw=1.3, alpha=0.9))


def panel_map(ax, inst, part, active, zcol, desat=None, mark=()):
    """(a) the partition, annotated with the resources it produced.

    Zones are drawn as territories -- each point of the plane is shaded by
    the zone owning its nearest AP -- so a zone reads as one contiguous
    region with real borders rather than as a cluster of identical discs.
    What actually couples two zones is a UE whose candidate RBs are owned on
    both sides of a border, so every boundary UE is drawn joined to the APs
    that offer it a candidate; those links are the ones that cross a border.
    """
    # The territory shading has to cover the axes exactly, or the frame shows a
    # white band where the grid stops.  Fix the extent first -- square, so that
    # `aspect("equal")` cannot pad one side -- and build the grid on it.
    if inst.geo is not None:
        # Exactly the region, with no margin: on the campus the frame is not
        # "wherever the points landed" but the ground the masks describe, and
        # that already fills the rasters top to bottom, so any padding is
        # ground the basemap cannot cover and shows as a white band.
        lo = inst.geo.lo
        hi = inst.geo.lo + inst.geo.side
    else:
        lo = np.minimum(inst.ue_xy.min(axis=0), inst.ap_xy.min(axis=0)) - 0.30
        hi = np.maximum(inst.ue_xy.max(axis=0), inst.ap_xy.max(axis=0)) + 0.30
    span = float((hi - lo).max())
    mid = 0.5 * (lo + hi)
    lo, hi = mid - span / 2, mid + span / 2
    gx, gy = np.meshgrid(np.linspace(lo[0], hi[0], 480),
                         np.linspace(lo[1], hi[1], 480))
    d2 = ((gx[..., None] - inst.ap_xy[:, 0]) ** 2
          + (gy[..., None] - inst.ap_xy[:, 1]) ** 2)
    terr = part.zone_of[np.argmin(d2, axis=2)]           # zone owning each point

    # On the campus the ground under the zones carries the reason they came
    # out the shape they did, so it is drawn: the buildings the APs sit on and
    # the open ground the UEs stand on.  Here the fills may be genuinely
    # semi-transparent -- the caution in `_tint` is about alpha over the
    # transparent page, and this alpha sits over an opaque basemap.
    on_map = inst.geo is not None
    if on_map:
        import model_geo
        img, extent = model_geo.basemap(
            inst.geo, desat=BASEMAP_DESAT if desat is None else desat)
        # "antialiased" picks the right filter in both directions -- the same
        # basemap is minified in the composite and magnified in the standalone
        # panel, and bilinear aliases the thin street lines when minifying.
        ax.imshow(img, extent=extent, origin="upper",
                  interpolation="antialiased", zorder=-1)

    for z in range(len(part.zones)):
        if not part.zones[z]:
            continue
        m = (terr == z).astype(float)
        if on_map:
            # Outline, not fill: any wash heavy enough to identify a zone is
            # also heavy enough to bury the ground it sits on, and the ground
            # is the reason the panel is over a map at all.  The border
            # carries the zone colour instead, over a white line wide enough
            # to keep it off the streets underneath.  Every halo goes down
            # before any colour does -- neighbours share a border, so a halo
            # drawn later would rub out the line it is meant to back.
            ax.contour(gx, gy, m, levels=[0.5], colors="white",
                       linewidths=2.2, zorder=1)
        else:
            ax.contourf(gx, gy, m, levels=[0.5, 1.5],
                        colors=[_tint(zcol.get(z, "#cccccc"), 0.30)], zorder=0)
            ax.contour(gx, gy, m, levels=[0.5], colors="white", linewidths=1.0,
                       zorder=1)

    if on_map:
        for z in range(len(part.zones)):
            if not part.zones[z]:
                continue
            ax.contour(gx, gy, (terr == z).astype(float), levels=[0.5],
                       colors=[_shade(zcol.get(z, "#999999"), 0.25)],
                       linewidths=1.1, zorder=1.1)

    # Over the map every mark is competing with printed streets and building
    # edges, so each is laid on a white stroke of its own.  On the bare square
    # there is nothing to compete with and the page is transparent, where a
    # white halo would print as a white blob -- so it is added only on the map.
    def halo(width):
        return [withStroke(linewidth=width, foreground="white")] if on_map else []

    # boundary UEs are joined to the APs that offer them a candidate RB
    bset = set(part.boundary.tolist())
    for i in bset:
        for r in inst.cand[i]:
            a = inst.ap_xy[inst.rb_owner[r]]
            ax.plot([inst.ue_xy[i, 0], a[0]], [inst.ue_xy[i, 1], a[1]],
                    color="#c1440e" if on_map else _tint("#c1440e", 0.55),
                    lw=0.6, zorder=2, path_effects=halo(1.6))

    for z, aps in enumerate(part.zones):
        if not aps:
            continue
        xy = inst.ap_xy[aps]
        ax.scatter(xy[:, 0], xy[:, 1], s=62, marker="s",
                   color=zcol.get(z, "#dddddd"), edgecolor="black",
                   linewidth=0.6, zorder=4, path_effects=halo(2.2))

    for i in range(inst.n_ue):
        x, y = inst.ue_xy[i]
        if i in bset:
            ax.scatter(x, y, s=18, marker="o",
                       clip_on=i not in mark,
                       facecolor="#ffd92f" if i in mark else "white",
                       edgecolor="#c1440e", linewidth=1.1, zorder=5,
                       path_effects=halo(1.8))
        else:
            ax.scatter(x, y, s=9 if on_map else 7, marker="o",
                       color=_tint(zcol.get(part.ue_zones[i][0], "#999999"),
                                   0.95 if on_map else 0.85),
                       edgecolor="white" if on_map else "none",
                       linewidth=0.5, zorder=3)

    ax.set_title(f"{BUDGET_DEFAULT} two-qubit budget: "
                 f"{inst.n_ap} APs, {inst.n_ue} UEs\n"
                 f"$\\rightarrow$ {len(active)} zones, "
                 f"$|\\mathcal{{B}}|$={len(part.boundary)} boundary UEs "
                 f"({100*part.boundary_density:.0f}%)", fontsize=FS_TITLE, pad=4)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_aspect("equal")
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    _place_zone_labels(ax, inst, part, active, lo, hi, bset, zcol, mark)
    ax.legend(handles=[
        Patch(facecolor="#bbbbbb", edgecolor="black", label="AP (colour = zone)"),
        plt.Line2D([], [], color=_tint("#c1440e", 0.55), lw=0.9,
                   label="UE-to-candidate-AP link"),
        plt.Line2D([], [], marker="o", ls="", mfc="white", mec="#c1440e",
                   mew=1.1, ms=5, label="boundary UE"),
        plt.Line2D([], [], marker="o", ls="", color="#999999", ms=3.5,
                   label="interior UE")]
        + ([plt.Line2D([], [], marker="o", ls="", mfc="#ffd92f", mec="#c1440e",
                       mew=1.1, ms=5, label="UE in (c)")] if mark else []),
        loc="upper left", bbox_to_anchor=(-0.01, -0.005), fontsize=FS_MAP_KEY,
        ncol=2, frameon=False, handletextpad=0.4, columnspacing=0.8,
        borderpad=0.2, labelspacing=0.25, handlelength=1.6,
        # two lines, not one: in the composite this panel is narrower than the
        # standalone, and a single line of this ran into the neighbouring axes
        title=("outline: zone territory (nearest AP)\n"
               "basemap: campus; APs on masts,\n"
               "UEs on open ground"
               if on_map else "shading: zone territory (nearest AP)"),
        title_fontsize=FS_MAP_KEY, alignment="left")


def pick_zone_panels(active, n):
    """Zones for the (b) row, chosen to span the range rather than repeat it.

    Taking the n largest feasible sets picks four zones that happen to be the
    same size, which says nothing about how the partition varies.  This walks
    |F_z| downwards, takes each distinct value once, and within a tie prefers
    the AP count that has appeared least -- so the row shows a one-AP zone
    beside a three-AP one, and a wide feasible set beside a narrow one.
    """
    cand = sorted(active, key=lambda r: -len(r["rows"]))
    chosen, seen, ap_seen = [], set(), {}
    for r in cand:
        f = len(r["rows"])
        if f in seen:
            continue
        peers = sorted((q for q in cand if len(q["rows"]) == f),
                       key=lambda q: (ap_seen.get(len(q["zone"].aps), 0),
                                      len(q["zone"].aps)))
        pick = peers[0]
        chosen.append(pick)
        seen.add(f)
        ap_seen[len(pick["zone"].aps)] = ap_seen.get(len(pick["zone"].aps), 0) + 1
        if len(chosen) == n:
            break
    return chosen


def panel_zone_law(ax, r, zcol, first):
    """(b) accepted law of one zone against the exact Gibbs reference."""
    zone = r["zone"]
    rank = np.argsort(-r["uref"])                    # high utility first
    ref = r["pref"][rank]
    key = {tuple(int(x) for x in row): t for t, row in enumerate(r["rows"][rank])}
    meas = np.zeros(len(ref))
    for row, wt in zip(r["codes"], r["weights"]):
        meas[key[tuple(int(x) for x in row)]] += wt
    if meas.sum() > 0:
        meas /= meas.sum()

    xs = np.arange(len(ref))
    # the classical sampler of Sec. V-B drew these, so they are sampled, not
    # measured; the TVD ties the panel to the number the text quotes
    tv = 0.5 * float(np.abs(meas - ref).sum())
    ax.bar(xs, meas, width=0.9, color=_tint(zcol.get(zone.idx, "#888"), 0.85),
           label=f"sampled,\nTVD {tv:.3f}", zorder=2)
    ax.step(np.concatenate([[-0.5], xs + 0.5]), np.concatenate([[ref[0]], ref]),
            where="pre", color="black", lw=1.0, label=r"$\propto e^{\lambda J_z}$",
            zorder=3)
    # the note runs up the band rather than across it, so the band can stay
    # narrow at print size without the text running off the axes
    pad = max(3, len(ref) * 0.16)
    ax.axvspan(len(ref) - 0.5, len(ref) + pad, color=_tint("#c1440e", 0.09), lw=0)
    ax.text(len(ref) + pad * 0.45, ax.get_ylim()[1] * 0.5,
            "infeasible", rotation=90,
            fontsize=FS_LEGEND, color="#c1440e", ha="center", va="center")
    ax.set_xlim(-0.8, len(ref) + pad)
    n_ap = len(zone.aps)
    ax.set_title(f"zone Z{zone.idx}: {n_ap} AP{'' if n_ap == 1 else 's'},\n"
                 f"$N_z$={zone.n_ue}, $|\mathcal{{F}}_z|$={len(ref)}",
                 fontsize=FS_TITLE)
    ax.set_xlabel("rank by $J_z$", fontsize=FS_LABEL)
    if first:
        ax.set_ylabel("accepted probability", fontsize=FS_LABEL)
    ax.legend(fontsize=FS_LEGEND, framealpha=0.9, loc="upper right",
              bbox_to_anchor=(0.86, 1.0), borderpad=0.25, labelspacing=0.25,
              handlelength=1.1, handletextpad=0.4, borderaxespad=0.2)
    ax.tick_params(labelsize=FS_TICK)


def strongest_pair(rep, only=None):
    """The most dependent pair of boundary UEs in a zone's report.

    Returns (tv, ka, kb, joint, product) with the empirical joint over that
    pair and the outer product of its own marginals, both taken from the
    retained draws with their reconstruction weights.
    """
    zone, bl = rep["zone"], rep["zone"].boundary_local
    codes, w = rep["codes"], rep["weights"]
    if len(bl) < 2 or len(codes) == 0:
        return None
    best = None
    for a in range(len(bl)):
        for b in range(a + 1, len(bl)):
            ka, kb = bl[a], bl[b]
            if only and {int(zone.ue[ka]), int(zone.ue[kb])} != set(only):
                continue
            j = np.zeros((len(zone.cand[ka]), len(zone.cand[kb])))
            for row, wt in zip(codes, w):
                j[row[ka], row[kb]] += wt
            if j.sum() <= 0:
                continue
            j = j / j.sum()
            prod = np.outer(j.sum(axis=1), j.sum(axis=0))
            tv = 0.5 * float(np.abs(j - prod).sum())
            if best is None or tv > best[0]:
                best = (tv, ka, kb, j, prod)
    return best


def panel_boundary(ax, item, inst, reports, zcol, first):
    """(c) what a joint report carries that a marginal exchange would not.

    The paper's boundary message is a list of retained *joint* draws, and it
    says the product of single-UE marginals is only a one-pass consensus
    estimate: the correlations among boundary UEs live in the joint list, not
    in the product.  The panel puts the two side by side for the most
    dependent pair of boundary UEs in a zone.  The bar to read first is the
    red one -- a combination the joint rules out entirely, which the product
    still backs with a fifth of its belief.
    """
    ri, (tv, ka, kb, joint, prod) = item
    rep = reports[ri]
    zone = rep["zone"]
    ua, ub = zone.ue[ka], zone.ue[kb]
    na, nb = joint.shape

    combos = [(x, y) for x in range(na) for y in range(nb)]
    xs = np.arange(len(combos))
    jv = np.array([joint[x, y] for x, y in combos])
    pv = np.array([prod[x, y] for x, y in combos])

    # a combination absent from F_z is not rare, it is infeasible: the two UEs
    # would break an owned RB or AP limit
    rows = rep["rows"]
    bad = np.array([not ((rows[:, ka] == x) & (rows[:, kb] == y)).any()
                    for x, y in combos])

    # an order set by the RBs alone, the shared ones last, so two zones showing
    # the same UEs have the same axis and differ in which bar is ruled out
    rb = [(int(zone.cand[ka][x]), int(zone.cand[kb][y])) for x, y in combos]
    order = sorted(range(len(combos)),
                   key=lambda i: (rb[i][0] == rb[i][1],
                                  rb[i][0] if rb[i][0] == rb[i][1] else -rb[i][0]))
    combos = [combos[i] for i in order]
    jv, pv, bad = jv[order], pv[order], bad[order]

    ax.bar(xs - 0.19, jv, width=0.36, color=_tint(zcol.get(zone.idx, "#888"), 0.95),
           label="joint samples")
    ax.bar(xs[~bad] + 0.19, pv[~bad], width=0.36, facecolor="none",
           edgecolor="#333333", hatch="////", lw=0.7, label="marginal product")
    ax.bar(xs[bad] + 0.19, pv[bad], width=0.36, facecolor="none",
           edgecolor="#c1440e", hatch="////", lw=1.1)

    top = max(jv.max(), pv.max())
    ax.set_ylim(0, top * 1.75)                     # headroom for the key
    ax.set_yticks([t for t in np.arange(0, 1.01, 0.2) if t <= top * 1.3])
    for i in np.where(bad)[0]:
        # one short word: two lines were wide enough to reach the neighbouring
        # bar once the composite narrows these panels
        # right-aligned to the bar so it cannot run off the axes, and lifted
        # clear of the neighbouring bars it now extends over
        y = max([pv[i]] + [max(jv[k], pv[k]) for k in (i - 1,) if k >= 0])
        ax.annotate("infeasible", (i + 0.37, y), textcoords="offset points",
                    xytext=(0, 3), ha="right", va="bottom", fontsize=FS_LEGEND,
                    color="#c1440e")

    ax.set_title(f"zone Z{zone.idx},\nboundary UEs {ua} & {ub}",
                 fontsize=FS_TITLE)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{int(zone.cand[ka][x])}\n{int(zone.cand[kb][y])}"
                        for x, y in combos], fontsize=FS_TICK)
    ax.set_xlabel("joint RB choice", fontsize=FS_LABEL)
    if first:
        ax.set_ylabel("probability", fontsize=FS_LABEL)
    ax.legend(fontsize=FS_LEGEND, framealpha=0.9, loc="upper right",
              borderpad=0.2, labelspacing=0.2, handlelength=1.0,
              handletextpad=0.3, borderaxespad=0.2)
    ax.tick_params(labelsize=FS_TICK)


def ablation_data():
    """Utility with the retained joint list, and with marginals only.

    `use_joint=False` treats each zone as though it had reported one marginal
    per boundary UE: nothing is conditioned after a commitment, so the
    correlations never re-enter.  Everything else -- the sampler, the guard,
    the commitment order -- is identical, so the difference is attributable to
    the report format alone.
    """
    if os.path.exists(ABLATION_CACHE):
        return np.load(ABLATION_CACHE)["data"]
    rows = []
    for g in ABLATION_G:
        for sd in ABLATION_SEEDS:
            inst = build_instance(sd, g=g)
            opt, _, ok = solve_centralized(inst)
            if not ok:
                continue
            part = partition_aps(inst)
            ub = utility_scale(inst)
            kw = dict(beta=BETA, ubar=ub, k_accept=K_ACCEPT,
                      shot_budget=SHOT_BUDGET)
            a = run_protocol(inst, part, rng=np.random.default_rng(5),
                             use_joint=True, **kw)
            b = run_protocol(inst, part, rng=np.random.default_rng(5),
                             use_joint=False, **kw)
            if not (a["feasible"] and b["feasible"]):
                # the utility of an assignment that breaks a constraint, or
                # leaves a UE out, is not comparable with the optimum
                print(f"ablation g={g} seed={sd} left out: feasible "
                      f"joint={a['feasible']} one-pass={b['feasible']}, utility "
                      f"{100 * a['utility'] / opt:.2f} {100 * b['utility'] / opt:.2f}")
                continue
            rows.append((100 * b["utility"] / opt, 100 * a["utility"] / opt))
    data = np.array(rows)
    np.savez(ABLATION_CACHE, data=data)
    return data


def panel_ablation(ax, data, first=False):
    """(c3) what dropping the re-conditioning costs.

    One point per instance: the utility reached when each zone's marginals
    are taken once and never revisited, against the utility reached when the
    retained joint list is re-conditioned after every commitment.  Points
    above the diagonal are instances where keeping the joint list helped.
    """
    lo_v, hi_v = data[:, 0], data[:, 1]
    # extra room below: the summary sits in the lower-right corner, and one
    # instance falls in that corner when the axis starts just under the data
    lo = min(data.min(), 96.0) - 2.0     # room under the lowest point for the stats
    hi = max(data.max(), 100.0) + 0.4

    ax.plot([lo, hi], [lo, hi], "-", color="#999999", lw=1.0, zorder=1)
    # below the line near its lower end, where no instance falls
    mid = lo + 0.62 * (hi - lo)
    ax.annotate("equal", (mid, mid), textcoords="offset points", xytext=(5, -3),
                ha="left", va="top", fontsize=FS_LEGEND, color="#777777")
    ax.plot(lo_v, hi_v, "o", ms=4.2, color=COL_RATIO, mec="white", mew=0.6,
            zorder=3)

    won = int((hi_v > lo_v).sum())
    gap = float((hi_v - lo_v).mean())
    ax.text(0.96, 0.03, f"+{gap:.1f} pp avg,\n{won}/{len(data)} above",
            transform=ax.transAxes, ha="right", va="bottom",
            fontsize=FS_LEGEND, color=COL_RATIO, linespacing=1.25)

    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ticks = [t for t in range(90, 101, 2) if lo <= t <= hi]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_title("cost of dropping\nthe joint list", fontsize=FS_TITLE)
    ax.set_xlabel("one-pass [%]", fontsize=FS_LABEL)
    ax.set_ylabel("re-conditioned [%]", fontsize=FS_LABEL)
    ax.grid(alpha=0.3, lw=0.5)
    ax.tick_params(labelsize=FS_TICK)


def panel_order(ax, res):
    """(d) the order decimation fixed the boundary UEs.

    One point per boundary UE, not per iteration: the x position is where
    that UE fell in the commitment sequence, so the panel says which
    overlaps were resolved early, not how many times anything was repeated.
    """
    conf = [t["conf"] for t in res["trace"]]
    ax.plot(np.arange(1, len(conf) + 1), conf, "o", ms=2.6, color="#1f6fb4")
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("boundary UE", fontsize=FS_LABEL)
    ax.set_ylabel(r"confidence $\gamma_i$", fontsize=FS_LABEL)
    n_exc = res["exceptions"]
    # The re-sample count moves off the title and into the panel.  This is the
    # narrowest column in the composite and the panel letter now sits in front
    # of the title, which left the count fitting at one digit and overflowing
    # at two -- a caption that breaks on the value it reports.  Inside the
    # axes it has room at any count, in a corner the curve does not reach.
    ax.set_title("fixing order,\nleast ambiguous first",
                 fontsize=FS_TITLE)
    ax.annotate(f"{n_exc} exception\nre-sample{'' if n_exc == 1 else 's'}",
                (0.97, 0.95), xycoords="axes fraction", ha="right", va="top",
                fontsize=FS_LEGEND, color="#555555")
    ax.grid(alpha=0.3, lw=0.5)
    ax.tick_params(labelsize=FS_TICK)


def main():
    (ratio, seed, inst, part, res, opt), all_ratios = pick_seed()
    reports = res["reports"]
    active = [r for r in reports if r["zone"].n_ue > 0]
    holders = res["holders"]
    print(f"snapshot: g={G} seed={seed} UEs={inst.n_ue} zones={len(active)} "
          f"ratio={ratio:.2f}% (peers {min(all_ratios):.2f}-{max(all_ratios):.2f}%, "
          f"mean {np.mean(all_ratios):.2f}%)")

    cmap = plt.get_cmap("tab20")
    zcol = {z: cmap(i % 20) for i, z in
            enumerate(sorted(r["zone"].idx for r in active))}

    # Two-column layout at print size, with the map (a) on the left at full
    # height and a 2 x 3 block beside it: the zone laws and the decimation
    # order above, the three (c) panels below.  Stacking the panels instead
    # made the figure a page tall.  Positions are in inches; the block's
    # columns are separated by spacer columns sized to what sits in the gap
    # (tick labels only in the middle, a y-label before the third column).
    H = 3.95
    t_top, map_w, b_bot, row_gap = 0.36, 2.6, 0.52, 0.72
    top_f = 1 - t_top / H
    fig = plt.figure(figsize=(FIG_W, H))
    left = fig.add_gridspec(1, 1, left=0.03 / FIG_W, right=(0.03 + map_w) / FIG_W,
                            top=top_f, bottom=top_f - map_w / H)
    x0, x1 = (0.03 + map_w + 0.56) / FIG_W, 0.975
    h_ax = (H - t_top - b_bot - row_gap) / 2
    blk = fig.add_gridspec(2, 5, width_ratios=[1, 0.44, 1, 0.48, 1],
                           left=x0, right=x1, top=top_f, bottom=b_bot / H,
                           wspace=0, hspace=row_gap / h_ax)
    cell = {(r, c): blk[r, 2 * c] for r in range(2) for c in range(3)}

    pairs = [(ri, best) for ri, rep in enumerate(reports)
             if (best := strongest_pair(rep)) is not None]
    pairs.sort(key=lambda it: -it[1][0])
    # the pairs chosen for SEED if they are there, else the most dependent
    at = {reports[ri]["zone"].idx: ri for ri, _ in pairs}
    chosen = [(at[z], strongest_pair(reports[at[z]], pr))
              for z, pr in PAIRS.items() if z in at]
    if len(chosen) == len(PAIRS) and all(best for _, best in chosen):
        pairs = chosen
    else:
        pairs = pairs[:N_BND_PANELS]
    mark = sorted({int(reports[ri]["zone"].ue[k])
                   for ri, best in pairs for k in best[1:3]})

    ax_map = fig.add_subplot(left[0])
    panel_map(ax_map, inst, part, active, zcol, mark=mark)
    _tag(ax_map, "a")

    by_idx = {r["zone"].idx: r for r in active}
    zone_panels = ([by_idx[z] for z in ZONE_PANELS]
                   if all(z in by_idx for z in ZONE_PANELS)
                   else pick_zone_panels(active, N_ZONE_PANELS))
    for j, r in enumerate(zone_panels):
        ax = fig.add_subplot(cell[0, j])
        panel_zone_law(ax, r, zcol, j == 0)
        _tag(ax, f"b{j + 1}")

    for j, item in enumerate(pairs):
        ax = fig.add_subplot(cell[1, j])
        panel_boundary(ax, item, inst, reports, zcol, j == 0)
        _tag(ax, f"c{j + 1}")
    abl = ablation_data()
    ax = fig.add_subplot(cell[1, N_BND_PANELS])
    panel_ablation(ax, abl)
    _tag(ax, f"c{N_BND_PANELS + 1}")
    ax = fig.add_subplot(cell[0, N_ZONE_PANELS])
    panel_order(ax, res)
    _tag(ax, "d")

    # No figure title and no caption block: the caption belongs to the
    # document that places the figure, and the numbers behind this instance
    # are printed to stdout and recorded in fig/README.md.
    os.makedirs("fig", exist_ok=True)
    _save(fig, "fig/fig_snapshot", formats=("pdf", "png"), dpi=400,
          bbox_inches="tight", pad_inches=0.02)      # no empty margin
    plt.close(fig)
    print("wrote fig/fig_snapshot.pdf and .png")

    # ---- the same panels again, standalone and separately editable -------
    os.makedirs(PANEL_DIR, exist_ok=True)
    # clear this script's own panels first: names carry zone and UE indices,
    # so a changed instance would otherwise leave stale files behind
    for old in glob.glob(f"{PANEL_DIR}/snapshot_*"):
        os.remove(old)
    specs = [("snapshot_a_partition", (6.4, 6.4),
              lambda ax: panel_map(ax, inst, part, active, zcol, mark=mark))]
    for j, r in enumerate(zone_panels):
        specs.append((f"snapshot_b{j+1}_zone_law_Z{r['zone'].idx}", (4.2, 3.2),
                      lambda ax, r=r: panel_zone_law(ax, r, zcol, True)))
    for j, item in enumerate(pairs):
        zi = reports[item[0]]["zone"]
        ua, ub = zi.ue[item[1][1]], zi.ue[item[1][2]]
        specs.append((f"snapshot_c{j+1}_joint_Z{zi.idx}_UE{ua}_{ub}", (4.0, 3.2),
                      lambda ax, item=item: panel_boundary(
                          ax, item, inst, reports, zcol, True)))
    specs.append((f"snapshot_c{N_BND_PANELS+1}_ablation_joint_vs_marginals",
                  (3.4, 3.2), lambda ax: panel_ablation(ax, abl)))
    specs.append(("snapshot_d_decimation_order", (4.2, 3.2),
                  lambda ax: panel_order(ax, res)))
    if GEO:
        # (a) once more with the campus pulled to grey.  The colour map is the
        # one in use: it is what the panel points at, and the markers carry
        # white strokes so they read over it.  The muted one is there for a
        # page too dense to spend hue on context.  Same instance, same marks,
        # one setting apart -- written rather than rebuilt by hand.
        specs.append(("snapshot_a_partition_muted_basemap", (6.4, 6.4),
                      lambda ax: panel_map(ax, inst, part, active, zcol,
                                           desat=0.85, mark=mark)))

    for stem, size, draw in specs:
        f, a = plt.subplots(figsize=size)
        draw(a)
        _tag(a, stem.split("_")[1])      # the letter the file is named for
        f.tight_layout()
        _save(f, f"{PANEL_DIR}/{stem}", bbox_inches="tight", dpi=200)
        plt.close(f)
    print(f"wrote {len(specs)} standalone panels to {PANEL_DIR}/ (pdf + svg + png)")


if __name__ == "__main__":
    main()
