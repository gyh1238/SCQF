from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch
from matplotlib.patheffects import withStroke

from scqf.network.instance import make_instance, utility_scale
from experiments.evaluation.export import save_eps
from scqf.network.partition import partition_aps
from scqf.coordination.protocol import run_protocol
from scqf.network.reference import solve_centralized
from scqf.network.cost import BUDGET_DEFAULT

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures" / "campus_coordination"

G = 5
SEED = 176
BETA = 1.5
K_ACCEPT = 200
SHOT_BUDGET = 10_000
FIG_W = 7.16
FS_TITLE = 8
FS_LABEL = 7.5
FS_TICK = 7
FS_LEGEND = 6.8
FS_MAP_ZONE = 6.2
FS_MAP_KEY = 7
COL_RATIO = "#1f6fb4"

GEO = True
BASEMAP_DESAT = 0.0

ZONE_PANELS = (3, 5)
PAIRS = {3: (6, 25), 5: (6, 25)}
ABLATION_CACHE = Path(__file__).resolve().parent / "cache" / "ablation_data.npz"
ABLATION_G = (4, 5, 6, 7)
ABLATION_SEEDS = range(4)


def _tint(color, frac):
    r, g, b = to_rgb(color)
    return (1 - frac + frac * r, 1 - frac + frac * g, 1 - frac + frac * b)


def _shade(color, frac):
    r, g, b = to_rgb(color)
    return ((1 - frac) * r, (1 - frac) * g, (1 - frac) * b)


def _raster_dpi(fig, floor=200):
    need = float(floor)
    fig.canvas.draw()
    for ax in fig.axes:
        for im in ax.get_images():
            h, w = np.shape(im.get_array())[:2]
            box = ax.get_window_extent()
            need = max(need, w / (box.width / fig.dpi),
                       h / (box.height / fig.dpi))
    return need


def _save(fig, stem, formats=("pdf", "png"), **kw):
    vector_dpi = None
    for ext in formats:
        kw_ext = dict(kw)
        if ext == "pdf":
            if vector_dpi is None:
                vector_dpi = _raster_dpi(fig, floor=kw.get("dpi", 200))
            kw_ext["dpi"] = vector_dpi
        fig.savefig(f"{stem}.{ext}", transparent=True, **kw_ext)


def build_instance(seed, g=None):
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


def _tag(ax, letter):
    ax.title.set_text(f"({letter}) {ax.title.get_text()}")


def _place_zone_labels(ax, inst, part, active, lo, hi, bset, zcol, mark=(), plain=False):
    span = float(hi[0] - lo[0])
    ax.apply_aspect()
    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    dpp = span / ax.get_window_extent(renderer).width
    pt = fig.dpi / 72.0 * dpp

    def rect(cx, cy, w, h):
        return (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)

    def overlap(r1, r2):
        dx = min(r1[2], r2[2]) - max(r1[0], r2[0])
        dy = min(r1[3], r2[3]) - max(r1[1], r2[1])
        return dx * dy if dx > 0 and dy > 0 else 0.0

    ap_half = (np.sqrt(62) / 2 + 1.2) * pt
    ue_half = (np.sqrt(18) / 2 + 0.9) * pt
    aps = [rect(x, y, 2 * ap_half, 2 * ap_half) for x, y in inst.ap_xy]
    ues = [rect(*inst.ue_xy[i], 2 * ue_half, 2 * ue_half) for i in bset]

    angles = np.deg2rad(np.arange(0, 360, 22.5))
    for i in mark:
        kw = dict(fontsize=FS_MAP_ZONE, fontweight="bold", color="#c1440e",
                  ha="center", va="center", zorder=7,
                  path_effects=[withStroke(linewidth=1.8, foreground="white")])
        t = ax.text(*inst.ue_xy[i], f"UE {i}", **kw)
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
        t.set_position(best[1])
        aps.append(best[2])

    items = []
    for r in active:
        zone = r["zone"]
        st = part.stats[zone.idx]
        text = f"Zone {zone.idx}" if plain else f"Z{zone.idx}\n{st['n2q']}"
        t = ax.text(0, 0, text, fontsize=FS_MAP_ZONE, linespacing=0.9)
        ext = t.get_window_extent(renderer)
        t.remove()
        pad = 2 * 0.15 * FS_MAP_ZONE * pt + 1.3 * pt
        items.append((text, inst.ap_xy[zone.aps], ext.width * dpp + pad,
                      ext.height * dpp + pad, zcol.get(zone.idx, "#999999")))

    placed = [None] * len(items)
    for _ in range(3):
        for k, (text, own, w, h, _) in enumerate(items):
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

    for (text, *_, col), box in zip(items, placed):
        ax.annotate(text, ((box[0] + box[2]) / 2, (box[1] + box[3]) / 2),
                    fontsize=FS_MAP_ZONE, ha="center", va="center", zorder=6,
                    linespacing=0.9,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=col,
                              lw=1.3, alpha=0.9))


def panel_map(ax, inst, part, active, zcol, desat=None, mark=(), plain=False):
    if inst.geo is not None:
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
    terr = part.zone_of[np.argmin(d2, axis=2)]

    on_map = inst.geo is not None
    if on_map:
        from scqf.network import geo as campus
        img, extent = campus.basemap(
            inst.geo, desat=BASEMAP_DESAT if desat is None else desat)
        ax.imshow(img, extent=extent, origin="upper",
                  interpolation="antialiased", zorder=-1)

    for z in range(len(part.zones)):
        if not part.zones[z]:
            continue
        m = (terr == z).astype(float)
        if on_map:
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

    def halo(width):
        return [withStroke(linewidth=width, foreground="white")] if on_map else []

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

    if not plain:
        ax.set_title(f"{BUDGET_DEFAULT} two-qubit budget: "
                     f"{inst.n_ap} APs, {inst.n_ue} UEs\n"
                     f"$\\rightarrow$ {len(active)} zones, "
                     f"$|\\mathcal{{B}}|$={len(part.boundary)} boundary UEs "
                     f"({100*part.boundary_density:.0f}%)", fontsize=FS_TITLE, pad=4)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_aspect("equal")
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    _place_zone_labels(ax, inst, part, active, lo, hi, bset, zcol, mark, plain)
    names = (("access point (colour = zone)", "link to a candidate access point",
              "user shared by two zones", "user inside one zone") if plain else
             ("AP (colour = zone)", "UE-to-candidate-AP link", "boundary UE",
              "interior UE"))
    if plain:
        ax.legend(handles=[
            Patch(facecolor="#bbbbbb", edgecolor="black", label=names[0]),
            plt.Line2D([], [], color=_tint("#c1440e", 0.55), lw=0.9, label=names[1]),
            plt.Line2D([], [], marker="o", ls="", mfc="white", mec="#c1440e",
                       mew=1.1, ms=5, label=names[2]),
            plt.Line2D([], [], marker="o", ls="", color="#999999", ms=3.5,
                       label=names[3])],
            loc="upper center", bbox_to_anchor=(0.5, -0.01), fontsize=FS_MAP_KEY,
            ncol=2, frameon=False, handletextpad=0.4, columnspacing=1.2,
            labelspacing=0.3, handlelength=1.6)
        return
    ax.legend(handles=[
        Patch(facecolor="#bbbbbb", edgecolor="black", label=names[0]),
        plt.Line2D([], [], color=_tint("#c1440e", 0.55), lw=0.9,
                   label=names[1]),
        plt.Line2D([], [], marker="o", ls="", mfc="white", mec="#c1440e",
                   mew=1.1, ms=5, label=names[2]),
        plt.Line2D([], [], marker="o", ls="", color="#999999", ms=3.5,
                   label=names[3])],
        loc="upper left", bbox_to_anchor=(-0.01, -0.005), fontsize=FS_MAP_KEY,
        ncol=2, frameon=False, handletextpad=0.4, columnspacing=0.8,
        borderpad=0.2, labelspacing=0.25, handlelength=1.6,
        title=("outline: zone territory (nearest AP)\n"
               "basemap: campus; APs on masts,\n"
               "UEs on open ground"
               if on_map else "shading: zone territory (nearest AP)"),
        title_fontsize=FS_MAP_KEY, alignment="left")


def panel_zone_law(ax, r, zcol, first):
    zone = r["zone"]
    rank = np.argsort(-r["uref"])
    ref = r["pref"][rank]
    key = {tuple(int(x) for x in row): t for t, row in enumerate(r["rows"][rank])}
    meas = np.zeros(len(ref))
    for row, wt in zip(r["codes"], r["weights"]):
        meas[key[tuple(int(x) for x in row)]] += wt
    if meas.sum() > 0:
        meas /= meas.sum()

    xs = np.arange(len(ref))
    tv = 0.5 * float(np.abs(meas - ref).sum())
    ax.bar(xs, meas, width=0.9, color=_tint(zcol.get(zone.idx, "#888"), 0.85),
           label=f"sampled,\nTVD {tv:.3f}", zorder=2)
    ax.step(np.concatenate([[-0.5], xs + 0.5]), np.concatenate([[ref[0]], ref]),
            where="pre", color="black", lw=1.0, label=r"$\propto e^{\lambda J_z}$",
            zorder=3)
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
    ri, (tv, ka, kb, joint, prod) = item
    rep = reports[ri]
    zone = rep["zone"]
    ua, ub = zone.ue[ka], zone.ue[kb]
    na, nb = joint.shape

    combos = [(x, y) for x in range(na) for y in range(nb)]
    xs = np.arange(len(combos))
    jv = np.array([joint[x, y] for x, y in combos])
    pv = np.array([prod[x, y] for x, y in combos])

    rows = rep["rows"]
    bad = np.array([not ((rows[:, ka] == x) & (rows[:, kb] == y)).any()
                    for x, y in combos])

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
    ax.set_ylim(0, top * 1.75)
    ax.set_yticks([t for t in np.arange(0, 1.01, 0.2) if t <= top * 1.3])
    for i in np.where(bad)[0]:
        ax.annotate("infeasible", (i + 0.19, pv[i]), textcoords="offset points",
                    xytext=(0, 2.5), ha="center", va="bottom", rotation=90,
                    fontsize=FS_LEGEND, color="#c1440e")

    ax.set_title(f"zone Z{zone.idx},\nboundary UEs {ua} & {ub}",
                 fontsize=FS_TITLE)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{int(zone.cand[ka][x])}\n{int(zone.cand[kb][y])}"
                        for x, y in combos], fontsize=FS_TICK)
    ax.set_xlabel("joint RB choice", fontsize=FS_LABEL)
    if first:
        ax.set_ylabel("probability", fontsize=FS_LABEL)
    ax.legend(fontsize=FS_LEGEND, framealpha=0.9, loc="upper right",
              borderpad=0.12, labelspacing=0.2, handlelength=0.75,
              handletextpad=0.25, borderaxespad=0.2)
    ax.tick_params(labelsize=FS_TICK)


def ablation_data():
    if ABLATION_CACHE.exists():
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
                print(f"ablation g={g} seed={sd} left out: feasible "
                      f"joint={a['feasible']} one-pass={b['feasible']}, utility "
                      f"{100 * a['utility'] / opt:.2f} {100 * b['utility'] / opt:.2f}")
                continue
            rows.append((100 * b["utility"] / opt, 100 * a["utility"] / opt))
    data = np.array(rows)
    np.savez(ABLATION_CACHE, data=data)
    return data


def panel_ablation(ax, data, first=False):
    lo_v, hi_v = data[:, 0], data[:, 1]
    lo = min(data.min(), 96.0) - 2.0
    hi = max(data.max(), 100.0) + 0.4

    ax.plot([lo, hi], [lo, hi], "-", color="#999999", lw=1.0, zorder=1)
    mid = lo + 0.62 * (hi - lo)
    ax.annotate("equal", (mid, mid), textcoords="offset points", xytext=(5, -3),
                ha="left", va="top", fontsize=FS_LEGEND, color="#777777")
    ax.plot(lo_v, hi_v, "o", ms=4.2, color=COL_RATIO, mec="white", mew=0.6,
            zorder=3)

    gap = float((hi_v - lo_v).mean())
    ax.text(0.96, 0.03, f"+{gap:.1f} pp avg",
            transform=ax.transAxes, ha="right", va="bottom",
            fontsize=FS_LEGEND, color=COL_RATIO, linespacing=1.25)

    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ticks = [t for t in range(90, 101, 2) if lo <= t <= hi]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_title("effect of sequential\nconditioning", fontsize=FS_TITLE)
    ax.set_xlabel("one-pass [%]", fontsize=FS_LABEL)
    ax.set_ylabel("sequential\nconditioning [%]", fontsize=FS_LABEL,
                  linespacing=1.15, labelpad=1)
    ax.grid(alpha=0.3, lw=0.5)
    ax.tick_params(labelsize=FS_TICK)


def panel_order(ax, res):
    conf = [t["conf"] for t in res["trace"]]
    ax.plot(np.arange(1, len(conf) + 1), conf, "o", ms=2.6, color="#1f6fb4")
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("boundary UE", fontsize=FS_LABEL)
    ax.set_ylabel("confidence", fontsize=FS_LABEL)
    n_exc = res["exceptions"]
    ax.set_title("fixing order,\nleast ambiguous first",
                 fontsize=FS_TITLE)
    ax.annotate(f"{n_exc} exception\nre-sample{'' if n_exc == 1 else 's'}",
                (0.97, 0.95), xycoords="axes fraction", ha="right", va="top",
                fontsize=FS_LEGEND, color="#555555")
    ax.grid(alpha=0.3, lw=0.5)
    ax.tick_params(labelsize=FS_TICK)


def main():
    ratio, seed, inst, part, res, opt = run_seed(SEED)
    reports = res["reports"]
    active = [r for r in reports if r["zone"].n_ue > 0]
    print(f"campus: g={G} seed={seed} UEs={inst.n_ue} zones={len(active)} "
          f"ratio={ratio:.2f}%")

    cmap = plt.get_cmap("tab20")
    zcol = {z: cmap(i % 20) for i, z in
            enumerate(sorted(r["zone"].idx for r in active))}

    H = 3.95
    t_top, map_w, b_bot, row_gap = 0.36, 2.6, 0.52, 0.72
    top_f = 1 - t_top / H
    fig = plt.figure(figsize=(FIG_W, H))
    left = fig.add_gridspec(1, 1, left=0.03 / FIG_W, right=(0.03 + map_w) / FIG_W,
                            top=top_f, bottom=top_f - map_w / H)
    x0, x1 = (0.03 + map_w + 0.56) / FIG_W, 0.975
    h_ax = (H - t_top - b_bot - row_gap) / 2
    blk = fig.add_gridspec(2, 5, width_ratios=[1, 0.44, 1, 0.58, 1],
                           left=x0, right=x1, top=top_f, bottom=b_bot / H,
                           wspace=0, hspace=row_gap / h_ax)
    cell = {(r, c): blk[r, 2 * c] for r in range(2) for c in range(3)}

    at = {rep["zone"].idx: ri for ri, rep in enumerate(reports)}
    pairs = [(at[z], strongest_pair(reports[at[z]], pr)) for z, pr in PAIRS.items()]
    mark = sorted({int(reports[ri]["zone"].ue[k])
                   for ri, best in pairs for k in best[1:3]})

    ax_map = fig.add_subplot(left[0])
    panel_map(ax_map, inst, part, active, zcol, mark=mark)
    _tag(ax_map, "a")

    by_idx = {r["zone"].idx: r for r in active}
    zone_panels = [by_idx[z] for z in ZONE_PANELS]
    for j, r in enumerate(zone_panels):
        ax = fig.add_subplot(cell[0, j])
        panel_zone_law(ax, r, zcol, j == 0)
        _tag(ax, f"b{j + 1}")

    for j, item in enumerate(pairs):
        ax = fig.add_subplot(cell[1, j])
        panel_boundary(ax, item, inst, reports, zcol, j == 0)
        _tag(ax, f"c{j + 1}")
    abl = ablation_data()
    ax = fig.add_subplot(cell[1, len(pairs)])
    panel_ablation(ax, abl)
    _tag(ax, f"c{len(pairs) + 1}")
    ax = fig.add_subplot(cell[0, len(zone_panels)])
    panel_order(ax, res)
    _tag(ax, "d")

    OUT.parent.mkdir(exist_ok=True)
    _save(fig, OUT, formats=("pdf", "png"), dpi=400,
          bbox_inches="tight", pad_inches=0.02)
    save_eps(fig, OUT.with_suffix(".eps"), dpi=_raster_dpi(fig, floor=400),
             bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print(f"wrote {OUT}.pdf, .png and .eps")


if __name__ == "__main__":
    main()
